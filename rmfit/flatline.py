"""Flat-line test for a running AZURE2 fit (the evaluator 2026-11-30: "This flat fit issue seems to happen a lot").

An AZURE2 mode-2 fit (``--use-gradient`` or MIGRAD) can reach its minimum and then keep iterating for hours without
improving and without exiting.  Its log keeps growing, so a "log silent for 1 h" test never fires
(one fit: best 9214.74 at iteration 3,570, still 9214.74 at iteration 24,410, ten hours of a
24-core slot).  This module reads the ``Iteration: N  Chi-Squared: X`` lines of the fit log and says whether the fit
is FLAT: at least ``min_iter`` iterations done and no improvement of the best chi2 by more than ``tol`` in the last
``patience`` iterations.

By hand or from a waiter::

    python3 -m rmfit.flatline log_fit_0.txt            # exit 0 improving / too early / ended, 3 flat,
                                                       # 2 no iteration lines, 4 in MIGRAD's final Hessian (below)

As a guard inside a job script (stops the fit itself, so it does not depend on a live session)::

    python3 -m rmfit.flatline log_fit_0.txt --guard --kill-child-of $$ --param output/param.fit &

The guard checks every ``--interval`` seconds while the parent shell lives; on FLAT it copies ``--param`` to
``<param>.flat_<date>.sav`` BEFORE stopping the fit, sends TERM to the parent's child processes whose name starts with
``--name`` (default AZURE2), writes one line to ``<log>.flatline`` and exits 3.  NOTE: AZURE2 writes param.fit at
whatever point is being evaluated, which can be a line-search trial point: re-score the snapshot (mode 1, into a
separate output directory) and compare with the "best" value reported here before using it.

THE FINAL HESSE IS NOT A FLAT FIT.  After MIGRAD reaches its minimum it may compute a numerical Hessian (HESSE),
about n(n+7)/2 function evaluations for n free parameters (7,620 for 120; 30,870 for 245), during which the iteration
counter runs on and chi2 stays at the minimum by design; the fit then exits with "valid minimum", param.sav and
errors.  Stopping it there keeps the minimum but loses the error matrix.  So: when the log carries the engine's
"computing a numerical Hessian (HESSE): about N function evaluations" note (engines of late 2026), the plateau must
outlast ``HESSE_MARGIN`` x N on top of ``patience`` before the fit counts as flat.  Older engines print no note: there
the test fires as before, and the message gives the HESSE estimate from the log's "of n free parameters" line so the
reader can tell a HESSE in progress from a stuck fit; ``--wait-hesse`` applies the same allowance from that estimate.
A fit that needs no error matrix (a structure test) can instead be stopped the moment the note appears: the guard's
``--stop-at-hesse``.  ``--max-calls=N`` of AZURE2 itself caps a MIGRAD fit; ``--use-lm`` takes its covariance from
the Jacobian and has no numerical HESSE.
(Found on another fit, 2026-11-30: a fit at iteration 8,210 of a 7,620-evaluation HESSE read as flat.)

Slow fits with few iterations (hundreds, a minute each) never reach the defaults: set ``--min-iter`` / ``--patience``
per fit (e.g. 200 / 150), or give the guard ``--flat-hours H`` (no gain for H hours of the guard's own watching).

Engine-free (no pyazr import).  Thresholds are per fit: ``tol`` should sit above the fit's thread noise (default the
larger of 0.05 and 1e-6 of the best chi2).
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import time
from typing import Iterable, List, Optional, Tuple

MIN_ITER = 2000
PATIENCE = 1500
TOL_ABS = 0.05
TOL_REL = 1.0e-6
HESSE_MARGIN = 1.25

_HESSE = re.compile(r"numerical Hessian \(HESSE\): about (\d+) function evaluations", re.I)
_NFREE = re.compile(r"of (\d+) free parameters", re.I)
_DONE = re.compile(r"MIGRAD converged|Thanks for using AZURE2", re.I)


def hesse_info(text: str) -> dict:
    """What the log says about MIGRAD's final numerical Hessian: ``announced`` (evaluations in the engine's HESSE
    note, None without one), ``nfree`` and ``estimate`` = nfree (nfree + 7) / 2 from the "of n free parameters" line,
    ``done`` (the fit has ended).  The LAST occurrence of each counts (a restart loop appends)."""
    a = _HESSE.findall(text)
    n = _NFREE.findall(text)
    nfree = int(n[-1]) if n else None
    return dict(announced=int(a[-1]) if a else None, nfree=nfree,
                estimate=(nfree * (nfree + 7)) // 2 if nfree else None, done=bool(_DONE.search(text)))

_LINE = re.compile(r"Iteration:\s*(\d+)\s+Chi-?Squared:\s*([-+0-9.eE]+|nan|inf)", re.I)


def parse_iterations(lines: Iterable[str]) -> List[Tuple[int, float]]:
    """(iteration, chi2) pairs of the LAST run in a log: a restart (the iteration number going down) starts over.
    Non-finite and unparsable values are skipped."""
    out: List[Tuple[int, float]] = []
    for ln in lines:
        for a, b in _LINE.findall(ln):            # one line can hold many entries (tab-separated, newer engines)
            try:
                it, x = int(a), float(b)
            except ValueError:
                continue
            if x != x or x in (float("inf"), float("-inf")):
                continue
            if out and it < out[-1][0]:
                out = []
            out.append((it, x))
    return out


def flat_status(points: List[Tuple[int, float]], min_iter: int = MIN_ITER, patience: int = PATIENCE,
                tol: Optional[float] = None, hesse: Optional[dict] = None, wait_hesse: bool = False) -> dict:
    """Is the fit flat?  ``best`` is the lowest chi2 so far; ``best_iter`` the iteration where the best last improved
    by more than ``tol`` (the start of the plateau).  flat = last iteration >= min_iter and last - best_iter >=
    patience.  Returns dict(n, last_iter, last, best, best_iter, since, tol, flat, why)."""
    if not points:
        return dict(n=0, last_iter=None, last=None, best=None, best_iter=None, since=None, tol=tol, flat=False,
                    why="no 'Iteration: N  Chi-Squared: X' lines")
    best, best_iter = points[0][1], points[0][0]
    for it, x in points[1:]:
        t = tol if tol is not None else max(TOL_ABS, TOL_REL * abs(best))
        if x < best - t:
            best, best_iter = x, it
        elif x < best:
            best = x                      # a gain below the threshold: keep the value, not the iteration
    t = tol if tol is not None else max(TOL_ABS, TOL_REL * abs(best))
    last_iter, last = points[-1]
    since = last_iter - best_iter
    h = hesse or {}
    allow = 0
    if h.get("announced"):
        allow = int(HESSE_MARGIN * h["announced"])
    elif wait_hesse and h.get("estimate"):
        allow = int(HESSE_MARGIN * h["estimate"])
    flat = bool(last_iter >= min_iter and since >= patience + allow and not h.get("done"))
    if h.get("done"):
        why = f"the fit has ended (best {best:.6g} at iteration {best_iter})"
    elif flat:
        why = f"FLAT at {best:.6g} since iteration {best_iter} ({since} iterations without a gain above {t:.3g})"
        if allow:
            why += f", beyond the {allow}-evaluation allowance for MIGRAD's final HESSE"
        elif h.get("estimate"):
            why += (f"; NOTE this may be MIGRAD's final numerical Hessian, about {h['estimate']} evaluations for "
                    f"{h['nfree']} free parameters ({max(h['estimate'] - since, 0)} to go if it began at the plateau): "
                    f"stopping keeps the minimum but loses the error matrix")
    elif allow and last_iter >= min_iter and since >= patience:
        why = (f"constant at {best:.6g} since iteration {best_iter} ({since} iterations), inside the {allow}-evaluation "
               f"allowance for MIGRAD's final numerical Hessian (HESSE): not flat")
    elif last_iter < min_iter:
        why = f"too early (iteration {last_iter} < {min_iter}); best {best:.6g} at iteration {best_iter}"
    else:
        why = f"improving: best {best:.6g} at iteration {best_iter}, {since} of {patience} iterations without a gain"
    in_hesse = bool(h.get("announced") and not h.get("done") and not flat)
    if in_hesse and "HESSE" not in why:
        why += f"; MIGRAD's final numerical Hessian has been announced ({h['announced']} evaluations)"
    return dict(n=len(points), last_iter=last_iter, last=last, best=best, best_iter=best_iter, since=since, tol=t,
                flat=flat, why=why, hesse_allowance=allow, in_hesse=in_hesse)


def check_log(path: str, **kw) -> dict:
    with open(path, "r", errors="replace") as f:
        text = f.read()
    return flat_status(parse_iterations(text.splitlines()), hesse=hesse_info(text), **kw)


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
        try:                                   # a finished process nobody has waited for yet is not alive
            with open(f"/proc/{pid}/stat") as f:
                if f.read().rsplit(")", 1)[-1].split()[0] == "Z":
                    return False
        except (OSError, IndexError):
            pass
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True


def _children(parent: int, name: str) -> List[int]:
    try:
        out = subprocess.run(["ps", "-o", "pid=,comm=", "--ppid", str(parent)], capture_output=True, text=True).stdout
    except OSError:
        return []
    pids = []
    for ln in out.splitlines():
        p = ln.split(None, 1)
        if len(p) == 2 and p[1].strip().startswith(name) and int(p[0]) != os.getpid():
            pids.append(int(p[0]))
    return pids


def guard(log: str, parent: int, name: str = "AZURE2", param: Optional[str] = None, interval: float = 300.0,
          max_checks: Optional[int] = None, flat_hours: Optional[float] = None, stop_at_hesse: bool = False,
          **kw) -> int:
    """Check ``log`` every ``interval`` s while ``parent`` lives; on FLAT snapshot ``param``, TERM the parent's
    children named ``name*`` and return 3.  Returns 0 when the parent has gone.  A new fit of the same job script
    (a restart loop) needs a new guard."""
    n = 0
    seen_best, seen_t = None, time.time()
    while _alive(parent):
        if os.path.exists(log):
            st = check_log(log, **kw)
            if st["n"] and (seen_best is None or st["best"] < seen_best - st["tol"]):
                seen_best, seen_t = st["best"], time.time()
            hours = (time.time() - seen_t) / 3600.0
            if (flat_hours and st["n"] and not st["flat"] and hours >= flat_hours and not st["hesse_allowance"]
                    and "ended" not in st["why"]):
                st["flat"] = True
                st["why"] = f"FLAT at {st['best']:.6g}: no gain above {st['tol']:.3g} in {hours:.1f} h of watching"
            if stop_at_hesse and st.get("in_hesse"):
                st["flat"] = True
                st["why"] = (f"minimum {st['best']:.6g} reached at iteration {st['best_iter']}; stopped at the start of "
                             f"MIGRAD's final numerical Hessian (--stop-at-hesse: no error matrix wanted)")
            if st["flat"]:
                stamp = time.strftime("%m-%d-%y_%H%M")
                snap = None
                if param and os.path.exists(param):
                    snap = f"{param}.flat_{stamp}.sav"
                    shutil.copy2(param, snap)                      # BEFORE the fit is stopped
                pids = _children(parent, name)
                for p in pids:
                    try:
                        os.kill(p, 15)
                    except ProcessLookupError:
                        pass
                msg = (f"{time.strftime('%Y-%m-%d %H:%M')} flatline guard: {st['why']}; last iteration "
                       f"{st['last_iter']}; stopped pid(s) {pids or 'none found'}; snapshot {snap or 'none'} "
                       f"(may be a trial point: re-score in mode 1 and compare with {st['best']:.6g})")
                print(msg, flush=True)
                try:
                    with open(log + ".flatline", "a") as f:
                        f.write(msg + "\n")
                except OSError:
                    pass
                return 3
        n += 1
        if max_checks is not None and n >= max_checks:
            return 0
        time.sleep(interval)
    return 0


def main(argv=None) -> int:
    import argparse
    p = argparse.ArgumentParser(prog="python3 -m rmfit.flatline", description=__doc__.split("\n\n")[0])
    p.add_argument("log", help="the fit log with 'Iteration: N  Chi-Squared: X' lines")
    p.add_argument("--min-iter", type=int, default=MIN_ITER)
    p.add_argument("--patience", type=int, default=PATIENCE, help="iterations without a gain above --tol")
    p.add_argument("--tol", type=float, default=None, help="chi2 gain that counts (default max(0.05, 1e-6 * best))")
    p.add_argument("--guard", action="store_true", help="keep checking and stop the fit when it is flat")
    p.add_argument("--kill-child-of", type=int, default=None, metavar="PID", help="guard: the job shell's pid ($$)")
    p.add_argument("--name", default="AZURE2", help="guard: process-name prefix of the fit (default AZURE2)")
    p.add_argument("--param", default=None, help="guard: parameter file to snapshot before stopping (output/param.fit)")
    p.add_argument("--interval", type=float, default=300.0, help="guard: seconds between checks")
    p.add_argument("--flat-hours", type=float, default=None,
                   help="guard: also flat when the best chi2 has not improved for this many hours of watching (slow fits)")
    p.add_argument("--stop-at-hesse", action="store_true",
                   help="guard: stop the fit as soon as the engine announces its final numerical Hessian (the minimum "
                        "is reached; the error matrix is given up).  For structure tests that need no errors")
    p.add_argument("--wait-hesse", action="store_true",
                   help="engines without the HESSE note: allow 1.25 n(n+7)/2 evaluations (n from the log) on top of --patience")
    a = p.parse_args(argv)
    kw = dict(min_iter=a.min_iter, patience=a.patience, tol=a.tol, wait_hesse=a.wait_hesse)
    if a.guard:
        if a.kill_child_of is None:
            p.error("--guard needs --kill-child-of PID (the job shell, $$)")
        return guard(a.log, a.kill_child_of, name=a.name, param=a.param, interval=a.interval,
                     flat_hours=a.flat_hours, stop_at_hesse=a.stop_at_hesse, **kw)
    if not os.path.exists(a.log):
        print(f"{a.log}: no such file")
        return 2
    st = check_log(a.log, **kw)
    print(f"{a.log}: {st['why']}" + (f"; last iteration {st['last_iter']} at {st['last']:.6g}" if st["n"] else ""))
    return 3 if st["flat"] else (2 if not st["n"] else (4 if st["in_hesse"] else 0))


if __name__ == "__main__":
    sys.exit(main())
