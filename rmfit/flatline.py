"""Flat-line test for a running AZURE2 fit (the evaluator 2026-11-30: "This flat fit issue seems to happen a lot").

An AZURE2 mode-2 fit (``--use-gradient`` or MIGRAD) can reach its minimum and then keep iterating for hours without
improving and without exiting.  Its log keeps growing, so a "log silent for 1 h" test never fires
(one fit: best 9214.74 at iteration 3,570, still 9214.74 at iteration 24,410, ten hours of a
24-core slot).  This module reads the ``Iteration: N  Chi-Squared: X`` lines of the fit log and says whether the fit
is FLAT: at least ``min_iter`` iterations done and no improvement of the best chi2 by more than ``tol`` in the last
``patience`` iterations.

By hand or from a waiter::

    python3 -m rmfit.flatline log_fit_0.txt            # exit 0 improving / too early, 3 flat, 2 no iteration lines

As a guard inside a job script (stops the fit itself, so it does not depend on a live session)::

    python3 -m rmfit.flatline log_fit_0.txt --guard --kill-child-of $$ --param output/param.fit &

The guard checks every ``--interval`` seconds while the parent shell lives; on FLAT it copies ``--param`` to
``<param>.flat_<date>.sav`` BEFORE stopping the fit, sends TERM to the parent's child processes whose name starts with
``--name`` (default AZURE2), writes one line to ``<log>.flatline`` and exits 3.  NOTE: AZURE2 writes param.fit at
whatever point is being evaluated, which can be a line-search trial point: re-score the snapshot (mode 1, into a
separate output directory) and compare with the "best" value reported here before using it.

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

_LINE = re.compile(r"Iteration:\s*(\d+)\s+Chi-?Squared:\s*([-+0-9.eE]+|nan|inf)", re.I)


def parse_iterations(lines: Iterable[str]) -> List[Tuple[int, float]]:
    """(iteration, chi2) pairs of the LAST run in a log: a restart (the iteration number going down) starts over.
    Non-finite and unparsable values are skipped."""
    out: List[Tuple[int, float]] = []
    for ln in lines:
        m = _LINE.search(ln)
        if not m:
            continue
        try:
            it, x = int(m.group(1)), float(m.group(2))
        except ValueError:
            continue
        if x != x or x in (float("inf"), float("-inf")):
            continue
        if out and it < out[-1][0]:
            out = []
        out.append((it, x))
    return out


def flat_status(points: List[Tuple[int, float]], min_iter: int = MIN_ITER, patience: int = PATIENCE,
                tol: Optional[float] = None) -> dict:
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
    flat = bool(last_iter >= min_iter and since >= patience)
    if flat:
        why = f"FLAT at {best:.6g} since iteration {best_iter} ({since} iterations without a gain above {t:.3g})"
    elif last_iter < min_iter:
        why = f"too early (iteration {last_iter} < {min_iter}); best {best:.6g} at iteration {best_iter}"
    else:
        why = f"improving: best {best:.6g} at iteration {best_iter}, {since} of {patience} iterations without a gain"
    return dict(n=len(points), last_iter=last_iter, last=last, best=best, best_iter=best_iter, since=since, tol=t,
                flat=flat, why=why)


def check_log(path: str, **kw) -> dict:
    with open(path, "r", errors="replace") as f:
        return flat_status(parse_iterations(f), **kw)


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
          max_checks: Optional[int] = None, **kw) -> int:
    """Check ``log`` every ``interval`` s while ``parent`` lives; on FLAT snapshot ``param``, TERM the parent's
    children named ``name*`` and return 3.  Returns 0 when the parent has gone.  A new fit of the same job script
    (a restart loop) needs a new guard."""
    n = 0
    while _alive(parent):
        if os.path.exists(log):
            st = check_log(log, **kw)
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
    a = p.parse_args(argv)
    kw = dict(min_iter=a.min_iter, patience=a.patience, tol=a.tol)
    if a.guard:
        if a.kill_child_of is None:
            p.error("--guard needs --kill-child-of PID (the job shell, $$)")
        return guard(a.log, a.kill_child_of, name=a.name, param=a.param, interval=a.interval, **kw)
    if not os.path.exists(a.log):
        print(f"{a.log}: no such file")
        return 2
    st = check_log(a.log, **kw)
    print(f"{a.log}: {st['why']}" + (f"; last iteration {st['last_iter']} at {st['last']:.6g}" if st["n"] else ""))
    return 3 if st["flat"] else (2 if not st["n"] else 0)


if __name__ == "__main__":
    sys.exit(main())
