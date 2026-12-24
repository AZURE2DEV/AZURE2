#!/usr/bin/env python3
"""x errors (a data set's energy_error) are refreshed by rmfit (2026-12-18).  The engine freezes their effective
variances V_x at a session's first evaluation (the project's start values); rmfit refreshes them at the point it
scores (Evaluator.score_at: verify, bake) and at a polish's start and end.  Before, a polish and its verified score
used V_x of the start model (a campaign, 12-18: a bake check off by 114 in chi2, all in the one energy_error set).
On a copy of 13N with energy_error "constant 3 keV" on two data sets, x1 = start with the 1/2+ energy moved 15 keV:
  (a) the evaluator sees the x errors; without energy_error it sees none and refresh is a no-op
  (b) score(x1) with V_x of the start differs from score_at(x1)
  (c) verify(x1) (a fresh session) = score_at(x1)
  (d) Sharded (2 shards) score_at(x1) = SingleSession's
  (e) a restarted shard worker re-applies the last refresh: score(x1) after the restart = score_at(x1)
  (f) polish returns the self-consistent objective (= score_at at its result) and says so
Run: python3 rmfit/tests/test_p3_x_errors_refresh_13n.py   (about a minute)"""
import os, sys, io, contextlib, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("AZURE2_ROOT", os.path.normpath(os.path.join(HERE, "..", ".."))))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test (x errors exist in pyazr 3 only)")
    sys.exit(77)
import numpy as np
from pyazr import Project
from _fixtures import copy_13n
from rmfit.engine import SingleSession, Sharded, verify
from rmfit.local import polish

fails = 0
def check(name, ok, info=""):
    global fails
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  {info}"))
    fails += 0 if ok else 1

def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)

def main():
    global fails
    plain = copy_13n()
    azr = copy_13n()
    p = Project.open(azr)
    for name in ("artemov", "meyer_84"):
        p.set(name, energy_error="constant 3 keV")
    p.save()
    work = os.path.dirname(azr)

    with SingleSession(plain, cwd=os.path.dirname(plain), flags={}, name="plain") as ev0:
        check("(a) no energy_error: no x errors, refresh is a no-op", not ev0.has_x_errors and ev0.refresh_x_errors(ev0.x0) is None,
              ev0.x_error_points)

    with SingleSession(azr, cwd=work, flags={}, name="single") as ev:
        check("(a) energy_error on two sets: the evaluator sees x errors", ev.has_x_errors, ev.x_error_points)
        j = [i for i, k in enumerate(ev.keys) if str(k).startswith("E[")][0]
        x1 = ev.x0.copy(); x1[j] += 0.015
        stale = ev.score(x1).objective
        at = ev.score_at(x1).objective
        check("(b) V_x of the start vs V_x at x1 differ", rel(stale, at) > 1e-6, f"{stale} {at}")
        keys = list(ev.keys)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            fr = polish(ev, x1, max_nfev=6)
        after = ev.score_at(fr.x).objective
        check("(f) polish returns the self-consistent objective", rel(fr.objective, after) < 1e-10, f"{fr.objective} {after}")
        check("(f) ... and says so", "refreshed at the result" in buf.getvalue(), buf.getvalue()[-300:])

    sc, _ = verify(azr, x1, {}, workdir=tempfile.mkdtemp(prefix="rmfit_xerr_v_"), keys=keys)
    check("(c) verify(x1) = score_at(x1)", rel(sc.objective, at) < 1e-9, f"{sc.objective} {at}")

    H = Sharded(azr, tempfile.mkdtemp(prefix="rmfit_xerr_sh_"), nshards=2, flags={})
    try:
        from rmfit.keys import take
        xs = take(x1, keys, H.keys, H.x0)
        sat = H.score_at(xs).objective
        check("(d) Sharded score_at = SingleSession score_at", rel(sat, at) < 1e-7, f"{sat} {at}")
        H.workers[0].restart()
        again = H.score(xs).objective
        check("(e) a restarted shard re-applies the last refresh", rel(again, at) < 1e-7, f"{again} {at}")
    finally:
        H.close()
    print("PASS" if not fails else f"FAIL {fails}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
