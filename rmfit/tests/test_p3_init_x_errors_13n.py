#!/usr/bin/env python3
"""Campaign.init scores its baseline with the x errors (energy_error) refreshed at the start vector (2026-12-26).
A campaign started from a .sav whose values differ from the .azr's used to report a baseline with V_x of the .azr's
values (the session's first evaluation): in one campaign the baseline was 0.2 % below the start file's
self-consistent objective (four energy_error sets).  On a copy of 13N with energy_error "constant 3 keV" on two data sets
and a start .sav with the 1/2+ energy moved 15 keV:
  (a) the init baseline equals SingleSession.score_at of the start vector (the self-consistent score)
  (b) ... and differs from the stale score (V_x of the .azr), so the test can tell them apart
Run: python3 rmfit/tests/test_p3_init_x_errors_13n.py   (about a minute)"""
import os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("AZURE2_ROOT", os.path.normpath(os.path.join(HERE, "..", ".."))))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test (x errors exist in pyazr 3 only)")
    sys.exit(77)
import numpy as np
from pyazr import Project, Session
from _fixtures import copy_13n
from rmfit.engine import SingleSession
from rmfit.campaign import Campaign

fails = 0
def check(name, ok, info=""):
    global fails
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  {info}"))
    fails += 0 if ok else 1

def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)

def main():
    azr = copy_13n()
    p = Project.open(azr)
    for name in ("artemov", "meyer_84"):
        p.set(name, energy_error="constant 3 keV")
    p.save()
    work = os.path.dirname(azr)

    # the start file: the 1/2+ energy moved 15 keV, written by pyazr next to a copy of the project
    s = Session(azr)
    names = list(s.parameters.names)
    j = [i for i, n in enumerate(names) if n.startswith("energy_")][0]
    xs = np.array(s.parameters.x0, float); xs[j] += 0.015
    sdir = tempfile.mkdtemp(prefix="rmfit_initx_sav_")
    _, sav = s.save_fit(os.path.join(sdir, "moved.azr"), xs)
    s.close() if hasattr(s, "close") else None

    cdir = tempfile.mkdtemp(prefix="rmfit_initx_c_")
    c = Campaign.init(cdir, azr, sav=sav, flags={}, nshards=1, note="init x-error test")
    cid, x, obj, keys = c.incumbent()
    with SingleSession(azr, cwd=work, flags={}, name="ref2") as ev:
        from rmfit.keys import take
        xv = take(x, keys, ev.keys, ev.x0)
        stale = ev.score(xv).objective
        at = ev.score_at(xv).objective
    check("(b) stale and self-consistent scores differ", rel(stale, at) > 1e-8, f"{stale} {at}")
    check("(a) init baseline = score_at(start)", rel(obj, at) < 1e-9, f"init {obj} score_at {at} stale {stale}")
    print("PASS" if not fails else f"FAIL {fails}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
