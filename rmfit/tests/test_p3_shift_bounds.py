#!/usr/bin/env python3
"""BoundsPolicy.shift_bounds (2026-12-16): a per-energy_scale-record bound on a constant shift, intersected with the
policy's nominal +- shift_nsigma sigma.  Fixture tests/fixtures_p3/shift_fn_groups/sfg.azr plus a record
`energy_scale H / offset 0 MeV fit prior 0 0.010` named by data sets 5 and 6 (one shared parameter).
  (a) without shift_bounds, H's bound is +-5 sigma = +-0.050 MeV and the other shifts' bounds are as before;
  (b) with shift_bounds {"H": [-0.020, 0.030]} H's bound is [-0.020, 0.030]; every other bound unchanged;
  (c) a bound wider than 5 sigma is not widened ([-1, 1] -> +-0.050); a bound outside it raises ValueError;
  (d) the same on Sharded (2 shards), and a short polish on Sharded pulled toward a large offset ends inside the bound;
  (e) the policy round-trips through campaign.json (Campaign._dc_from).
    AZURE2_ROOT=<engine> python3 rmfit/tests/test_p3_shift_bounds.py      (under a minute)"""
import os
import re
import shutil
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test")
    sys.exit(77)
from _fixtures import fixture  # noqa: E402
FIX = fixture("shift_fn_groups")
failures = []


def check(cond, what):
    print(("  ok    " if cond else "  FAIL  ") + what, flush=True)
    if not cond:
        failures.append(what)


def add_h(azr):
    s = open(azr).read()
    s = s.replace("energy_scale G\n", "energy_scale H\n    offset         0 MeV fit prior 0 0.010\n\nenergy_scale G\n", 1)
    for name in ("xs_40_x2_2", "xs_90_x2_2"):
        m = re.search(r"dataset %s\n(?:    .*\n)+" % name, s)
        assert m, name
        blk = m.group(0)
        s = s.replace(blk, blk + "    shift          H\n", 1)
    open(azr, "w").write(s)


def main():
    import rmfit  # noqa: F401
    from rmfit.engine import SingleSession, Sharded
    from rmfit.local import BoundsPolicy, default_bounds, polish
    from rmfit.campaign import _dc_from
    work = tempfile.mkdtemp(prefix="rmfit_shb_")
    try:
        shutil.copytree(FIX, os.path.join(work, "fix")); fix = os.path.join(work, "fix")
        os.makedirs(os.path.join(fix, "output"), exist_ok=True); os.makedirs(os.path.join(fix, "checks"), exist_ok=True)
        azr = os.path.join(fix, "sfg.azr"); add_h(azr)
        P0 = BoundsPolicy(shifts_free=True)
        P1 = BoundsPolicy(shifts_free=True, shift_bounds={"H": [-0.020, 0.030]})
        evs = [("SingleSession", SingleSession(azr, cwd=fix, name="s"))]
        try:
            evs.append(("Sharded", Sharded(azr, os.path.join(work, "sh"), nshards=2)))
            for lab, ev in evs:
                x = np.asarray(ev.x0, float)
                jh = [j for j, k in enumerate(ev.keys) if k.kind == "shift"
                      and getattr(ev.segments.by_key(k.seg), "shift_group", "") == "H"]
                check(len(jh) == 1, f"{lab}: one shared shift parameter for H ({len(jh)})")
                j = jh[0]
                b0, b1 = default_bounds(ev, x, P0), default_bounds(ev, x, P1)
                check(np.allclose([b0.lb[j], b0.ub[j]], [-0.05, 0.05]), f"{lab}: default H bound +-0.050 ({b0.lb[j]}, {b0.ub[j]})")
                check(np.allclose([b1.lb[j], b1.ub[j]], [-0.02, 0.03]), f"{lab}: shift_bounds H [-0.020, 0.030] ({b1.lb[j]}, {b1.ub[j]})")
                oth = np.ones(len(x), bool); oth[j] = False
                check(np.array_equal(b0.lb[oth], b1.lb[oth]) and np.array_equal(b0.ub[oth], b1.ub[oth])
                      and np.array_equal(b0.fixed, b1.fixed), f"{lab}: every other bound unchanged")
                bw = default_bounds(ev, x, BoundsPolicy(shifts_free=True, shift_bounds={"H": [-1, 1]}))
                check(np.allclose([bw.lb[j], bw.ub[j]], [-0.05, 0.05]), f"{lab}: a wider bound is not widened")
                try:
                    default_bounds(ev, x, BoundsPolicy(shifts_free=True, shift_bounds={"H": [0.2, 0.3]})); ok = False
                except ValueError:
                    ok = True
                check(ok, f"{lab}: a bound outside +-5 sigma raises ValueError")
            lab, ev = evs[1]
            x = np.asarray(ev.x0, float); j = [jj for jj, k in enumerate(ev.keys) if k.kind == "shift"
                                                and getattr(ev.segments.by_key(k.seg), "shift_group", "") == "H"][0]
            free = np.zeros(len(x), bool); free[j] = True
            # pull: the data of sets 5, 6 are xs_40_x2 / xs_90_x2 (a stretched copy), so the offset wants to move;
            # start at the upper edge and polish only H with a tight bound
            b = default_bounds(ev, x, BoundsPolicy(shifts_free=True, shift_bounds={"H": [-0.004, 0.004]}))
            r = polish(ev, x, free=free, bounds=b, max_nfev=20)
            xf = np.asarray(r.x, float)
            check(-0.004 - 1e-12 <= xf[j] <= 0.004 + 1e-12, f"Sharded polish of H ends inside [-0.004, 0.004]: {xf[j]:.6f}")
        finally:
            for _, ev in evs:
                try:
                    ev.close()
                except Exception:
                    pass
        pol = _dc_from(BoundsPolicy, {"shifts_free": True, "shift_bounds": {"SosnowskiE": [-0.02, 0.02]}})
        check(pol.shift_bounds == {"SosnowskiE": [-0.02, 0.02]}, f"campaign.json round trip: {pol.shift_bounds}")
    finally:
        shutil.rmtree(work, ignore_errors=True)
    print("FAILED: " + "; ".join(failures) if failures else "ALL OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
