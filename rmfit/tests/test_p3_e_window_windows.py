#!/usr/bin/env python3
"""Per-level energy windows (BoundsPolicy.e_window_windows) on 13N.  2026-12-08, the evaluator: "Widen the energy window to
1 MeV" for the eight broad 12.800 MeV levels only, the other free level energies keeping e_window."""
import os, shutil, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT); os.environ.setdefault("OMP_NUM_THREADS", "1")
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test"); sys.exit(77)
import numpy as np
from _fixtures import AZURE2_SRC  # noqa: E402
from rmfit.engine import SingleSession
from rmfit.local import BoundsPolicy, default_bounds, keep_off_thresholds, sanity
from rmfit.model import single_variant
from rmfit.azr3 import Model as AzrModel
failures = []
def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}")); sys.stdout.flush()
    if not ok: failures.append(name)
def main():
    p = BoundsPolicy(e_window=0.3, e_window_windows=[[12.795, 12.805, 0.5, True], [9.0, 9.1, 0.1]])
    check("e_window_for: inside a window", p.e_window_for(12.8) == (0.5, True))
    check("e_window_for: 3-element entry -> no threshold crossing", p.e_window_for(9.05) == (0.1, False))
    check("e_window_for: outside -> e_window", p.e_window_for(13.0) == (0.3, False))
    check("e_window_for: default policy", BoundsPolicy().e_window_for(5.0) == (0.3, False))
    tmp = tempfile.mkdtemp(prefix="rmfit_ewin_"); work = os.path.join(tmp, "13N")
    shutil.copytree(os.path.join(AZURE2_SRC, "tests", "13N"), work)
    for r, ds, fs in os.walk(work):        # the source tree is read-only and copytree keeps its modes
        for n in ds + fs + [""]:
            os.chmod(os.path.join(r, n), os.stat(os.path.join(r, n)).st_mode | 0o200)
    shutil.rmtree(os.path.join(work, "output"), ignore_errors=True); os.makedirs(os.path.join(work, "output"))
    base = AzrModel.from_file(os.path.join(work, "13N.azr")).write(os.path.join(work, "base.azr"))
    T = 1.94351   # 12C + p threshold of the 13N fixture
    with SingleSession(single_variant(base, "b", tmp), cwd=tmp, name="b") as ev:
        x = ev.x0.copy()
        free_e = [(j, k) for j, k in enumerate(ev.keys) if k.kind == "energy"]
        b0 = default_bounds(ev, x, BoundsPolicy(bg_energy=15.0, e_window=0.3))
        free_e = [(j, k) for j, k in free_e if not b0.fixed[j]]
        # the target: a free level whose +-0.8 MeV window touches the p threshold (so crossing matters)
        cands = [(j, k) for j, k in free_e if x[j] - 0.8 < T + 0.003 and x[j] + 0.8 > T - 0.003]
        check("fixture has a free level within 0.8 MeV of the p threshold (the test has teeth)", bool(cands), str(free_e))
        if not cands:
            return 1
        jt, kt = cands[0]; es = ev.level_energy[kt.level]; win = [es - 1e-4, es + 1e-4]
        print(f"  target {kt.level}: seed {es:.5f} MeV, x {x[jt]:.5f}")
        bX = default_bounds(ev, x, BoundsPolicy(bg_energy=15.0, e_window=0.3, e_window_windows=[win + [0.8, True]]))
        bC = default_bounds(ev, x, BoundsPolicy(bg_energy=15.0, e_window=0.3, e_window_windows=[win + [0.8]]))
        check("crossing window: exactly x +- 0.8 MeV, not cut at the threshold",
              abs(bX.lb[jt] - (x[jt] - 0.8)) < 1e-12 and abs(bX.ub[jt] - (x[jt] + 0.8)) < 1e-12, (bX.lb[jt], bX.ub[jt]))
        lo, hi = keep_off_thresholds(x[jt] - 0.8, x[jt] + 0.8, x[jt], [T], 0.003)
        check("non-crossing window: +-0.8 MeV cut 3 keV short of the threshold", abs(bC.lb[jt] - lo) < 1e-12 and abs(bC.ub[jt] - hi) < 1e-12,
              (bC.lb[jt], bC.ub[jt], lo, hi))
        others = [j for j in range(x.size) if j != jt]
        check("every other bound unchanged", all(abs(bX.lb[j] - b0.lb[j]) < 1e-12 and abs(bX.ub[j] - b0.ub[j]) < 1e-12 for j in others
                                                 if np.isfinite(b0.lb[j]) or np.isfinite(b0.ub[j])))
        check("fixed flags identical", np.array_equal(b0.fixed, bX.fixed))
        xm = x.copy(); xm[jt] = x[jt] + 0.5
        r0 = sanity(ev, xm, BoundsPolicy(bg_energy=15.0, e_window=0.3), x_ref=x)
        rX = sanity(ev, xm, BoundsPolicy(bg_energy=15.0, e_window=0.3, e_window_windows=[win + [0.8, True]]), x_ref=x)
        check("sanity: a 0.5 MeV move violates e_window 0.3 ...", any(kt.level in v or str(kt) in v for v in r0.energy_violations) or bool(r0.energy_violations), r0.energy_violations)
        check("... but not the level's own 0.8 MeV window", not rX.energy_violations, rX.energy_violations)
    shutil.rmtree(tmp, ignore_errors=True)
    print("FAILURES: " + ", ".join(failures) if failures else "ALL OK"); return 1 if failures else 0
if __name__ == "__main__":
    sys.exit(main())
