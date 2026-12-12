#!/usr/bin/env python3
"""run_remove's "last level of a J^pi" guard counts every active level of the group, fixed ones included (2026-11-20).

On a windowed model the levels above the window are fixed, so a level added inside the window was the only one of its
J^pi with FREE widths, and run_remove kept it as "the only level of 6+ (it carries the group's hard-sphere term)" --
a spurious narrow 6+ added in a benchmark (frozen removal cost well below the threshold).  Here: 13N
with the 20 MeV 5/2+ background level fixed, so the 5/2+ 3.5453 MeV level is the group's only free one; run_remove must
not call it "the only level of 5/2+".  The 3/2+ group has a single level: that one must still be kept.
Run:  python3 rmfit/tests/test_p3_remove_guard_13n.py (pyazr 3; the pyazr 2 version is test_remove_guard_13n.py)"""
import os, shutil, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
os.environ.setdefault("OMP_NUM_THREADS", "1")
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test; this process runs pyazr 2 (the pyazr 2 version is test_remove_guard_13n.py)")
    sys.exit(77)
from rmfit import AZURE2_ROOT
from _fixtures import AZURE2_SRC  # noqa: E402  (AZURE2 test inputs; frozen engines have no tests/)
from rmfit.campaign import Campaign
from rmfit.azr3 import Model as AzrModel

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}")); sys.stdout.flush()
    if not ok:
        failures.append(name)


def main():
    tmp = tempfile.mkdtemp(prefix="rmfit_remove_guard_")
    try:
        shutil.copytree(os.path.join(AZURE2_SRC, "tests", "13N", "data"), os.path.join(tmp, "data"))
        os.makedirs(os.path.join(tmp, "output"))
        mdl = AzrModel.from_file(os.path.join(AZURE2_SRC, "tests", "13N", "13N.azr"))
        for lv in mdl.levels:
            if lv.jpi == "5/2+" and float(lv.energy) > 10:
                lv.set_fixed(True)
                for c in lv.channels:
                    c.channel_fixed = True
        mdl.set_output_dir(os.path.join(tmp, "output"))
        base = mdl.write(os.path.join(tmp, "13N.azr"))
        c = Campaign.init(tmp, base, flags={}, nshards=2, policy=dict(bg_energy=15.0, e_window=0.5), note="remove guard test")
        lines = []
        c.log = lambda s, *a, **k: lines.append(str(s))
        c.run_remove(top=12, nfev=10)
        text = "\n".join(lines)
        only = [l for l in lines if "the only level of" in l]
        check("5/2+ 3.5453 (only FREE 5/2+; the 20 MeV 5/2+ is fixed) is not called the only level of 5/2+",
              not any("of 5/2+" in l for l in only), "; ".join(only))
        check("the single 3/2+ level is still kept as the only level of its group", any("of 3/2+" in l for l in only)
              or "3/2+" not in text, "; ".join(only))
        c.close()
        # keep_last_of_jpi (2026-12-12): the drive's PRUNE passes False for the levels it added itself
        # (structure.prune_sole_own).  A second model with the 20 MeV 5/2+ switched off: the 5/2+ 3.5453 is the only
        # active level of its group and has free widths, so the screen ranks it.  True keeps it unrefitted, False refits
        # and judges it.  (The 13N 3/2+ is no case for this: its widths are fixed, so the screen never ranks it.)
        tmp2 = os.path.join(tmp, "sole")
        os.makedirs(os.path.join(tmp2, "output"))
        shutil.copytree(os.path.join(tmp, "data"), os.path.join(tmp2, "data"))
        m2 = AzrModel.from_file(os.path.join(AZURE2_SRC, "tests", "13N", "13N.azr"))
        for lv in m2.levels:
            if lv.jpi == "5/2+" and float(lv.energy) > 10:
                lv.set_active(False)
        m2.set_output_dir(os.path.join(tmp2, "output"))
        base2 = m2.write(os.path.join(tmp2, "13N.azr"))
        c2 = Campaign.init(tmp2, base2, flags={}, nshards=2, policy=dict(bg_energy=15.0, e_window=0.5), note="sole J^pi test")
        lines2 = []
        c2.log = lambda s, *a, **k: lines2.append(str(s))
        only5 = [dict(jpi="5/2+", energy=3.5453)]
        st = c2.run_remove(top=12, nfev=10, only=only5)
        res = st.get("results", []) or []
        check("keep_last_of_jpi=True (default): the sole 5/2+ is kept as the only level of its group, not refitted",
              any("the only level of 5/2+" in l for l in lines2) and not res, f"results {res}; " + " | ".join(lines2[-8:]))
        lines2.clear()
        st = c2.run_remove(top=12, nfev=10, only=only5, keep_last_of_jpi=False)
        res = st.get("results", []) or []
        check("keep_last_of_jpi=False: the sole 5/2+ is refitted and given a verdict",
              not any("the only level of" in l for l in lines2)
              and any(str(r.get("level", "")).startswith("5/2+") and r.get("verdict") for r in res),
              f"results {res}; " + " | ".join(l for l in lines2 if "5/2+" in l or "restricted" in l or "skipped" in l))
        c2.close()
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print()
    if failures:
        print(f"FAILED: {len(failures)}: {', '.join(failures)}"); sys.exit(1)
    print("all remove-guard checks passed")


if __name__ == "__main__":
    main()
