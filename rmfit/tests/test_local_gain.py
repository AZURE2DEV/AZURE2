"""local_gain (diagnose.py): where a level's gain is, from a window_delta result.  Trial method 3 (the evaluator 2026-11-29);
the numbers of a real level test are the worked case.  Engine-free, both backends.

Run:  python3 rmfit/tests/test_local_gain.py      (a second)"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from rmfit.diagnose import local_gain, format_local_gain  # noqa: E402

fails = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        fails.append(name)


def win(total_delta, d1, d2, d3):
    ws = [dict(m=float(m), half=0.01 * m, lo=13.4 - 0.01 * m, hi=13.4 + 0.01 * m, n=10 * m, without=0.0, delta=d,
               outside=total_delta - d, **{"with": 0.0}) for m, d in ((1, d1), (2, d2), (3, d3))]
    return dict(e_r=13.4, gamma_mev=0.01, total_without=0.0, total_with=0.0, total_delta=total_delta, windows=ws, datasets=[])


# the worked case: gain 23,112, of which 1,008 inside +-3 Gamma
lg = local_gain(win(-23112.0, -300.0, -700.0, -1008.0))
check("D-038 is nonlocal", lg["verdict"] == "nonlocal", lg)
check("D-038 numbers", abs(lg["inside"] - 1008) < 1e-9 and abs(lg["outside"] - 22104) < 1e-9 and abs(lg["frac"] - 1008 / 23112) < 1e-12, lg)
check("uses the +-3 Gamma window", lg["m"] == 3.0, lg)
check("line names it", "NONLOCAL" in format_local_gain(lg) and "re-polish" in format_local_gain(lg), format_local_gain(lg))
lg = local_gain(win(-1500.0, -900.0, -1200.0, -1400.0))
check("a level whose gain is at the level is local", lg["verdict"] == "local" and lg["frac"] > 0.9, lg)
lg = local_gain(win(+40.0, -5.0, -5.0, -5.0))
check("no total gain", lg["verdict"] == "no-gain" and lg["frac"] is None, lg)
lg = local_gain(win(-100.0, -50.0, -50.0, -50.0))
check("exactly half inside counts as local", lg["verdict"] == "local", lg)
lg = local_gain(win(-100.0, -200.0, -180.0, -150.0))
check("inside gain larger than the total (outside got worse) is local", lg["verdict"] == "local" and lg["outside"] < 0, lg)
print("test_local_gain:", "FAIL " + str(fails) if fails else "PASS")
sys.exit(1 if fails else 0)
