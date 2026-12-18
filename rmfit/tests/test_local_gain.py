"""local_gain (diagnose.py): where a level's gain is, from a window_delta result.  Trial method 3 (the evaluator 2026-11-29);
the numbers of a real level test are the worked case.  Engine-free, both backends.

Run:  python3 rmfit/tests/test_local_gain.py      (a second)"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from rmfit.diagnose import local_gain, format_local_gain, local_gate, MIN_LOCAL_GAIN_FRAC  # noqa: E402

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

# the gate (default since 2026-12-08): rung 4's two NONLOCAL adoptions are stopped, its three LOCAL ones pass
check("default threshold is one half", MIN_LOCAL_GAIN_FRAC == 0.5)
for name, total, inside, stop in (("3- 14.100", 853.2, -93.9, True), ("1- 13.906", 1654.2, 700.8, True),
                                  ("3- 15.828", 33021.5, 34342.4, False), ("6+ 16.275", 2622.6, 2648.8, False),
                                  ("0+ 14.032", 1909.5, 1012.0, False)):
    lg = local_gain(win(-total, -inside / 3, -inside / 2, -inside))
    st, why = local_gate(lg)
    check(f"rung 4 {name}: {'stopped' if stop else 'passes'}", st is stop, (lg, why))
lg = local_gain(win(+40.0, -5.0, -5.0, -5.0))
st, why = local_gate(lg)
check("no data-chi2 gain is stopped", st and "no data-chi2 gain" in why, why)
st, why = local_gate(local_gain(win(-1654.2, -100.0, -300.0, -700.8)), 0.0)
check("threshold 0 = gate off", not st and "off" in why, why)
st, why = local_gate(None)
check("unmeasured split is not gated", not st and "not measured" in why, why)
st, why = local_gate(local_gain(win(-1654.2, -100.0, -300.0, -700.8)), 0.4)
check("threshold 0.4 lets 42 % through", not st, why)
# the data window (report only, 2026-12-16; a benchmark level: most of its gain outside +-3 Gamma, nearly all within the data)
r = win(-810.0, -150.0, -250.0, -340.0)
r["wide"] = dict(half=0.05, spacing=0.004, lo=13.35, hi=13.45, n=60, without=0.0, delta=-786.0, outside=-24.0, **{"with": 0.0})
lg = local_gain(r)
check("data window reported", lg["wide"] and abs(lg["wide"]["inside"] - 786) < 1e-9 and lg["wide"]["verdict"] == "local", lg)
st, why = local_gate(lg)
check("gate decides on the data window (the evaluator 2026-12-16): 13.71 passes", not st and lg["verdict"] == "nonlocal"
      and "data window" in why, (st, why))
check("line flags 'beside its data'", "beside its data" in format_local_gain(lg) and "gate decides on this window" in format_local_gain(lg),
      format_local_gain(lg))
r["wide"]["delta"] = -300.0
st, why = local_gate(local_gain(r))
check("a gain mostly outside the data window is still stopped", st and "data window" in why, why)
check("no wide entry: old behaviour", local_gain(win(-100.0, -50.0, -50.0, -50.0))["wide"] is None)
print("test_local_gain:", "FAIL " + str(fails) if fails else "PASS")
sys.exit(1 if fails else 0)
