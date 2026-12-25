"""rmfit review's excess-chi2 map (Review.excess_windows, 2026-12-17), engine-free on a synthetic point table:
a resonance-shaped misfit in one window is a MEDIUM excess-window finding naming its data set, a window carried by
one point is LOW excess-window-points naming the point, a window in the test record is INFO, and a flat window with
chi2 ~ N gets nothing."""
import os, sys, tempfile
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from rmfit import review as R

fails = 0
def check(name, ok, info=""):
    global fails
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  {info}"))
    fails += 0 if ok else 1

rng = np.random.default_rng(1)
ex = np.linspace(10.0, 12.0, 401)
r = rng.normal(size=ex.size)
r += 6.0 * np.exp(-0.5 * ((ex - 10.5) / 0.04) ** 2)       # coherent bump: missing structure at 10.5
i_out = int(np.argmin(abs(ex - 11.31))); r[i_out] = 60.0  # one outlier at 11.31
r += 5.0 * np.exp(-0.5 * ((ex - 11.7) / 0.04) ** 2)       # a second bump at 11.7, already tested
n = ex.size
name = np.array(["setA"] * n); name[ex > 11.0] = "setB"
tab = R.PointTable(key=np.zeros(n, int), name=name, ecm=ex - 4.7, ex=ex, ang=np.full(n, 90.0), fit=r, data=np.zeros(n),
                   err=np.ones(n), norm=np.ones(n))
lev = [R.Level("2+", 10.9, 0.2)]
d = tempfile.mkdtemp(prefix="rmfit_excess_")
tf = os.path.join(d, "tested.txt")
open(tf, "w").write("# comment line\n11.6 11.8 2026-12-17 add 2+,3- vs control\n")
rv = R.Review(tab, lev, None, aaa=False, tested=R.read_tested(tf), zero_open=[("3-", 10.52, 2, 3, 5e4)])
rv.excess_windows()
fs = {(f.code, f.message.split(":")[0]): f for f in rv.findings}
check("bump at 10.5 -> MEDIUM excess-window", ("excess-window", "Ex 10.40-10.60") in fs and fs[("excess-window", "Ex 10.40-10.60")].severity == "MEDIUM", list(fs))
check("... names its data set", "setA" in fs.get(("excess-window", "Ex 10.40-10.60"), R.Finding("", "", "", "")).evidence)
check("outlier at 11.31 -> LOW excess-window-points naming the point",
      ("excess-window-points", "Ex 11.20-11.40") in fs and "Ex 11.3" in fs[("excess-window-points", "Ex 11.20-11.40")].evidence, list(fs))
check("tested window 11.6-11.8 -> INFO", ("excess-window", "Ex 11.60-11.80") in fs and fs[("excess-window", "Ex 11.60-11.80")].severity == "INFO", list(fs))
check("flat window 10.0-10.2 -> no finding", not any(k[1] == "Ex 10.00-10.20" for k in fs), list(fs))
f105 = fs.get(("excess-window", "Ex 10.40-10.60"))
check("zero-width open channel in the window named", f105 is not None and "OPEN CHANNELS AT WIDTH 0" in f105.evidence and "3- 10.520 p2 L3" in f105.evidence, f105 and f105.evidence)
check("not named in a window 0.1 MeV away or more", "p2 L3" not in fs.get(("excess-window", "Ex 11.60-11.80")).evidence)
sec = dict(rv.sections).get("Excess chi2 by Ex window", [])
check("section lists the tested note", any("add 2+,3- vs control" in ln for ln in sec))
check("read_tested skips comments", len(rv.tested) == 1, rv.tested)
open(tf, "a").write("zero-ok 2 5 no data constrain these pairs in this stage\n")
check("read_tested skips zero-ok lines", len(R.read_tested(tf)) == 1)
zo = R.read_zero_ok(tf)
check("read_zero_ok", zo == {(2, None, None): "no data constrain these pairs in this stage", (5, None, None): "no data constrain these pairs in this stage"}, zo)
rv2 = R.Review(tab, lev, None, aaa=False, tested=R.read_tested(tf), zero_open=[("3-", 10.52, 2, 3, 5e4, 1.0)], zero_ok=zo)
rv2.excess_windows()
f2 = [f for f in rv2.findings if f.message.startswith("Ex 10.40-10.60")][0]
check("accepted pair left out of the finding", "OPEN CHANNELS" not in f2.evidence, f2.evidence)
tf2 = os.path.join(d, "t2.txt"); open(tf2, "w").write("zero-ok 2:S0 7:S1:L2 second-spin only\n")
zo2 = R.read_zero_ok(tf2)
check("qualified selectors parsed", zo2 == {(2, 0.0, None): "second-spin only", (7, 1.0, 2): "second-spin only"}, zo2)
check("2:S0 does not hide an S1 channel", not R.zero_ok_match(zo2, ("3-", 10.52, 2, 3, 5e4, 1.0)))
check("2:S0 hides an S0 channel", R.zero_ok_match(zo2, ("3-", 10.52, 2, 3, 5e4, 0.0)))
check("7:S1:L2 needs both", R.zero_ok_match(zo2, ("2+", 11.0, 7, 2, 5e4, 1.0)) and not R.zero_ok_match(zo2, ("2+", 11.0, 7, 0, 5e4, 1.0)))
check("... and named in the section", any("pair 2: no data" in ln for ln in dict(rv2.sections)["Excess chi2 by Ex window"]))
# two compound nuclei on one Ex axis (a mirror fit): windows and level support split by the segment's entrance pair
class Seg:
    def __init__(s_, key, ent): s_.key = key; s_.entrance_key = ent
ex2 = np.concatenate([np.linspace(6.0, 7.0, 101), np.linspace(6.0, 7.0, 101)])
key2 = np.array([1] * 101 + [2] * 101)
r2 = rng.normal(size=ex2.size); r2[:101] += 6.0 * np.exp(-0.5 * ((ex2[:101] - 6.5) / 0.04) ** 2)   # misfit in nucleus A only
nm2 = np.array(["dA"] * 101 + ["dB"] * 101)
tab2 = R.PointTable(key=key2, name=nm2, ecm=ex2, ex=ex2, ang=np.full(ex2.size, 90.0), fit=r2, data=np.zeros(ex2.size),
                    err=np.ones(ex2.size), norm=np.ones(ex2.size))
lvA = R.Level("1/2+", 6.45, 0.05, nucleus="13X"); lvB = R.Level("5/2+", 6.47, 1e-9, nucleus="13Y")
rv3 = R.Review(tab2, [lvA, lvB], [Seg(1, 1), Seg(2, 2)], aaa=False, nuclei={1: "13X", 2: "13Y"})
rv3.excess_windows()
w = [f for f in rv3.findings if f.code == "excess-window"]
check("mirror: the window is labelled with its nucleus", w and w[0].message.startswith("13X Ex 6.40-6.60"), [f.message[:40] for f in w])
check("mirror: only nucleus A's data and levels in it", w and "dB" not in w[0].evidence and "5/2+" not in w[0].evidence, w and w[0].evidence)
check("mirror: no window of nucleus B flagged", not any(f.message.startswith("13Y") for f in w))
rv3.level_support()
row = [ln for ln in dict(rv3.sections)["Levels inside the data range"] if ln.startswith("| 5/2+")]
check("mirror: level support counts only its own nucleus's points", row and "dA" not in row[0] and "dB" in row[0], row)
# zero-width column: [] = checked and none ("none"), None = not checked ("n/a") -- 2026-12-18, an empty list printed n/a
def zcol(zero_open):
    rvz = R.Review(tab, lev, None, aaa=False, zero_open=zero_open)
    rvz.excess_windows()
    row = [ln for ln in dict(rvz.sections)["Excess chi2 by Ex window"] if ln.startswith("| 10.40-10.60")]
    return row[0].split("|")[8].strip() if row else None
check("zero-width column: checked, none -> 'none'", zcol([]) == "none", zcol([]))
check("zero-width column: not checked -> 'n/a'", zcol(None) == "n/a", zcol(None))
check("zero_open_channels: unreadable model -> None", R.zero_open_channels(os.path.join(d, "missing.azr")) is None)
print("PASS" if not fails else f"FAIL {fails}")
sys.exit(1 if fails else 0)
