#!/usr/bin/env python3
"""rmfit.bgpoles (2026-12-02): the background-pole and subthreshold-amplitude checks on hand-made tables (no engine)."""
import os, sys
sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from rmfit import bgpoles as bp

fails = []


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  -- {info}"))
    if not ok:
        fails.append(name)


class P:
    def __init__(self, **kw):
        self.__dict__.update(dict(kind="width", fixed=False, free_index=None, L=0, S=0.5, wigner_limit=1.0), **kw)


# width_table: fixed rows kept, photon rows (no Wigner limit) and non-width rows dropped, unreadable rows skipped
ps = [P(free_index=0, lab="a"), P(fixed=True, lab="a", L=2), P(wigner_limit=0.0, lab="a"), P(kind="energy", lab="a"),
      P(wigner_limit=None, lab="b"), P(fixed=True, lab="b", L="x")]
wt = bp.width_table(ps, lambda p: p.lab, lambda p: 1, lambda i, p: 0.1 * (i + 1))
check("width_table: one free and one fixed row", [(r["fixed"], r["free_index"], r["L"]) for r in wt] == [(False, 0, 0), (True, None, 2)], str(wt))
t2 = bp.with_theta2(wt, x=[3.0])
check("with_theta2: the free row takes the vector's amplitude, the fixed row its own", abs(t2[0]["theta2"] - 9.0) < 1e-12 and abs(t2[1]["theta2"] - 0.04) < 1e-12, str(t2))


def row(level, theta2, pair=1, L=0, fixed=False):
    return dict(level=level, pair=pair, L=L, S=0.0, fixed=fixed, free_index=None, rwa=theta2 ** 0.5, wigner=1.0, theta2=theta2)


en = {"1-#1": 9.6, "1-#2": 12.0, "2+#1": 6.9, "2+#2": 13.5, "3-#1": 40.0, "4+#1": 12.5}
rows = [row("1-#1", 0.3), row("1-#2", 2.0), row("2+#1", 1.4, fixed=True), row("2+#1", 0.2, pair=2), row("2+#2", 0.1),
        row("3-#1", 55.0, L=3), row("4+#1", 0.4)]
thr = {1: 7.16, 2: 12.13}
f = bp.pole_findings(en, rows, ex_top=11.5, thresholds=thr, energy_free={"1-#2", "1-#1", "2+#2"})
codes = [(s, c) for s, c, m, e in f]
msg = {c: m for s, c, m, e in f}
check("codes: energy-free, near-data, radius, one fixed ANC", codes == [("MEDIUM", "bg-pole-energy-free"), ("MEDIUM", "bg-pole-near-data"),
                                                                        ("LOW", "bg-pole-radius"), ("MEDIUM", "anc-theta2")], str(codes))
check("energy-free names the strong pole above the data only (not the level inside, not the weak one above)",
      "1- 12.000" in msg["bg-pole-energy-free"] and "9.600" not in msg["bg-pole-energy-free"] and "13.500" not in msg["bg-pole-energy-free"])
check("near-data: 0.50 MeV above the top; the weak 4+ (theta^2 0.4) is a level, not a pole", "+0.50 MeV" in msg["bg-pole-near-data"] and "4+" not in msg["bg-pole-near-data"])
check("radius: the theta^2 55 pole", "3- 40.000" in msg["bg-pole-radius"] and "theta^2 55" in msg["bg-pole-radius"])
check("ANC: the fixed 2+ amplitude 260 keV below pair 1; its pair-2 amplitude (theta^2 0.2) is not reported",
      "260 keV below pair 1" in msg["anc-theta2"] and "pair 2" not in msg["anc-theta2"], msg["anc-theta2"])
f2 = bp.pole_findings(en, rows, ex_top=11.5, thresholds=thr, energy_free=set(), bg_energy=12.4)
m2 = {c: m for s, c, m, e in f2}
check("with a campaign bg_energy the weak 4+ above it counts as a pole", "4+ 12.500" in m2.get("bg-pole-near-data", ""), str(m2))
check("no free energies: no energy-free finding", "bg-pole-energy-free" not in m2)
f3 = bp.pole_findings(en, rows, ex_top=None, thresholds=thr)
check("unknown data top: only the ANC check runs", [c for s, c, m, e in f3] == ["anc-theta2"], str(f3))
f4 = bp.pole_findings(en, [dict(r, fixed=False) for r in rows], ex_top=50.0, thresholds=thr)
check("a free subthreshold amplitude is LOW", [(s, c) for s, c, m, e in f4] == [("LOW", "anc-theta2")], str(f4))
many = {f"0+#{i}": 20.0 + i for i in range(20)}
f5 = bp.pole_findings(many, [row(l, 20.0) for l in many], ex_top=5.0)
check("a long list is cut at twelve", "... 8 more" in f5[0][2], f5[0][2][-40:])
check("nothing to report: empty", bp.pole_findings({"1-#1": 9.6}, [row("1-#1", 0.3)], ex_top=11.5, thresholds=thr) == [])
# perturb_poles: only free amplitudes of poles at or above bg_energy move; at least one sign flips; levels untouched
import numpy as np
from rmfit.keys import ParamKey
keys = [ParamKey("energy", level="1-#1"), ParamKey("width", level="1-#1", pair=1, L=1, S=0.0),
        ParamKey("energy", level="1-#2"), ParamKey("width", level="1-#2", pair=1, L=1, S=0.0), ParamKey("width", level="1-#2", pair=2, L=1, S=0.0),
        ParamKey("width", level="2+#9", pair=1, L=2, S=0.0), ParamKey("width", level="2+#9", pair=2, L=2, S=0.0), ParamKey("norm", seg=3)]
x0 = np.array([9.6, 0.4, 25.0, 1.5, -0.7, 2.0, 0.0, 1.0])
le = {"1-#1": 9.6, "1-#2": 12.0, "2+#9": 30.0}          # 1-#2: the file says 12, the vector says 25 (a free energy)
allflip = True
for seed in range(40):
    xp, flipped, n = bp.perturb_poles(x0, keys, le, 20.0, np.random.default_rng(seed), scale=3.0)
    moved = [j for j in range(len(x0)) if xp[j] != x0[j]]
    r = np.abs(xp[[3, 4, 5]] / x0[[3, 4, 5]])
    ok = (n == 3 and moved == [3, 4, 5] and (r >= 1 / 3 - 1e-12).all() and (r <= 3 + 1e-12).all() and len(flipped) >= 1
          and all((xp[keys.index(k)] > 0) != (x0[keys.index(k)] > 0) for k in flipped)
          and sum((xp[j] > 0) != (x0[j] > 0) for j in (3, 4, 5)) == len(flipped))
    allflip = allflip and ok
check("perturb_poles: 40 seeds, the three pole amplitudes move within [1/3, 3], >= 1 sign flips, level, zero width and norm untouched", allflip)
xp, flipped, n = bp.perturb_poles(x0, keys, le, 50.0, np.random.default_rng(0))
check("perturb_poles: no pole above bg_energy -> unchanged, 0", n == 0 and flipped == [] and (xp == x0).all())
check("perturb_poles: scale 1 flips only", np.allclose(np.abs(bp.perturb_poles(x0, keys, le, 20.0, np.random.default_rng(1), scale=1.0)[0]), np.abs(x0)))
print(f"FAILED {len(fails)}: " + ", ".join(fails) if fails else "all ok")
sys.exit(1 if fails else 0)
