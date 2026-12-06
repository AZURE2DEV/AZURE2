"""rmfit uq --basins (2026-12-05), the engine-free part: the recorded basins read from the ledger's population rounds,
the selection (tolerance, explicit ids, unknown ids), the comparison (spread between candidates vs the largest
within-candidate error, magnitudes for a sign that differs), the markdown section and its place in UQ.md.  The engine
path is tests/test_uq_basins_13n.py."""
import json
import os
import sys
import tempfile

sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
import numpy as np  # noqa: E402
from rmfit.keys import ParamKey  # noqa: E402
from rmfit.ledger import Ledger  # noqa: E402
from rmfit import uq_basins as UB  # noqa: E402

fails = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        fails.append(msg)


class _Score:
    def __init__(self, obj):
        self.objective, self.chi2, self.penalty = obj, obj, 0.0


def row(cid, role, obj, a, sa, grid_best, grid_sig):
    return dict(cid=cid, role=role, objective=obj, chi2=obj - 1.0, npts=50, nfree=3, n_sampled=3, signs="++-", sign_distance=0 if role == "incumbent" else 1,
                differs=[] if role == "incumbent" else ["width_1_1"], params={"energy_1": [2.37, 0.001], "width_1_1": [a, sa], "norm_1": [1.0, None]},
                grids=[dict(key=1, label="S", quantity="sfactor", npts=3, e_cm=[0.1, 0.2, 0.3], best=grid_best, sigma_lin=grid_sig)])


def main():
    d = tempfile.mkdtemp(prefix="rmfit_uqbasins_")
    led = Ledger(os.path.join(d, "ledger.sqlite"))
    keys = [ParamKey(kind="energy", level="1/2+#1"), ParamKey(kind="width", level="1/2+#1", pair=1, L=0, S=0.5)]
    sid = led.add_structure("base", os.path.join(d, "x.azr"), keys)
    cids = []
    for obj in (100.0, 100.2, 100.4, 101.5):
        c = led.add_candidate(sid, np.array([1.0, 0.5]), keys, status="population")
        led.record(c, _Score(obj), "global")
        cids.append(c)
    inc, b1, b2, b3 = cids
    check(UB.recorded_basins(led, sid) == [], "no population round: no recorded basin")
    r1 = led.start_round(sid, "population")
    led.finish_round(r1, basins=[dict(name="restart 1", cid=b1, obj=100.2, rel=0.002, sign_distance=2, differs=["a"])])
    r2 = led.start_round(sid, "population")
    led.finish_round(r2, basins=[dict(name="restart 2", cid=b2, obj=100.4, rel=0.004, sign_distance=1, differs=["b"]),
                                 dict(name="restart 3", cid=b3, obj=101.5, rel=0.015, sign_distance=3, differs=["c"])])
    led.finish_round(led.start_round(sid, "polish"), basins=[dict(cid=inc, obj=1.0)])     # not a population round: ignored
    rec = UB.recorded_basins(led, sid)
    check([b["cid"] for b in rec] == [b1, b2, b3] and rec[0]["round"] == r1, f"three recorded basins, best first, with their round: {rec}")
    ch, sk, un = UB.select(rec, led, inc, 100.0, basin_tol=0.005)
    check([b["cid"] for b in ch] == [b1, b2] and [b["cid"] for b in sk] == [b3] and not un,
          "default selection: within 0.5 % of the incumbent computed, the 1.5 % basin skipped with a reason")
    check("basin_tol" in sk[0]["reason"], "the skip names the tolerance")
    ch, sk, un = UB.select(rec, led, inc, 100.0, basin_ids=[b3, inc], basin_tol=0.005)
    check([b["cid"] for b in ch] == [b3] and not un, "--basin-ids picks a recorded basin and bypasses the tolerance (the incumbent id is implicit)")
    ch, sk, un = UB.select(rec, led, inc, 100.0, basin_ids=[999])
    check(un == [999], "an id that is not a recorded basin is reported")

    # comparison: grid point 0 spread 0.02 within 0.01 (ratio 2); point 1 equal; point 2 spread 0.005 within 0.01
    rows = [row(inc, "incumbent", 100.0, 0.50, 0.05, [1.00, 2.0, 3.000], [0.010, 0.02, 0.010]),
            row(b1, "basin", 100.2, -0.62, 0.04, [1.02, 2.0, 3.005], [0.008, 0.02, 0.009])]
    res = UB.compare(rows)
    g = res["grids"][0]
    check(res["best_cid"] == inc and abs(res["candidates"][1]["delta_objective"] - 0.2) < 1e-12, "best candidate and Delta objective")
    check(abs(g["spread"][0] - 0.02) < 1e-12 and abs(g["within"][0] - 0.010) < 1e-12 and abs(g["ratio0"] - 2.0) < 1e-9,
          f"grid point 0: spread 0.02, within = the largest sigma 0.010, ratio 2: {g['spread'][0]} {g['within'][0]} {g['ratio0']}")
    check(g["n_exceed"] == 1 and abs(g["ratio_max"] - 2.0) < 1e-9 and g["e_ratio_max"] == 0.1, "one energy with spread > within, max at 0.1 MeV")
    p = {q["name"]: q for q in res["params"]}
    check(p["width_1_1"]["sign_differs"] and abs(p["width_1_1"]["spread"] - 0.12) < 1e-12 and abs(p["width_1_1"]["ratio"] - 2.4) < 1e-9,
          f"a sign that differs is compared in magnitude (|-0.62| - 0.50 = 0.12, within 0.05, ratio 2.4): {p['width_1_1']}")
    check(p["norm_1"]["sd"] == [None, None] and not np.isfinite(p["norm_1"]["within"]), "a held parameter has no within-candidate error")
    check(p["energy_1"]["spread"] == 0.0 and p["energy_1"]["ratio"] == 0.0, "an equal parameter: spread 0, ratio 0")
    res["_rows"] = rows
    md = UB.markdown(res, skipped=sk, basin_tol=0.005)
    check("## Basins" in md and "EXCEEDS" in md and "| width_1_1 (sign differs" in md, "markdown: section, verdict, parameter table")
    js = json.dumps({k: v for k, v in res.items() if not k.startswith("_")}, default=float)
    check(len(json.loads(js)["grids"][0]["ratio"]) == 3, "the comparison is JSON-serialisable with per-point ratios")

    # UQ.md: created when absent, the section replaced (not duplicated) on a re-run, an existing report kept
    out = os.path.join(d, "uq")
    os.makedirs(out)
    path = UB.write_report(d, out, md, res)
    t = open(path).read()
    check(t.count(UB.BEGIN) == 1 and "has not written this file yet" in t and os.path.exists(os.path.join(out, "basins.json")),
          "UQ.md created with the section; basins.json written")
    open(path, "w").write("# rmfit uq -- report\n\n## Bands\n\nkept\n\n" + UB.section_block("old section") + "\n")
    UB.write_report(d, out, md, res)
    t = open(path).read()
    check(t.count(UB.BEGIN) == 1 and "old section" not in t and "kept" in t and "EXCEEDS" in t, "a re-run replaces the section and keeps the report")
    one = UB.markdown(dict(ncand=1, message="nothing to compare"))
    check("nothing to compare" in one, "one candidate: the section says there is nothing to compare")
    led.close()
    print("FAILED: " + "; ".join(fails) if fails else "ALL OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
