"""pair_verdict / stop_kind (diagnose.py) and the known-levels matching (levels.py): trial methods 4 and 2 (the evaluator
2026-11-29).  Engine-free, both backends.

Run:  python3 rmfit/tests/test_pair_verdict.py      (a second)"""
import json
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from rmfit.diagnose import pair_verdict, stop_kind  # noqa: E402
from rmfit import levels as lv  # noqa: E402

fails = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        fails.append(name)


print("stop_kind")
check("ftol is converged", stop_kind("converged", "`ftol` termination condition is satisfied.") == "converged")
check("gtol is converged", stop_kind("converged", "`gtol` termination condition is satisfied.") == "converged")
check("xtol is not", stop_kind("converged", "`xtol` termination condition is satisfied.") == "xtol")
check("both ftol and xtol is converged", stop_kind("converged", "Both `ftol` and `xtol` termination conditions are satisfied.") == "converged")
check("max_nfev", stop_kind("max_nfev", "The maximum number of function evaluations is exceeded.") == "max_nfev")

print("pair_verdict")
v = pair_verdict(1000.0, "converged", 80, 900.0, "converged", 200, noise=50.0)
check("both converged, above the noise: decided", v["decided"] and v["verdict"] == "b better", v)
v = pair_verdict(1000.0, "converged", 80, 970.0, "converged", 200, noise=50.0)
check("within the noise: not decided", not v["decided"] and "noise" in v["why"], v)
v = pair_verdict(607477.2, "max_nfev", 217, 605043.0, "max_nfev", 1200, noise=500.0)       # a -2,434 'gain' bought with 5x the evaluations
check("1200 vs 217 evaluations: not decided", not v["decided"] and not v["comparable"], v)
v = pair_verdict(607477.2, "max_nfev", 1202, 580878.9, "max_nfev", 1200, noise=500.0)      # a J^pi swap at equal budget
check("equal budget, -26,598: decided", v["decided"] and v["verdict"] == "b better", v)
v = pair_verdict(1000.0, "xtol", 49, 800.0, "converged", 300, noise=10.0)
check("an xtol stop is not a converged fit", not v["decided"], v)
v = pair_verdict(1000.0, "converged", 80, 900.0, "converged", 200)
check("no measured noise: decided on the pair, and says so", v["decided"] and "not measured" in v["why"], v)
v = pair_verdict(900.0, "converged", 80, 1000.0, "converged", 200, noise=10.0)
check("a is better", v["verdict"] == "a better", v)
r = subprocess.run([sys.executable, "-m", "rmfit.diagnose", "pair", "1000", "xtol", "49", "800", "converged", "300", "--noise", "10"],
                   capture_output=True, text=True, cwd=ROOT, env=dict(os.environ, PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", "")))
check("CLI: exit 3 and 'not decided'", r.returncode == 3 and "not decided" in r.stdout, (r.returncode, r.stdout, r.stderr[-300:]))

print("levels: matching and dispositions")
known = [dict(energy=9.585, jp="1-", width_kev=420.0), dict(energy=11.08, jp="3+", width_kev=12.0),
         dict(energy=12.049, jp="0+", width_kev=1.5), dict(energy=13.02, jp="(2+)", width_kev=150.0),
         dict(energy=14.1, jp="3-", width_kev=750.0), dict(energy=14.3, jp="4(-)", width_kev=34.0), dict(energy=14.6, jp="", width_kev=None)]
model = [("1-", 9.70), ("4+", 11.0967), ("2+", 13.035), ("2-", 13.98), ("5-", 14.61)]
rows, extra = lv.match_levels(known, model)
by = {round(r["energy"], 3): r for r in rows}
check("a broad level matches within half its width (115 keV away)", by[9.585]["status"] == "in model" and abs(by[9.585]["d_kev"] - 115) < 1e-6, by[9.585])
check("another J^pi nearby is 'near', not a match", by[11.08]["status"] == "MISSING" and "J^pi differs" in by[11.08]["near"], by[11.08])
check("a narrow level 1 MeV from anything is missing", by[12.049]["status"] == "MISSING" and not by[12.049]["near"], by[12.049])
check("a tentative J^pi is read as firm", by[13.02]["status"] == "in model" and by[13.02]["jpi"] == "2+", by[13.02])
check("4(-) is 4-", by[14.3]["jpi"] == "4-", by[14.3])
check("an unknown J^pi matches any model level", by[14.6]["status"] == "in model" and by[14.6]["model_jpi"] == "5-", by[14.6])
check("3- 14.1 (750 keV) does not take the 2-", by[14.1]["status"] == "MISSING", by[14.1])
check("unmatched model levels are listed", sorted(e["jpi"] for e in extra) == ["2-", "4+"], extra)
check("open rows", len(lv.open_rows(lv.apply_dispositions(rows, None))) == 4, [r["energy"] for r in lv.open_rows(rows)])
with tempfile.TemporaryDirectory() as tmp:
    json.dump(dict(cn="16O", ex=[9.0, 15.0], ex_given=True, model="m.azr", rows=rows, extra=extra), open(os.path.join(tmp, "levels.json"), "w"))
    check("gate: open rows refuse", "without a disposition" in (lv.gate_reason(tmp) or ""), lv.gate_reason(tmp))
    for e in (11.08, 12.049, 14.3):
        lv.set_disposition(tmp, e, "not expected in the data", why="unnatural parity or too narrow (test)", who="test")
    lv.set_disposition(tmp, 14.1, "to test")
    check("'to test' keeps the gate closed", "1 known level" in (lv.gate_reason(tmp) or ""), lv.gate_reason(tmp))
    lv.set_disposition(tmp, 14.1, "evaluator: leave out", why="test", who="test")
    check("all closed: the gate opens", lv.gate_reason(tmp) is None, lv.gate_reason(tmp))
    old = json.load(open(os.path.join(tmp, "levels.json")))
    rows2, _ = lv.match_levels(known, model + [("3-", 14.2)])
    rows2 = lv.apply_dispositions(rows2, old)
    b2 = {round(r["energy"], 3): r for r in rows2}
    check("a re-run keeps dispositions and drops the one now in the model",
          b2[11.08]["disposition"] == "not expected in the data" and b2[14.1]["status"] == "in model" and not b2[14.1].get("disposition"), b2[14.1])
    check("LEVELS.md written", "evaluator: leave out" in open(os.path.join(tmp, "LEVELS.md")).read())
    try:
        lv.set_disposition(tmp, 12.049, "outside the data")
        check("a closing disposition needs a reason", False)
    except SystemExit:
        check("a closing disposition needs a reason", True)
with tempfile.TemporaryDirectory() as tmp:
    check("gate: no table refuses", "no LEVELS.md" in (lv.gate_reason(tmp) or ""))
    check("gate: campaign.json levels.ok opens it", lv.gate_reason(tmp, {"levels": {"ok": "fixture"}}) is None)
print("test_pair_verdict:", "FAIL " + str(fails) if fails else "PASS")
sys.exit(1 if fails else 0)

# one-sided cases (13N level test, 2026-11-30: control converged after 19, level at max_nfev after 26, level better)
v = pair_verdict(200000.0, "converged", 19, 16537.5, "max_nfev", 26)
assert v["decided"] and v["verdict"] == "b better", v
v = pair_verdict(1000.0, "max_nfev", 300, 800.0, "xtol", 120, noise=10.0)     # worse fit had more budget
assert v["decided"] and v["verdict"] == "b better", v
v = pair_verdict(1000.0, "max_nfev", 100, 800.0, "max_nfev", 300, noise=10.0)  # better fit had 3x the budget
assert not v["decided"], v
v = pair_verdict(800.0, "converged", 300, 1000.0, "max_nfev", 26, noise=10.0)   # worse fit unconverged, small budget
assert not v["decided"], v
print("one-sided cases ok")
