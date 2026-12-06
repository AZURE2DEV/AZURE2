#!/usr/bin/env python3
"""Background restarts of the population stage (2026-12-02), through the CLI, with the real engine on 13N (either backend).
`population --bg-restarts B` adds B members that restart the background configuration (rmfit.bgpoles.perturb_poles: the
free amplitudes of the poles at or above the policy's bg_energy scaled and sign-flipped, levels untouched).
  - with bg_energy 3.0 MeV the fixture has levels above it: two ledger candidates of kind population_bg_restart, the round's
    stats say bg_restarts 2, the log names the pole amplitudes;
  - the incumbent is never made worse;
  - with bg_energy above every level: the restarts are skipped and said so, bg_restarts 0;
  - without the option nothing changes (bg_restarts 0, no such candidate).
Run: python3 rmfit/tests/test_population_bg_13n.py   (about 3.5 minutes on pyazr 3, 8 on pyazr 2: queue it)"""
import os, sys, shutil, tempfile, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
os.environ.setdefault("OMP_NUM_THREADS", "1")
from _fixtures import AZURE2_SRC  # noqa: E402  (AZURE2 test inputs; frozen engines have no tests/)
from rmfit.backend import AzrModel  # noqa: E402
from rmfit.campaign import Campaign  # noqa: E402
from rmfit import cli  # noqa: E402
failures = []
FLAGS = dict(use_brune=True)


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"), flush=True)
    if not ok:
        failures.append(name)


def campaign(tmp, name, bg_energy):
    d = os.path.join(tmp, name)
    os.makedirs(os.path.join(d, "output"))
    shutil.copytree(os.path.join(AZURE2_SRC, "tests", "13N", "data"), os.path.join(d, "data"))
    mdl = AzrModel.from_file(os.path.join(AZURE2_SRC, "tests", "13N", "13N.azr"))
    mdl.set_output_dir(os.path.join(d, "output"))
    base = mdl.write(os.path.join(d, "13N.azr"))
    camp = os.path.join(d, "camp")
    rc = cli.main([camp, "init", "--base", base, "--nshards", "2", "--flags", json.dumps(FLAGS),
                   "--policy", json.dumps(dict(bg_energy=bg_energy)),
                   # the fixture's two open channels at width 0: refused without a reason on format 3 since 2026-12-05
                   "--zero-open-ok", "13N test fixture: two closed-in-practice channels left at zero on purpose"])
    return camp, rc


def kinds(camp):
    c = Campaign(camp)
    try:
        rows = c.ledger.db.execute("select move from candidates").fetchall()
        rounds = [r for r in c.ledger.rounds() if r["kind"] == "population"]
        obj = c.incumbent()[2]
    finally:
        c.close()
    ks = [json.loads(r[0]).get("kind") if r[0] else None for r in rows]
    return ks, rounds, obj


def main():
    tmp = tempfile.mkdtemp(prefix="rmfit_popbg_")
    try:
        common = ["--restarts", "1", "--flips", "1", "--nfev", "15", "--rounds-max", "1", "--passes", "0", "--seed", "3"]
        camp, rc = campaign(tmp, "A", 3.0)
        check("init through the CLI", rc in (0, None), str(rc))
        obj0 = kinds(camp)[2]
        rc = cli.main([camp, "population"] + common)
        ks, rounds, obj1 = kinds(camp)
        st = json.loads(rounds[-1]["stats"]) if isinstance(rounds[-1]["stats"], str) else rounds[-1]["stats"]
        check("without --bg-restarts: no background member, stats bg_restarts 0",
              "population_bg_restart" not in ks and st.get("bg_restarts") == 0 and ks.count("population_restart") == 1, f"{ks} {st}")
        rc = cli.main([camp, "population"] + common + ["--bg-restarts", "2", "--bg-scale", "2.5"])
        ks, rounds, obj2 = kinds(camp)
        st = json.loads(rounds[-1]["stats"]) if isinstance(rounds[-1]["stats"], str) else rounds[-1]["stats"]
        check("--bg-restarts 2: two ledger candidates of kind population_bg_restart", ks.count("population_bg_restart") == 2, str(ks))
        check("the round's stats record bg_restarts 2 and both members", st.get("bg_restarts") == 2
              and all(f"background restart {i}" in st.get("members", {}) for i in (1, 2)), str(st))
        log = open(os.path.join(camp, "campaign.log")).read()
        check("the log names the pole amplitudes and the scale", "background restart 1:" in log and "pole amplitudes x [1/2.5, 2.5]" in log)
        check("the incumbent is never made worse", obj2 <= obj1 * (1 + 1e-12) and obj1 <= obj0 * (1 + 1e-12), f"{obj0} {obj1} {obj2}")
        # near-equal basins (2026-12-05): a list in the stats; each entry within the tolerance, another sign pattern
        b = st.get("basins")
        check("stats carry the near-equal basins (a list; each within 0.5 %, another sign pattern)", isinstance(b, list)
              and all(x["rel"] <= 0.005 + 1e-12 and x["sign_distance"] > 0 and x["cid"] for x in b), str(b))
        rc = cli.main([camp, "population"] + common + ["--bg-restarts", "2", "--basin-tol", "100"])
        ks, rounds, _ = kinds(camp)
        st = json.loads(rounds[-1]["stats"]) if isinstance(rounds[-1]["stats"], str) else rounds[-1]["stats"]
        b = st.get("basins") or []
        npat = st.get("members", {})
        check("--basin-tol 100: every member of another sign pattern is recorded once, with its candidate id",
              all(x["sign_distance"] > 0 and x["cid"] and x["name"] in npat for x in b) and len({x["name"] for x in b}) == len(b), str(b))
        camp, rc = campaign(tmp, "B", 500.0)
        rc = cli.main([camp, "population"] + common + ["--bg-restarts", "2"])
        ks, rounds, _ = kinds(camp)
        st = json.loads(rounds[-1]["stats"]) if isinstance(rounds[-1]["stats"], str) else rounds[-1]["stats"]
        log = open(os.path.join(camp, "campaign.log")).read()
        check("no pole at or above bg_energy: skipped and said so", "population_bg_restart" not in ks and st.get("bg_restarts") == 0
              and "background restarts: no free amplitude" in log, f"{ks} {st}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("FAILED: " + ", ".join(failures) if failures else "all ok")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
