#!/usr/bin/env python3
"""Parallel lanes (rmfit.lanes, 2026-12-09) through the CLI, with the real engine on 13N (either backend).
Two copies of one campaign, A serial (lanes 1) and B on 2 lanes, run the same sign round and the same population round
(restarts + one crossover pass):
  - `rmfit <dir> lanes 2` sets and reports the setting; the job script asks for nshards x lanes slots when that is above 24;
  - B's log says the lanes started and ran tasks; A's has no lane line; each lane's master has 1/L of the BLAS threads;
  - the sign round gives the same proposals, screen, trials (move, outcome, objective) and result on both;
  - the population round gives the same members, the same crossover patterns and the same result on both;
  - a lane killed before a batch: its task goes to the other lane, the results equal the serial ones.
Run: python3 rmfit/tests/test_lanes_13n.py   (a few minutes: queue it)"""
import os, sys, shutil, tempfile, json, signal
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.pop("RMFIT_LANES", None)
os.environ["RMFIT_MASTER_BLAS_THREADS"] = "2"     # the serial master's BLAS threads; each of 2 lanes gets 1
import numpy as np  # noqa: E402
from _fixtures import AZURE2_SRC  # noqa: E402
from rmfit.backend import AzrModel  # noqa: E402
from rmfit.campaign import Campaign  # noqa: E402
from rmfit import cli  # noqa: E402
failures = []
FLAGS = dict(use_brune=True)
SEARCH = dict(top_k=3, pairs_per_group=2, stage1_nfev=15, stage2_nfev=25, union_nfev=25)
REL = 1e-9


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"), flush=True)
    if not ok:
        failures.append(name)


def close(a, b):
    return abs(a - b) <= REL * max(1.0, abs(a), abs(b))


def rounds_of(camp, kind):
    c = Campaign(camp)
    try:
        out = [dict(r, stats=json.loads(r["stats"]) if isinstance(r["stats"], str) else r["stats"])
               for r in c.ledger.rounds() if r["kind"] == kind]
        inc = c.incumbent()[2]
    finally:
        c.close()
    return out, inc


def main():
    tmp = tempfile.mkdtemp(prefix="rmfit_lanes_")
    try:
        d = os.path.join(tmp, "A")
        os.makedirs(os.path.join(d, "output"))
        shutil.copytree(os.path.join(AZURE2_SRC, "tests", "13N", "data"), os.path.join(d, "data"))
        mdl = AzrModel.from_file(os.path.join(AZURE2_SRC, "tests", "13N", "13N.azr"))
        mdl.set_output_dir(os.path.join(d, "output"))
        base = mdl.write(os.path.join(d, "13N.azr"))
        A, B = os.path.join(d, "campA"), os.path.join(d, "campB")
        rc = cli.main([A, "init", "--base", base, "--nshards", "2", "--flags", json.dumps(FLAGS),
                       "--policy", json.dumps(dict(bg_energy=3.0)), "--search", json.dumps(SEARCH),
                       "--zero-open-ok", "13N test fixture: two closed-in-practice channels left at zero on purpose"])
        check("init through the CLI", rc in (0, None), str(rc))
        rc = cli.main([A, "polish", "--nfev", "20"])
        shutil.copytree(A, B)
        rc = cli.main([B, "lanes", "2"])
        check("rmfit lanes 2 writes campaign.json", json.load(open(os.path.join(B, "campaign.json"))).get("lanes") == 2)
        c = Campaign(B)
        try:
            c.cfg["lanes"] = 16
            p = c.write_job_script(name="run_lanes_test", overwrite=True)
            pe16 = [ln for ln in open(p) if ln.startswith("#$ -pe")]
            c.cfg["lanes"] = 2
            p = c.write_job_script(name="run_lanes_test", overwrite=True)
            pe2 = [ln for ln in open(p) if ln.startswith("#$ -pe")]
        finally:
            c.close()
        check("job script: 2 shards x 16 lanes -> 32 slots; x 2 lanes -> the template's 24",
              pe16 and pe16[0].split()[-1] == "32" and pe2 and pe2[0].split()[-1] == "24", f"{pe16} {pe2}")

        # the same sign round on both
        for camp in (A, B):
            rc = cli.main([camp, "round"])
        (ra, ia), (rb, ib) = rounds_of(A, "sign"), rounds_of(B, "sign")
        sa, sb = ra[-1]["stats"], rb[-1]["stats"]
        check("sign round: same proposals, screened and improving counts",
              all(sa.get(k) == sb.get(k) for k in ("proposed", "screened", "improving_screen", "polished", "accepted")),
              f"{ {k: (sa.get(k), sb.get(k)) for k in ('proposed', 'screened', 'improving_screen', 'polished', 'accepted')} }")
        scr_a = [(s["move"], s["gn"]) for s in sa.get("screen") or []]
        scr_b = [(s["move"], s["gn"]) for s in sb.get("screen") or []]
        check("sign round: the screen list is the serial one (order and GN objectives)",
              [m for m, _ in scr_a] == [m for m, _ in scr_b] and all(close(x, y) for (_, x), (_, y) in zip(scr_a, scr_b)),
              f"{scr_a[:3]} vs {scr_b[:3]}")
        la, lb = open(os.path.join(A, "campaign.log")).read(), open(os.path.join(B, "campaign.log")).read()
        check("sign round: same result", close(sa["after"], sb["after"]) and close(ia, ib), f"{sa['after']} {sb['after']} {ia} {ib}")
        check("B's log: lanes started and ran the screen and the polishes",
              "lanes up: 2 of 2" in lb and "screen task(s) on 2 lane(s)" in lb and "flip polishes on 2 lane(s)" in lb)
        check("A's log: no lane line", "lanes up" not in la)
        check("each lane's master gets 1/L of the BLAS threads (2 // 2 = 1)", "1 BLAS thread(s) in its trust-region solve" in lb)

        # the same population round on both
        pop = ["population", "--restarts", "2", "--flips", "1,2", "--nfev", "15", "--rounds-max", "2", "--passes", "1", "--seed", "3"]
        for camp in (A, B):
            rc = cli.main([camp] + pop)
        (pa, ia), (pb, ib) = rounds_of(A, "population"), rounds_of(B, "population")
        sa, sb = pa[-1]["stats"], pb[-1]["stats"]
        ma, mb = sa.get("members") or {}, sb.get("members") or {}
        check("population: same members", sorted(ma) == sorted(mb) and all(close(ma[k], mb[k]) for k in ma), f"{ma} {mb}")
        check("population: same crossover patterns and polish count",
              sa.get("crossover_moves") == sb.get("crossover_moves") and sa.get("polishes") == sb.get("polishes"),
              f"{sa.get('crossover_moves')}/{sa.get('polishes')} vs {sb.get('crossover_moves')}/{sb.get('polishes')}")
        check("population: same result", close(sa["after"], sb["after"]) and sa.get("best") == sb.get("best") and close(ia, ib),
              f"{sa['after']} {sb['after']} {sa.get('best')} {sb.get('best')}")
        lb = open(os.path.join(B, "campaign.log")).read()
        check("B's log: population chains on the lanes", "chain task(s) on 2 lane(s)" in lb and "; 2 lanes" in lb)

        # a lane killed before a batch
        from rmfit.lanes import run_local
        c = Campaign(B)
        try:
            ev, ln = c.sharded, c.lanes
            cid, x, obj, keys = c.incumbent()
            from rmfit.keys import take
            xs = take(x, keys, ev.keys, ev.x0)
            tasks = [("chain", dict(x0=xs * (1 + 0.01 * k), label=f"t{k}", locked_bounds=None, max_rounds=1, rounds_max=1,
                                    nfev=8, gain_tol=0.0, policy=c.policy, t0=0.0, raw_label=None)) for k in range(4)]
            ref = run_local(ev, tasks, log=lambda *_: None)
            victim = ln.live[0]
            os.kill(ln.procs[victim].pid, signal.SIGKILL)
            ln.procs[victim].join(timeout=30)
            msgs = []
            got = ln.map(tasks, ev, log=msgs.append)
            check("a killed lane: dropped, its task done elsewhere, results equal the serial ones",
                  len(ln.live) == 1 and all(close(a[1], b[1]) for a, b in zip(ref, got))
                  and any("gone" in m or "died" in m for m in msgs), f"{[a[1] for a in ref]} {[b[1] for b in got]} {msgs[:3]}")
        finally:
            c.close()
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("ALL PASSED" if not failures else f"FAILED: {failures}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
