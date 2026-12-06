"""rmfit claimcheck and the claims of `rmfit <dir> status` and `rmfit bench score` (2026-12-05), through the command line.
No AZURE2 session: a synthetic campaign ledger (status) and two synthetic campaigns on the 13N project (bench score:
ledgers only).  The command line imports the campaign module, so pyazr must import (exit 77 otherwise).  Seconds.

Checks that the numbers come from their true source: the incumbent is the base model's structure's best verified candidate
(not the minimum over all candidates), the bench numbers come from the row written to results.tsv, the level-add rounds
give level_test / comparison claims, and that claimcheck's exit codes and --rederive / --readme / --id work."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, ROOT)
try:
    import rmfit.campaign  # noqa: F401
except Exception as err:  # noqa: BLE001
    print(f"SKIP: the campaign module does not import here ({err})")
    sys.exit(77)
from rmfit.ledger import Ledger  # noqa: E402
from rmfit import claims as cl  # noqa: E402

fails = []
ENV = dict(os.environ, PYTHONPATH=os.pathsep.join([ROOT] + [p for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p]))


def check(cond, msg, info=""):
    print(("  ok    " if cond else "  FAIL  ") + msg + ("" if cond or not info else f"  -- {str(info)[-1500:]}"))
    if not cond:
        fails.append(msg)


def run(*args):
    return subprocess.run([sys.executable, *args], capture_output=True, text=True, env=ENV, timeout=600)


def score(o, segs=None):
    return SimpleNamespace(objective=o, chi2=o - 2.0, penalty=2.0, npts=10, nfev=7, segment_chi2=segs or {})


def by_name(claims):
    return {c["id"].split("-", 3)[-1]: c for c in claims}


def status_part(d):
    camp = os.path.join(d, "camp")
    os.makedirs(camp)
    open(os.path.join(camp, "base.azr"), "w").write("")
    json.dump({"base_azr": "base.azr"}, open(os.path.join(camp, "campaign.json"), "w"))
    L = Ledger(os.path.join(camp, "ledger.sqlite"))
    s1 = L.add_structure("base", os.path.join(camp, "base.azr"), [])
    s2 = L.add_structure("pruned add", os.path.join(camp, "variants", "add.azr"), [])
    c1 = L.add_candidate(s1, [], [], status="verified"); L.record(c1, score(1000.0), "verified")
    c2 = L.add_candidate(s1, [], [], status="verified"); L.record(c2, score(900.0), "verified")
    c3 = L.add_candidate(s2, [], [], status="verified"); L.record(c3, score(700.0), "verified")   # a structure the drive left
    c4 = L.add_candidate(s1, [], [], status="stage"); L.record(c4, score(850.0), "global")
    # three level-add rounds: a local gain, a nonlocal one accepted, an undecided pair
    good = dict(outcome="accept", jpi="5/2+", energy=3.5, local_gain=json.dumps(dict(inside=800.0, outside=100.0, total=900.0, m=3.0)),
                pair=json.dumps(dict(delta=-900.0, comparable=True, decided=True, verdict="b better", noise=200.0, why="both converged",
                                     a=dict(objective=1800.0, stop="converged", nfev=90), b=dict(objective=900.0, stop="converged", nfev=120))),
                control=1800.0, verified=900.0, control_cid=c1)
    bad = dict(outcome="accept", jpi="3/2-", energy=4.1, local_gain=json.dumps(dict(inside=1008.0, outside=22104.0, total=23112.0, m=3.0)),
               pair=json.dumps(dict(delta=-23112.0, comparable=True, decided=True, verdict="b better", noise=None, why="both converged",
                                    a=dict(objective=24012.0, stop="converged", nfev=90), b=dict(objective=900.0, stop="converged", nfev=95))))
    pend = dict(outcome="reject", jpi="1/2+", energy=5.0, local_gain="",
                pair=json.dumps(dict(delta=-30.0, comparable=False, decided=False, verdict="not decided", noise=None,
                                     why="unequal pair", a=dict(objective=930.0, stop="max_nfev", nfev=217),
                                     b=dict(objective=900.0, stop="max_nfev", nfev=1200))))
    rids = []
    for st in (good, bad, pend):
        rid = L.start_round(s1, "level_add")
        L.finish_round(rid, **st)
        rids.append(rid)
    L.close()

    r = run("-m", "rmfit.cli", camp, "status")
    check(r.returncode == 0 and "best verified" in r.stdout, "rmfit <dir> status runs", r.stdout + r.stderr)
    cpath = os.path.join(camp, "claims.jsonl")
    check(os.path.exists(cpath) and "claims:" in r.stderr, "status appends claims.jsonl and says so on stderr", r.stderr)
    cs = by_name(cl.read_claims(cpath))
    inc = cs.get("incumbent", {})
    check(inc.get("kind") == "model_chi2" and inc.get("value") == 900.0 and inc.get("cid") == c2,
          "incumbent claim = candidate 2 at 900 (the base structure's best, not the 700 of another structure)", inc)
    check(cs.get(f"s{s2}.best_verified", {}).get("value") == 700.0, "the other structure's best is its own claim", sorted(cs))
    check(cs.get(f"s{s1}.best_unverified", {}).get("value") == 850.0, "best unverified (sharded) claim")
    lt = [cs.get(f"round{i}.level_test") for i in rids]
    check(all(lt) and lt[0]["verdict"] == "level" and lt[1]["verdict"] == "level" and lt[2]["verdict"] == "not a level",
          "one level_test claim per level-add round, verdict from the outcome", [x and x.get("verdict") for x in lt])
    check(all(cs.get(f"round{i}.pair") for i in rids), "one comparison claim per round with a pair verdict")

    n1 = len(cl.read_claims(cpath))
    r = run("-m", "rmfit.cli", camp, "status")
    check(r.returncode == 0 and len(cl.read_claims(cpath)) == n1 and "0 appended" in r.stderr and f"{n1} unchanged" in r.stderr,
          "status again on an unchanged ledger: 0 new lines, all skipped as unchanged", r.stderr)
    r = run("-m", "rmfit.cli", "claimcheck", cpath, "--rederive")
    out = r.stdout
    line = lambda name: next((ln for ln in out.splitlines() if f"-{name} [" in ln), "")   # noqa: E731
    check(r.returncode == 1, "claimcheck --rederive: exit 1 (the planted bad round fails)", out + r.stderr)
    check(line("incumbent").startswith("ok"), "the incumbent re-derives from the ledger", line("incumbent"))
    check(line(f"round{rids[0]}.level_test").startswith("ok") and line(f"round{rids[0]}.pair").startswith("ok"),
          "the good round passes (local gain, decided pair above the noise)")
    check(line(f"round{rids[1]}.level_test").startswith("FAIL") and "re-polish" in line(f"round{rids[1]}.level_test"),
          "an accepted level with its gain mostly outside fails", line(f"round{rids[1]}.level_test"))
    check(line(f"round{rids[1]}.pair").startswith("FAIL") and "noise" in line(f"round{rids[1]}.pair"),
          "a decided pair without the measured noise fails", line(f"round{rids[1]}.pair"))
    check(line(f"round{rids[2]}.pair").startswith("ok"), "an undecided pair reported as not decided passes")
    ok_ids = [cs[k]["id"] for k in ("incumbent", f"s{s1}.best_verified", f"round{rids[0]}.level_test")]
    r = run("-m", "rmfit.cli", "claimcheck", cpath, "--rederive", *sum((["--id", i] for i in ok_ids), []))
    check(r.returncode == 0, "--id on the good claims: exit 0", r.stdout)

    # the readme check
    rd = os.path.join(camp, "readme")
    open(rd, "w").write(f"2026-12-05: incumbent 900.000 [claim:{inc['id']}]\n")
    r = run("-m", "rmfit.cli", "claimcheck", cpath, "--rederive", "--readme", rd)
    check(r.returncode == 0 and "1 claims checked" in r.stdout,
          "--readme checks the cited claim only, and the first id of an unchanged fact stays valid: exit 0", r.stdout)
    open(rd, "w").write(f"2026-12-05: incumbent 700 [claim:{inc['id']}]\n")
    r = run("-m", "rmfit.cli", "claimcheck", cpath, "--readme", rd)
    check(r.returncode == 1 and "writes 700" in r.stdout, "--readme: a quoted number that is not the claim's -> exit 1", r.stdout)

    # the incumbent moves on: the old claim is stale (cid no longer re-derives), the number itself still does
    L = Ledger(os.path.join(camp, "ledger.sqlite"))
    c5 = L.add_candidate(s1, [], [], status="verified"); L.record(c5, score(880.0), "verified")
    L.close()
    r = run("-m", "rmfit.cli", "claimcheck", cpath, "--rederive", "--id", inc["id"])
    check(r.returncode == 1 and "cid" in r.stdout and str(c5) in r.stdout, "a stale incumbent claim fails on its cid", r.stdout)
    r = run("-m", "rmfit.cli", camp, "status")
    new = cl.read_claims(cpath)[n1:]
    check(sorted(c["name"] for c in new) == sorted(["incumbent", f"s{s1}.best_verified"]) and [c["value"] for c in new if c["name"] == "incumbent"] == [880.0],
          "after a new verified score status writes only the changed claims (incumbent, its structure's best)",
          [(c["name"], c["value"]) for c in new])
    hand = os.path.join(camp, "hand.jsonl")
    open(hand, "w").write(json.dumps(dict(id="w1", kind="window", summed_gain=13450, merged_gain=976)) + "\n")
    r = run("-m", "rmfit.cli", "claimcheck", hand)
    check(r.returncode == 2 and r.stdout.startswith("WARN"), "a WARN only -> exit 2", r.stdout)


def bench_part(d):
    from _fixtures import AZURE2_SRC
    from rmfit import AZURE2_ROOT
    from rmfit.model import base_segments
    src = os.path.join(AZURE2_SRC, "tests", "13N")
    if not os.path.exists(os.path.join(src, "13N.azr")):
        print(f"  (bench part skipped: no 13N project under {AZURE2_SRC})")
        return
    keys = {}
    for name, segobj in (("ref", 600.0), ("run", 590.0)):
        cd = os.path.join(d, name)
        os.makedirs(cd)
        shutil.copy(os.path.join(src, "13N.azr"), cd)
        shutil.copytree(os.path.join(src, "data"), os.path.join(cd, "data"))
        azr = os.path.join(cd, "13N.azr")
        json.dump({"base_azr": "13N.azr", "nshards": 2}, open(os.path.join(cd, "campaign.json"), "w"))
        segs = [s.key for s in base_segments(azr) if s.active]
        keys[name] = segs
        L = Ledger(os.path.join(cd, "ledger.sqlite"))
        sid = L.add_structure("base", azr, [])
        c = L.add_candidate(sid, [], [], status="verified")
        L.record(c, score(segobj + 5.0, {k: segobj / len(segs) for k in segs}), "verified")
        L.close()
    case = dict(name="synthetic_13N", tier=0, base_dir=d, reference=dict(campaign="ref", azure2_root=AZURE2_ROOT),
                runs=dict(r1=dict(dir="run", label="synthetic run")))
    cf = os.path.join(d, "case.json")
    json.dump(case, open(cf, "w"))
    res, clp = os.path.join(d, "results.tsv"), os.path.join(d, "claims.jsonl")
    # the bench CLI (main) with its results.tsv and claims.jsonl pointed at the scratch directory
    code = (f"import rmfit.bench.bench as b; b.RESULTS = {res!r}; b.CLAIMS = {clp!r}; b.main(['score', {cf!r}, 'r1'])")
    r = run("-c", code)
    check(r.returncode == 0 and os.path.exists(res), "bench score runs on the synthetic case", r.stdout + r.stderr)
    r = run("-c", code)                          # a second score: a second row, claims at its line
    check(os.path.exists(clp), "bench score appends claims.jsonl beside results.tsv", r.stderr)
    if not os.path.exists(clp):
        return
    cs = cl.read_claims(clp)
    obj = [c for c in cs if c["id"].endswith(".objective") and "reference" not in c["id"]]
    check(len(obj) == 2 and obj[0]["value"] == 595.0 and {o["derive"]["line"] for o in obj} == {2, 3},
          "one objective claim per row, at that row's line of results.tsv", [(o["value"], o["derive"]) for o in obj])
    dc = [c for c in cs if c["id"].endswith(".data_chi2")]
    check(dc and abs(dc[0]["value"] - 590.0) < 0.05, "data chi2 claim = the row's sum of segment scores", dc and dc[0]["value"])
    check(any(c["kind"] == "text" and c["id"].endswith(".verdict") for c in cs), "the verdict is a text claim")
    r = run("-m", "rmfit.cli", "claimcheck", clp, "--rederive")
    check(r.returncode == 0, "claimcheck --rederive of the bench claims: exit 0", r.stdout + r.stderr)
    lines = open(res).read().split("\n")
    lines[2] = lines[2].replace("595.0", "596.0", 1)
    open(res, "w").write("\n".join(lines))
    r = run("-m", "rmfit.cli", "claimcheck", clp, "--rederive")
    check(r.returncode == 1 and "596" in r.stdout, "an edited results.tsv row fails the re-derivation", r.stdout)


def main():
    d = tempfile.mkdtemp(prefix="rmfit_claims_cli_")
    try:
        status_part(d)
        bench_part(d)
    finally:
        shutil.rmtree(d, ignore_errors=True)
    print("FAILED: " + "; ".join(fails) if fails else "ALL OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main()
