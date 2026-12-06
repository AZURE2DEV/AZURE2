"""rmfit.claims (2026-12-05): the claims checker -- verdict rules, derives, readme citations, exit codes.  Engine-free
(a synthetic ledger written with rmfit.ledger; no AZURE2 session), both backends, seconds.

The six incidents of the AI-techniques trial (a window chi2 reported as a model chi2, window gains without a useful
merged re-score, a reopened fit that does not reproduce its saved chi2, a comparison of unequal budgets, a constraint
claimed to hold with violations, a level whose gain is mostly outside it) must each be flagged; their corrected
versions must pass.  History in DESIGN.md (2026-12-05)."""
import io
import json
import os
import sys
import tempfile

sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from rmfit import claims as cl  # noqa: E402

fails = []


def check(cond, msg, info=""):
    print(("  ok    " if cond else "  FAIL  ") + msg + ("" if cond or not info else f"  -- {info}"))
    if not cond:
        fails.append(msg)


def worst(c, base=".", rederive=False):
    return cl._worst(cl.check_claim(c, base, rederive=rederive))


def main():
    # -- 1. the verdict rules on the trial's six incidents, and their corrected versions
    retro = {
        "S1": (dict(id="S1", kind="model_chi2", value=2.0, scope="window", derive=2.0), "FAIL"),
        "S2": (dict(id="S2", kind="window", summed_gain=13450, merged_gain=976), "WARN"),
        "S3": (dict(id="S3", kind="reopen", saved_chi2=69138, start_chi2=223133), "FAIL"),
        "S4": (dict(id="S4", kind="comparison", verdict="decided", noise=600, a=dict(objective=0, nfev=1200, converged=False),
                    b=dict(objective=2434, nfev=217, converged=False)), "FAIL"),
        "S5": (dict(id="S5", kind="constraint", name="Wigner cap", holds=True, violations=30), "FAIL"),
        "S6": (dict(id="S6", kind="level_test", verdict="level", delta_in=-1008, delta_out=-22104, control_delta=None), "FAIL"),
    }
    for k, (c, want) in retro.items():
        got = worst(c)
        check(got == want, f"incident {k} ({c['kind']}) -> {want}", got)
    good = [
        dict(id="g1", kind="model_chi2", value=5.0, scope="all data", derive=5.0),
        dict(id="g2", kind="window", summed_gain=13450, merged_gain=9000),
        dict(id="g3", kind="reopen", saved_chi2=69138, start_chi2=69138.0001),
        dict(id="g4", kind="comparison", verdict="decided", noise=600, a=dict(objective=607477.2, stop="max_nfev", nfev=1202),
             b=dict(objective=580878.9, stop="max_nfev", nfev=1200)),
        dict(id="g5", kind="constraint", name="Wigner cap", holds=True, violations=0),
        dict(id="g6", kind="level_test", verdict="level", gain_in=1500, gain_out=300, against="control"),
        dict(id="g7", kind="level_test", verdict="level", gain_in=1500, gain_out=300, against="incumbent", control_gain=200),
        dict(id="g8", kind="comparison", verdict="not decided", a=dict(objective=1), b=dict(objective=2)),
        dict(id="g9", kind="level_test", verdict="not a level", gain_in=10, gain_out=5000, against="control"),
    ]
    for c in good:
        check(worst(c) == "ok", f"corrected {c['id']} ({c['kind']}) passes", cl.check_claim(c, "."))
    check(worst(dict(id="n", kind="number", value=3.0)) == "FAIL", "a number without a derive fails")
    check(worst(dict(id="w", kind="window", summed_gain=100)) == "FAIL", "window gains without the merged re-score fail")
    check(worst(dict(id="lt", kind="level_test", verdict="level", gain_in=-5, gain_out=-10, against="control")) == "FAIL",
          "a level with no inside gain over the control fails")
    check(worst(dict(id="c1", kind="comparison", verdict="decided", a=dict(objective=1000, stop="converged", nfev=80),
                     b=dict(objective=900, stop="converged", nfev=200))) == "FAIL", "decided without the measured noise fails")
    check(worst(dict(id="c2", kind="comparison", verdict="decided", noise=50, a=dict(objective=1000, stop="converged", nfev=80),
                     b=dict(objective=970, stop="converged", nfev=200))) == "FAIL", "decided within the noise fails")
    check(worst(dict(id="c3", kind="comparison", verdict="decided", noise=5, a=dict(objective=1000),
                     b=dict(objective=900), tool_comparable=True, tool_why="both converged")) == "WARN",
          "an old round without stops / budgets: WARN, not FAIL")
    check(worst(dict(id="u", kind="mystery")) == "FAIL", "unknown kind fails")

    # -- 2. comparability agrees with rmfit.diagnose.pair_verdict (when that module imports here)
    try:
        from rmfit.diagnose import pair_verdict
    except Exception as err:  # noqa: BLE001
        print(f"  (pair_verdict agreement not checked: {err})")
    else:
        cases = [(1000, "converged", 80, 900, "converged", 200), (607477.2, "max_nfev", 217, 605043.0, "max_nfev", 1200),
                 (607477.2, "max_nfev", 1202, 580878.9, "max_nfev", 1200), (1000, "converged", 300, 900, "xtol", 49),
                 (1000, "xtol", 49, 900, "converged", 300), (1000, "max_nfev", 400, 900, "max_nfev", 380),
                 (1000, "xtol", 30, 900, "max_nfev", 400)]
        agree = all(bool(cl.comparable(dict(objective=a, stop=sa, nfev=na), dict(objective=b, stop=sb, nfev=nb))[0])
                    == pair_verdict(a, sa, na, b, sb, nb, noise=1.0)["comparable"] for a, sa, na, b, sb, nb in cases)
        check(agree, "comparable() agrees with pair_verdict on 7 pairs (both converged, unequal, equal budget, one-sided)")

    # -- 3. derives on files and on a synthetic ledger
    d = tempfile.mkdtemp(prefix="rmfit_claims_")
    open(os.path.join(d, "REPORT.md"), "w").write("objective 1,234.5 here\n- **HIGH** `a`: x\n- **HIGH** `b`: y\n- **LOW** `c`: z\n")
    check(cl.derive({"file": "REPORT.md", "regex": r"objective ([\d,.]+)"}, d) == 1234.5, "bare {file, regex} derive (trial form)")
    check(cl.derive({"op": "count", "file": "REPORT.md", "regex": r"^- \*\*HIGH\*\* "}, d) == 2.0, "count derive")
    check(cl.derive("echo value 42", d) == 42.0, "shell derive: the last number printed")
    open(os.path.join(d, "results.tsv"), "w").write("date\tcase\trun\tobjective\tverdict\n2026-12-05\tc1\tr1\t101.5\tPASS\n"
                                                     "2026-12-05\tc1\tr2\t99.25\tFAIL\n")
    spec = {"op": "tsv_row", "file": "results.tsv", "line": 3, "column": "objective", "match": {"case": "c1", "run": "r2"}}
    check(cl.derive(spec, d) == 99.25, "tsv_row derive")
    check(cl.derive(dict(spec, column="verdict"), d) == "FAIL", "tsv_row derive of a text column")
    try:
        cl.derive(dict(spec, match={"run": "r1"}), d)
        check(False, "tsv_row refuses a line that is not the claimed row")
    except ValueError:
        check(True, "tsv_row refuses a line that is not the claimed row")

    from rmfit.ledger import Ledger
    from types import SimpleNamespace
    camp = os.path.join(d, "camp")
    os.makedirs(camp)
    json.dump({"base_azr": "base.azr"}, open(os.path.join(camp, "campaign.json"), "w"))
    L = Ledger(os.path.join(camp, "ledger.sqlite"))
    s1 = L.add_structure("base", os.path.join(camp, "base.azr"), [])
    s2 = L.add_structure("pruned", os.path.join(camp, "other.azr"), [])
    sc = lambda o: SimpleNamespace(objective=o, chi2=o - 1.0, penalty=1.0, npts=10, nfev=5, segment_chi2={1: o / 2, 2: o / 2})  # noqa: E731
    c1 = L.add_candidate(s1, [], [], status="verified"); L.record(c1, sc(500.0), "verified")
    c2 = L.add_candidate(s1, [], [], status="verified"); L.record(c2, sc(450.0), "verified")
    c3 = L.add_candidate(s2, [], [], status="verified"); L.record(c3, sc(300.0), "verified")    # lower, but another structure
    rid = L.start_round(s1, "level_add")
    L.finish_round(rid, outcome="accept", local_gain=json.dumps(dict(inside=40.0, outside=10.0, m=3.0)))
    check(cl.derive({"op": "incumbent", "campaign": "camp", "field": "cid"}, d) == c2,
          "incumbent derive = the base model's structure's best, not the minimum over all candidates")
    check(cl.derive({"op": "incumbent", "campaign": "camp"}, d) == 450.0, "incumbent objective")
    check(cl.derive({"op": "structure_best", "campaign": "camp", "structure": s2, "stages": ["global", "verified"]}, d) == 300.0,
          "structure_best falls through the stages")
    check(cl.derive({"op": "score", "campaign": "camp", "cid": c1, "field": "chi2"}, d) == 499.0, "score derive (chi2)")
    check(cl.derive({"op": "round_stat", "campaign": "camp", "round": rid, "path": "local_gain.outside"}, d) == 10.0,
          "round_stat derive through a JSON string")

    # -- 4. re-derivation and tolerances
    base = dict(id="x", kind="number", value=450.0, derive={"op": "incumbent", "campaign": "camp"}, tol=1e-9)
    check(worst(base, d, True) == "ok", "a value that re-derives")
    check(worst(dict(base, value=451.0), d, True) == "FAIL", "a value that does not re-derive fails")
    check(worst(dict(base, derive_cid={"op": "incumbent", "campaign": "camp", "field": "cid"}, cid=c1), d, True) == "FAIL",
          "a field (stale incumbent cid) that does not re-derive fails")
    check(worst(dict(base, value=1234.46, derive={"file": "REPORT.md", "regex": r"objective ([\d,.]+)"}, tol=0, atol=0.05), d, True)
          == "ok", "atol: a value read back from a report rounded to 0.1")
    check(worst(dict(id="r", kind="reopen", saved_chi2=None, start_chi2=450.0,
                     derive_saved_chi2={"op": "score", "campaign": "camp", "cid": c2}), d, True) == "ok",
          "a missing field is taken from the records with --rederive")
    check(worst(dict(base, derive={"op": "nope"}), d, True) == "FAIL", "an unknown derive op fails")

    # -- 5. the writer: unique ids, relative paths, appending
    p = os.path.join(d, "claims.jsonl")
    w = cl.ClaimWriter(p, "status", stamp="261205-120000")
    i1 = w.add("incumbent", "model_chi2", 450.0, scope="all data", derive={"op": "incumbent", "campaign": w.rel(camp)}, tol=1e-9)
    w.add("pruned", "number", 300.0, derive={"op": "structure_best", "campaign": w.rel(camp), "structure": s2}, tol=1e-9)
    check(w.write() == 2 and w.rel(camp) == "camp", "writer: two lines, paths relative to the claims file")
    w2 = cl.ClaimWriter(p, "status", stamp="261205-120000")
    i2 = w2.add("incumbent", "model_chi2", 450.0 * (1 + 1e-12), scope="all data", derive={"op": "incumbent", "campaign": "camp"},
                tol=1e-9)
    check(w2.write() == 0 and i2 == i1 and w2.skipped == 1 and len(cl.read_claims(p)) == 2,
          "an unchanged claim (value within tol) is skipped and keeps its first id", f"{i1} {i2}")
    pc = os.path.join(d, "claims_cid.jsonl")
    wc = cl.ClaimWriter(pc, "status", stamp="261205-120000")
    wc.add("bestc", "number", 300.0, derive={"op": "structure_best", "campaign": "camp", "structure": s2}, cid=7, tol=1e-9)
    wc.write()
    wc2 = cl.ClaimWriter(pc, "status", stamp="261205-120000")
    wc2.add("bestc", "number", 300.0, derive={"op": "structure_best", "campaign": "camp", "structure": s2}, cid=9, tol=1e-9)
    check(wc2.write() == 1, "the same value under a new candidate id is written (the old cid would not re-derive)")
    w3 = cl.ClaimWriter(p, "status", stamp="261205-120000")
    i3 = w3.add("incumbent", "model_chi2", 449.0, scope="all data", derive={"op": "incumbent", "campaign": "camp"}, tol=1e-9)
    i4 = w3.add("pruned", "number", 300.0, derive={"op": "structure_best", "campaign": "camp", "structure": s2, "stages": ["global"]},
                tol=1e-9)
    check(w3.write() == 2 and len({i1, i3, i4}) == 3 and len(cl.read_claims(p)) == 4,
          "a changed value or derive is written, with an id distinct even in the same second", f"{i1} {i3} {i4}")
    w4 = cl.ClaimWriter(p, "review", stamp="261205-120001")
    check(w4.add("incumbent", "model_chi2", 449.0, scope="all data", derive={"op": "incumbent", "campaign": "camp"}, tol=1e-9) != i3,
          "the skip is per tool")
    check(cl.claim_name({"id": "bench-261205-120000.2-c1.r1.objective"}) == "c1.r1.objective", "claim_name parses an old id")
    lines = [ln for ln in open(p) if ln.strip()]
    open(p, "w").write("".join(lines[:2]))      # back to the two consistent claims for the checks below
    buf = io.StringIO()
    check(cl.check_file(p, rederive=True, out=buf) == 0, "check_file: all ok -> exit 0", buf.getvalue())

    # -- 6. readme citations and exit codes
    rd = os.path.join(d, "readme")
    open(rd, "w").write(f"incumbent 450.0 [claim:{i1}], the other structure [claim:{i2}]\n")
    buf = io.StringIO()
    check(cl.check_file(p, readme=rd, out=buf) == 0, "readme: cited ids found, the written number agrees -> 0", buf.getvalue())
    open(rd, "w").write(f"incumbent 451 [claim:{i1}]\n")
    buf = io.StringIO()
    check(cl.check_file(p, readme=rd, out=buf) == 1 and "writes 451" in buf.getvalue(), "readme: a number that disagrees -> 1")
    open(rd, "w").write(f"incumbent 4.5e2 [claim:{i1}] and 450.00 % [claim:{i1}]\n")
    check(cl.check_file(p, readme=rd, out=io.StringIO()) == 0, "readme: precision taken from the written form")
    open(rd, "w").write("see [claim:status-000000-000000-nothing]\n")
    check(cl.check_file(p, readme=rd, out=io.StringIO()) == 1, "readme: a cited id that is not in the file -> 1")
    open(rd, "w").write("no citations here\n")
    check(cl.check_file(p, readme=rd, out=io.StringIO()) == 2, "readme citing nothing -> WARN, exit 2")
    pw = os.path.join(d, "warn.jsonl")
    open(pw, "w").write(json.dumps(retro["S2"][0]) + "\n" + json.dumps(good[0]) + "\n")
    check(cl.check_file(pw, out=io.StringIO()) == 2, "a WARN and no FAIL -> exit 2")
    check(cl.check_file(pw, ids=["g1"], out=io.StringIO()) == 0, "--id selects one claim")

    print("FAILED: " + "; ".join(fails) if fails else "ALL OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
