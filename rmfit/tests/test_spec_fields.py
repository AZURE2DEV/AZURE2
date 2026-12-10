"""The declared field tables (2026-12-09): spec.json (rmfit.spec.FIELDS) and claims.jsonl lines (rmfit.claims.CLAIM_FIELDS).
Engine-free, both backends, seconds.

The recurring input errors of the retrospective -- a norm prior written in percent where a fraction is read, a c.m.
fit window, keV written as MeV, a channel radius in the wrong unit, a misspelled role or adopt rule -- must each be a
finding of ``FitSpec.validate``, with HIGH for the percent prior (the drive's SPEC_CHECK stops on HIGH); the filled-in
template must be clean.  A malformed claim line must be refused by the writer and FAIL the check, and a line that is
not JSON must be reported, not crash the check."""
import copy
import io
import json
import os
import sys
import tempfile

sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from rmfit import claims as cl  # noqa: E402
from rmfit.spec import FitSpec, fields_md, FIELDS  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
fails = []


def check(cond, msg, info=""):
    print(("  ok    " if cond else "  FAIL  ") + msg + ("" if cond or not info else f"  -- {info}"))
    if not cond:
        fails.append(msg)


def filled_template():
    t = json.load(open(os.path.join(HERE, "..", "templates", "SPEC_TEMPLATE.json")))
    t.pop("_status")
    t["model"]["fit_window"]["E_lab_MeV"] = [0.5, 3.0]
    t["data_sets"][0]["window"] = [0.5, 3.0]
    t["standing_decisions"][0]["date"] = "2026-12-09"
    t["data_sets"][1]["file"], t["data_sets"][2]["file"] = "setB", "setC"
    return t


def findings(data):
    return FitSpec(data).validate()


def has(fs, code, sev=None, text=""):
    return any(f.code == code and (sev is None or f.severity == sev) and text in f.message for f in fs)


def spec_tests():
    base = filled_template()
    fs = findings(base)
    check(not fs, "the filled-in template is clean", [f.line() for f in fs])
    check("| `data_sets[].norm.prior_sigma` |" in fields_md() and "FRACTION" in fields_md(), "spec fields prints the table")
    check(len({f.path for f in FIELDS}) == len(FIELDS), "no field declared twice")

    def mutated(fn):
        d = copy.deepcopy(base)
        fn(d)
        return findings(d)

    fs = mutated(lambda d: d["data_sets"][1]["norm"].__setitem__("prior_sigma", 10))
    check(has(fs, "spec-field", "HIGH", "percent"), "prior_sigma 10 (a percent) is HIGH", [f.line() for f in fs])
    fs = mutated(lambda d: d["data_sets"][1]["norm"].__setitem__("prior_sigma", 0.5))
    check(not fs, "prior_sigma 0.5 passes", [f.line() for f in fs])
    fs = mutated(lambda d: d["model"].__setitem__("fit_window", {"E_cm_MeV": [0.5, 3.0]}))
    check(has(fs, "spec-unknown-key", "MEDIUM", "no c.m. window"), "a c.m. fit window is named", [f.line() for f in fs])
    fs = mutated(lambda d: d["model"]["fit_window"].__setitem__("E_lab_MeV", [500.0, 3000.0]))
    check(has(fs, "spec-field", "MEDIUM", "keV"), "a window in keV is flagged", [f.line() for f in fs])
    fs = mutated(lambda d: d["model"]["fit_window"].__setitem__("E_lab_MeV", [3.0, 0.5]))
    check(has(fs, "spec-field", None, "lo < hi"), "a reversed window is flagged", [f.line() for f in fs])
    fs = mutated(lambda d: d["model"].__setitem__("radius_fm", {"1": 0.0055}))
    check(has(fs, "spec-field", "MEDIUM", "fm"), "a radius in the wrong unit is flagged", [f.line() for f in fs])
    fs = mutated(lambda d: d["data_sets"][0].__setitem__("role", "anchr"))
    check(has(fs, "spec-role", "MEDIUM"), "a misspelled role keeps its code spec-role", [f.line() for f in fs])
    fs = mutated(lambda d: d.__setitem__("parametrization", "brunne"))
    check(has(fs, "spec-parametrization", "MEDIUM"), "an unknown parametrization keeps its code", [f.line() for f in fs])
    fs = mutated(lambda d: d["data_sets"][0]["norm"].__setitem__("fixed", "yes"))
    check(has(fs, "spec-field", "MEDIUM", "expected bool"), "a string where a bool is read", [f.line() for f in fs])
    fs = mutated(lambda d: d["pre_authorized"].__setitem__("adopt_level", {"forbid_near_same_jpi_kev": 50}))
    check(has(fs, "spec-unknown-key", "MEDIUM", "forbid_near_same_jpi (a bool)"),
          "the adopt rule's old name points to the one rmfit reads", [f.line() for f in fs])
    fs = mutated(lambda d: d["data_sets"][0]["target_int"].__setitem__("energy_kind", "surface"))
    check(has(fs, "spec-field", None, "'surface' not in"), "energy_kind outside beam/effective", [f.line() for f in fs])
    fs = mutated(lambda d: d["standing_decisions"][0].__setitem__("date", "12/9/26"))
    check(has(fs, "spec-field", "LOW", "YYYY-MM-DD"), "a decision date not YYYY-MM-DD", [f.line() for f in fs])
    fs = mutated(lambda d: d["data_sets"][0].__setitem__("norm_err", 5))
    check(has(fs, "spec-unknown-key", "LOW", "data_sets[0].norm_err"), "an unknown data-set key is reported with its index",
          [f.line() for f in fs])
    fs = mutated(lambda d: d.__setitem__("bogus_section", 1))
    check(has(fs, "spec-unknown-key", "LOW"), "an unknown section is reported", [f.line() for f in fs])
    fs = mutated(lambda d: d.__setitem__("nshards", 2.5))
    check(has(fs, "spec-field", None, "expected int"), "nshards 2.5 is flagged", [f.line() for f in fs])
    fs = mutated(lambda d: d.__setitem__("open_decisions", ["a question", {"date": "2026-12-09", "for": "x", "text": "y"}]))
    check(not fs, "open decisions as strings or {date, for, text}", [f.line() for f in fs])


def claim_tests():
    good = dict(schema=1, id="t-1", name="n", kind="number", value=195221.0, scope="all data", source="x",
                derive={"op": "regex", "file": "f", "regex": "x"}, tol=1e-3)
    check(not [m for l, m in cl.shape(good) if l != "ok"], "a well-formed claim has no shape finding")
    for field, val, why in (("value", "195,221", "a chi2 written as a string"), ("tol", "1e-3", "tol as a string"),
                            ("tol", -1.0, "a negative tol"), ("derive_n", [1], "a derive as a list")):
        c = dict(good, **{field: val})
        check(cl._worst(cl.rules(c)) == "FAIL", f"{why} FAILs")
    c = dict(good, kind="constraint", name="cap", violations=3.0, holds=True)
    check(any("violations" in m for _, m in cl.shape(c)), "a count written as 3.0 FAILs")
    c = dict(good, kind="level_test", verdict="not decided", against="contrl")
    check(any("against" in m for _, m in cl.shape(c)), "against outside control/incumbent FAILs")
    c = dict(good, kind="comparison", verdict="not decided", a={"objective": "1.0"}, b={"objective": 2.0})
    check(any("a.objective" in m for _, m in cl.shape(c)), "a comparison side with a string objective FAILs")
    check(cl._worst(cl.rules(dict(good, schema=2))) == "WARN", "another schema WARNs")
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "claims.jsonl")
        w = cl.ClaimWriter(p, "test")
        try:
            w.add("bad", "number", value="195,221", derive={"op": "regex", "file": "f", "regex": "x"})
            refused = False
        except ValueError as err:
            refused = "refused" in str(err)
        check(refused, "the writer refuses a malformed claim")
        w.add("good", "number", value=1.5, derive={"op": "regex", "file": "f", "regex": "x"})
        w.write()
        with open(p, "a") as fh:
            fh.write("{not json\n[1, 2]\n")
        buf = io.StringIO()
        rc = cl.check_file(p, out=buf)
        out = buf.getvalue()
        check(rc == 1 and "line 2" in out and "line 3" in out, "lines that are not claims FAIL the check, not crash it", out)
        w2 = cl.ClaimWriter(p, "test")              # a writer still appends past a bad line
        w2.add("good2", "number", value=2.5, derive={"op": "regex", "file": "f", "regex": "x"})
        check(w2.write() == 1, "a writer appends past a bad line")


def cli_tests():
    """``rmfit <dir> spec fields`` through the command line (the CLI imports the campaign module: needs pyazr)."""
    import subprocess
    try:
        import rmfit.campaign  # noqa: F401
    except Exception as err:  # noqa: BLE001
        print(f"  skip  the CLI part: the campaign module does not import here ({err})")
        return
    root = os.path.normpath(os.path.join(HERE, "..", ".."))
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([root] + [p for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p]))
    with tempfile.TemporaryDirectory() as tmp:
        camp = os.path.join(tmp, "camp")
        os.makedirs(camp)
        open(os.path.join(camp, "base.azr"), "w").write("")
        json.dump({"base_azr": "base.azr"}, open(os.path.join(camp, "campaign.json"), "w"))
        r = subprocess.run([sys.executable, "-m", "rmfit.cli", camp, "spec", "fields"], capture_output=True, text=True,
                           env=env, timeout=600)
        check(r.returncode == 0 and "| `data_sets[].norm.prior_sigma` |" in r.stdout,
              "rmfit <dir> spec fields prints the table (no spec.json needed)", r.stdout[-500:] + r.stderr[-1500:])


def main():
    print("spec.json field table")
    spec_tests()
    print("claims.jsonl field table")
    claim_tests()
    print("command line")
    cli_tests()
    print(f"{'FAIL' if fails else 'PASS'}: {len(fails)} failure(s)" + (f": {fails}" if fails else ""))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
