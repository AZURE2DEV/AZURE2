#!/usr/bin/env python3
"""rmfit.bench prepare: a shipped case is runnable from rmfit and AZURE2 alone.

  (a) every case that names ``inputs`` ships that directory, and every file its reference and runs name (flags, policy,
      spec) is in it -- the public 13N case once named files that lived only in an ignored working directory;
  (b) engine_root: the case's pin, else $AZURE2_ROOT; azure2_source: $RMFIT_AZURE2_SRC first;
  (c) prepare on a copy of 13N_tier0 with its base in a temporary directory copies the inputs and the reference project
      (tests/13N of the AZURE2 source, without output/ and checks/, empty ones made), is idempotent (a second call makes
      nothing), and write_job then writes a script that names the prepared files;
  (d) pyazr 3 only: a run with start.remove_levels gets a start project with exactly that level inactive and the others
      as in the source; a level that is not in the source stops prepare with a message.
Engine-free for (a)-(c) (file copies); (d) opens the project with pyazr.  Run:  python3 rmfit/tests/test_bench_prepare.py"""
import copy, json, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
from rmfit.bench import bench                          # noqa: E402
from _fixtures import AZURE2_SRC                       # noqa: E402

FAILS = []


def check(name, ok, info=""):
    print(("ok   " if ok else "FAIL ") + name + ("" if ok else f"  [{info}]"))
    if not ok:
        FAILS.append(name)


CASES = os.path.join(HERE, "..", "bench", "cases")

# (a) shipped inputs are complete
for f in sorted(os.listdir(CASES)):
    if not f.endswith(".json"):
        continue
    c = bench.load_case(os.path.join(CASES, f))
    if not c.get("inputs"):
        continue
    d = os.path.join(CASES, c["inputs"])
    names = [c["reference"].get(k) for k in ("flags", "policy", "search")] + [r.get("spec") for r in c["runs"].values()]
    missing = [n for n in names if n and not os.path.isfile(os.path.join(d, n))]
    check(f"(a) {c['name']}: inputs/{c['inputs']} has every file the case names", os.path.isdir(d) and not missing, missing)

# (b) engine root and source resolution
saved = {k: os.environ.get(k) for k in ("AZURE2_ROOT", "RMFIT_AZURE2_SRC")}
os.environ["AZURE2_ROOT"] = "/x/engine"
check("(b) engine_root: the case's pin wins", bench.engine_root({"azure2_root": "/pinned"}) == "/pinned")
check("(b) engine_root: else $AZURE2_ROOT", bench.engine_root({}) == "/x/engine")
os.environ["RMFIT_AZURE2_SRC"] = "/x/src"
check("(b) azure2_source: $RMFIT_AZURE2_SRC first", bench.azure2_source({}) == "/x/src")
for k, v in saved.items():
    if v is None:
        os.environ.pop(k, None)
    else:
        os.environ[k] = v
os.environ["RMFIT_AZURE2_SRC"] = AZURE2_SRC

# (c) prepare + write_job on a copy of 13N_tier0
tmp = tempfile.mkdtemp(prefix="rmfit_bench_prepare_")
try:
    case = bench.load_case(os.path.join(CASES, "13N_tier0.json"))
    case["_base"] = os.path.join(tmp, "13N_tier0")
    made = bench.prepare(case, quiet=True)
    ref_dir = os.path.join(case["_base"], "ref")
    check("(c) inputs copied", all(os.path.isfile(os.path.join(case["_base"], n)) for n in ("flags.json", "policy.json", "spec_recovery.json")))
    check("(c) reference project copied", os.path.isfile(os.path.join(ref_dir, "13N.azr")) and os.path.isdir(os.path.join(ref_dir, "data")))
    check("(c) fresh output/ and checks/", os.path.isdir(os.path.join(ref_dir, "output")) and not os.listdir(os.path.join(ref_dir, "output"))
          and os.path.isdir(os.path.join(ref_dir, "checks")))
    check("(c) idempotent", bench.prepare(case, quiet=True) == [] and len(made) == 4, made)
    job = open(bench.write_job(case, "pert4f")).read()
    check("(c) the job initialises the prepared reference", "init --base ref/13N.azr" in job and "spec_recovery.json" in job)

    # (d) start.remove_levels (pyazr 3: a format-3 project)
    from rmfit.backend import PYAZR3
    if not PYAZR3:
        print("skip (d): pyazr 2 backend")
    else:
        from rmfit import azr3
        c2 = copy.deepcopy(case)
        c2["_base"] = os.path.join(tmp, "13N_rm")
        c2["runs"]["rm"] = dict(dir="rm", spec="spec_recovery.json", start=dict(remove_levels=[["3/2-", 3.5032]]))
        bench.prepare(c2, quiet=True)
        p = os.path.join(c2["_base"], bench.start_azr(c2, "rm"))
        src = [(l.jpi, round(l.energy, 4), l.active) for l in azr3.Model.from_file(os.path.join(AZURE2_SRC, "tests", "13N", "13N.azr")).levels]
        got = [(l.jpi, round(l.energy, 4), l.active) for l in azr3.Model.from_file(p).levels]
        want = [(j, e, a and not (j == "3/2-" and abs(e - 3.5032) < 0.01)) for j, e, a in src]
        check("(d) start: the named level inactive, the others as in the source", got == want, got)
        job = open(bench.write_job(c2, "rm")).read()
        check("(d) the job starts from that file", "init --base start_rm/13N.azr" in job)
        # (d2) reference.datasets_off: off in the reference and in the start, the others untouched
        c4 = copy.deepcopy(case)
        c4["_base"] = os.path.join(tmp, "13N_off")
        c4["reference"]["datasets_off"] = ["baumann_1618"]
        c4["runs"]["rm"] = dict(dir="rm", spec="spec_recovery.json", start=dict(remove_levels=[["3/2-", 3.5032]]))
        bench.prepare(c4, quiet=True)

        def active_sets(path):
            recs = azr3.open_project(path).records()
            return {n: str(r.get("active", "yes")) != "no" for n, r in recs.items() if r.record_kind == "dataset"}
        src_sets = active_sets(os.path.join(AZURE2_SRC, "tests", "13N", "13N.azr"))
        want = {n: (a and n != "baumann_1618") for n, a in src_sets.items()}
        check("(d2) datasets_off: the set is off in the reference, the others as in the source",
              active_sets(os.path.join(c4["_base"], "ref", "13N.azr")) == want and src_sets.get("baumann_1618") is True)
        check("(d2) datasets_off: and in a start with levels removed",
              active_sets(os.path.join(c4["_base"], bench.start_azr(c4, "rm"))) == want)
        c3 = copy.deepcopy(case)
        c3["_base"] = os.path.join(tmp, "13N_bad")
        c3["runs"]["bad"] = dict(dir="bad", spec="spec_recovery.json", start=dict(remove_levels=[["9/2+", 3.0]]))
        try:
            bench.prepare(c3, quiet=True)
            check("(d) a level not in the source stops prepare", False)
        except SystemExit as e:
            check("(d) a level not in the source stops prepare", "need exactly one" in str(e), str(e))
finally:
    shutil.rmtree(tmp, ignore_errors=True)

print("FAIL" if FAILS else "PASS", f"({len(FAILS)} failure(s))" if FAILS else "")
sys.exit(1 if FAILS else 0)
