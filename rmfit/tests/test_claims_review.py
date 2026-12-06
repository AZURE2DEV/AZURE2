"""The claims of `rmfit review` (2026-12-05).  Two parts:

(a) the campaign review's emitter on a synthetic point table: REVIEW.md written by rmfit.review.Review, the per-point and
    per-data-set numbers read back from it at the printed precision, the ledger objective and the re-score as a reopen
    claim (a fresh session must reproduce the verified objective).  Engine-free.
(b) the engine-free review of a finished run, `python3 -m rmfit.review <azr>`, on the 13N project's AZURE2 output
    (pyazr 2: the stored output; pyazr 3: `AZURE2 calculate` on a copy, as test_p3_review.py), then `rmfit claimcheck
    --rederive` through the command line: every number re-derives exactly from AZUREOut_*.out.  Skipped (part only) when
    no output can be had.  Seconds."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
try:
    from rmfit import review as rv
except Exception as err:  # noqa: BLE001
    print(f"SKIP: rmfit.review does not import here ({err})")
    sys.exit(77)
from rmfit import claims as cl  # noqa: E402
from rmfit.ledger import Ledger  # noqa: E402

fails = []
ENV = dict(os.environ, PYTHONPATH=os.pathsep.join([ROOT] + [p for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p]))


def check(cond, msg, info=""):
    print(("  ok    " if cond else "  FAIL  ") + msg + ("" if cond or not info else f"  -- {str(info)[-1500:]}"))
    if not cond:
        fails.append(msg)


def claimcheck(*args):
    return subprocess.run([sys.executable, "-m", "rmfit.cli", "claimcheck", *args], capture_output=True, text=True, env=ENV, timeout=600)


def synthetic_part(d):
    rng = np.random.default_rng(3)
    n = 60
    ex = np.linspace(2.0, 3.0, n)
    name = np.array(["SetA_dsdo"] * 30 + ["SetB_sf"] * 30, dtype=object)
    data = 1.0 + 0.2 * np.sin(8 * ex)
    err = np.full(n, 0.05)
    fit = data + err * rng.normal(0, 1.3, n)
    fit[40:43] += 0.6                                  # three points carry most of SetB's chi2
    tab = rv.PointTable(key=np.array([1] * 30 + [2] * 30), name=name, ecm=ex - 1.9, ex=ex, ang=np.full(n, np.nan), fit=fit,
                        data=data, err=err, norm=np.ones(n))
    camp = os.path.join(d, "camp")
    os.makedirs(camp)
    json.dump({"base_azr": "base.azr"}, open(os.path.join(camp, "campaign.json"), "w"))
    L = Ledger(os.path.join(camp, "ledger.sqlite"))
    sid = L.add_structure("base", os.path.join(camp, "base.azr"), [])
    cid = L.add_candidate(sid, [], [], status="verified")
    L.record(cid, SimpleNamespace(objective=123.456789, chi2=120.0, penalty=3.456789, npts=n, nfev=1, segment_chi2={}), "verified")
    L.close()
    r = rv.Review(tab, [], None, "").run(None)
    path = os.path.join(camp, "REVIEW.md")
    counts = r.write(path)
    cpath, nw = cl.emit_review(os.path.join(camp, cl.FILENAME), path, tab, r.per_point_rows, counts, campaign_dir=camp, cid=cid,
                               saved_objective=123.456789, single_objective=123.456789)
    cs = {c["id"].split("-", 3)[-1]: c for c in cl.read_claims(cpath)}
    check({"points.n", "points.chi2", "points.pct2", "points.median_r", "points.k50", "ds.SetA_dsdo.chi2", "ds.SetB_sf.chi2",
           "findings.HIGH", "objective", "reopen"} <= set(cs), "campaign review: summary, data-set, finding, objective, reopen claims",
          sorted(cs))
    check(abs(cs["points.chi2"]["value"] - float(tab.chi2.sum())) < 1e-9, "the claim carries the exact chi2, not the rounded print")
    r1 = claimcheck(cpath, "--rederive")
    check(r1.returncode == 0, "claimcheck --rederive: every number reads back from REVIEW.md / the ledger", r1.stdout + r1.stderr)
    # a re-score that does not reproduce the ledger: the reopen claim fails
    cpath2 = os.path.join(d, "claims2.jsonl")
    cl.emit_review(cpath2, path, tab, r.per_point_rows, counts, campaign_dir=camp, cid=cid, saved_objective=123.456789,
                   single_objective=125.0)
    r2 = claimcheck(cpath2)
    check(r2.returncode == 1 and "reopen" in r2.stdout and "jump" in r2.stdout, "a re-score that moves -> reopen FAIL", r2.stdout)
    # REVIEW.md rewritten for another fit: the old claims no longer re-derive
    open(path, "w").write(open(path).read().replace(f"{len(tab.key)} points, chi2", f"{len(tab.key) + 1} points, chi2"))
    r3 = claimcheck(cpath, "--rederive")
    check(r3.returncode == 1 and "points.n" in r3.stdout, "a REVIEW.md that changed under the claims fails", r3.stdout)


def output_run(d):
    """(azr, output dir) of a finished 13N run, or None."""
    from rmfit.backend import PYAZR3
    from rmfit import AZURE2_ROOT
    from _fixtures import AZURE2_SRC
    src = os.path.join(AZURE2_SRC, "tests", "13N")
    if not os.path.exists(os.path.join(src, "13N.azr")):
        return None
    if not PYAZR3:
        return (os.path.join(src, "13N.azr"), os.path.join(src, "output")) if os.path.exists(os.path.join(src, "output", "chiSquared.out")) else None
    exe = os.environ.get("AZURE2_BIN") or next((p for p in (os.path.join(AZURE2_ROOT, "build", "src", "AZURE2"),
                                                         os.path.join(AZURE2_ROOT, "bin", "AZURE2")) if os.path.isfile(p)), None)
    if not exe:
        return None
    w = os.path.join(d, "run13N")
    os.makedirs(w)
    shutil.copy(os.path.join(src, "13N.azr"), w)
    shutil.copytree(os.path.join(src, "data"), os.path.join(w, "data"))
    for sub in ("output", "checks"):
        os.makedirs(os.path.join(w, sub))
    r = subprocess.run([exe, "calculate", "13N.azr"], cwd=w, stdin=subprocess.DEVNULL, capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(os.path.join(w, "output", "chiSquared.out")):
        print("  (AZURE2 calculate failed on the 13N copy)\n" + (r.stdout + r.stderr)[-800:])
        return None
    return os.path.join(w, "13N.azr"), os.path.join(w, "output")


def output_part(d):
    got = output_run(d)
    if got is None:
        print("  (engine-free review part skipped: no finished 13N run here)")
        return
    azr, odir = got
    out = os.path.join(d, "review13N")
    r = subprocess.run([sys.executable, "-m", "rmfit.review", azr, "--output", odir, "--out", out, "--figures", "0"],
                       capture_output=True, text=True, env=ENV, timeout=600)
    cpath = os.path.join(out, cl.FILENAME)
    check(r.returncode == 0 and os.path.exists(cpath), "python3 -m rmfit.review writes claims.jsonl beside REVIEW.md", r.stdout + r.stderr)
    if not os.path.exists(cpath):
        return
    cs = cl.read_claims(cpath)
    tab = rv.table_from_output(azr, odir)
    pc = [c for c in cs if c["id"].endswith("points.chi2")]
    check(pc and abs(pc[0]["value"] - float(tab.chi2.sum())) < 1e-9 and pc[0]["derive"]["op"] == "output_points",
          "the plain chi2 claim derives from the AZURE2 output")
    check(sum(1 for c in cs if "-ds." in c["id"]) == len(set(tab.name)), "one claim per data set")
    r1 = claimcheck(cpath, "--rederive")
    check(r1.returncode == 0, "claimcheck --rederive: every review number re-derives from AZUREOut_*.out", r1.stdout + r1.stderr)
    bad = [dict(c, value=c["value"] * 1.01) if c["id"].endswith("points.chi2") else c for c in cs]
    open(cpath, "w").write("".join(json.dumps(c) + "\n" for c in bad))
    r2 = claimcheck(cpath, "--rederive")
    check(r2.returncode == 1 and "points.chi2" in r2.stdout, "a chi2 quoted 1 % off fails", r2.stdout)


def main():
    d = tempfile.mkdtemp(prefix="rmfit_claims_review_")
    try:
        synthetic_part(d)
        output_part(d)
    finally:
        shutil.rmtree(d, ignore_errors=True)
    print("FAILED: " + "; ".join(fails) if fails else "ALL OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
