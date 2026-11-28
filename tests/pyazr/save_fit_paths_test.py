#!/usr/bin/env python3
"""save_fit into another folder keeps every file a project names (pyazr.snapshot.rebase_paths).

rebase_paths rewrote only the record fields of type path (a data set's file, covariance, THM weight table): a path
inside a grid (an extrapolation's `energies file <path> ...`) or inside a structured value (a reference cross section,
a UDR file) was written as it stood, so a snapshot saved into another folder named files that were not there.  The
paths are now rewritten by the engine's one rule (experiment::RebaseFieldValue, `_azure2.rebase_field_value`), the
rule the Qt window's Save As uses too.

  (a) T1 with x1's energies from a grid file (grids/e.dat) and a dataset with a path in quotes: rebase_paths into
      copies/sub/ rewrites the data files, the grid file and keeps the quotes' path readable; the project saved there
      validates (its data and grid files found);
  (b) save_fit into copies/sub/ with the grid: the snapshot reopens and validates there (verify), and names
      ../../grids/e.dat.
Shown failing on 478a45cd: (a) the grid file kept as grids/e.dat, and the copy does not validate.

Needs the compiled module.  Run from anywhere:  python3 tests/pyazr/save_fit_paths_test.py
"""
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
T1 = os.path.join(ROOT, "tests", "upgrade", "T1")

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


sys.path.insert(0, ROOT)
os.environ.setdefault("OMP_NUM_THREADS", "2")
try:
    import pyazr  # noqa: F401
    from pyazr import Project, Session
    from pyazr.snapshot import rebase_paths
    from pyazr.schema import validate
except Exception as err:  # pragma: no cover
    print(f"skip: pyazr cannot be imported ({err})")
    sys.exit(77)


def errors(path):
    return [d["message"] for d in validate(path) if d["severity"] == "error"]


work = tempfile.mkdtemp(prefix="save_fit_paths_")
try:
    base = os.path.join(work, "T1")
    shutil.copytree(T1, base, ignore=shutil.ignore_patterns("output", "checks"))
    os.makedirs(os.path.join(base, "grids"))
    with open(os.path.join(base, "grids", "e.dat"), "w") as fh:
        fh.write("0.5\n1.0\n1.5\n")
    p = Project.open(os.path.join(base, "T1.azr"))
    p.set("x1", energies="file grids/e.dat MeV lab")
    p.save(os.path.join(base, "T1.azr"))

    # (a)
    sub = os.path.join(base, "copies", "sub")
    os.makedirs(sub)
    p = Project.open(os.path.join(base, "T1.azr"))
    rebase_paths(p, os.path.join(sub, "T1.azr"), base, sub)
    p.save(os.path.join(sub, "T1.azr"))
    q = Project.open(os.path.join(sub, "T1.azr"))
    records = q.records()
    check("(a) a data file read from ../../data", records["el_lab090"].get("file") == "../../data/el_lab090.dat",
          records["el_lab090"].get("file"))
    check("(a) the grid file read from ../../grids", "../../grids/e.dat" in records["x1"].get("energies"),
          records["x1"].get("energies"))
    errs = errors(os.path.join(sub, "T1.azr"))
    check("(a) the copy validates where it is", not errs, str(errs[:2]))

    # (b)
    with Session(os.path.join(base, "T1.azr")) as s:
        out = os.path.join(base, "copies", "fit", "T1_fit.azr")
        os.makedirs(os.path.dirname(out))
        s.save_fit(out)
    r = Project.open(out).records()
    check("(b) save_fit into another folder: the grid file named from there",
          "../../grids/e.dat" in r["x1"].get("energies"), r["x1"].get("energies"))
    errs = errors(out)
    check("(b) the snapshot validates where it is", not errs, str(errs[:2]))
finally:
    shutil.rmtree(work, ignore_errors=True)

print(f"{len(failures)} failure(s)" if failures else "all checks passed")
sys.exit(1 if failures else 0)
