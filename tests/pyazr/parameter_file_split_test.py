#!/usr/bin/env python3
"""A session made with parameter_file= says when its free / fixed split differs from the program's.

The program's external parameter file frees a parameter fixed at 0 that the file gives a value (not one whose
<levels> fix flag is set) and fixes a free one the file sets to 0 (AZUREParams::ReadUserParameters).  A session keeps
the project's split (pyazr/parameter_file.py), so a fit made from it fitted another set of parameters than the
program's fit of the same project and file, silently (12C+alpha, 2026-12-12: 212 free in the program, 209 in the
session).  Pinned on tests/13N, whose level 2 has a free photon width given as 0 (width_2_2):

  * a file that repeats the project's values: no warning, and the record's fixed_by_project is False for it;
  * width_2_2 = 0.1 in the file: the split warning names it as freed by the program, and the session still holds
    it fixed (the split is the project's) with the file's value in the engine;
  * a free non-zero width set to 0 by the file: the warning names it as fixed by the program;
  * with width_2_2's fix flag set in the project: fixed_by_project is True and the file's 0.1 does not warn;
  * the count matches the program's: a fit with --max-calls=1 on the same file reports one more free parameter than
    the session (when a built AZURE2 binary is given in AZURE2_BIN).

Needs the compiled engine; skips cleanly without it.
Run from anywhere:  python3 tests/pyazr/parameter_file_split_test.py
"""
import os
import shutil
import subprocess
import sys
import tempfile
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


try:
    sys.path.insert(0, ROOT)
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    import numpy as np
    from pyazr import Session, Project
    from pyazr.parameters import read_parameter_file
except Exception as err:                                   # engine not built
    print(f"skip: engine not available ({type(err).__name__}: {err})")
    sys.exit(77)


def edit_file(src, dst, changes):
    """Copy the parameter file src to dst with the values of the names in changes replaced."""
    with open(src) as fh, open(dst, "w") as out:
        for line in fh:
            parts = line.split()
            if parts and parts[0] in changes:
                line = f"{parts[0]:>28s} {changes[parts[0]]: .16e} {0.0: .7e}\n"
            out.write(line)


def open_session(azr, work, sav):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        s = Session(azr, cwd=work, parameter_file=sav)
    said = [str(w.message) for w in caught if "free / fixed split" in str(w.message)]
    return s, said


with tempfile.TemporaryDirectory() as tmp:
    work = os.path.join(tmp, "13N")
    shutil.copytree(os.path.join(ROOT, "tests", "13N"), work)
    for junk in ("output", "checks"):
        shutil.rmtree(os.path.join(work, junk), ignore_errors=True)
        os.makedirs(os.path.join(work, junk))
    azr = os.path.join(work, "13N.azr")
    p0 = os.path.join(work, "p0.sav")
    with Session(azr, cwd=work) as s:
        P = s.parameters
        rec = {p.name: p for p in P}
        s.parameters.write(p0, P.x0)
        n_free = len(P.x0)
    zero = rec.get("width_2_2")
    check("13N has width_2_2, fixed at 0 without its fix flag",
          zero is not None and zero.fixed and zero.start == 0.0 and zero.fixed_by_project is False,
          repr(zero and (zero.fixed, zero.start, zero.fixed_by_project)))
    other = next((p.name for p in P if p.kind == "width" and not p.fixed and p.start != 0.0), None)
    check("13N has a free non-zero width", other is not None)
    if failures:
        sys.exit(1)

    print("1. the project's own values: no warning")
    s, said = open_session(azr, work, p0)
    s.close()
    check("no split warning", not said, " | ".join(said))

    print("2. width_2_2 = 0.1 in the file")
    p1 = os.path.join(work, "p1.sav")
    edit_file(p0, p1, {"width_2_2": 0.1})
    s, said = open_session(azr, work, p1)
    with s:
        k = s.parameters.names.index("width_2_2")
        held = float(np.asarray(s._engine.params_all_rwa(), float)[k])
        check("warns, naming it as freed by the program",
              len(said) == 1 and "width_2_2" in said[0] and "frees them" in said[0], " | ".join(said))
        check("the session keeps it fixed (the project's split)", len(s.parameters.x0) == n_free,
              f"{len(s.parameters.x0)} vs {n_free}")
        check("the engine holds the file's value", held == read_parameter_file(p1)[1]["width_2_2"], repr(held))

    print("3. a free non-zero width set to 0 in the file")
    p2 = os.path.join(work, "p2.sav")
    edit_file(p0, p2, {other: 0.0})
    s, said = open_session(azr, work, p2)
    s.close()
    check("warns, naming it as fixed by the program",
          len(said) == 1 and other in said[0] and "fixes them" in said[0], " | ".join(said))

    print("4. width_2_2's fix flag set in the project: the program never frees it")
    model = Project.open(azr)
    level = next(lv for lv in model.levels() if lv.label == zero.level_label)
    c = next(c for c in level.channels if c.pair == zero.pair_key and c.l == zero.L and c.s == zero.S)
    check("the project row is the free zero one", c.width == 0.0 and not c.fixed, repr(c))
    model.set_channel(level, c.pair, c.l, c.s, fixed=True)
    flagged = model.save(os.path.join(work, "flagged.azr"))
    s, said = open_session(flagged, work, p1)
    with s:
        r = {p.name: p for p in s.parameters}["width_2_2"]
        check("fixed_by_project is True", r.fixed_by_project is True, repr(r.fixed_by_project))
        check("no split warning", not said, " | ".join(said))

    binary = os.environ.get("AZURE2_BIN")
    if binary and os.access(binary, os.X_OK):
        print("5. the program's own count on the same file")
        # The program writes a fixed parameter's error as 0 in output/param.sav, a free one's as its step or error.
        run = subprocess.run([binary, "fit", "--parameter-file=p1.sav", "--max-calls=1", "13N.azr"], cwd=work,
                             capture_output=True, text=True, timeout=1200)
        check("the program's fit runs", run.returncode == 0, (run.stdout + run.stderr)[-500:])
        free_in_program = set()
        with open(os.path.join(work, "output", "param.sav")) as fh:
            for line in fh:
                parts = line.split()
                if len(parts) == 3 and not parts[0].startswith("#") and float(parts[2]) != 0.0:
                    free_in_program.add(parts[0])
        check("the program frees width_2_2", "width_2_2" in free_in_program, sorted(free_in_program))
        check("the program fits one more than the session", len(free_in_program) == n_free + 1,
              f"{len(free_in_program)} vs {n_free}")
    else:
        print("5. skipped: no AZURE2_BIN")

print("\nFAILED: " + ", ".join(failures) if failures else "\nall passed")
sys.exit(1 if failures else 0)
