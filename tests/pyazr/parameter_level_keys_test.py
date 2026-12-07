#!/usr/bin/env python3
"""A parameter file's level list (#levels) in pyazr: the level keys of the records, written and applied.

Level parameters are named by the level's number over the run's active levels (energy_<n>, width_<n>_<c>), so a file
written while a level was active hands every later level its neighbour's values once that level is switched off.  The
program's files list which level each number is ("#levels <count> <IDs>:<J><parity>:<nucleus> ...",
include/ParameterFileLevels.h) and the program renumbers a file with the list; pyazr reads, writes and applies the
same line through the engine's functions.  Checked on a copy of tests/13N ("full", 12 levels) and the same with level
ID 3 (the 1/2+ 2.3682 MeV level) switched off ("off", 11 levels):

  1. the records: every level parameter has level_ids and level_key; a level's widths carry its energy's key; the
     key holds the level's IDs; Parameters.level_keys is the #levels line of the program's param.par, key by key;
  2. Parameters.write puts the program's #levels line in the file;
  3. full's file (tagged) applied to off by Session(parameter_file=): every level parameter of off gets the file's
     value of the same level and channel (not of the same number); a warning names the renumbering and the level
     not applied; the same file read by number would have put other values on some rows (the check can fail);
  4. Parameters.read of off on the same file gives the renumbered values on the free rows;
  5. the file without its #levels line, read by off: a warning that it names a level number beyond the run's;
  6. off's file applied to full: renumbered, full's level 3 keeps the project's values.

Needs the compiled engine and the program (AZURE2_BIN); without them exits 77 (ctest: Skipped).

Run from anywhere:  AZURE2_BIN=<build>/src/AZURE2 python3 tests/pyazr/parameter_level_keys_test.py

This test reads the binding's values itself (`_azure2.Session`), so it uses the private handle `Session._engine`.
"""
import os
import shutil
import subprocess
import sys
import tempfile
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
os.environ.setdefault("OMP_NUM_THREADS", "2")

failures = []


def check(name, ok, detail=""):
    print(("  ok    " if ok else "  FAIL  ") + name + ("" if ok else f"  ({str(detail)[:600]})"))
    if not ok:
        failures.append(name)


try:
    import numpy as np
    from pyazr import Session
    from pyazr.parameters import read_level_keys, read_parameter_file
except Exception as err:  # pragma: no cover
    print(f"skip: the engine module is not available ({type(err).__name__}: {err})")
    sys.exit(77)
AZURE2_BIN = os.environ.get("AZURE2_BIN", "")
if not (AZURE2_BIN and os.access(AZURE2_BIN, os.X_OK)):
    print("skip: AZURE2_BIN is not set to the program")
    sys.exit(77)

SRC = os.path.join(ROOT, "tests", "13N")


def project(work, name, level_off=None):
    """A private copy of tests/13N in work/name, with the level of this ID switched off (column 10 = 0)."""
    d = os.path.join(work, name)
    os.makedirs(os.path.join(d, "output"))
    os.makedirs(os.path.join(d, "checks"))
    shutil.copytree(os.path.join(SRC, "data"), os.path.join(d, "data"))
    lines, inside = [], False
    with open(os.path.join(SRC, "13N.azr"), encoding="utf-8") as fh:
        for line in fh:
            if "<levels>" in line:
                inside = True
            elif "</levels>" in line:
                inside = False
            t = line.split()
            if inside and level_off is not None and len(t) > 20 and t[8] == str(level_off):
                t[9] = "0"
                line = " ".join(t) + "\n"
            lines.append(line)
    with open(os.path.join(d, "13N.azr"), "w", encoding="utf-8") as fh:
        fh.writelines(lines)
    return os.path.join(d, "13N.azr")


def levels_line(path):
    with open(path, encoding="utf-8") as fh:
        return next((line.split() for line in fh if line.split()[:1] == ["#levels"]), None)


def values_of(s):
    """{name: value} of a session's every parameter (the engine's params_all_rwa)."""
    return dict(zip(s.parameters.names, np.asarray(s._engine.params_all_rwa(), float)))


def by_level(s, values):
    """{(level_key, kind, channel): value} of a session's level parameters."""
    return {(p.level_key, p.kind, p.channel): values[p.name] for p in s.parameters if p.level_key is not None}


def warned(fn):
    with warnings.catch_warnings(record=True) as got:
        warnings.simplefilter("always")
        out = fn()
    return out, [str(w.message) for w in got]


work = tempfile.mkdtemp(prefix="levelkeys.")
try:
    full_azr, off_azr = project(work, "full"), project(work, "off", level_off=3)
    run = subprocess.run([AZURE2_BIN, "calculate", "--no-gui", "13N.azr"], cwd=os.path.dirname(full_azr),
                         capture_output=True, text=True)
    full_par = os.path.join(os.path.dirname(full_azr), "output", "param.par")
    program_line = levels_line(full_par) if os.path.exists(full_par) else None
    check("the program's param.par of full has a #levels line of 12 levels",
          program_line is not None and program_line[1] == "12", (run.returncode, run.stdout[-400:], program_line))

    full, off = Session(full_azr), Session(off_azr)
    P = full.parameters

    # ---- 1. the records -------------------------------------------------------------------------------------------
    level_rows = [p for p in P if p.level_number]
    check("every level parameter has level_ids and level_key",
          level_rows and all(p.level_key and p.level_ids for p in level_rows),
          [(p.name, p.level_ids, p.level_key) for p in level_rows if not (p.level_key and p.level_ids)][:5])
    energy_key = {p.level_number: p.level_key for p in P if p.kind == "energy"}
    check("a level's widths carry its energy's key",
          all(p.level_key == energy_key.get(p.level_number) for p in level_rows),
          [(p.name, p.level_key, energy_key.get(p.level_number)) for p in level_rows
           if p.level_key != energy_key.get(p.level_number)][:5])
    check("the key holds the level's IDs",
          all(p.level_key.split(":")[0] == "+".join(str(i) for i in p.level_ids) for p in level_rows),
          [(p.name, p.level_ids, p.level_key) for p in level_rows][:3])
    check("Parameters.level_keys is the program's #levels line",
          program_line is not None and P.level_keys == program_line[2:], (P.level_keys, program_line))
    check("off has 11 level keys, without 3:0.5+:1", len(off.parameters.level_keys) == 11
          and "3:0.5+:1" not in off.parameters.level_keys and "3:0.5+:1" in P.level_keys, off.parameters.level_keys)

    # ---- 2. Parameters.write --------------------------------------------------------------------------------------
    full_file = os.path.join(work, "full.sav")
    P.write(full_file, P.x0)
    check("Parameters.write puts the program's #levels line in the file", levels_line(full_file) == program_line,
          (levels_line(full_file), program_line))
    check("read_level_keys gives the file's keys", read_level_keys(full_file) == P.level_keys)

    # ---- 3. full's file applied to off ----------------------------------------------------------------------------
    file_values = by_level(full, values_of(full))
    applied, said = warned(lambda: Session(off_azr, parameter_file=full_file))
    got = by_level(applied, values_of(applied))
    wrong = [(k, v, file_values.get(k)) for k, v in got.items() if file_values.get(k) != v]
    check("Session(parameter_file=) of full's file on off: every level parameter has the file's value of its level",
          not wrong, wrong[:5])
    check("a warning names the renumbering and the level not applied",
          any("energy_4 -> energy_3 (4:0.5+:1)" in m and "energy_3 (3:0.5+:1)" in m for m in said), said)
    _, by_number = read_parameter_file(full_file)
    differs = [p.name for p in applied.parameters if p.level_key is not None and p.name in by_number
               and by_number[p.name] != got[(p.level_key, p.kind, p.channel)]]
    check("read by number, the same file would have put other values on some of off's rows", len(differs) > 0)

    # ---- 4. Parameters.read ---------------------------------------------------------------------------------------
    O = off.parameters
    x, _ = warned(lambda: O.read(full_file))
    wrong = [(p.name, x[p.free_index], file_values[(p.level_key, p.kind, p.channel)]) for p in O.free
             if p.level_key is not None and x[p.free_index] != file_values[(p.level_key, p.kind, p.channel)]]
    check("Parameters.read of off: the free level rows take the file's value of their level", not wrong, wrong[:5])

    # ---- 5. no #levels line, a level number beyond the run's ------------------------------------------------------
    untagged = os.path.join(work, "untagged.sav")
    with open(full_file, encoding="utf-8") as src, open(untagged, "w", encoding="utf-8") as dst:
        dst.writelines(line for line in src if line.split()[:1] != ["#levels"])
    _, said = warned(lambda: read_parameter_file(untagged, level_keys=O.level_keys))
    check("no #levels line, energy_12 beyond off's 11 levels: warned",
          any("beyond this run's 11 levels (first: energy_12)" in m for m in said), said)

    # ---- 6. off's file applied to full ----------------------------------------------------------------------------
    off_file = os.path.join(work, "off.sav")
    O.write(off_file, O.x0 * 1.01)
    off_values = {}
    _, raw = read_parameter_file(off_file)
    for p in O:
        if p.level_key is not None:
            off_values[(p.level_key, p.kind, p.channel)] = raw[p.name]
    back, said = warned(lambda: Session(full_azr, parameter_file=off_file))
    got = by_level(back, values_of(back))
    own = by_level(full, values_of(full))
    wrong = [(k, v) for k, v in got.items()
             if v != (off_values[k] if k in off_values else own[k])]
    check("off's file applied to full: renumbered, level 3 keeps the project's values", not wrong, wrong[:5])
    check("a warning names the renumbering, none a level not applied",
          any("energy_3 -> energy_4 (4:0.5+:1)" in m for m in said) and not any("not applied" in m for m in said),
          said)
finally:
    shutil.rmtree(work, ignore_errors=True)

print()
if failures:
    print(f"parameter_level_keys: {len(failures)} check(s) failed")
    sys.exit(1)
print("parameter_level_keys: all checks passed")
