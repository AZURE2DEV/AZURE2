#!/usr/bin/env python3
"""save_fit and write_values of a project with the option ``transform`` off.

With ``transform=0`` in ``<config>`` (``--no-transform``) the ``<levels>`` rows hold the formal level energies and
reduced-width amplitudes themselves; nothing is converted when the project is read.  save_fit wrote the physical
values (:meth:`pyazr.Session.transform`) into the rows whatever the option was, so the snapshot's widths were read
back as amplitudes: its own check refused it ("the snapshot does not read back as the fit it was made from"), and
with ``verify=False`` a file of another model was kept (found 2026-12-21 on a project written by pyazr.endf, which
are all of this kind).

Model: tests/no_shift/models/f_shift0.azr (four levels of n + 238U, Reich-Moore, formal, transform=0, no data), with
its level energies and widths made free.

  1. the case is there: a width's physical value is not its amplitude;
  2. save_fit at the project's own values passes its check, and the rows are the ones the project had;
  3. save_fit at a changed fit vector passes its check, the snapshot reopens with that vector, the same physical
     values and the same cross sections, and its rows state the amplitudes (not the physical widths);
  4. write_values puts the same numbers into a Project in memory.

Run from anywhere:  python3 tests/pyazr/save_fit_no_transform_test.py
"""
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
SOURCE = os.path.join(ROOT, "tests", "no_shift", "models", "f_shift0.azr")

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


try:
    sys.path.insert(0, ROOT)
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    import numpy as np
    from pyazr import Project, Session
    from pyazr.snapshot import write_values
except Exception as err:                                   # engine not built
    print(f"skip: engine not available ({type(err).__name__}: {err})")
    sys.exit(77)


def rows(project):
    """(level energy, width) of every channel row, in file order."""
    return np.array([(level.energy, c.width) for level in project.levels() for c in level.channels], float)


def curves(session, x):
    return np.concatenate([np.asarray(d.model, float) for d in session.evaluate(x).data])


work = tempfile.mkdtemp(prefix="save_fit_no_transform_")
try:
    azr = os.path.join(work, "f.azr")
    project = Project.open(SOURCE)                         # the model's levels are all fixed: free them
    for level in project.levels():
        project.set_level(level.label, fixed=False)
        for c in level.channels:
            project.set_channel(level.label, c.pair, c.l, c.s, fixed=False)
    project.save(azr)
    for sub in ("output", "checks"):
        os.makedirs(os.path.join(work, sub), exist_ok=True)

    with Session(azr, cwd=work, extrapolations=True) as s:
        check("the session has the option transform off", s.options.get("transform") is False,
              f"options['transform'] = {s.options.get('transform')!r}")
        x0 = np.asarray(s.parameters.x0, float)
        check("the fit vector has energies and widths",
              {p.kind for p in s.parameters.free} == {"energy", "width"} and x0.size >= 8, f"{x0.size} free")
        full0 = np.asarray(s._all_rwa(x0), float)
        phys0 = np.asarray(s.transform(x0), float)
        widths = [p.index for p in s.parameters if p.kind == "width"]
        check("1. a width's physical value is not its amplitude",
              max(abs(phys0[i] / full0[i] - 1.0) for i in widths if full0[i] != 0.0) > 0.01)

        same, _ = s.save_fit(os.path.join(work, "same.azr"), param_sav=False)
        before, after = rows(Project.open(azr)), rows(Project.open(same))
        check("2. save_fit at the project's values passes its check and keeps the rows",
              before.shape == after.shape and np.allclose(after, before, rtol=1e-9, atol=0.0),
              f"largest relative change {np.max(np.abs(after / before - 1.0)) if before.shape == after.shape else 'shape'}")

        x1 = x0 * np.where(np.arange(x0.size) % 2 == 0, 1.07, 0.94)
        for p in s.parameters.free:
            if p.kind == "energy":
                x1[p.free_index] = x0[p.free_index] + 2.0e-7
        full1 = np.asarray(s._all_rwa(x1), float)
        phys1 = np.asarray(s.transform(x1), float)
        y1 = curves(s, x1)
        moved, sav = s.save_fit(os.path.join(work, "moved.azr"), x1)
        check("3. save_fit at a changed vector passes its check and writes the .sav",
              os.path.isfile(moved) and sav is not None and os.path.isfile(sav))
        in_memory = rows(write_values(s, Project.open(azr), x1))
        names = [p.name for p in s.parameters]

    with Session(moved, cwd=work, extrapolations=True) as t:
        x_back = np.asarray(t.parameters.x0, float)
        check("3. the snapshot has the same parameters", [p.name for p in t.parameters] == names)
        check("3. the snapshot reopens with the fit vector", np.allclose(x_back, x1, rtol=1e-9, atol=0.0),
              f"largest relative difference {np.max(np.abs(x_back / x1 - 1.0))}")
        check("3. ... the same physical values",
              np.allclose(np.asarray(t.transform(x_back), float), phys1, rtol=1e-8, atol=0.0))
        check("3. ... and the same cross sections", np.allclose(curves(t, x_back), y1, rtol=1e-8, atol=0.0))
    written = rows(Project.open(moved))
    stated = sorted(abs(v) for v in written[:, 1])
    check("3. the rows state the amplitudes, not the physical widths",
          np.allclose(stated, sorted(abs(full1[i]) for i in widths), rtol=1e-9, atol=0.0)
          and not np.allclose(stated, sorted(abs(phys1[i]) for i in widths), rtol=1e-3, atol=0.0))
    check("4. write_values puts the same rows into a Project in memory",
          in_memory.shape == written.shape and np.allclose(in_memory, written, rtol=1e-12, atol=0.0))
finally:
    shutil.rmtree(work, ignore_errors=True)

print("save_fit_no_transform_test: " + ("FAILED: " + ", ".join(failures) if failures else "all checks passed"))
sys.exit(1 if failures else 0)
