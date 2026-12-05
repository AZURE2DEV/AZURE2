#!/usr/bin/env python3
"""Project.add_channel: a channel added to every level of a J^pi (experiment::AddChannel).

The levels of a J^pi share one channel set, and add_level refuses a channel outside it; before add_channel the only way
to give a J^pi a new pair's channel was to remove its levels and add them again (7Li+a, 2026-12-05).

On tests/13N (format 3), with a new pair p + 12C(2+, 4.4389 MeV):
  (a) add_channel(3/2-, pair, l=1, s=3/2) gives each 3/2- level, active or not, one row after its last, with the width
      and fixed flag given and the level's own columns; the pair row of the new pair is gone, the pair still listed;
      no other line changes (the edit is insertions and the pair row's removal);
  (b) the engine reads it: a zero-width fixed channel leaves the chi-squared as it was; a free one adds one free
      width per active 3/2- level;
  (c) refusals leave the project unchanged: an unknown pair, a J^pi with no level, a channel the spins and parities do
      not allow (particle l of the wrong parity, a photon multipolarity the triangle rule excludes), a channel the
      levels have, a width that is not finite.

Run from anywhere:  python3 tests/pyazr/add_channel_test.py
"""
import difflib
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


try:
    import pyazr  # noqa: E402
    from pyazr import Project, FormatError  # noqa: E402
except Exception as err:
    print(f"skip: pyazr engine not importable ({type(err).__name__}: {err})")
    sys.exit(77)

SRC = os.path.join(ROOT, "tests", "13N", "13N.azr")
C12_2PLUS = dict(light=dict(J=0.5, parity=1, Z=1, mass=1.00728), heavy=dict(J=2, parity=1, Z=6, mass=12.0),
                 heavy_excitation=4.4389, separation_energy=1.94351, radius=3.6)


def with_pair():
    p = Project.open(SRC)
    return p, p.add_pair(**C12_2PLUS)


print("(a) the rows")
p, k = with_pair()
before = p.to_bytes()
jpi = [lv.label for lv in p.levels() if lv.jpi == "3/2-"]
p.set_level("3/2- 20", active=False)
inactive = p.to_bytes()
p.add_channel(1.5, -1, k, 1, 1.5, width=2.5, fixed=False)
for label in jpi:
    lv = p.level(label)
    c = lv.channels[-1]
    check(f"(a) {label}: the new channel last, with its width and fixed flag",
          (c.pair, c.l, c.s, c.width, c.fixed) == (k, 1, 1.5, 2.5, False) and len(lv.channels) == 4, lv.channels)
    check(f"(a) {label}: its row right after the level's other rows",
          [x.line for x in lv.channels] == list(range(lv.channels[0].line, lv.channels[0].line + 4)),
          [x.line for x in lv.channels])
check("(a) the inactive level got the row too, and stays inactive", not p.level("3/2- 20").active)
others = [lv for lv in p.levels() if lv.jpi != "3/2-"]
check("(a) no other level changed", all(len(lv.channels) == len(Project.open(SRC).level(lv.label).channels) for lv in others))
check("(a) the pair is still listed, its pair row gone", [q.key for q in p.pairs()] == [1, 2, k]
      and len(p.text.split("\n")) == len(inactive.decode().split("\n")) + len(jpi) - 2,
      (len(p.text.split("\n")), len(inactive.decode().split("\n"))))
ops = difflib.SequenceMatcher(None, inactive.decode().split("\n"), p.text.split("\n"), autojunk=False).get_opcodes()
kinds = sorted(op[0] for op in ops if op[0] != "equal")
check("(a) the edit is two insertions and the pair row's removal (with its blank line)",
      kinds == ["delete", "insert", "insert"], [op for op in ops if op[0] != "equal"])
new_rows = [line for op in ops if op[0] == "insert" for line in p.text.split("\n")[op[3]:op[4]]]
check("(a) each new row writes its level's E_x and level ID", all(
    r.split()[2] == p.text.split("\n")[p.level(label).channels[0].line - 1].split()[2] for r, label in zip(new_rows, jpi)),
      new_rows)

print("(b) the engine reads it")
work = tempfile.mkdtemp(prefix="pyazr_add_channel_")
try:
    shutil.copytree(os.path.join(ROOT, "tests", "13N"), os.path.join(work, "13N"),
                    ignore=shutil.ignore_patterns("output", "checks"))
    for d in ("output", "checks"):
        os.makedirs(os.path.join(work, "13N", d))

    def run(project, name):
        path = os.path.join(work, "13N", name)
        project.save(path)
        with pyazr.Session(path, cwd=os.path.dirname(path)) as s:
            return s.evaluate(s.parameters.x0).chi2, sum(1 for prm in s.parameters if not prm.fixed)

    chi0, free0 = run(Project.open(SRC), "base.azr")
    q, kq = with_pair()
    q.add_channel(1.5, -1, kq, 1, 1.5)
    chi1, free1 = run(q, "zero.azr")
    check("(b) a zero-width fixed channel: the chi-squared as it was, no new free parameter",
          abs(chi1 - chi0) <= 1e-10 * abs(chi0) and free1 == free0, (chi0, chi1, free0, free1))
    q, kq = with_pair()
    q.add_channel(1.5, -1, kq, 1, 1.5, width=1.0, fixed=False)
    chi2, free2 = run(q, "free.azr")
    check("(b) a free channel: one free width per 3/2- level", free2 == free0 + len(jpi), (free0, free2))
    check("(b) a 1 eV width moves the chi-squared (the engine uses the row)", chi2 != chi0 and chi2 == chi2, (chi0, chi2))
finally:
    shutil.rmtree(work, ignore_errors=True)

print("(c) refusals")


def refused(what, call, *texts):
    q, kq = with_pair()
    before = q.to_bytes()
    try:
        call(q, kq)
        check(f"(c) {what} refused", False, "no error")
    except FormatError as e:
        check(f"(c) {what} refused, the project unchanged", q.to_bytes() == before and all(t in str(e) for t in texts),
              str(e)[:240])


refused("an unknown pair", lambda q, kq: q.add_channel(1.5, -1, 9, 1, 0.5), "no pair has the key 9")
refused("a J^pi with no level", lambda q, kq: q.add_channel(4.5, 1, kq, 4, 1.5), "no 9/2+ level", "add_level")
refused("l of the wrong parity", lambda q, kq: q.add_channel(1.5, -1, kq, 2, 1.5), "is not a channel of a 3/2- level")
refused("a photon multipolarity the triangle rule excludes", lambda q, kq: q.add_channel(1.5, -1, 2, 3, 0.5),
        "is not a channel of a 3/2- level")
refused("a channel the levels have", lambda q, kq: q.add_channel(1.5, -1, 1, 1, 0.5), "already", "set_channel")
refused("a width that is not finite", lambda q, kq: q.add_channel(1.5, -1, kq, 1, 1.5, width=float("inf")), "finite")

print()
if failures:
    print(f"FAIL: {len(failures)} check(s)")
    sys.exit(1)
print("all checks passed")
