#!/usr/bin/env python3
"""A level whose observed widths no reduced width gives, as pyazr reports it (W_WIDTHS_OUT_OF_REACH, 2026-11-28).

The engine keeps sqrt(|gamma^2|) for such a level (tests/widths_out_of_reach/check.sh); pyazr returns the levels:
``Session.widths_out_of_reach()`` (the run's end summary as data) and ``Project.validate()`` (without a session).
Model: tests/ec_e1m1_phase/models/p_1.azr with its p + 16O ANC raised from 20 to 84 fm^-1/2 (out of reach), and the
project as it is (in reach).
  1. the session names the 1/2- level at E_x = 0.4996 MeV, its p + 16O channel, a negative denominator, the code and
     the summary's line; the project as it is: none;
  2. Project.validate() has one W_WIDTHS_OUT_OF_REACH warning, found "1/2- 0.4996", on the level's first <levels>
     line; the project as it is: none.
Before 2026-11-28 neither existed (the warning was printed at the set-up only).

Run from anywhere:  python3 tests/pyazr/widths_out_of_reach_test.py
"""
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
    import numpy  # noqa: F401
    import pyazr
except Exception as err:
    print(f"skip: pyazr not importable ({type(err).__name__}: {err})")
    sys.exit(77)

SRC = os.path.join(ROOT, "tests", "ec_e1m1_phase", "models")
work = tempfile.mkdtemp(prefix="widths_out_of_reach_")
try:
    for d in ("output", "checks"):
        os.makedirs(os.path.join(work, d))
    shutil.copytree(os.path.join(SRC, "data"), os.path.join(work, "data"))
    text = open(os.path.join(SRC, "p_1.azr")).read()
    row = "0.5 -1 0.4996 1 1 1 1 2 1 1 1 20.0 "
    assert text.count(row) == 1
    plain = os.path.join(work, "anc20.azr")
    raised = os.path.join(work, "anc84.azr")
    open(plain, "w").write(text)
    open(raised, "w").write(text.replace(row, row.replace(" 20.0 ", " 84.0 ")))
    line = 1 + text.splitlines().index(next(l for l in text.splitlines() if l.startswith(row)))

    print("1. Session.widths_out_of_reach")
    with pyazr.Session(raised) as s:
        w = s.widths_out_of_reach()
    check("one level", len(w) == 1, w)
    if w:
        r = w[0]
        check("the 1/2- level at 0.4996 MeV, code W_WIDTHS_OUT_OF_REACH",
              r["code"] == "W_WIDTHS_OUT_OF_REACH" and r["J"] == 0.5 and r["parity"] == -1 and r["energy_MeV"] == 0.4996, r)
        check("its p + 16O channel and a negative denominator (Brune)",
              "p+16O" in r["channel"] and r["value"] < 0 and r["park"] is False, r)
        check("the summary's line", r["message"].startswith("the 1/2- level at E_x = 0.4996 MeV: no reduced width")
              and "|gamma^2|" in r["message"], r["message"])
    with pyazr.Session(plain) as s:
        check("ANC 20: none", s.widths_out_of_reach() == [], s.widths_out_of_reach())

    print("2. Project.validate")
    d = [x for x in pyazr.Project.open(raised).validate() if x["code"] == "W_WIDTHS_OUT_OF_REACH"]
    check("one warning, found '1/2- 0.4996', on the level's line",
          len(d) == 1 and d[0]["severity"] == "warning" and d[0].get("found", "").startswith("1/2- 0.4996")
          and d[0].get("line") == line, (d, line))
    d = [x for x in pyazr.Project.open(plain).validate() if x["code"] == "W_WIDTHS_OUT_OF_REACH"]
    check("ANC 20: none", d == [], d)
finally:
    shutil.rmtree(work, ignore_errors=True)

print("FAIL" if failures else "PASS", f"({len(failures)} failure(s))")
sys.exit(1 if failures else 0)
