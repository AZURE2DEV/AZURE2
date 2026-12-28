#!/usr/bin/env python3
"""A partial wave with absorption inside the channel radius (docs/upgrade/potential_background.md section 15) through
pyazr: the collision-matrix element of the block report (``Session.jpi_block``, the binding's own assembly of the
channel rows, not the command line's) against the reference of tests/absorptive_interior (make_reference.py --level:
scipy's integration of the complex potential with a 1/2+ level on top in Brune's parameters), and the ``wave``
dictionaries of ``Session.nuclear_potential``.

The project is tests/absorptive_interior/models/absorb.azr with the level given its observed energy and width (as
check 4a of that directory's check.sh) and the s-wave phase-shift data set of tests/potential_background, which a
session needs.

Run from anywhere:  python3 tests/pyazr/interior_terms_session_test.py
"""
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
SOURCE = os.path.join(ROOT, "tests", "absorptive_interior")
sys.path.insert(0, ROOT)

failures = []

# |U - reference| accepted: the reference's own accuracy (DOP853 at rtol 1e-12, a 1 keV difference for dS/dE) and the
# engine's Numerov grid; found 2.3e-7 at most.
TOLERANCE = 2e-6

DATASET = """<data>
dataset swave
    reaction       4He(h,h)4He
    quantity       phase_shift
    unit           deg
    J              1/2
    l              0
    s              1/2
    file           data/swave.dat
    columns        E_cm[MeV] _ value error
    norm           1 fixed"""


def check(what, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {what}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(what)


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise SystemExit(f"{old!r} occurs {text.count(old)} times in absorb.azr")
    return text.replace(old, new)


def main():
    try:
        import numpy  # noqa: F401
        import pyazr
        from pyazr import _azure2  # noqa: F401
    except Exception as err:  # the skip of the other pyazr tests
        print(f"skip: pyazr engine not importable ({type(err).__name__}: {err})")
        return 77
    work = tempfile.mkdtemp(prefix="interior_terms_session.")
    try:
        for d in ("output", "checks", "data"):
            os.makedirs(os.path.join(work, d))
        shutil.copy(os.path.join(ROOT, "tests", "potential_background", "models", "data", "swave.dat"),
                    os.path.join(work, "data"))
        with open(os.path.join(SOURCE, "models", "absorb.azr")) as f:
            text = f.read()
        text = replace_once(text, "0.5 1        40 1 1 1 1 0 2 1 1             0 0.5",
                            "0.5 1        4.0 1 1 1 1 0 2 1 1        5e+05 0.5")
        text = replace_once(text, "<data>", DATASET)
        with open(os.path.join(work, "level.azr"), "w") as f:
            f.write(text)
        reference = {}
        with open(os.path.join(SOURCE, "data", "reference_level.csv")) as f:
            for line in f:
                p = line.split(",")
                if p[0] == "S" and p[1] == "0":
                    reference[float(p[3])] = complex(float(p[4]), float(p[5]))
        session = pyazr.Session(os.path.join(work, "level.azr"))

        waves = session.nuclear_potential(1).waves
        s, p32, d52 = waves[0]["interior_terms"], waves[2]["interior_terms"], waves[4]["interior_terms"]
        check("the s wave's absorption and its width in the wave's dictionary",
              s is not None and s["absorption"] == 3.0 and s["absorption_width"] == 1.8 and
              s["absorption_onset"] is None, repr(s))
        check("a wave without the keywords has interior_terms None", p32 is None, repr(p32))
        check("the d5/2 wave's onset and rise",
              d52 is not None and d52["absorption_onset"] == 1.5 and d52["absorption_rise"] == 1.0, repr(d52))

        energies = sorted(reference)
        block = session.jpi_block(1, [e + 1.5866 for e in energies])
        element, phases = block["elements"][0], block["phase_shifts"][0]
        worst = 0.0
        for i, e in enumerate(energies):
            u = complex(element["U_re"][i], element["U_im"][i])
            worst = max(worst, abs(u - reference[e]))
        check(f"U of the absorptive s wave with a level = the reference at {len(energies)} energies ({worst:.1e})",
              len(energies) == 4 and worst < TOLERANCE, f"largest |U - reference| {worst:.3e}")
        eta = [float(x) for x in phases["eta"]]
        check("the elasticity |U| is below 1 at every energy (" + ", ".join(f"{x:.4f}" for x in eta) + ")",
              all(0.5 < x < 0.999 for x in eta))
    finally:
        shutil.rmtree(work, ignore_errors=True)
    print("interior_terms_session: " + ("PASS" if not failures else f"{len(failures)} FAILED"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
