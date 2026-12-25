#!/usr/bin/env python3
"""The review of a run's AZUREOut files weights energy_error data sets as the engine does (2026-12-20).  AZUREOut_*.out
holds the MEASURED errors, while the engine weights a set with an energy_error by sqrt(dy^2 + V_x); before, the excess
map and the per-set quality of such a set were read with the measured errors (on 13N with a 3 keV energy_error, meyer_84's
effective errors are ~11x the file's, so its chi2 was ~100x too large).
On a copy of 13N with energy_error "constant 3 keV" on meyer_84 and artemov, outputs written by a session:
  (a) x_error_ratios names exactly those two segments, and none on the plain fixture
  (b) with apply_x_errors the table's chi2 of each of them is the engine's (to the precision AZUREOut prints)
  (c) without it, it is not (the measured errors): the check can tell the two apart
  (d) the measured errors are kept in err_meas; review_output applies the ratios (its REVIEW.md says so)
Run: python3 rmfit/tests/test_p3_review_x_errors_output_13n.py   (about a minute)"""
import os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("AZURE2_ROOT", os.path.normpath(os.path.join(HERE, "..", ".."))))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit.backend import PYAZR3  # noqa: E402
if not PYAZR3:
    print("SKIP: a pyazr 3 test (energy_error is a format-3 record)")
    sys.exit(77)
import numpy as np  # noqa: E402

fails = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'} {name}" + ("" if ok else f"  -- {detail}"), flush=True)
    if not ok:
        fails.append(name)


def main():
    import pyazr
    from pyazr import Project
    from _fixtures import copy_13n
    from rmfit import review as rv

    plain = copy_13n()
    check("(a) plain 13N: no energy_error set", rv.x_error_ratios(plain) == {}, rv.x_error_ratios(plain))

    azr = copy_13n()
    work = os.path.dirname(azr)
    p = Project.open(azr)
    for name in ("artemov", "meyer_84"):
        p.set(name, energy_error="constant 3 keV")
    p.save()
    s = pyazr.Session(azr, cwd=work)
    ev = s.evaluate(s.parameters.x0)
    s.write_outputs()
    eng = {int(d.segment_key): float(d.chi2) for d in ev.data
           if d.extra.get("x_error") is not None and np.any(np.asarray(d.extra["x_error"], float))}
    names = {int(d.segment_key): d.name for d in ev.data}
    s.close()

    ratios = rv.x_error_ratios(azr)
    check("(a) x_error_ratios: the two energy_error sets", ratios is not None and set(ratios) == set(eng) and len(eng) == 2,
          (sorted(ratios or {}), sorted(eng), [names[k] for k in eng]))

    tab = rv.table_from_output(azr, os.path.join(work, "output"))
    raw = {k: float(tab.chi2[tab.key == k].sum()) for k in eng}
    rv.apply_x_errors(tab, ratios, "test")
    fixed = {k: float(tab.chi2[tab.key == k].sum()) for k in eng}
    for k in eng:
        check(f"(b) {names[k]}: table chi2 {fixed[k]:.4f} = engine {eng[k]:.4f}", abs(fixed[k] - eng[k]) <= 2e-4 * eng[k] + 1e-6,
              (fixed[k], eng[k]))
        check(f"(c) {names[k]}: with the measured errors it is not ({raw[k]:.1f})", raw[k] > 1.5 * eng[k], (raw[k], eng[k]))
    check("(d) measured errors kept in err_meas", tab.err_meas is not None and np.all(tab.err_meas <= tab.err + 1e-30))

    out = tempfile.mkdtemp(prefix="rmfit_rev_xe_")
    rv.review_output(azr, out_dir=out, figures=0, aaa=False)
    rep = open(os.path.join(out, "REVIEW.md")).read()
    check("(d) review_output applies them (REVIEW.md notes the effective errors)", "effective errors sqrt(dy^2 + V_x)" in rep,
          rep[:1500])

    print("PASS" if not fails else f"FAIL ({fails})")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
