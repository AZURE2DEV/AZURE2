#!/usr/bin/env python3
"""bake writes the FITTED norms and energy shifts into the exported .azr, with the priors' stated centres kept
(2026-12-20).  Until then the pyazr 3 bake used save_fit(norms="nominal"): the fitted <levels> went into the .azr but
the norms and shifts stayed at the base model's values, and the fitted ones were only in the companion .sav.  The .azr
alone -- what the GUI or a plain `AZURE2 calculate` opens -- was then another model (a campaign's export: 54 of 1,010
parameters, a norm at 1.20 for a fitted 0.99, a 41 keV offset at 0).
On a copy of 13N with a free norm (prior 1, 5 %) on meyer_84 and a free energy offset (prior 0, 5 keV) on kettner_55, a
vector with that norm at 0.93 and that offset at +3 keV is baked:
  (a) bake passes its fresh-session check;
  (b) the .azr alone (no .sav) holds the fitted norm and offset as its start values;
  (c) the priors keep their stated centres (1 and 0), not the fitted values;
  (d) the .azr alone scores the source's objective.
Run: python3 rmfit/tests/test_p3_bake_fitted_nuisances_13n.py   (about a minute)"""
import os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("AZURE2_ROOT", os.path.normpath(os.path.join(HERE, "..", ".."))))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit.backend import PYAZR3  # noqa: E402
if not PYAZR3:
    print("SKIP: a pyazr 3 test (format-2 exports keep nominal norms: there a norm's value is its prior centre)")
    sys.exit(77)
import numpy as np  # noqa: E402

fails = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'} {name}" + ("" if ok else f"  -- {detail}"), flush=True)
    if not ok:
        fails.append(name)


def main():
    import pyazr
    from pyazr import Project, Nuisance
    from _fixtures import copy_13n
    from rmfit.engine import SingleSession, bake
    from rmfit.model import single_variant

    azr = copy_13n()
    work = os.path.dirname(azr)
    p = Project.open(azr)
    p.set("meyer_84", norm=Nuisance(1, "fit", prior=(1, "5%")))
    p.set("kettner_55", shift=["offset 0 MeV fit prior 0 0.005"])
    p.save()
    flags = dict(use_brune=True)

    with SingleSession(azr, cwd=work, flags=flags, name="src") as ev:
        keys = list(ev.keys)
        x = np.asarray(ev.x0, float).copy()
        inorm = [i for i, k in enumerate(keys) if k.kind == "norm"]          # meyer_84's, the only free norm
        ishift = [i for i, k in enumerate(keys) if k.kind == "shift"]        # kettner_55's, the only free shift
        check("fixture: one free norm and one free shift", len(inorm) == 1 and len(ishift) == 1, [str(k) for k in keys if k.kind != "energy" and k.kind != "width"])
        x[inorm[0]] = 0.93
        x[ishift[0]] = 0.003
        want = ev.score_at(x)

    vdir = tempfile.mkdtemp(prefix="rmfit_bake_nuis_")
    out = os.path.join(work, "baked", "13N_fit.azr")
    path, sav, got = bake(azr, x, keys, out, flags, workdir=vdir, name="bk")
    check("(a) bake passes its check (objective and the .azr alone)", abs(got.objective - want.objective) <= 1e-6 * want.objective,
          (got.objective, want.objective, getattr(got, "roundtrip", None)))

    s = pyazr.Session(path, cwd=os.path.dirname(path), use_brune=True)
    try:
        P = s.parameters
        nq = [q for q in P if q.kind == "norm" and not q.fixed]
        sq = [q for q in P if q.kind == "shift" and not q.fixed]
        check("(b) the .azr alone holds the fitted norm 0.93", len(nq) == 1 and abs(float(nq[0].value) - 0.93) < 1e-9,
              [(q.name, q.value) for q in nq])
        check("(b) ... and the fitted offset +3 keV", len(sq) == 1 and abs(float(sq[0].value) - 0.003) < 1e-12,
              [(q.name, q.value) for q in sq])
    finally:
        s.close()
    text = open(path).read()
    blk = lambda name: text[text.index(name):text.index(name) + 1200]
    check("(c) the norm's prior keeps its centre 1 (5 %)", "prior 1 5%" in blk("meyer_84"), blk("meyer_84")[:600])
    check("(c) the offset's prior keeps its centre 0", "prior 0 0.005" in blk("kettner_55"), blk("kettner_55")[:600])

    chk = single_variant(path, "alone", vdir)
    with SingleSession(chk, cwd=vdir, flags=flags, name="alone") as ev2:
        alone = ev2.score_at(ev2.x0)
    check("(d) the .azr alone scores the source's objective", abs(alone.objective - want.objective) <= 1e-6 * want.objective,
          (alone.objective, want.objective))

    print("PASS" if not fails else f"FAIL ({fails})")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
