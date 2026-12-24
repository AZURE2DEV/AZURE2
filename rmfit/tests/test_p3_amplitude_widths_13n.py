#!/usr/bin/env python3
"""Channel rows entered as reduced-width amplitudes (``width_is_amplitude``, MeV^1/2) are read as widths by rmfit
(2026-12-18).  Before, review.levels_from_azr, review.levels_from_evaluator, datapeaks.model_widths and levelscan's
partition prior read the row's value as eV whatever the flag (the engine's transform returns the amplitude itself for
such a row): on a campaign broad levels of 41 and 496 keV showed as 1.4 eV in the excess map.
On a copy of 13N where the 3/2- 3.5032 proton channel (55.2 keV) is rewritten as the engine's own amplitude for it:
  (a) the engine's objective is unchanged (the fixture is the same model)
  (b) review.levels_from_azr: the level's total width unchanged (the engine's observed-level record)
  (c) review.levels_from_evaluator, SingleSession and Sharded (2 shards): unchanged (Evaluator.observed_widths)
  (d) datapeaks.model_widths: the offline 2 P gamma^2 estimate, above the observed width by the level's shift factor
      (59.3 against 55.2 keV), within 15 %
  (e) structure.channel_width_ev: a width row as written; a zero amplitude 0
Run: python3 rmfit/tests/test_p3_amplitude_widths_13n.py   (about a minute)"""
import os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("AZURE2_ROOT", os.path.normpath(os.path.join(HERE, "..", ".."))))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test (amplitude rows exist in pyazr 3 projects only)")
    sys.exit(77)

fails = 0
def check(name, ok, info=""):
    global fails
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  {info}"))
    fails += 0 if ok else 1

def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def main():
    import pyazr
    from pyazr import Project
    from _fixtures import copy_13n
    from rmfit.backend import AzrModel
    from rmfit.structure import channel_width_ev
    from rmfit import review as rv, datapeaks
    from rmfit.engine import SingleSession, Sharded

    E0 = 3.5032
    orig = copy_13n()
    amp = copy_13n()
    s = pyazr.Session(orig, cwd=os.path.dirname(orig))
    q = [q for q in s.parameters.of_kind("width") if q.pair_key == 1 and abs(q.level_energy - E0) < 1e-3][0]
    g = float(s.parameters.x0[q.free_index])            # the engine's amplitude of the 55.2 keV row
    G = float(q.value)
    s.close()
    p = Project.open(amp)
    plv = [l for l in p.levels() if abs(float(l.energy) - E0) < 1e-4][0]
    p.set_channel(plv, 1, q.L, q.S, width=g, width_is_amplitude=True)
    p.save()
    ca = [c for c in [l for l in AzrModel.from_file(amp).levels if abs(float(l.energy) - E0) < 1e-4][0].channels
          if c.pair == 1][0]
    check("fixture: the row is an amplitude row now", ca.amplitude and abs(float(ca.gamma) - g) < 1e-12, (ca.amplitude, ca.gamma))

    def tot(levels):
        return [l.gamma_mev for l in levels if abs(l.energy - E0) < 1e-3][0]

    obj, ev_tot = [], []
    for path in (orig, amp):
        with SingleSession(path, cwd=os.path.dirname(path), flags={}, name="amp") as ev:
            obj.append(ev.score(ev.x0).objective)
            ev_tot.append(tot(rv.levels_from_evaluator(ev, ev.x0)))
    check("(a) the engine's objective is unchanged", rel(obj[1], obj[0]) < 1e-10, obj)

    t0, t1 = tot(rv.levels_from_azr(orig)), tot(rv.levels_from_azr(amp))
    check("(b) levels_from_azr: total width unchanged", rel(t1, t0) < 1e-6, (t0, t1))

    check("(c) levels_from_evaluator (SingleSession): unchanged", rel(ev_tot[1], ev_tot[0]) < 1e-6, ev_tot)
    H = Sharded(amp, tempfile.mkdtemp(prefix="rmfit_amp_sh_"), nshards=2, flags={})
    try:
        sh = tot(rv.levels_from_evaluator(H, H.x0))
    finally:
        H.close()
    check("(c) levels_from_evaluator (Sharded): unchanged", rel(sh, ev_tot[0]) < 1e-6, (sh, ev_tot[0]))

    d0 = [r[2] for r in datapeaks.model_widths(orig) if abs(r[1] - E0) < 1e-3][0]
    d1 = [r[2] for r in datapeaks.model_widths(amp) if abs(r[1] - E0) < 1e-3][0]
    check("(d) datapeaks.model_widths: the 2 P gamma^2 estimate, within 15 % above", 1.0 <= d1 / d0 < 1.15, (d0, d1))

    c = [c for c in [l for l in AzrModel.from_file(orig).levels if abs(float(l.energy) - E0) < 1e-4][0].channels
         if c.pair == 1][0]
    check("(e) a width row is read as written", channel_width_ev(c, E0) == abs(G), (channel_width_ev(c, E0), G))
    class Z:  # an amplitude row at zero
        gamma, amplitude, is_photon = 0.0, True, False
    check("(e) a zero amplitude is 0", channel_width_ev(Z(), E0) == 0.0)

    print("PASS" if not fails else f"FAIL ({fails})")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
