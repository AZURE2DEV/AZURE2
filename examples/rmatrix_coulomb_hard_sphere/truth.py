"""Independent truth for examples/rmatrix_coulomb_hard_sphere: p + 12C elastic scattering with no resonance at all.

Every partial wave l <= 4 is hard-sphere scattering at a = 5 fm in the Coulomb field, U_l = exp(2i(omega_l - phi_l)).
The cross section is the textbook partial-wave sum f = f_C + (1/2ik) sum (2l+1) e^{2i omega_l}(e^{-2i phi_l} - 1) P_l
with mpmath Coulomb functions (the function dsdo of tests/coulomb_nuclear_sign/truth.py; Lane and Thomas, Rev. Mod.
Phys. 30, 257 (1958)).  Writes data/el_<E>.dat: E_cm (MeV), theta_cm (deg), dsigma/dOmega (b/sr, c.m.), error 1e-3 of
the value, at E_lab = 1, 2, 3 MeV (E_cm = E_lab 12/13.00782) and theta_cm = 20 ... 170 deg.
"""
import os
import sys

import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tests", "coulomb_nuclear_sign"))
from truth import dsdo  # noqa: E402

for elab in (1, 2, 3):
    ecm = mp.mpf(elab) * 12 / mp.mpf("13.00782")
    with open(os.path.join(here, "data", "el_%d.dat" % elab), "w") as f:
        f.write("# p + 12C hard-sphere + Coulomb, E_lab = %d MeV: truth.py (mpmath, independent of AZURE2)\n" % elab)
        f.write("# E_cm(MeV) theta_cm(deg) dsigma/dOmega(b/sr) error(1e-3 of the value)\n")
        for th in range(20, 171, 5):
            v = dsdo(ecm, th) / 1000
            f.write("%s %d %s %s\n" % (mp.nstr(ecm, 12), th, mp.nstr(v, 12), mp.nstr(v * mp.mpf("1e-3"), 6)))
