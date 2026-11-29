"""Independent truth for examples/rmatrix_interference_sign: two 1- levels of alpha + 12C that feed 12C(a,a1), with
the relative sign of their reduced-width amplitudes taken both ways.

The levels of examples/verify_alpha12c_brune (E_x = 16.0 and 16.4 MeV; Gamma_a0 = 200 and -100 keV, Gamma_a1 = 2 and
20 keV): there the product of the second level's signs is opposite to the first's.  Here the second level's alpha_1
width is -20 keV: the products have the same sign.  Between the two resonances the amplitudes then add with the
opposite sign; the cross section there changes by a large factor while the peaks stay.  sigma(a0 -> a1) from the
mpmath Brune R-matrix of verify_alpha12c_brune/truth.py (Lane and Thomas, Rev. Mod. Phys. 30, 257 (1958); Brune,
Phys. Rev. C 66, 044611 (2002)); no AZURE2 code.  Writes data/a0a1.dat (this sign) and data/a0a1_other.dat (the
sign of verify_alpha12c_brune, for the figure): E_cm (MeV, alpha + 12C g.s.), 0, sigma (b), error 1e-3 of the value.
"""
import importlib.util
import os

import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("v", os.path.join(here, "..", "verify_alpha12c_brune", "truth.py"))
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)

for name, g1 in (("a0a1.dat", -20e3), ("a0a1_other.dat", 20e3)):
    v.levels = {1: [(mp.mpf(16.0), [200e3, 2e3]), (mp.mpf(16.4), [-100e3, g1])]}
    v.GAM = {J: v.brune_amplitudes(J) for J in v.levels}
    with open(os.path.join(here, "data", name), "w") as f:
        f.write("# 12C(a,a1)12C(7.654), two 1- levels, second level Gamma_a1 = %+g keV: truth.py (mpmath)\n" % (g1 / 1e3))
        f.write("# E_cm(MeV, alpha + 12C g.s.) 0 sigma(b) error(1e-3 of the value)\n")
        for i in range(41):
            E = mp.mpf("8.4") + mp.mpf("0.025") * i
            s = v.sigma(E, 0, 1)
            f.write("%s 0 %s %s\n" % (mp.nstr(E, 8), mp.nstr(s, 12), mp.nstr(s * mp.mpf("1e-3"), 6)))
