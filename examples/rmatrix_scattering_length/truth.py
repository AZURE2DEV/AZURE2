"""Independent truth for examples/rmatrix_scattering_length: an s-wave level that carries a given scattering length and
effective range.

Target values: the Coulomb-free 1S0 p-p scattering length a_pp = -18.17 fm and effective range r0 = 2.80 fm that
Tumino et al., Commun. Phys. 6, 106 (2023), doi:10.1038/s42005-023-01221-0, extract from the quasi-free p + d -> p + p + n
reaction.  A neutral pair of two nucleons of the proton's mass (1.007276 u, Z = 0: "Coulomb-free"), channel radius
a = 4 fm, one formal 0+ level (B = 0): tan(delta + k a) = k a gamma^2/(E_lambda - E) for l = 0 (Lane and Thomas, Rev.
Mod. Phys. 30, 257 (1958)).  E_lambda and gamma^2 are solved here (mpmath) so that k cot(delta) = -1/a0 + r0 k^2/2
at k -> 0 holds with the paper's a0 and r0: E_lambda = 0.786068842 MeV, gamma^2 = 4.356786559 MeV.  Writes
data/phase.dat (E_lab of one nucleon on the other, MeV; 0; delta in degrees; error 0.01 deg) and data/ere.dat (the
effective-range expansion alone, for the figure).  No AZURE2 code.
"""
import os

import mpmath as mp

mp.mp.dps = 30
HBARC, U = mp.mpf("197.3269804"), mp.mpf("931.49410242")
m = mp.mpf("1.007276")
mu = m / 2 * U
A, A0, R0 = mp.mpf(4), mp.mpf("-18.17"), mp.mpf("2.80")


def delta(E, El, g2):  # E c.m. (MeV) -> radians
    k = mp.sqrt(2 * mu * E) / HBARC
    return mp.atan(k * A * g2 / (El - E)) - k * A


def ere_of(El, g2):
    E1, E2 = mp.mpf("1e-6"), mp.mpf("4e-6")
    k1, k2 = mp.sqrt(2 * mu * E1) / HBARC, mp.sqrt(2 * mu * E2) / HBARC
    y1, y2 = k1 / mp.tan(delta(E1, El, g2)), k2 / mp.tan(delta(E2, El, g2))
    r = 2 * (y2 - y1) / (k2 ** 2 - k1 ** 2)
    return -1 / (y1 - r * k1 ** 2 / 2), r


EL, G2 = mp.findroot(lambda El, g2: [ere_of(El, g2)[0] - A0, ere_of(El, g2)[1] - R0], (mp.mpf(1), mp.mpf(5)))

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    print("E_lambda = %s MeV, gamma = %s MeV^1/2" % (mp.nstr(EL, 15), mp.nstr(mp.sqrt(G2), 15)))
    with open(os.path.join(here, "data", "phase.dat"), "w") as f, open(os.path.join(here, "data", "ere.dat"), "w") as g:
        f.write("# 1S0 phase shift of the level of truth.py (mpmath); E_lab = 2 E_cm\n# E_lab(MeV) 0 delta(deg) error\n")
        g.write("# effective-range expansion k cot delta = -1/a0 + r0 k^2/2, a0 = -18.17 fm, r0 = 2.80 fm\n"
                "# E_lab(MeV) 0 delta(deg) 0\n")
        for i in range(1, 41):
            elab = mp.mpf("0.125") * i
            E = elab / 2
            d = mp.degrees(delta(E, EL, G2))
            if d < 0:
                d += 180
            k = mp.sqrt(2 * mu * E) / HBARC
            de = mp.degrees(mp.acot((-1 / A0 + R0 * k ** 2 / 2) / k))
            if de < 0:
                de += 180
            f.write("%s 0 %s 0.01\n" % (mp.nstr(elab, 6), mp.nstr(d, 12)))
            g.write("%s 0 %s 0\n" % (mp.nstr(elab, 6), mp.nstr(de, 12)))
