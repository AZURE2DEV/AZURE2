"""Independent truth for examples/rmatrix_gamow_window: the astrophysical S factor of 16O(p,g)17F(0.495) E1 external
capture and the Gamow window.

The cross section is the golden-rule truth of tests/ec_m1_exact (column 2 of expected/sigma.dat: long-wavelength E1,
no AZURE2 code).  The S factor is S(E) = E sigma(E) exp(2 pi eta), eta = Z1 Z2 alpha (mu c^2 / 2E)^1/2 with the
model's masses (1.007276 u, 15.99053 u) and CODATA constants (C. Iliadis, Nuclear Physics of Stars, Wiley-VCH 2007).
Writes data/sfactor.dat: E_cm (MeV), 0, S (keV b), error 1e-3 of the value.
"""
import math
import os

here = os.path.dirname(os.path.abspath(__file__))
U, ALPHA = 931.49410242, 1 / 137.035999084
mu = 1.007276 * 15.99053 / (1.007276 + 15.99053) * U
rows = [l.split() for l in open(os.path.join(here, "..", "..", "tests", "ec_m1_exact", "expected", "sigma.dat"))
        if l.strip() and not l.startswith("#")]
with open(os.path.join(here, "data", "sfactor.dat"), "w") as f:
    f.write("# 16O(p,g)17F(0.495) E1 external capture: S = E sigma exp(2 pi eta), sigma from tests/ec_m1_exact/truth.py\n")
    f.write("# E_cm(MeV) 0 S(keV b) error(1e-3 of the value)\n")
    for r in rows:
        E, sig = float(r[0]), float(r[1])
        eta = 8 * ALPHA * math.sqrt(mu / (2 * E))
        S = E * sig * math.exp(2 * math.pi * eta) * 1000
        f.write("%.4f 0 %.10e %.4e\n" % (E, S, S * 1e-3))
