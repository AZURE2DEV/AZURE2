"""Independent truth for examples/rmatrix_thick_target_step: the thick-target yield of a narrow resonance.

16O(p,g)17F(0.495) through one narrow 1/2- resonance (E_R = 1.000 MeV c.m., Gamma_p = 100 eV with l = 1, a = 5 fm,
Gamma_gamma = 0.1 eV E1, so omega gamma = 0.1 eV; no external capture) in an infinitely thick 16O target with a constant
stopping cross section eps = 1e-20 MeV cm^2 per 16O nucleus (lab).  The yield per incident proton at the beam energy E_0
(lab) is Y(E_0) = 1e-24 / eps int^{E_0} sigma(E_lab) dE_lab, sigma in b.  sigma is the one-level formula with energy-
dependent widths (Lane and Thomas, Rev. Mod. Phys. 30, 257 (1958), section XII):

    sigma = (pi/k^2) g Gamma_p(E) Gamma_g(E) / [(E_R + Delta(E) - E)^2 + Gamma_p(E)^2/4],
    Gamma_p(E) = 2 P(E) gamma^2,  Delta(E) = -gamma^2 [S(E) - S(E_R)],  Gamma_g(E) = N Gamma_g (E_gamma/E_gamma,R)^3,

N = 1/(1 - Gamma_p S'(E_R)/(2 P(E_R))), gamma^2 = N Gamma_p/(2 P(E_R)): the Brune amplitudes of the observed widths (Brune, Phys. Rev. C 66, 044611 (2002)); P, S from mpmath Coulomb
functions; the integral by mpmath quadrature from 0.2 MeV.  Far above the resonance Y tends to the step height
Y_max = (lambda^2/2)(omega gamma/eps)(M+m)/M (the area rule; C. Iliadis, Nuclear Physics of Stars, Wiley-VCH 2007),
printed in the header.  Writes data/yield.dat: E_lab (MeV), 0, Y (per proton), error 1e-3 of max(Y, Y_max/10).
"""
import os

import mpmath as mp

mp.mp.dps = 15
HBARC, U, ALPHA = mp.mpf("197.3269804"), mp.mpf("931.49410242"), 1 / mp.mpf("137.035999084")
m1, m2 = mp.mpf("1.007276"), mp.mpf("15.99053")
mu = m1 * m2 / (m1 + m2) * U
ER, GP, GG, EPS, R, SEP, EF = mp.mpf(1), mp.mpf("100e-6"), mp.mpf("0.1e-6"), mp.mpf("1e-20"), mp.mpf(5), \
    mp.mpf("0.599607"), mp.mpf("0.4953")
FLAB = (m1 + m2) / m2


def chan(E):
    k = mp.sqrt(2 * mu * E) / HBARC
    eta = 8 * ALPHA * mu / (HBARC * k)
    rho = k * R
    F, G = mp.coulombf(1, eta, rho), mp.coulombg(1, eta, rho)
    F2, G2 = mp.coulombf(2, eta, rho), mp.coulombg(2, eta, rho)
    Rl, Sl = mp.sqrt(1 + (eta / 2) ** 2), 2 / rho + eta / 2   # DLMF 33.4.1 with l + 1 = 2
    Fp, Gp = Sl * F - Rl * F2, Sl * G - Rl * G2
    A2 = F * F + G * G
    return k, rho / A2, rho * (F * Fp + G * Gp) / A2


kR, PR, SR = chan(ER)
SpR = mp.diff(lambda e: chan(e)[2], ER)
NB = 1 / (1 - GP / (2 * PR) * SpR)  # Brune's normalisation, on every channel of the level
g2 = GP / (2 * PR) * NB
EGR = ER + SEP - EF


def sigma(E):  # b, E c.m. MeV
    k, P, S = chan(E)
    Gp = 2 * P * g2
    Gg = GG * NB * ((E + SEP - EF) / EGR) ** 3
    D = -g2 * (S - SR)
    return mp.pi / k ** 2 * Gp * Gg / ((ER + D - E) ** 2 + Gp ** 2 / 4) / 100


def Y(elab):
    e = elab / FLAB
    pts = [mp.mpf("0.2"), ER - 200 * GP, ER - 20 * GP, ER, ER + 20 * GP, ER + 200 * GP]
    pts = [p for p in pts if p < e] + [e]
    return mp.mpf("1e-24") / EPS * FLAB * mp.quad(sigma, pts)


YMAX = 2 * mp.pi ** 2 / kR ** 2 * GP * GG / (GP + GG) / EPS * FLAB * mp.mpf("1e-26")

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "data", "yield.dat"), "w") as f:
        f.write("# thick-target yield per proton across a narrow resonance: truth.py (mpmath); Y_max = %s\n" % mp.nstr(YMAX, 8))
        f.write("# E_lab(MeV) 0 yield(1/particle) error\n")
        for d in (-1000, -400, -200, -100, -50, 0, 50, 100, 200, 400, 1000, 2000, 5000):
            e = ER * FLAB + mp.mpf(d) * mp.mpf("1e-6")
            y = Y(e)
            f.write("%s 0 %s %s\n" % (mp.nstr(e, 10), mp.nstr(y, 12), mp.nstr(max(y, YMAX / 10) * mp.mpf("1e-3"), 6)))
