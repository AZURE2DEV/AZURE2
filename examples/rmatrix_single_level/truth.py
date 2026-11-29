"""Independent truth for examples/rmatrix_single_level: one isolated level is a Breit-Wigner resonance.

alpha + 12C, one 1- level at E_x = 16.0 MeV (E = 8.83808 MeV above the alpha + 12C threshold) with observed widths
Gamma_0 = 200 keV (alpha_0) and Gamma_1 = 2 keV (alpha_1 to 12C(7.654)), l = 1, a = 5 fm.  The one-level R-matrix
is exactly the Breit-Wigner form with energy-dependent widths and level shift (Lane and Thomas, Rev. Mod. Phys. 30,
257 (1958), section XII):

    sigma_01(E) = (pi/k_0^2) (2J+1) Gamma_0(E) Gamma_1(E) / [(E_lambda + Delta(E) - E)^2 + Gamma(E)^2/4],
    Gamma_c(E) = 2 P_c(E) gamma_c^2,  Delta(E) = -sum_c gamma_c^2 [S_c(E) - S_c(E_lambda)]  (Brune's boundary),

with the Brune amplitudes gamma_c^2 = Gamma_c/(2 P_c(E_lambda)) / (1 - sum_c Gamma_c S_c'(E_lambda)/(2 P_c(E_lambda)))
(Brune, Phys. Rev. C 66, 044611 (2002)).  P, S from mpmath Coulomb functions; no AZURE2 code.  Writes
data/a0a1.dat (E_cm of alpha + 12C g.s. in MeV, 0, sigma in b, error 1e-3 of the value) and data/bw_constant.dat,
the Breit-Wigner with the widths frozen at E_lambda and no shift (for the figure only).
"""
import os
import mpmath as mp

mp.mp.dps = 20
HBARC, U, ALPHA = mp.mpf('197.3269804'), mp.mpf('931.49410242'), 1 / mp.mpf('137.035999084')
m1, m2 = mp.mpf('4.00260325413'), mp.mpf('12.0')
mu = m1 * m2 / (m1 + m2) * U
Z1Z2, R, E2, L = 12, mp.mpf(5), mp.mpf('7.65407'), 1
EL = mp.mpf('16.0') - mp.mpf('7.16192')
G_OBS = [mp.mpf('200e-3'), mp.mpf('2e-3')]   # MeV
THR = [mp.mpf(0), E2]


def chan(E):
    k = mp.sqrt(2 * mu * E) / HBARC
    eta = Z1Z2 * ALPHA * mu / (HBARC * k)
    rho = k * R
    F, G = mp.coulombf(L, eta, rho), mp.coulombg(L, eta, rho)
    Fp = mp.diff(lambda r: mp.coulombf(L, eta, r), rho)
    Gp = mp.diff(lambda r: mp.coulombg(L, eta, r), rho)
    A2 = F * F + G * G
    return k, rho / A2, rho * (F * Fp + G * Gp) / A2


P0 = [chan(EL - t)[1] for t in THR]
S0 = [chan(EL - t)[2] for t in THR]
Sp = [mp.diff(lambda e: chan(e)[2], EL - t) for t in THR]
den = 1 - mp.fsum(G / (2 * P) * s for G, P, s in zip(G_OBS, P0, Sp))
g2 = [G / (2 * P) / den for G, P in zip(G_OBS, P0)]


def sigma(E, constant=False):
    k0 = chan(E)[0]
    if constant:
        G = G_OBS
        D = 0
    else:
        ch = [chan(E - t) for t in THR]
        G = [2 * c[1] * g for c, g in zip(ch, g2)]
        D = -mp.fsum(g * (c[2] - s) for g, c, s in zip(g2, ch, S0))
    return mp.pi / k0 ** 2 * 3 * G[0] * G[1] / ((EL + D - E) ** 2 + (G[0] + G[1]) ** 2 / 4) / 100


if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    for name, const in (('a0a1.dat', False), ('bw_constant.dat', True)):
        with open(os.path.join(here, 'data', name), 'w') as f:
            f.write('# 12C(a,a1)12C(7.654) through one 1- level: %s (truth.py, mpmath)\n' %
                    ('Breit-Wigner with Gamma(E), Delta(E)' if not const else 'Breit-Wigner, constant widths, no shift'))
            f.write('# E_cm(MeV, alpha + 12C g.s.) 0 sigma(b) error(1e-3 of the value)\n')
            for i in range(41):
                E = mp.mpf('7.80') + mp.mpf('0.05') * i
                v = sigma(E, const)
                f.write('%s 0 %s %s\n' % (mp.nstr(E, 8), mp.nstr(v, 12), mp.nstr(v * mp.mpf('1e-3'), 6)))
