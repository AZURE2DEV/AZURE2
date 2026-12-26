#!/usr/bin/env python3
"""The collision function of 3He + 4He in the Gaussian potential VD of tests/potential_background (make_phases.py
there: depths per (l, J), Coulomb of a uniform sphere R_C = 3.095 fm, the models' masses) with the interior terms of
models/absorb.azr, independent of the engine.  Inside a_c = 3.5 fm only:

    s1/2   -i W f_I(r), W = 3 MeV, f_I = exp(-(r/1.8 fm)^2)
    p1/2   the real depth V0 + V1 (E - E0), V1 = -0.5, E0 = 1 MeV
    d5/2   -i W(E) exp(-(r/2.5200031651 fm)^2), W(E) = 5 MeV x^2/(x^2 + 1 MeV^2), x = E - 1.5 MeV above 1.5 MeV, else 0

scipy's solve_ivp (DOP853, rtol 1e-12) on the complex radial equation, outward from r = 1e-4 fm with u = r^(l+1) to
a_c, and on from a_c to 15 fm with the real potential (two calls: the potential jumps at a_c), matched there to
mpmath's F_l, G_l (30 digits): u = F + K G, S = (1 + i K)/(1 - i K) = |S| e^(2 i delta).

Writes data/reference.csv: rows "S, l, 2J, E_cm (MeV), Re S, Im S" for the seven waves, and rows
"X, E_cm (MeV), theta_cm (deg), dsigma/dOmega (b/sr)" of the elastic cross section of a spin-1/2 on a spin-0 particle
from those S (l <= 3; higher waves pure Coulomb):

    f = f_C + (1/2ik) sum_l e^(2 i sigma_l) [(l + 1)(S_l+ - 1) + l (S_l- - 1)] P_l(cos theta)
    g =       (1/2ik) sum_l e^(2 i sigma_l) (S_l+ - S_l-) P_l^1(cos theta),      dsigma/dOmega = |f|^2 + |g|^2
    f_C = -eta/(2 k sin^2(theta/2)) exp(-i eta ln sin^2(theta/2) + 2 i sigma_0)

    python3 make_reference.py > data/reference.csv      (a few seconds; needs numpy, scipy, mpmath)

With --level (data/reference_level.csv): the same with a 1/2+ level on top of the absorptive s wave, given as the
engine reads it in Brune's parameters: observed energy E~ = 2.4134 MeV c.m. (E_x = 4.0 MeV, S = 1.5866 MeV) and
observed width Gamma = 0.5 MeV.  With l_t = a u'/u of the complex interior solution at a_c, lambda = a O'/O of the
outgoing solution of the real potential (integrated inward from G + iF at 15 fm), B_bg = 0 and R_t = 1/(l_t - B_bg):

    L'(E) = (lambda - B_bg)/(1 - R_t (lambda - B_bg)),     A(E) = the same with conj(lambda),     S = Re L' + B_bg,  P = Im L'
    U0 = (conj(O)/O) (1 - R_t conj(lambda - B_bg))/(1 - R_t (lambda - B_bg))
    gamma~^2 = Gamma/(2 P(E~) - Gamma dS/dE(E~))
    U = U0 [1 + gamma~^2 (L' - A)/(E~ - E - gamma~^2 (L'(E) - Re L'(E~)))]

(one level: Brune's form is the formal one with the boundary S(E~)).  dS/dE by a central difference of 1 keV.
"""
import cmath
import math

import mpmath as mp
from scipy.integrate import solve_ivp

mp.mp.dps = 30
HBARC, UCONV, ALPHA = 197.3269804, 931.49410242, 1.0 / 137.035999084
M1, M2 = 3.0160293, 4.0026032
MU = M1 * M2 / (M1 + M2) * UCONV
RC, WIDTH, AC, RM = 3.095, 2.5200031651, 3.5, 15.0
DEPTH = {(0, 1): 67.5, (1, 1): 81.815179, (1, 3): 83.589554, (2, 3): 66.0, (2, 5): 69.0, (3, 5): 75.9, (3, 7): 84.8}
ENERGIES = [0.5, 1.0, 2.0, 4.0]
ANGLES = [40.0, 90.0, 140.0]


def interior_terms(wave, E):
    """(change of the real depth, W, width of f_I) inside a_c."""
    if wave == (0, 1):
        return 0.0, 3.0, 1.8
    if wave == (1, 1):
        return -0.5 * (E - 1.0), 0.0, WIDTH
    if wave == (2, 5):
        x = E - 1.5
        return 0.0, (5.0 * x * x / (x * x + 1.0) if x > 0.0 else 0.0), WIDTH
    return 0.0, 0.0, WIDTH


def V(r, l, v0):
    e2 = ALPHA * HBARC
    vc = 4 * e2 / (2.0 * RC) * (3.0 - (r / RC) ** 2) if r < RC else 4 * e2 / r
    return vc - v0 * math.exp(-(r / WIDTH) ** 2) + HBARC ** 2 / (2.0 * MU) * l * (l + 1) / r ** 2


def collision(wave, E):
    l = wave[0]
    v0 = DEPTH[wave]
    dv, W, wI = interior_terms(wave, E)
    k2 = 2.0 * MU / HBARC ** 2
    r0 = 1e-4

    def inside(r, y):
        return [y[1], k2 * (V(r, l, v0 + dv) - 1j * W * math.exp(-(r / wI) ** 2) - E) * y[0]]

    def outside(r, y):
        return [y[1], k2 * (V(r, l, v0) - E) * y[0]]

    a = solve_ivp(inside, (r0, AC), [complex(r0 ** (l + 1)), complex((l + 1) * r0 ** l)], method="DOP853", rtol=1e-12,
                  atol=1e-14 * r0 ** (l + 1))
    b = solve_ivp(outside, (AC, RM), [a.y[0, -1], a.y[1, -1]], method="DOP853", rtol=1e-12, atol=1e-18)
    u, du = b.y[0, -1], b.y[1, -1]
    k = math.sqrt(2.0 * MU * E) / HBARC
    eta = 4 * ALPHA * math.sqrt(MU / (2.0 * E))
    F, G = float(mp.coulombf(l, eta, k * RM)), float(mp.coulombg(l, eta, k * RM))
    dF = float(mp.diff(lambda x: mp.coulombf(l, eta, x), k * RM))
    dG = float(mp.diff(lambda x: mp.coulombg(l, eta, x), k * RM))
    K = (u * k * dF - du * F) / (du * G - u * k * dG)
    return (1 + 1j * K) / (1 - 1j * K)


def channel_functions(wave, E):
    """(R_t at B_bg = 0, lambda = a O'/O, O) at a_c."""
    l = wave[0]
    v0 = DEPTH[wave]
    dv, W, wI = interior_terms(wave, E)
    k2 = 2.0 * MU / HBARC ** 2
    r0 = 1e-4
    a = solve_ivp(lambda r, y: [y[1], k2 * (V(r, l, v0 + dv) - 1j * W * math.exp(-(r / wI) ** 2) - E) * y[0]], (r0, AC),
                  [complex(r0 ** (l + 1)), complex((l + 1) * r0 ** l)], method="DOP853", rtol=1e-12,
                  atol=1e-14 * r0 ** (l + 1))
    k = math.sqrt(2.0 * MU * E) / HBARC
    eta = 4 * ALPHA * math.sqrt(MU / (2.0 * E))
    F, G = float(mp.coulombf(l, eta, k * RM)), float(mp.coulombg(l, eta, k * RM))
    dF = float(mp.diff(lambda x: mp.coulombf(l, eta, x), k * RM))
    dG = float(mp.diff(lambda x: mp.coulombg(l, eta, x), k * RM))
    o = solve_ivp(lambda r, y: [y[1], k2 * (V(r, l, v0) - E) * y[0]], (RM, AC), [G + 1j * F, k * (dG + 1j * dF)],
                  method="DOP853", rtol=1e-12, atol=1e-14)
    O, dO = o.y[0, -1], o.y[1, -1]
    return a.y[0, -1] / (AC * a.y[1, -1]), AC * dO / O, O


def folded(wave, E):
    Rt, lam, O = channel_functions(wave, E)
    return lam / (1 - Rt * lam), lam.conjugate() / (1 - Rt * lam.conjugate()), O.conjugate() / O * (
        1 - Rt * lam.conjugate()) / (1 - Rt * lam)


def collision_with_level(wave, E, e_obs, width):
    h = 1e-3
    Lo, _, _ = folded(wave, e_obs)
    dS = (folded(wave, e_obs + h)[0].real - folded(wave, e_obs - h)[0].real) / (2 * h)
    g2 = width / (2 * Lo.imag - width * dS)
    L, A, U0 = folded(wave, E)
    return U0 * (1 + g2 * (L - A) / (e_obs - E - g2 * (L - Lo.real)))


def legendre(lmax, x):
    """P_l(x) and P_l^1 = sin(theta) dP_l/dx, l = 0..lmax."""
    p = [1.0, x]
    for l in range(1, lmax):
        p.append(((2 * l + 1) * x * p[l] - l * p[l - 1]) / (l + 1))
    s = math.sqrt(1.0 - x * x)
    p1 = [0.0] + [l * (x * p[l] - p[l - 1]) / (x * x - 1.0) * s for l in range(1, lmax + 1)]
    return p, p1


def cross_section(S, E, theta_deg):
    k = math.sqrt(2.0 * MU * E) / HBARC
    eta = 4 * ALPHA * math.sqrt(MU / (2.0 * E))
    sigma = [float(mp.arg(mp.gamma(l + 1 + 1j * eta))) for l in range(4)]
    th = math.radians(theta_deg)
    s2 = math.sin(th / 2) ** 2
    f = -eta / (2 * k * s2) * cmath.exp(-1j * eta * math.log(s2) + 2j * sigma[0])
    g = 0.0
    p, p1 = legendre(3, math.cos(th))
    for l in range(4):
        plus = S[(l, 2 * l + 1)]
        minus = S[(l, 2 * l - 1)] if l > 0 else 1.0
        e = cmath.exp(2j * sigma[l])
        f += e * ((l + 1) * (plus - 1) + l * (minus - 1)) * p[l] / (2j * k)
        g += e * (plus - minus) * p1[l] / (2j * k)
    return (abs(f) ** 2 + abs(g) ** 2) * 0.01  # fm^2 -> b


def main():
    import sys
    level = "--level" in sys.argv
    print("kind,a,b,c,d,e")
    for E in ENERGIES:
        S = {w: collision(w, E) for w in DEPTH}
        # the two routes to the background alone agree (a check of channel_functions)
        assert abs(folded((0, 1), E)[2] - S[(0, 1)]) < 1e-9, (E, folded((0, 1), E)[2], S[(0, 1)])
        if level:
            S[(0, 1)] = collision_with_level((0, 1), E, 4.0 - 1.5866, 0.5)
        for w in DEPTH:
            print(f"S,{w[0]},{w[1]},{E},{S[w].real:.12e},{S[w].imag:.12e}")
        for th in ANGLES:
            print(f"X,{E},{th},{cross_section(S, E, th):.10e},,")


if __name__ == "__main__":
    main()
