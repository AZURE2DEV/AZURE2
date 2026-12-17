#!/usr/bin/env python3
"""Independent truth of tests/line_window_group: the windowed capture cross sections of the models as ratios to the
one-level line shape (one_level), from the textbook forms, without the engine's construction of the nodes.

Model: one initial level (3/2+) captures by E1 into the 1/2- group of n + 4He (l = 1, a = 3 fm), external capture off.
The entrance amplitude is then common to every final energy and every fed level, so at a fixed entrance energy

  sigma(E_f) ~ E_gamma^3 |T(E_f)|^2,  E_gamma = E_x(entrance) - (threshold + E_f),

and the windowed cross section is the integral over E_f in [max(E_R - W, 1 keV), E_R + W].

- one-level shape (line_window alone): T = gamma_3 A(E_f) with the final level's real scattering state,
    A = sqrt(2 mu/(pi hbar^2 k)) (cos d F + sin d G)/(g~ s),  d = delta_R - phi,
    tan delta_R = P g^2/(E_R - E - g^2 (S - S_R)),  g^2 = g~^2/(1 - g~^2 S'(E_R)),  s = sqrt(2 mu a)/hbar;
- group shape (line_shape group): the multi-level feeding of an unbound final state (the form of beta-delayed particle
  emission, Barker and Warburton; the d+t session's S ~ E^3 P |a.A.g|^2):
    |T|^2 = (1/pi) P(E_f) |sum_mu c_mu (A~ g~)_mu|^2,  c_mu = gamma_mu n_mu,  n_mu = sqrt(1 + g~_mu^2 S'(E_mu)),
  A~ the Brune level matrix of the group at E_f (Brune, PRC 66 (2002) 044611):
    (A~^-1)_mm = E_m - E - g_m^2 (S + i P) + g_m^2 S(E_m),
    (A~^-1)_mn = - g_m g_n (S + i P) + g_m g_n [S(E_m)(E - E_n) - S(E_n)(E - E_m)]/(E_m - E_n),
  with the Brune amplitudes g~ from the observed widths, g~^2 = (Gamma/2P)/(1 - (Gamma/2P) S') at the level energy.
For one level the two agree (A^2 = n^2 P |A~ g~|^2 / pi): one_group = one_level is a check of the engine alone.

The photon amplitudes gamma_mu of the 3/2+ level into each fed level's pair come from the input widths,
Gamma = 2 P_gamma gamma~^2 / N with P_gamma = (|E_gamma|/hbar c)^3 at the level energy and N common to the level's
photon channels: gamma_4/gamma_3 = sign sqrt(Gamma_4 P_3 / (Gamma_3 P_4)).

  verify.py DIR   (DIR/<model>/output/AZUREOut_aa=1_R=3.extrap for each model)
"""
import math
import os
import sys

import numpy as np
from scipy.integrate import quad

HBARC, UCONV = 197.3269804, 931.49410242
M_N, M_A = 1.0086649159, 4.00260325413
MU = M_N * M_A / (M_N + M_A) * UCONV
A_RAD = 3.0
THR = -0.735          # n + 4He threshold, E_x of 5He
SEP_DT = 16.8543      # d + t threshold
E_IN = 16.9355        # the 3/2+ level
LEVELS = [(1.27, 1.5), (26.8543, -40.0)]   # the 1/2- group: E_x (MeV), observed n+4He width (MeV), sign = amplitude's
E_FINAL = 1.27
W = 3.0               # line_window (MeV)
FEED = {"bg_feed_p": 3.0, "bg_feed_m": -3.0}   # the photon width (eV) into pair 4 (the pole); pair 3: 1.0 eV


def rho(e):
    return math.sqrt(2.0 * MU * e) / HBARC * A_RAD


def channel(e):
    """F, G, P, S of l = 1 neutral at E (MeV above threshold)."""
    r = rho(e)
    F = math.sin(r) / r - math.cos(r)
    G = math.cos(r) / r + math.sin(r)
    return F, G, r**3 / (1 + r * r), -1.0 / (1 + r * r)


def dS(e):  # dS/dE
    r = rho(e)
    return 2 * r / (1 + r * r) ** 2 * r / (2 * e)


def brune_amplitude(ex, width):
    e = ex - THR
    _, _, P, _ = channel(e)
    q = abs(width) / (2 * P)
    return math.copysign(math.sqrt(q / (1 - q * dS(e))), width)


def observed_amplitude(ex, width):
    _, _, P, _ = channel(ex - THR)
    return math.copysign(math.sqrt(abs(width) / (2 * P)), width)


def window(ecm):
    e_x_in = ecm + SEP_DT
    er = E_FINAL - THR
    lo, hi = max(er - W, 1e-3), min(er + W, e_x_in - THR - 1e-3)
    return e_x_in, er, lo, hi


def one_level_integrand(ef, e_x_in):
    er = E_FINAL - THR
    gt = observed_amplitude(*LEVELS[0])
    F, G, P, S = channel(ef)
    _, _, PR, SR = channel(er)
    g2 = gt * gt / (1 - gt * gt * dS(er))
    dR = math.atan2(P * g2, er - ef - g2 * (S - SR))
    d = dR - math.atan2(F, G)
    k = math.sqrt(2 * MU * ef) / HBARC
    s = math.sqrt(2 * MU * A_RAD) / HBARC
    amp = math.sqrt(2 * MU / (math.pi * HBARC**2 * k)) * (math.cos(d) * F + math.sin(d) * G) / (gt * s)
    eg = e_x_in - (THR + ef)
    return eg**3 * amp**2


def group_integrand(ef, e_x_in, c, levels):
    F, G, P, S = channel(ef)
    E = ef + THR
    n = len(levels)
    g = [brune_amplitude(*lv) for lv in levels]
    Sl = [channel(lv[0] - THR)[3] for lv in levels]
    M = np.zeros((n, n), complex)
    for m in range(n):
        for k in range(n):
            M[m, k] = -g[m] * g[k] * (S + 1j * P)
            if m == k:
                M[m, k] += levels[m][0] - E + g[m] ** 2 * Sl[m]
            else:
                Em, Ek = levels[m][0], levels[k][0]
                M[m, k] += g[m] * g[k] * (Sl[m] * (E - Ek) - Sl[k] * (E - Em)) / (Em - Ek)
    w = np.linalg.solve(M, np.array(g, complex))
    norm = [math.sqrt(1 + g[m] ** 2 * dS(levels[m][0] - THR)) for m in range(n)]
    t = sum(c[m] * norm[m] * w[m] for m in range(n))
    eg = e_x_in - (THR + ef)
    return eg**3 * P * abs(t) ** 2 / math.pi


def integrate(f, lo, hi, er):
    pts = [p for p in (er - 0.5, er, er + 0.5) if lo < p < hi]
    return quad(f, lo, hi, points=pts, epsabs=0.0, epsrel=1e-11, limit=400)[0]


def photon_ratio(width4):
    p3 = abs(E_IN - E_FINAL) ** 3
    p4 = abs(E_IN - LEVELS[1][0]) ** 3
    return math.copysign(math.sqrt(abs(width4) / 1.0 * p3 / p4), width4)


def truth(name, ecm):
    e_x_in, er, lo, hi = window(ecm)
    one = integrate(lambda ef: one_level_integrand(ef, e_x_in), lo, hi, er)
    if name in ("one_group",):
        val = integrate(lambda ef: group_integrand(ef, e_x_in, [1.0], LEVELS[:1]), lo, hi, er)
    elif name == "bg_level":
        val = one
    elif name == "bg_group":
        val = integrate(lambda ef: group_integrand(ef, e_x_in, [1.0, 0.0], LEVELS), lo, hi, er)
    else:
        val = integrate(lambda ef: group_integrand(ef, e_x_in, [1.0, photon_ratio(FEED[name])], LEVELS), lo, hi, er)
    return val / one


def read(path):
    rows = []
    for line in open(path):
        f = line.split()
        if len(f) >= 4 and not line.lstrip().startswith("#"):
            try:
                rows.append((float(f[0]), float(f[3])))
            except ValueError:
                pass
    return rows


def main(work):
    failures = 0
    base = read(os.path.join(work, "one_level", "output", "AZUREOut_aa=1_R=3.extrap"))
    for name in ("one_group", "bg_level", "bg_group", "bg_feed_p", "bg_feed_m"):
        rows = read(os.path.join(work, name, "output", "AZUREOut_aa=1_R=3.extrap"))
        if len(rows) != len(base) or not rows:
            print(f"  FAIL  {name}: {len(rows)} points against {len(base)}")
            failures += 1
            continue
        tol = 1e-9 if name in ("one_group", "bg_level") else 2e-5
        worst, shown = 0.0, []
        for (ecm, sig), (ecm0, sig0) in zip(rows, base):
            r_engine = sig / sig0
            r_truth = truth(name, ecm)
            worst = max(worst, abs(r_engine / r_truth - 1))
            shown.append(f"{r_engine:.6g}/{r_truth:.6g}")
        status = "ok  " if worst <= tol else "FAIL"
        failures += worst > tol
        print(f"  {status}  {name}: sigma / one-level = {', '.join(shown)} (engine/truth), worst {worst:.1e} (tol {tol:.0e})")
    return failures


if __name__ == "__main__":
    sys.exit(min(main(sys.argv[1]), 100))
