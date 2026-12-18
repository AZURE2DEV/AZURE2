#!/usr/bin/env python3
"""The capture spin observables of models/spin1.azr against a magnetic-substate calculation.

The model: a neutral spin-1 projectile (mass 2.0141) on a spin-1/2- target (15.0001), three levels with l = 1 that
decay by E1 to a 1/2- final state: A (3/2+, channel spin 1/2), B (3/2+, channel spin 3/2) and C (1/2+, channel spin
3/2).  No level shares a particle channel with another, so (Brune parametrization) each pathway's amplitude is
  T(E) = gamma_s gamma_gamma / D,  D = E_lambda - E - gamma_s^2 [S(E) - S(E_lambda)] - i gamma_s^2 P(E),
with the amplitudes from the model's observed widths (Gamma = 2 P gamma^2 / (1 + gamma^2 S'), checked against the
6 digits of parameters.out) and the closed-form neutral l = 1 functions S = -1/(1 + rho^2), P = rho^3/(1 + rho^2).  Every other factor (i^l, the hard-sphere phase of l = 1, the E1 photon
penetrability to the one final state, the normalisation) is common to the three pathways and drops out of every
ratio below.

The observables are then formed from the amplitude in magnetic substates, as in tests/capture_ay_coupling/verify.py
(Lane and Thomas, the channel spin coupled LIGHT PARTICLE FIRST):
  F(m_f lambda; m_x m_a) = sum_s <x m_x a m_a|s nu> A(s nu, m_f, lambda),
  A(s nu, m_f, lambda) = sum over pathways of channel spin s of
      i sqrt(pi) sqrt(2l+1) <s nu l 0|J nu> <I_f m_f L mu|J nu> T sqrt((2L+1)/4pi) d^L_{mu lambda}(theta) / sqrt2,
and O = Re(c Tr(F (A x 1) F^dagger)) / Tr(F F^dagger) for the beam operator A (Madison: S_y / x, tau_kq with
<x m'|tau_kq|x m> = sqrt(2k+1) <x m k q|x m'>, the Cartesian (3/2)(S_i S_j + S_j S_i) - 2 delta_ij), c = i for iT.
Nothing of Seyler and Weller's sums is used here.

  python3 verify.py WORKDIR   (WORKDIR/output/AZUREOut_aa=1_R=2.extrap and WORKDIR/output/parameters.out)
"""
import os
import re
import sys
from math import cos, factorial, pi, sin, sqrt

import numpy as np
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan


class M:
    """The numbers of models/spin1.azr the reference needs (change them with the model's records)."""
    MX, MA = 2.0141, 15.0001               # masses of the projectile and the target (u)
    X, A, IF = 1.0, 0.5, 0.5               # spins of the projectile, the target and the final state
    S_N = 2.491                            # projectile separation energy (MeV)
    RADIUS = 4.5                           # channel radius (fm)
    # (J, E_x, channel spin, particle width, photon width; widths in MeV, with the amplitude's sign) of A, B, C
    LEVELS = [(1.5, 3.491, 0.5, 0.150, 1.0e-9), (1.5, 3.791, 1.5, -0.120, 1.0e-9), (0.5, 3.691, 1.5, 0.100, -0.8e-9)]
    # the extrapolations in their order (models/spin1.azr), each: operator, c, and the matrix's name
    OPERATORS = ["b:y", "b:iT11", "b:T20", "b:T21", "b:T22", "b:yy", "b:xx", "b:zz", "b:xz"]


HBARC, UCONV = 197.3269804, 931.49410242   # include/Constants.h


def R(x):
    return Rational(int(round(2 * x)), 2)


def CG(j1, m1, j2, m2, J, Mm):
    try:
        return float(clebsch_gordan(R(j1), R(j2), R(J), R(m1), R(m2), R(Mm)))
    except ValueError:
        return 0.0


def dsmall(j, mp, m, beta):
    """Wigner d^j_{mp m}(beta)."""
    j2 = int(round(2 * j))
    jpm, jmm, jpmp, jmmp = (int(round(j + m)), int(round(j - m)), int(round(j + mp)), int(round(j - mp)))
    pref = sqrt(factorial(jpmp) * factorial(jmmp) * factorial(jpm) * factorial(jmm))
    mpm = int(round(mp - m))
    res = 0.0
    for k in range(0, j2 + 1):
        a, b, c, d = jpm - k, k, jmmp - k, k + mpm
        if min(a, b, c, d) < 0:
            continue
        res += ((-1) ** (k + mpm) * cos(beta / 2) ** (2 * j - 2 * k - mpm) * sin(beta / 2) ** (2 * k + mpm)
                / (factorial(a) * factorial(b) * factorial(c) * factorial(d)))
    return pref * res


def mrange(j):
    return [-j + i for i in range(int(round(2 * j)) + 1)]


def spin_matrices(j):
    """S_x, S_y, S_z in the basis m = -j .. j."""
    ms = mrange(j)
    n = len(ms)
    sp = np.zeros((n, n), complex)
    for i, m in enumerate(ms[:-1]):
        sp[i + 1, i] = sqrt(j * (j + 1) - m * (m + 1))
    sm = sp.conj().T
    return (sp + sm) / 2, (sp - sm) / 2j, np.diag(ms).astype(complex)


def tau(j, k, q):
    ms = mrange(j)
    t = np.zeros((len(ms), len(ms)), complex)
    for c, m in enumerate(ms):
        for r, mp in enumerate(ms):
            t[r, c] = sqrt(2 * k + 1) * CG(j, m, k, q, j, mp)
    return t


def beam_operator(op, x):
    """(c, matrix) of a beam operator token."""
    sx, sy, sz = spin_matrices(x)
    s = {"x": sx, "y": sy, "z": sz}
    name = op.split(":")[1]
    if name in s:
        return 1.0, s[name] / x
    if name.startswith("iT") or name.startswith("T"):
        c = 1j if name.startswith("i") else 1.0
        k, q = int(name[-2]), int(name[-1])
        return c, tau(x, k, q)
    a, b = s[name[0]], s[name[1]]
    return 1.0, 1.5 * (a @ b + b @ a) - (2.0 * np.eye(len(a)) if name[0] == name[1] else 0.0)


def amplitude_matrix(paths, theta):
    """F(m_f lambda; m_x m_a), rows m_f then lambda = +1, -1; columns m_x then m_a."""
    sins = sorted({p["s"] for p in paths})
    mx, ma, mf = mrange(M.X), mrange(M.A), mrange(M.IF)

    def A(s, nu, m_f, lam):
        out = 0j
        for p in paths:
            if p["s"] != s:
                continue
            mu = nu - m_f
            J, l, L = p["J"], p["l"], p["L"]
            if abs(mu) > L or abs(nu) > J:
                continue
            out += (1j * sqrt(pi) * sqrt(2 * l + 1) * CG(s, nu, l, 0, J, nu) * CG(M.IF, m_f, L, mu, J, nu) * p["T"]
                    * sqrt((2 * L + 1) / (4 * pi)) * dsmall(L, mu, lam, theta) / sqrt(2))
        return out

    F = np.zeros((2 * len(mf), len(mx) * len(ma)), complex)
    for i, m_f in enumerate(mf):
        for il, lam in enumerate((1, -1)):
            for ix, m_x in enumerate(mx):
                for ia, m_a in enumerate(ma):
                    nu = m_x + m_a
                    F[2 * i + il, ix * len(ma) + ia] = sum(CG(M.X, m_x, M.A, m_a, s, nu) * A(s, nu, m_f, lam)
                                                          for s in sins if abs(nu) <= s)
    return F


def observable(F, op):
    c, a = beam_operator(op, M.X)
    full = np.kron(a, np.eye(int(round(2 * M.A + 1))))
    return float(np.real(c * np.trace(F @ full @ F.conj().T)) / np.real(np.trace(F @ F.conj().T)))


def read_gammas(path):
    """{(J, E_level, R, s): g_int} from parameters.out."""
    out, level = {}, None
    for line in open(path):
        m = re.match(r"\s*J =\s*([0-9.]+)([+-])\s+E_level =\s*([0-9.]+)", line)
        if m:
            level = (float(m.group(1)), float(m.group(3)))
            continue
        m = re.match(r"\s*R =\s*(\d+)\s+[lL] =\s*(\S+)\s+s =\s*([0-9.]+).*?g_int =\s*(-?[0-9.]+)", line)
        if m and level:
            out[(level[0], level[1], int(m.group(1)), float(m.group(3)))] = float(m.group(4))
    return out


def neutral_l1(e_cm):
    mu = M.MX * M.MA / (M.MX + M.MA)
    k = sqrt(2.0 * mu * UCONV * e_cm) / HBARC
    rho = k * M.RADIUS
    return -1.0 / (1.0 + rho * rho), rho ** 3 / (1.0 + rho * rho)


def neutral_l1_dS(e_cm):
    """dS/dE of the neutral l = 1 shift: S = -1/(1 + rho^2), drho/dE = rho/(2E)."""
    s, _ = neutral_l1(e_cm)
    rho2 = 1.0 / -s - 1.0
    return 2.0 * rho2 / (1.0 + rho2) ** 2 / (2.0 * e_cm)


def reduced_widths(e_level, width_mev, gamma_mev, e_gamma):
    """The Brune amplitudes of a level with one particle channel from its observed widths: the particle one from
    Gamma = 2 P g^2 / (1 + g^2 S'), the photon one from Gamma_gamma = 2 P_gamma g_gamma^2 / (1 + g^2 S') with
    P_gamma = E_gamma^3 (E1; its constant is common to the three levels and drops out).  Signs from the widths."""
    _, p = neutral_l1(e_level)
    ds = neutral_l1_dS(e_level)
    g2 = abs(width_mev) / (2.0 * p - abs(width_mev) * ds)
    gg2 = abs(gamma_mev) * (1.0 + g2 * ds) / (2.0 * e_gamma ** 3)
    return np.copysign(sqrt(g2), width_mev), np.copysign(sqrt(gg2), gamma_mev)


def amplitude(e_cm, e_level, g_n, g_gam):
    s_e, p_e = neutral_l1(e_cm)
    s_l, _ = neutral_l1(e_level)
    d = (e_level - e_cm) - g_n * g_n * (s_e - s_l) - 1j * g_n * g_n * p_e
    return g_n * g_gam / d


def blocks(path):
    """The extrapolation's segments: blocks of rows separated by blank lines."""
    out, cur = [], []
    for line in open(path):
        if line.strip():
            cur.append([float(v) for v in line.split()])
        elif cur:
            out.append(np.array(cur))
            cur = []
    if cur:
        out.append(np.array(cur))
    return out


def main(work):
    failures = 0
    # the amplitudes from the model's widths; parameters.out (6 digits) must agree with them
    g = read_gammas(os.path.join(work, "output", "parameters.out"))
    pars = []
    for J, ex, s, width, gamma in M.LEVELS:
        gn, gg = reduced_widths(ex - M.S_N, width, gamma, ex)
        printed = g.get((J, round(ex, 4), 1, s))
        if printed is None or abs(printed - gn) > 1e-6 * max(1.0, abs(gn)) + 5e-7:
            print(f"  FAIL  level {J} at {ex}: particle amplitude {gn:.7f} from the width, parameters.out {printed}")
            return 1
        pars.append((J, ex - M.S_N, s, gn, gg))
    ratio = [p[4] / g[(p[0], round(p[1] + M.S_N, 4), 2, M.IF)] for p in pars]
    if max(ratio) - min(ratio) > 1e-4 * abs(ratio[0]):
        print(f"  FAIL  photon amplitudes not proportional to parameters.out's: {ratio}")
        return 1
    segs = blocks(os.path.join(work, "output", "AZUREOut_aa=1_R=2.extrap"))
    if len(segs) != len(M.OPERATORS):
        print(f"  FAIL  {len(segs)} extrapolation blocks, expected {len(M.OPERATORS)}")
        return 1
    for op, rows in zip(M.OPERATORS, segs):
        worst, biggest = 0.0, 0.0
        for e_cm, theta_deg, value in rows[:, [0, 2, 3]]:
            paths = [dict(J=J, s=s, l=1, L=1, T=amplitude(e_cm, el, gn, gg)) for J, el, s, gn, gg in pars]
            truth = observable(amplitude_matrix(paths, np.radians(theta_deg)), op)
            worst = max(worst, abs(value - truth))
            biggest = max(biggest, abs(truth))
        line = f"{op:7s} {len(rows)} points, |O| up to {biggest:.4f}, worst |engine - truth| {worst:.2e}"
        if biggest < 0.05:
            print(f"  FAIL  {line}: the check is vacuous"); failures += 1
        elif worst <= 1e-8:
            print(f"  ok    {line}")
        else:
            print(f"  FAIL  {line} (> 1e-8)"); failures += 1
    return failures


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
