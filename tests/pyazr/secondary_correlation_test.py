#!/usr/bin/env python3
"""Session.secondary_correlation: the primary's dsigma/dOmega and the spin state of the residual nucleus B.

On the single-level models of tests/secondary_particle (13C + alpha in 17O at the level energy; exit n + 16O(6.13,
3-) for spin2_plus and spin2_multil, alpha + 13C(3.68, 3/2-) for mixing):

  (a) dsigma/dOmega of the door at the primary angles = the engine's differential cross section of the same reaction
      (the models' *_part data sets), to 1e-8 relative;
  (b) B's density matrix at three primary angles = one rebuilt here from jpi_block's T-matrix with Seyler's Eq. (4)
      in the particles' projections, the light particle first in a channel spin and the channels coupled (l s)J as
      in the engine's UPOS tensors (own Clebsch-Gordan coefficients and spherical harmonics; nothing of the
      amplitude matrix of the engine, which couples (s l)J), off-diagonal elements included;
  (c) the tensors are those of that density matrix: W(Omega_c) = sum t_kq R_k sqrt(4 pi/(2k+1)) Y_kq(Omega_c) equals
      the substate sum sum_{M M' sigma} rho(M, M') A_M A_M'^* (A_M = sum_m (l m s sigma | J M) Y_lm) at directions
      off the xz plane, for the decays of the models' secondary_particle fields;
  (d) dsigma/dOmega_b W integrated over the primary direction (Gauss-Legendre in cos theta_b; only q = 0 survives the
      phi_b integral) / sigma = the secondary_particle angular distribution of tests/secondary_particle/expected (a
      substate sum of make_expected.py), to 1e-8.

Run from anywhere:  python3 tests/pyazr/secondary_correlation_test.py
"""
import math
import os
import shutil
import sys
import tempfile
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
SUITE = os.path.join(ROOT, "tests", "secondary_particle")

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


try:
    import pyazr  # noqa: E402
except ImportError as exc:
    print(f"SKIP: pyazr not importable ({exc})")
    sys.exit(77)


# ---- angular momentum, by the Racah formulas (no sympy, no scipy) -----------------------------------------------
def _f(x):
    return math.factorial(int(round(x)))


def cg(j1, m1, j2, m2, J, M):
    """(j1 m1 j2 m2 | J M)."""
    if abs(m1 + m2 - M) > 1e-9 or not abs(j1 - j2) <= J <= j1 + j2 or abs(m1) > j1 or abs(m2) > j2 or abs(M) > J:
        return 0.0
    for v in (j1 + m1, j2 + m2, J + M, j1 + j2 + J):
        if abs(v - round(v)) > 1e-9:
            return 0.0
    pre = math.sqrt((2 * J + 1) * _f(J + j1 - j2) * _f(J - j1 + j2) * _f(j1 + j2 - J) / _f(j1 + j2 + J + 1))
    pre *= math.sqrt(_f(J + M) * _f(J - M) * _f(j1 - m1) * _f(j1 + m1) * _f(j2 - m2) * _f(j2 + m2))
    s = 0.0
    for k in range(0, int(round(j1 + j2 + J)) + 1):
        a = [k, j1 + j2 - J - k, j1 - m1 - k, j2 + m2 - k, J - j2 + m1 + k, J - j1 - m2 + k]
        if min(a) < -1e-9:
            continue
        s += (-1) ** k / np.prod([_f(x) for x in a])
    return pre * s


def racah_w(a, b, c, d, e, f):
    """W(a b c d; e f)."""
    def tri(x, y, z):
        if not abs(x - y) <= z <= x + y or abs((x + y + z) - round(x + y + z)) > 1e-9:
            return None
        return _f(x + y - z) * _f(x - y + z) * _f(-x + y + z) / _f(x + y + z + 1)
    t = [tri(a, b, e), tri(c, d, e), tri(a, c, f), tri(b, d, f)]
    if any(v is None for v in t):
        return 0.0
    s = 0.0
    for k in range(0, int(round(a + b + c + d)) + 2):
        den = [k - a - b - e, k - c - d - e, k - a - c - f, k - b - d - f, a + b + c + d - k, a + d + e + f - k,
               b + c + e + f - k]
        if min(den) < -1e-9:
            continue
        s += (-1) ** int(round(k + a + b + c + d)) * _f(k + 1) / np.prod([_f(x) for x in den])
    return math.sqrt(np.prod(t)) * s


def rk(J, l, lp, s, k):
    """The particle radiation parameter of the secondary_particle data kind."""
    return math.sqrt((2 * J + 1) * (2 * l + 1) * (2 * lp + 1)) * (-1) ** int(round(J - s + l - lp + k)) \
        * cg(lp, 0, l, 0, k, 0) * racah_w(l, lp, J, J, k, s)


def ylm(l, m, theta, phi):
    """Y_lm with the Condon-Shortley phase."""
    am = abs(m)
    x = math.cos(theta)
    # P_l^|m|(x) by the upward recurrence
    pmm = 1.0
    if am > 0:
        somx2 = math.sqrt(max(0.0, 1 - x * x))
        fact = 1.0
        for _ in range(am):
            pmm *= -fact * somx2
            fact += 2.0
    if l == am:
        plm = pmm
    else:
        pmmp1 = x * (2 * am + 1) * pmm
        if l == am + 1:
            plm = pmmp1
        else:
            for ll in range(am + 2, l + 1):
                pll = (x * (2 * ll - 1) * pmmp1 - (ll + am - 1) * pmm) / (ll - am)
                pmm, pmmp1 = pmmp1, pll
            plm = pmmp1
    norm = math.sqrt((2 * l + 1) / (4 * math.pi) * _f(l - am) / _f(l + am))
    y = norm * plm * complex(math.cos(am * phi), math.sin(am * phi))
    return y if m >= 0 else (-1) ** am * y.conjugate()


def projections(j):
    return [j - i for i in range(int(round(2 * j)) + 1)]


# ---- the models --------------------------------------------------------------------------------------------------
# name: exit key, B's spin, the secondary decay (l, s, delta) of the model's secondary_particle field
MODELS = {"spin2_plus": (5, 3.0, (3, 0.0, 0.0)), "spin2_multil": (5, 3.0, (2, 1.0, 0.4)),
          "mixing": (6, 1.5, (1, 0.5, 0.0))}
E_X = 11.0
ENTRANCE = 2  # alpha + 13C


def seyler_density(s, jb, jB, ja, jA, theta):
    """B's density matrix at the primary angle theta (rad) from jpi_block's T-matrix, Seyler Eq. (4) in the
    particles' projections (light first in both channel spins, channels (l s)J), normalized to trace 1."""
    blocks = []
    for jg in range(1, 40):
        try:
            blk = s.jpi_block(jg, [E_X])
        except ValueError:
            break
        blocks.append(blk)
    F = {}
    for blk in blocks:
        J = blk["J"]
        ch = {c["channel"]: c for c in blk["channels"]}
        for el in blk["elements"]:
            for c_in, c_out in ((el["channel"], el["channel_out"]), (el["channel_out"], el["channel"])):
                a, b = ch[c_in], ch[c_out]
                if a["pair"] != ENTRANCE or b["pair"] != EXIT or (c_in == c_out):
                    continue
                T = complex(el["T_re"][0], el["T_im"][0])
                if not np.isfinite(T.real):
                    continue
                l, sc, lp, sp = a["l"], a["s"], b["l"], b["s"]
                for ma in projections(ja):
                    for mA in projections(jA):
                        v = ma + mA
                        c1 = cg(ja, ma, jA, mA, sc, v) * cg(l, 0, sc, v, J, v)
                        if c1 == 0.0:
                            continue
                        for mb in projections(jb):
                            for mB in projections(jB):
                                vp = mb + mB
                                mu = v - vp
                                if abs(mu) > lp:
                                    continue
                                c2 = cg(jb, mb, jB, mB, sp, vp) * cg(lp, mu, sp, vp, J, v)
                                if c2 == 0.0:
                                    continue
                                key = (mb, mB, ma, mA)
                                F[key] = F.get(key, 0) + 1j * math.sqrt(2 * l + 1) * c1 * c2 * T * \
                                    ylm(lp, int(round(mu)), theta, 0.0)
    d = int(round(2 * jB + 1))
    rho = np.zeros((d, d), complex)
    for i, M in enumerate(projections(jB)):
        for k, Mp in enumerate(projections(jB)):
            for mb in projections(jb):
                for ma in projections(ja):
                    for mA in projections(jA):
                        rho[i, k] += F.get((mb, M, ma, mA), 0) * np.conj(F.get((mb, Mp, ma, mA), 0))
    return rho / np.trace(rho).real


tmp = tempfile.mkdtemp(prefix="secondary_correlation_")
try:
    for sub_dir in ("output", "checks"):
        os.makedirs(os.path.join(tmp, sub_dir))
    shutil.copytree(os.path.join(SUITE, "models", "data"), os.path.join(tmp, "data"))
    for name, (EXIT, JB, (l, sdec, delta)) in MODELS.items():
        print(f"== {name}")
        shutil.copy(os.path.join(SUITE, "models", name + ".azr"), tmp)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with pyazr.Session(os.path.join(tmp, name + ".azr")) as s:
                ev = s.evaluate(s.parameters.x0)
                upos, sigma, part = (np.asarray(ev.data[i].model, float) for i in range(3))
                angles = np.arange(0.0, 181.0, 15.0)
                r = s.secondary_correlation(ENTRANCE, EXIT, E_X, angles)
                # (a)
                dev = np.max(np.abs(r["dsigma_domega"] / part - 1.0))
                check(f"(a) {name}: dsigma/dOmega_b = the engine's differential cross section (max rel. {dev:.1e})",
                      dev < 1e-8, f"{r['dsigma_domega'][:3]} vs {part[:3]}")
                d = int(round(2 * r["J"] + 1))
                check(f"{name}: J of B", abs(r["J"] - JB) < 1e-12, str(r["J"]))
                # (b)
                spins = {"spin2_plus": (0.5, 3.0), "spin2_multil": (0.5, 3.0), "mixing": (0.0, 1.5)}[name]
                worst = 0.0
                for t in (2, 5, 9):
                    rho = (np.asarray(r["rho_re"][t]) + 1j * np.asarray(r["rho_im"][t])).reshape(d, d)
                    ref = seyler_density(s, spins[0], spins[1], 0.0, 0.5, math.radians(angles[t]))
                    worst = max(worst, np.max(np.abs(rho - ref)))
                check(f"(b) {name}: B's density matrix = Seyler's amplitudes from jpi_block's T (max {worst:.1e})",
                      worst < 1e-10, f"{worst}")
                # (c)
                worst = 0.0
                for t in (3, 7):
                    rho = (np.asarray(r["rho_re"][t]) + 1j * np.asarray(r["rho_im"][t])).reshape(d, d)
                    tk = np.asarray(r["tensors_re"][t]) + 1j * np.asarray(r["tensors_im"][t])
                    for th, ph in ((0.4, 0.9), (1.7, -2.1), (2.6, 2.8)):
                        w_sub = 0.0
                        for sig in projections(sdec):
                            amp = np.zeros(d, complex)
                            for i, M in enumerate(projections(JB)):
                                for ll, cl in ((l, 1.0), (l + 2, delta)):
                                    if cl != 0.0 and abs(M - sig) <= ll:
                                        amp[i] += cl * cg(ll, M - sig, sdec, sig, JB, M) * \
                                            ylm(ll, int(round(M - sig)), th, ph)
                            w_sub += np.real(amp @ rho @ amp.conj())
                        w_sub *= 4 * math.pi / (1 + delta ** 2)
                        w_t = 0.0
                        for k in range(0, d):
                            R = rk(JB, l, l, sdec, k)
                            if delta:
                                R = (R + 2 * delta * rk(JB, l, l + 2, sdec, k) + delta ** 2 * rk(JB, l + 2, l + 2, sdec, k)) \
                                    / (1 + delta ** 2)
                            for q in range(-k, k + 1):
                                w_t += tk[k * k + q + k] * R * math.sqrt(4 * math.pi / (2 * k + 1)) * ylm(k, q, th, ph)
                        worst = max(worst, abs(w_t - w_sub), abs(complex(w_t).imag))
                check(f"(c) {name}: W(Omega_c) from the tensors = the substate sum off the xz plane (max {worst:.1e})",
                      worst < 1e-10, f"{worst}")
                # (d)
                x, wgt = np.polynomial.legendre.leggauss(48)
                rg = s.secondary_correlation(ENTRANCE, EXIT, E_X, np.degrees(np.arccos(x)))
                ds = np.asarray(rg["dsigma_domega"])
                sig_tot = 2 * math.pi * np.sum(wgt * ds)
                tk0 = [2 * math.pi * np.sum(wgt * ds * np.asarray(rg["tensors_re"])[:, k * k + k]) / sig_tot
                       for k in range(d)]
                exp = np.loadtxt(os.path.join(SUITE, "expected", name + ".dat"))
                w = np.zeros(len(exp))
                for k in range(d):
                    R = rk(JB, l, l, sdec, k)
                    if delta:
                        R = (R + 2 * delta * rk(JB, l, l + 2, sdec, k) + delta ** 2 * rk(JB, l + 2, l + 2, sdec, k)) \
                            / (1 + delta ** 2)
                    w += tk0[k] * R * np.polynomial.legendre.legval(np.cos(np.radians(exp[:, 0])), [0] * k + [1])
                dev = np.max(np.abs(w / exp[:, 1] - 1.0))
                check(f"(d) {name}: integrated over the primary, = the secondary_particle distribution (max rel. {dev:.1e})",
                      dev < 1e-8, f"{w[:3]} vs {exp[:3, 1]}")
                dev = abs(sig_tot / sigma[0] - 1.0)
                check(f"(d) {name}: the integral of dsigma/dOmega_b = the angle-integrated sigma (rel. {dev:.1e})",
                      dev < 1e-8, f"{sig_tot} vs {sigma[0]}")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

if failures:
    print(f"FAIL: {len(failures)} check(s): {failures}")
    sys.exit(1)
print("ok")
