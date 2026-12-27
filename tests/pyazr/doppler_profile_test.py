#!/usr/bin/env python3
"""pyazr.doppler_profile: the Doppler-broadened profile of the gamma ray of a recoiling residual nucleus.

Models written here (no project files): 12C(alpha, alpha')12C(4.44, 2+) in 16O, spin-0 particles, and
15N(p, alpha1)12C(4.44) with its two entrance channel spins; the 4.44 MeV E2 gamma ray to the 0+ ground state.

  (a) detector at 0 deg, one level J^pi = 1-, 3-, 4+ decaying by the orbital angular momentum l': the correlation over
      the primary's angle is |Y_{l' 1}(theta)|^2 (only the substates M = +-1 of the 2+ state radiate along the beam),
      its Legendre coefficients are those of that function, and without a resolution the profile is that function of
      the gamma-ray energy; a 2+ level decaying by l' = 0 gives nothing at 0 deg (Ophel et al. 1971, sect. 4.4);
  (b) detector at 45 and 90 deg, one 3- level: the folded profile against a calculation written here from the
      amplitudes (l' -M 2 M | J 0) Y_{l' -M} of the alpha particle and the radiation pattern |Q n|^2 - |n.Q n|^2 of
      the quadrupole tensor Q of the 2+ state (no rotation matrices, no density matrix of the engine);
  (c) two interfering levels (3- and 1-), and 15N + p with two channel spins: the profile's integral at each detector
      angle is the engine's secondary_gamma data set at that angle, and summed over the photon's directions it is
      the reaction's cross section;
  (d) the kinematic limits of the line against the two-body velocities computed here.

Run from anywhere:  python3 tests/pyazr/doppler_profile_test.py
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
failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


try:
    import pyazr  # noqa: E402
    from pyazr import doppler_profile as dp  # noqa: E402
except ImportError as exc:
    print(f"SKIP: pyazr not importable ({exc})")
    sys.exit(77)

EG, AMU = 4.43982, 931.49410242
HEAD = """<config>
true #Perform A-Matrix Calculation
output/ #Full Path to Output Directory
checks/ #Full Path to Checks Directory
none #Compond Nucleus Check
none #Boundary Condition Check
none #Data Check
none #Lo-Matrix and Penetrability Check
none #Legendre Polynomial Check
none #Coulomb Amplitudes Check
none #Reaction Pathway Check
none #Angular Distributions Check
format=3
</config>
<levels>
"""
TAIL = """
</levels>
<data>
dataset gam
    reaction       {reaction}
    quantity       dsigma_domega
    unit           b/sr
    secondary_gamma L 2 Ic 0 delta 0
    file           data/gam.dat
    columns        E_lab[MeV] theta_cm[deg] value error
    energy_window  0.1 20 MeV
    angle_window   0 180 deg
    norm           1 fixed
</data>
<extrapolations>
</extrapolations>
<targets>
</targets>
"""
ANGLES = (0.0, 30.0, 45.0, 90.0, 135.0)


def c12_level(J, pi, ex, l, lp, g_in=50000.0, g_out=50000.0):
    """One level of 16O with alpha + 12C(g.s.) in l and alpha + 12C(4.44, 2+) in l', channel spin 2."""
    tail = "2  6  7.16192  7.16192  0  0  0.0  0  5.4  0  0  0"
    return (f"{J}  {pi}  {ex}  1  1  1  0  {2 * l}  1  1  1  {g_in}  0  1  0  1  0  4.0026  12.0  {tail}\n"
            f"{J}  {pi}  {ex}  1  1  2  4  {2 * lp}  1  1  1  {g_out}  0  1  2  1  {EG}  4.0026  12.0  {tail}\n")


def n15_level():
    """A 2- level of 16O: p + 15N in l = 2 with channel spins 1 and 0, alpha + 12C(4.44) in l' = 1 and 3."""
    p = "0.5  1  0.5  -1  0  1.00783  15.0001  1  7  7.16192  12.1276  0  0  0.0  0  5.0  0  0  0"
    a = f"0  1  2  1  {EG}  4.0026  12.0  2  6  7.16192  7.16192  0  0  0.0  0  5.4  0  0  0"
    return (f"2  -1  12.97  1  1  1  2  4  1  1  1  2000.0  {p}\n2  -1  12.97  1  1  1  0  4  1  1  1  -900.0  {p}\n"
            f"2  -1  12.97  1  1  2  4  2  1  1  1  3000.0  {a}\n2  -1  12.97  1  1  2  4  6  1  1  1  100.0  {a}\n")


def write(tmp, name, levels, reaction, e_lab):
    with open(os.path.join(tmp, "data", "gam.dat"), "w") as f:
        for t in ANGLES:
            f.write(f"{e_lab} {t} 1.0 0.1\n")
    path = os.path.join(tmp, name + ".azr")
    with open(path, "w") as f:
        f.write(HEAD + levels + TAIL.format(reaction=reaction))
    return path


# ---- independent angular momentum (Racah formula; Y_lm from derivatives of the Legendre polynomial) ----------------
def _f(x):
    return math.factorial(int(round(x)))


def cg(j1, m1, j2, m2, J, M):
    if abs(m1 + m2 - M) > 1e-9 or not abs(j1 - j2) <= J <= j1 + j2 or abs(m1) > j1 or abs(m2) > j2 or abs(M) > J:
        return 0.0
    pre = math.sqrt((2 * J + 1) * _f(J + j1 - j2) * _f(J - j1 + j2) * _f(j1 + j2 - J) / _f(j1 + j2 + J + 1)
                    * _f(J + M) * _f(J - M) * _f(j1 - m1) * _f(j1 + m1) * _f(j2 - m2) * _f(j2 + m2))
    tot = 0.0
    for k in range(0, 60):
        t = (k, j1 + j2 - J - k, j1 - m1 - k, j2 + m2 - k, J - j2 + m1 + k, J - j1 - m2 + k)
        if min(t) < -1e-9:
            continue
        den = 1.0
        for v in t:
            den *= _f(v)
        tot += (-1.0) ** k / den
    return pre * tot


def ylm(l, m, x, phi=0.0):
    """Y_lm at cos(theta) = x (Condon-Shortley)."""
    am = abs(m)
    if am > l:
        return 0.0
    P = np.polynomial.legendre.Legendre.basis(l).deriv(am)(x) * (1.0 - x * x) ** (am / 2.0) * (-1.0) ** am
    y = math.sqrt((2 * l + 1) / (4 * math.pi) * _f(l - am) / _f(l + am)) * P * np.exp(1j * am * phi)
    return y if m >= 0 else (-1.0) ** am * np.conj(y)


def quadrupole_basis():
    """The five Cartesian tensors T^(M) = sum (1 mu 1 nu | 2 M) e_mu e_nu of a spin-2 state."""
    e = {1: np.array([-1.0, -1.0j, 0.0]) / math.sqrt(2.0), 0: np.array([0.0, 0.0, 1.0], complex),
         -1: np.array([1.0, -1.0j, 0.0]) / math.sqrt(2.0)}
    return {M: sum(cg(1, mu, 1, M - mu, 2, M) * np.outer(e[mu], e[M - mu]) for mu in (-1, 0, 1) if abs(M - mu) <= 1)
            for M in (2, 1, 0, -1, -2)}


def direct_profile(J, lp, td, e0, half, fwhm, energies, nx=96, nphi=192):
    """Folded profile (unit area) of a single level of spin J decaying by l' (spin-0 particles), detector at td."""
    T = quadrupole_basis()
    n = np.array([math.sin(td), 0.0, math.cos(td)])
    xs, ws = np.polynomial.legendre.leggauss(nx)
    sig = fwhm / 2.3548200450309493
    out = np.zeros_like(energies)
    for xb, wb in zip(xs, ws):
        sb = math.sqrt(1.0 - xb * xb)
        for k in range(nphi):
            ph = (k + 0.5) * 2.0 * math.pi / nphi
            Q = sum(cg(lp, -M, 2, M, J, 0) * ylm(lp, -M, xb, ph) * T[M] for M in (2, 1, 0, -1, -2))
            v = Q @ n
            w = (np.vdot(v, v).real - abs(n @ v) ** 2) * wb
            e = e0 + half * (-xb * math.cos(td) - sb * math.cos(ph) * math.sin(td))
            out += w * np.exp(-0.5 * ((energies - e) / sig) ** 2)
    return out / np.trapezoid(out, energies)


tmp = tempfile.mkdtemp(prefix="doppler_profile_")
try:
    for sub_dir in ("output", "checks", "data"):
        os.makedirs(os.path.join(tmp, sub_dir))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # ---- (a), (d): single levels at 0 deg
        for J, pi, l, lp in ((1, -1, 1, 1), (3, -1, 3, 1), (4, 1, 4, 2)):
            ex = 14.0
            with pyazr.Session(write(tmp, f"one_{J}", c12_level(J, pi, ex, l, lp), "12C(a,a)12C[4.43982]", 9.118)) as s:
                r = dp.doppler_profile(s, 1, 2, ex, EG, 2, 0.0)
                x, c = r["cos_theta"], r["correlation"]
                ref = np.abs(ylm(lp, 1, x)) ** 2
                dev = np.max(np.abs(c / c.max() - ref / ref.max()))
                check(f"(a) J = {J}, l' = {lp}: the correlation at 0 deg is |Y_(l' 1)|^2 (max {dev:.1e})", dev < 1e-10)
                gx, gw = np.polynomial.legendre.leggauss(40)
                yref = np.abs(ylm(lp, 1, gx)) ** 2
                bref = np.array([(2 * L + 1) / 2 * np.sum(gw * yref * np.polynomial.legendre.Legendre.basis(L)(gx))
                                 for L in range(len(r["b_L"]))])
                dev = np.max(np.abs(r["b_L"] - bref / bref[0]))
                check(f"(a) J = {J}: the Legendre coefficients b_L (max {dev:.1e})", dev < 1e-9, str(r["b_L"][:5]))
                e = r["E_gamma"]
                inside = (e > r["E_min"]) & (e < r["E_max"])
                xe = -(e[inside] - 0.5 * (r["E_min"] + r["E_max"])) / (0.5 * (r["E_max"] - r["E_min"]))
                shape = np.abs(ylm(lp, 1, xe)) ** 2
                p = r["profile"][inside]
                dev = np.max(np.abs(p / p.max() - shape / shape.max()))
                check(f"(a) J = {J}: the profile without a resolution is that function of E_gamma (max {dev:.1e})",
                      dev < 2e-3, str(dev))
                area = np.trapezoid(r["profile"], e)
                rel = area / r["dsigma_domega_gamma"] - 1
                check(f"(a) J = {J}: the profile's integral is dsigma/dOmega_gamma (rel. {rel:.1e})", abs(rel) < 2e-3)
                if J == 3:
                    # (d) two-body kinematics, written out here
                    ma, mA, mb, mB = 4.0026, 12.0, 4.0026, 12.0
                    ecm, ecmx = ex - 7.16192, ex - 7.16192 - EG
                    bcm = math.sqrt(2 * ma * AMU * ecm * (ma + mA) / mA) / ((ma + mA) * AMU)
                    bB = math.sqrt(2 * ecmx * mb * mB / (mb + mB) / AMU) / mB
                    check("(d) the kinematic limits of the line at 0 deg",
                          abs(r["E_min"] - EG * (1 + bcm - bB)) < 1e-9 and abs(r["E_max"] - EG * (1 + bcm + bB)) < 1e-9,
                          f"{r['E_min']} {r['E_max']} vs {EG * (1 + bcm - bB)} {EG * (1 + bcm + bB)}")
                    # ---- (b) off the beam axis
                    for det in (45.0, 90.0):
                        fw = 0.004
                        rr = dp.doppler_profile(s, 1, 2, ex, EG, 2, 0.0, detector_angle=det, resolution=fw, n_theta=96)
                        e = rr["E_gamma"]
                        mine = rr["profile"] / np.trapezoid(rr["profile"], e)
                        td = math.radians(det)
                        ref = direct_profile(3, 1, td, EG * (1 + bcm * math.cos(td)), EG * bB, fw, e)
                        dev = np.max(np.abs(mine - ref)) / ref.max()
                        check(f"(b) 3- level, detector at {det:g} deg: the folded profile = the amplitudes' "
                              f"(max {dev:.1e} of the peak)", dev < 1e-5, str(dev))
        with pyazr.Session(write(tmp, "two_plus", c12_level(2, 1, 14.0, 2, 0), "12C(a,a)12C[4.43982]", 9.118)) as s:
            r = dp.doppler_profile(s, 1, 2, 14.0, EG, 2, 0.0)
            # m = 0 only, so the pattern is sin^2 cos^2: it vanishes at 90 deg too and peaks at 45 deg
            r45 = dp.doppler_profile(s, 1, 2, 14.0, EG, 2, 0.0, detector_angle=45.0, n_theta=48)
            check("(a) a 2+ level decaying by l' = 0 gives no gamma ray at 0 deg",
                  r["dsigma_domega_gamma"] < 1e-12 * r45["dsigma_domega_gamma"],
                  f"{r['dsigma_domega_gamma']} against {r45['dsigma_domega_gamma']} at 45 deg")
        # ---- (c) interference and non-zero spins: against the engine's secondary_gamma data set and cross section
        cases = (("c12 3- + 1-", c12_level(3, -1, 14.0, 3, 1) + c12_level(1, -1, 14.3, 1, 3, 90000.0, 2000.0),
                  "12C(a,a)12C[4.43982]", 9.25, 14.1),
                 ("15N + p 2-", n15_level(), "15N(p,a)12C[4.43982]", 0.90, None))
        for name, levels, reaction, e_lab, ex in cases:
            with pyazr.Session(write(tmp, "c_" + name.split()[0], levels, reaction, e_lab)) as s:
                engine = np.asarray(s.evaluate(s.parameters.x0).data[0].model, float)
                if ex is None:
                    ex = 12.1276 + e_lab * 15.0001 / (15.0001 + 1.00783)
                else:
                    ex = 7.16192 + e_lab * 12.0 / 16.0026
                mine = np.array([dp.doppler_profile(s, 1, 2, ex, EG, 2, 0.0, detector_angle=t, n_theta=64)
                                 ["dsigma_domega_gamma"] for t in ANGLES])
                dev = np.max(np.abs(mine / engine - 1.0))
                check(f"(c) {name}: the profile's integral = the secondary_gamma data set at 5 angles "
                      f"(max rel. {dev:.1e})", dev < 1e-7, f"{mine} vs {engine}")
                gx, gw = np.polynomial.legendre.leggauss(8)
                tot = 2 * math.pi * sum(w * dp.doppler_profile(s, 1, 2, ex, EG, 2, 0.0, n_theta=64,
                                                               detector_angle=math.degrees(math.acos(v)))
                                        ["dsigma_domega_gamma"] for v, w in zip(gx, gw))
                bx, bw = np.polynomial.legendre.leggauss(64)
                primary = s.secondary_correlation(1, 2, ex, np.degrees(np.arccos(bx)))["dsigma_domega"]
                sig = 2 * math.pi * np.sum(bw * primary)
                check(f"(c) {name}: summed over the photon's directions = the reaction's cross section "
                      f"(rel. {tot / sig - 1:.1e})", abs(tot / sig - 1) < 1e-9)
                r0 = dp.doppler_profile(s, 1, 2, ex, EG, 2, 0.0)
                odd = np.max(np.abs(r0["b_L"][1::2]))
                check(f"(c) {name}: b_0 = 1; levels of one parity give even orders only (b_2, b_4 = "
                      f"{np.round(r0['b_L'][2:5:2], 4)}, largest odd {odd:.1e})",
                      abs(r0["b_L"][0] - 1) < 1e-12 and odd < 1e-10)
finally:
    shutil.rmtree(tmp, ignore_errors=True)

if failures:
    print(f"FAIL: {len(failures)} check(s)")
    sys.exit(1)
print("PASS")
