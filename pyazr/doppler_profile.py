"""Doppler-broadened profile of a gamma ray emitted by the recoiling residual nucleus of a reaction A(a,b)B*(gamma).

B* recoils against the primary b, so a gamma ray seen in a detector at a fixed direction is shifted by the
component of B*'s velocity along that direction: the gamma-ray energy tells where b went, and the profile of the
line is the b-gamma angular correlation written as a spectrum (Cloud and Ophel, Nucl. Phys. A136 (1969) 592;
Ophel et al., Nucl. Phys. A173 (1971) 609; Bray et al., Nucl. Phys. A284 (1977) 334, for 12C(alpha, alpha' gamma)
and 15N(p, alpha1 gamma) and the 4.44 MeV line of 12C).

Nothing of the reaction is computed here: the primary's cross section and the spin density matrix of B* at each
primary angle are :meth:`pyazr.Session.secondary_correlation`'s.  This module adds the photon's decay amplitudes
(a substate sum), the two-body kinematics and the Doppler shift.

What is assumed: B* emits before it slows (a thin or gas target, or a lifetime short against the stopping time; the
4.44 MeV state of 12C lives 61 fs); the photon is emitted in B*'s rest frame towards the detector direction (the
aberration, of order beta, is left out of the direction and kept in the energy); the detector is a point.
"""
import math

import numpy as np

AMU_MEV = 931.49410242
__all__ = ["doppler_profile", "photon_distribution", "wigner_d"]


def _fact(n):
    return math.factorial(int(round(n)))


def clebsch(j1, m1, j2, m2, j, m):
    """(j1 m1 j2 m2 | j m), any half-integers (Racah's formula)."""
    if abs(m1 + m2 - m) > 1e-9 or j < abs(j1 - j2) - 1e-9 or j > j1 + j2 + 1e-9:
        return 0.0
    if abs(m1) > j1 + 1e-9 or abs(m2) > j2 + 1e-9 or abs(m) > j + 1e-9:
        return 0.0
    pre = math.sqrt((2 * j + 1) * _fact(j + j1 - j2) * _fact(j - j1 + j2) * _fact(j1 + j2 - j) / _fact(j1 + j2 + j + 1))
    pre *= math.sqrt(_fact(j + m) * _fact(j - m) * _fact(j1 - m1) * _fact(j1 + m1) * _fact(j2 - m2) * _fact(j2 + m2))
    total = 0.0
    for k in range(0, int(round(j1 + j2 - j)) + 1):
        terms = (k, j1 + j2 - j - k, j1 - m1 - k, j2 + m2 - k, j - j2 + m1 + k, j - j1 - m2 + k)
        if min(terms) < -1e-9:
            continue
        den = 1.0
        for t in terms:
            den *= _fact(t)
        total += (-1.0) ** k / den
    return pre * total


def wigner_d(j, m, n, beta):
    """Wigner's d^j_{m n}(beta) (Edmonds/Rose convention, d^1_{1 0} = -sin(beta)/sqrt 2), beta in rad."""
    c, s = math.cos(beta / 2.0), math.sin(beta / 2.0)
    pre = math.sqrt(_fact(j + m) * _fact(j - m) * _fact(j + n) * _fact(j - n))
    total = 0.0
    for k in range(0, int(round(2 * j)) + 1):
        terms = (j + n - k, k, m - n + k, j - m - k)
        if min(terms) < -1e-9:
            continue
        den = 1.0
        for t in terms:
            den *= _fact(t)
        total += (-1.0) ** (m - n + k) * c ** (2 * j - m + n - 2 * k) * s ** (m - n + 2 * k) / den
    return pre * total


def _photon_matrix(J, final_spin, multipole, mixing, theta, phi):
    """K(M, M') with W = sum rho(M, M') K(M, M'): the photon emitted towards (theta, phi), both helicities and
    every substate of the final level summed, angle average of W equal to 1 for tr rho = 1.  M = J, J-1, ..., -J."""
    d = int(round(2 * J)) + 1
    ms = [J - i for i in range(d)]
    mults = [(multipole, 1.0)] + ([(multipole + 1, mixing)] if mixing else [])
    K = np.zeros((d, d), complex)
    nf = int(round(2 * final_spin)) + 1
    for sigma in (1, -1):
        for i_f in range(nf):
            mf = final_spin - i_f
            amp = np.zeros(d, complex)
            for i, M in enumerate(ms):
                mu = M - mf
                for L, a in mults:
                    if abs(mu) > L:
                        continue
                    # the mixing ratio's helicity sign: sigma^(L - multipole) (electric against magnetic of L+1)
                    hel = float(sigma) ** (L - multipole)
                    amp[i] += (a * hel * math.sqrt(2 * L + 1.0) * clebsch(final_spin, mf, L, mu, J, M)
                               * wigner_d(L, mu, sigma, theta) * np.exp(1j * mu * phi))
            K += np.outer(amp, amp.conj())
    return K / (2.0 * (1.0 + mixing * mixing))


def photon_distribution(rho, J, final_spin, multipole, theta, phi=0.0, mixing=0.0):
    """W(theta, phi) of the photon of a state with density matrix ``rho`` (rows and columns M = J .. -J; trace 1),
    angles in rad in the axes of ``rho``; its average over all directions is 1."""
    rho = np.asarray(rho, complex).reshape(int(round(2 * J)) + 1, -1)
    return float(np.real(np.sum(rho * _photon_matrix(J, final_spin, multipole, mixing, theta, phi))))


def _pair_masses(session, key):
    for p in session.pairs:
        if int(p.key) == int(key):
            return float(p.M1), float(p.M2)
    raise ValueError("doppler_profile: no pair with key %d" % key)


def doppler_profile(session, entrance, exit, e_x, e_gamma, multipole, final_spin, *, detector_angle=0.0, mixing=0.0,
                    masses=None, resolution=None, energies=None, n_theta=181, n_phi=None, params=None):
    """The Doppler-broadened profile of B*'s gamma ray in a detector at ``detector_angle`` (deg, lab, to the beam).

    ``entrance``, ``exit`` (pair keys), ``e_x`` (MeV) and ``params`` as :meth:`pyazr.Session.secondary_correlation`;
    ``e_gamma`` the transition energy (MeV), ``multipole`` its L, ``final_spin`` the spin of the level it feeds,
    ``mixing`` the amplitude ratio of L + 1 to L.  ``masses`` = (m_a, m_A, m_b, m_B*) in u; by default the pairs'
    own (the exit pair's heavy mass must then be the excited nucleus's, or near enough).  ``resolution``: the
    detector's Gaussian FWHM (MeV) at ``e_gamma``.  ``energies``: the gamma-ray energies (MeV) of the result, by
    default 400 points over the kinematic range (wider by three FWHM).  Off the beam axis without a resolution the
    profile is a histogram of the quadrature's points (it shows binning noise): give a resolution there.

    Returns a dict: ``E_gamma``; ``profile`` (b/sr/MeV: d^2 sigma / dOmega_gamma dE_gamma, lab, its integral over
    ``E_gamma`` is ``dsigma_domega_gamma``); ``dsigma_domega_gamma`` (b/sr); ``E_min``/``E_max`` (the kinematic
    limits); ``beta_cm``, ``beta_recoil`` (v/c of the centre of mass and of B* in it); and, for a detector at 0 or
    180 deg, ``cos_theta`` with ``correlation`` (the b-gamma correlation dsigma/dOmega_b W over the cosine of the
    primary's c.m. angle, b/sr) and its Legendre coefficients ``b_L`` (b_0 = 1) -- the b_L of Bray et al.
    """
    if masses is None:
        (ma, mA), (mb, mB) = _pair_masses(session, entrance), _pair_masses(session, exit)
    else:
        ma, mA, mb, mB = (float(m) for m in masses)
    td = math.radians(float(detector_angle))
    on_axis = abs(math.sin(td)) < 1e-12
    x, wx = np.polynomial.legendre.leggauss(int(n_theta))
    theta_b = np.degrees(np.arccos(x))
    r = session.secondary_correlation(entrance, exit, e_x, theta_b, params=params)
    J = float(r["J"])
    d = int(round(2 * J)) + 1
    rho = (np.asarray(r["rho_re"]) + 1j * np.asarray(r["rho_im"])).reshape(len(x), d, d)
    ds = np.asarray(r["dsigma_domega"], float)
    # non-relativistic two-body kinematics; photon energy to first order in beta (the second order is < 1e-4)
    beta_cm = math.sqrt(2.0 * ma * AMU_MEV * r["E_cm"] * (ma + mA) / mA) / ((ma + mA) * AMU_MEV)
    beta_B = math.sqrt(2.0 * r["E_cm_exit"] * mb / (mB * (mb + mB) * AMU_MEV))
    nphi = 1 if on_axis else int(n_phi or 2 * int(n_theta))
    phis = np.array([0.0]) if on_axis else (np.arange(nphi) + 0.5) * 2.0 * math.pi / nphi
    K = [_photon_matrix(J, final_spin, multipole, mixing, td, -ph) for ph in phis]   # photon at phi_gamma - phi_b
    e_list, w_list = [], []
    corr = np.zeros(len(x))
    for i, xb in enumerate(x):
        sb = math.sqrt(max(0.0, 1.0 - xb * xb))
        for ph, k in zip(phis, K):
            w = float(np.real(np.sum(rho[i] * k)))
            # B* moves opposite to b in the c.m.: its direction (pi - theta_b, phi_b + pi)
            along = -xb * math.cos(td) - sb * math.cos(ph) * math.sin(td)
            e_list.append(e_gamma * (1.0 + beta_cm * math.cos(td) + beta_B * along))
            w_list.append(ds[i] * w * wx[i] * (2.0 * math.pi / nphi) / (4.0 * math.pi))
            corr[i] += ds[i] * w / nphi
    e_arr, w_arr = np.array(e_list), np.array(w_list)
    centre = e_gamma * (1.0 + beta_cm * math.cos(td))
    e_min, e_max = centre - e_gamma * beta_B, centre + e_gamma * beta_B
    sigma = (float(resolution) / 2.3548200450309493) if resolution else 0.0
    if energies is None:
        energies = np.linspace(e_min - 3.0 * 2.3548200450309493 * sigma, e_max + 3.0 * 2.3548200450309493 * sigma, 400)
    energies = np.asarray(energies, float)
    out = {"E_gamma": energies, "dsigma_domega_gamma": float(w_arr.sum()), "E_min": e_min, "E_max": e_max,
           "beta_cm": beta_cm, "beta_recoil": beta_B}
    if sigma > 0.0:
        z = (energies[:, None] - e_arr[None, :]) / sigma
        out["profile"] = (np.exp(-0.5 * z * z) @ w_arr) / (sigma * math.sqrt(2.0 * math.pi))
    elif on_axis:
        # E_gamma is linear in cos(theta_b): the profile is the correlation itself, exactly
        slope = e_gamma * beta_B * abs(math.cos(td))
        xe = -(energies - centre) / (e_gamma * beta_B * math.cos(td))
        inside = np.abs(xe) <= 1.0
        prof = np.zeros_like(energies)
        order = np.argsort(x)
        prof[inside] = np.interp(xe[inside], x[order], corr[order]) * 2.0 * math.pi / (4.0 * math.pi) / slope
        out["profile"] = prof
    else:
        edges = np.concatenate(([energies[0] - 0.5 * (energies[1] - energies[0])], 0.5 * (energies[1:] + energies[:-1]),
                                [energies[-1] + 0.5 * (energies[-1] - energies[-2])]))
        hist, _ = np.histogram(e_arr, bins=edges, weights=w_arr)
        out["profile"] = hist / np.diff(edges)
    if on_axis:
        out["cos_theta"], out["correlation"] = x.copy(), corr
        lmax = int(round(2 * J)) + 2 * int(round(multipole)) + (2 if mixing else 0)
        lmax = min(lmax, 2 * int(round(multipole)) + (2 if mixing else 0) + 24)
        c = np.array([(2 * L + 1) / 2.0 * np.sum(wx * corr * np.polynomial.legendre.Legendre.basis(L)(x))
                      for L in range(0, lmax + 1)])
        out["b_L"] = c / c[0] if c[0] else c
    return out
