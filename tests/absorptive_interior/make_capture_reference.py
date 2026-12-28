#!/usr/bin/env python3
"""External E1 capture 3He + 4He -> 7Be(g.s.) from the s wave alone (models/capture.azr), with the interior terms of the
s wave of make_reference.py (W = 3 MeV, f_I = exp(-(r/1.8 fm)^2) inside a_c = 3.5 fm) and with a 1/2+ level on top of
it (E_x = 4.0 MeV, observed width 0.5 MeV, no internal photon width), independent of the engine.

Outside a_c the entrance wave is that of the real potential with the collision function U of the whole problem,

    psi(r) = (i/2) [conj(O(r)) - U O(r)],      O the outgoing solution of the real potential (G + iF beyond 15 fm),

and the external capture amplitude is its overlap with the final state's wave beyond a_c in the long-wavelength E1
operator, A = int_a^inf psi(r) r w_f(r) dr.  Every other factor (charge, photon energy, the final state's asymptotic
normalization, spin algebra) is the same with and without the terms and the level, so the cross section divided by
that of the real potential alone is

    rho = |A|^2 / |A_real|^2,        A = (i/2) [conj(I_O) - U I_O],     I_O = int_a^inf O(r) r w_f(r) dr.

w_f: the decaying solution at the binding energy 1.5866 MeV of the p3/2 potential, a Whittaker function
W_{-eta_b, 3/2}(2 kappa r) beyond 15 fm (--whittaker: the Whittaker function from a_c on).  U from
make_reference.py (collision, collision_with_level; `real`: the same with the terms switched off).

    python3 make_capture_reference.py > data/reference_capture.csv      (about a minute; numpy, scipy, mpmath)

Rows: E_cm (MeV), rho of: the terms, the level without the terms, the level with the terms.
"""
import math
import sys

import mpmath as mp
import numpy as np
from scipy.integrate import simpson, solve_ivp

import make_reference as ref

WAVE, FINAL, BINDING = (0, 1), (1, 3), 1.5866
ENERGIES = [0.3, 0.5, 1.0, 2.0, 3.0, 4.0]
E_OBS, WIDTH_OBS = 4.0 - 1.5866, 0.5
R_END = 90.0
K2 = 2.0 * ref.MU / ref.HBARC ** 2


def coulomb_only(r, l):
    return 4 * ref.ALPHA * ref.HBARC / r + ref.HBARC ** 2 / (2.0 * ref.MU) * l * (l + 1) / r ** 2


GRID = np.linspace(ref.AC, R_END, 34601)  # 2.5e-3 fm: Simpson's rule, far below the tolerance of the comparison


def final_wave(whittaker_only):
    """w_f on GRID: inward from the Whittaker function at R_END (the stable direction of the decaying solution)."""
    kappa = math.sqrt(2.0 * ref.MU * BINDING) / ref.HBARC
    eta = 4 * ref.ALPHA * ref.MU / (ref.HBARC * kappa)
    W = lambda r: mp.whitw(-eta, FINAL[0] + 0.5, 2 * kappa * r)
    lf = FINAL[0]
    pot = (lambda r: coulomb_only(r, lf)) if whittaker_only else (lambda r: ref.V(r, lf, ref.DEPTH[FINAL]))
    s = solve_ivp(lambda r, y: [y[1], K2 * (pot(r) + BINDING) * y[0]], (R_END, ref.AC),
                  [float(W(R_END)), float(mp.diff(W, R_END))], method="DOP853", rtol=1e-12, atol=1e-30,
                  t_eval=GRID[::-1])
    return s.y[0][::-1]


def outgoing_integral(E, wf):
    """I_O = int_a^R_END O(r) r w_f(r) dr: O inward and outward from G + iF at 15 fm."""
    l = WAVE[0]
    k = math.sqrt(2.0 * ref.MU * E) / ref.HBARC
    eta = 4 * ref.ALPHA * math.sqrt(ref.MU / (2.0 * E))
    F = lambda x: mp.coulombf(l, eta, x)
    G = lambda x: mp.coulombg(l, eta, x)
    x = k * ref.RM
    start = [complex(G(x)) + 1j * complex(F(x)), k * (complex(mp.diff(G, x)) + 1j * complex(mp.diff(F, x)))]
    rhs = lambda r, y: [y[1], K2 * (ref.V(r, l, ref.DEPTH[WAVE]) - E) * y[0]]
    inner, outer = GRID[GRID <= ref.RM], GRID[GRID >= ref.RM]
    a = solve_ivp(rhs, (ref.RM, ref.AC), start, method="DOP853", rtol=1e-12, atol=1e-14, t_eval=inner[::-1])
    b = solve_ivp(rhs, (ref.RM, R_END), start, method="DOP853", rtol=1e-12, atol=1e-14, t_eval=outer)
    O = np.concatenate([a.y[0][::-1], b.y[0][1:]])
    return complex(simpson(O * GRID * wf, x=GRID))


def amplitude(U, io):
    return 0.5j * (io.conjugate() - U * io)


def level_wave_integral(E, wf):
    """(O(a) D, J): J = I_O / (O(a) D), the overlap of the outgoing wave per unit of a level's surface amplitude,
    D = 1 - R_t lambda."""
    Rt, lam, O = ref.channel_functions(WAVE, E)
    od = O * (1 - Rt * lam)
    return od, outgoing_integral(E, wf) / od


def amplitude_with_level(E, wf, io):
    """The level is given no photon width: with --no-ignore-externals its internal photon amplitude is then
    -Re(gamma^ext), gamma^ext the external width at the level energy (external_capture.md Eq. (4) and section 9), so
    the wave the level feeds enters as J(E) - Re J(E~)."""
    U0 = ref.folded(WAVE, E)[2]
    U = ref.collision_with_level(WAVE, E, E_OBS, WIDTH_OBS)
    od, _ = level_wave_integral(E, wf)
    return amplitude(U, io) + 0.5j * (U - U0) * od * level_wave_integral(E_OBS, wf)[1].real


def main():
    wf = final_wave("--whittaker" in sys.argv)
    terms = ref.interior_terms
    print("# make_capture_reference.py: E_cm (MeV), sigma/sigma_real of: terms, level, level + terms")
    for E in ENERGIES:
        io = outgoing_integral(E, wf)
        ref.interior_terms = terms
        a_abs, a_abs_level = amplitude(ref.collision(WAVE, E), io), amplitude_with_level(E, wf, io)
        ref.interior_terms = lambda wave, e: (0.0, 0.0, ref.WIDTH)
        a_real, a_level = amplitude(ref.collision(WAVE, E), io), amplitude_with_level(E, wf, io)
        print(f"{E:.1f}, " + ", ".join(f"{abs(a) ** 2 / abs(a_real) ** 2:.8f}" for a in (a_abs, a_level, a_abs_level)))


if __name__ == "__main__":
    main()
