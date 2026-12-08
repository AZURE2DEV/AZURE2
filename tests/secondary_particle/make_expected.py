#!/usr/bin/env python3
"""Expected angular distributions of a secondary PARTICLE (secondary_particle) for the models in models/.

The models are the single-level secondary_gamma models (13C + alpha in 17O, evaluated at the level energy; see
../secondary_gamma/README.md) with the secondary_gamma field replaced by secondary_particle:

  spin2_plus   : 5/2+ -> n + 16O(3-), s' = 5/2 and 7/2 (+20, +10 keV); B(3-) -> particle l = 3, s = 0
  spin2_minus  : as plus with the 7/2 width -10 keV;                     B(3-) -> l = 3, s = 1
  spin2_multil : l' = 1 and 3 in both channel spins;                     B(3-) -> l = 2 and 4 mixed, s = 1, delta 0.4
  mixing       : 5/2+ -> alpha + 13C(3/2-), l' = 1 and 3;                B(3/2-) -> l = 1, s = 1/2 (as 13C* -> n + 12C)

The populations of the magnetic substates of B are those of ../secondary_gamma/truth.py (brute force from the
scattering amplitude).  The particle distribution is then summed over substates directly,
  W(theta) ~ sum_M P(M) sum_sigma | sum_l a_l (l, M - sigma, s, sigma | J M) Y_l,M-sigma(theta, 0) |^2,
with a_l = 1 and a_(l+2) = delta: no statistical tensors and no R_k.  W is normalised to angle average 1, i.e.
W = 4 pi (dsigma/dOmega_secondary) / sigma, which verify.py forms from each run's UPOS and angle-integrated segments.

Run from this directory: python3 make_expected.py  (needs numpy, scipy, sympy; writes expected/).
"""
import os
import sys

import numpy as np
from scipy.special import sph_harm_y

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "secondary_gamma"))
import truth  # noqa: E402  (populations, cg, projections)

ANGLES = np.arange(0.0, 181.0, 15.0)


def amp(g):
    return np.sign(g) * np.sqrt(abs(g))


def particle_distribution(P, J, l, s, delta, th):
    w = np.zeros_like(th)
    for M, p in P.items():
        for sig in truth.projections(s):
            a = np.zeros_like(th, dtype=complex)
            for ll, c in ((l, 1.0), (l + 2, delta)):
                m = M - sig
                if c == 0.0 or abs(m) > ll or not abs(ll - s) <= J <= ll + s:
                    continue
                a += c * truth.cg(ll, s, J, m, sig, M) * sph_harm_y(ll, int(m), th, 0.0)
            w += float(p) * np.abs(a) ** 2
    # normalise to angle average 1 (the integral over 4 pi, by Gauss-Legendre in cos theta)
    x, wt = np.polynomial.legendre.leggauss(40)
    tot = 0.0
    for M, p in P.items():
        for sig in truth.projections(s):
            a = np.zeros_like(x, dtype=complex)
            for ll, c in ((l, 1.0), (l + 2, delta)):
                m = M - sig
                if c == 0.0 or abs(m) > ll or not abs(ll - s) <= J <= ll + s:
                    continue
                a += c * truth.cg(ll, s, J, m, sig, M) * sph_harm_y(ll, int(m), np.arccos(x), 0.0)
            tot += float(p) * 2 * np.pi * np.sum(wt * np.abs(a) ** 2)
    return w * 4 * np.pi / tot


def write(name, T, Ib, IB, decay):
    l, s, delta = decay
    P = truth.populations(T, 0, 0.5, Ib, IB)
    w = particle_distribution(P, IB, l, s, delta, np.radians(ANGLES))
    with open(os.path.join(HERE, "expected", name + ".dat"), "w") as f:
        f.write("# theta(deg) of the secondary particle  W = 4 pi dsigma/dOmega / sigma  (make_expected.py)\n")
        for a, v in zip(ANGLES, w):
            f.write(f"{a:6.1f}  {v:.12f}\n")


def main():
    os.makedirs(os.path.join(HERE, "expected"), exist_ok=True)
    half = 0.5
    for name, g72, decay in (("spin2_plus", 1.0e4, (3, 0, 0.0)), ("spin2_minus", -1.0e4, (3, 1, 0.0))):
        w = {(2.5, 1): 2.0e4, (3.5, 1): g72}
        write(name, {(2.5, sp, lp, 0.5, 3): amp(g) for (sp, lp), g in w.items()}, 0.5, 3, decay)
    w = {(2.5, 1): 2.0e4, (3.5, 1): 1.0e4, (2.5, 3): -5.0e3, (3.5, 3): 8.0e3}
    write("spin2_multil", {(2.5, sp, lp, 0.5, 3): amp(g) for (sp, lp), g in w.items()}, 0.5, 3, (2, 1, 0.4))
    w = {(1.5, 1): 1.0e4, (1.5, 3): -3.0e3}
    write("mixing", {(2.5, sp, lp, 0.5, 3): amp(g) for (sp, lp), g in w.items()}, 0, 1.5, (1, half, 0.0))


if __name__ == "__main__":
    main()
