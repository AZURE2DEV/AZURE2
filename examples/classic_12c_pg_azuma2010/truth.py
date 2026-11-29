"""The reduced-width amplitude of the 13N ground state from its ANC, in closed form (examples/classic_12c_pg_azuma2010).

For a bound channel, with X = hbar^2 C^2 W_{-eta,l+1/2}(2 kappa a)^2 / (2 mu a) (C the ANC, W the Whittaker function)
the observed (Brune) amplitude is gamma^2 = X / (1 - X dS/dE) with S the shift function below threshold, S = a W'/W
(Brune, Phys. Rev. C 66, 044611 (2002)).  p + 12C, l = 1, a = 3.4 fm, binding 1.9435 MeV, C = 1.87 fm^-1/2 (Azuma et
al., Phys. Rev. C 81, 045805 (2010), Table I).  mpmath; prints gamma (MeV^1/2), which anc_as_amplitude.azr uses.
"""
import mpmath as mp

mp.mp.dps = 25
HBARC, U, AL = mp.mpf("197.3269804"), mp.mpf("931.49410242"), 1 / mp.mpf("137.035999084")
m1, m2 = mp.mpf("1.00782503"), mp.mpf("12.0")
mu = m1 * m2 / (m1 + m2) * U
a, l, C, Bp = mp.mpf("3.4"), 1, mp.mpf("1.87"), mp.mpf("1.9435")


def shift(B):
    kap = mp.sqrt(2 * mu * B) / HBARC
    eta = 6 * AL * mu / (HBARC * kap)
    f = lambda r: mp.whitw(-eta, l + mp.mpf(1) / 2, 2 * kap * r)
    return a * mp.diff(f, a) / f(a), kap, eta


S0, kap, eta = shift(Bp)
dSdE = -mp.diff(lambda B: shift(B)[0], Bp)
W = mp.whitw(-eta, l + mp.mpf(1) / 2, 2 * kap * a)
X = HBARC ** 2 * C ** 2 * W ** 2 / (2 * mu * a)
print("gamma = %s MeV^1/2 (S = %s, dS/dE = %s 1/MeV)" % (mp.nstr(mp.sqrt(X / (1 - X * dSdE)), 12), mp.nstr(S0, 8),
                                                          mp.nstr(dSdE, 8)))
