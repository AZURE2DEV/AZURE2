#!/usr/bin/env python3
"""Independent reference values of tests/reference/sample_scattering_reference_test.cpp (mpmath, 30 digits).

  E_3(x)                     mpmath.expint(3, x)
  1 - p_esc(x, F)            SAMMY manual Eqs. (III D.13)-(III D.14): 1 - [(1/2 - E_3(x))/x] (1/2 + x)/(1/2 + x/F)
  G(n, s, s', mu)            Eqs. (III D.7), (III D.8) as printed, forward with "+", backward with "-" (the
                             manual's backward "+" is a misprint: the depth integral
                             int_0^n e^{-s u} (1 - e^{s' u/mu}) du gives "-"):
                               mu > 0: (1 - e^{-ns})/s + (e^{-ns} - e^{-ns'/mu})/(s - s'/mu)
                               mu < 0: (1 - e^{-ns})/s - (1 - e^{-n(s - s'/mu)})/(s - s'/mu)
                             and the limit d = s - s'/mu = 0: (1 - e^{-ns})/s - n e^{-ns}

    python3 sample_scattering_reference.py      prints the tables of the test
"""
import mpmath as mp

mp.mp.dps = 30


def e3(x):
    return mp.expint(3, mp.mpf(x))


def interaction(x, F):
    x = mp.mpf(x)
    h = (mp.mpf(1) / 2 - e3(x)) / x
    return 1 - h * (mp.mpf(1) / 2 + x) / (mp.mpf(1) / 2 + x / F)


def slab(n, s, sp, mu):
    n, s, sp, mu = map(mp.mpf, (n, s, sp, mu))
    d = s - sp / mu
    if d == 0:
        return (1 - mp.exp(-n * s)) / s - n * mp.exp(-n * s)
    if mu > 0:
        return (1 - mp.exp(-n * s)) / s + (mp.exp(-n * s) - mp.exp(-n * sp / mu)) / d
    return (1 - mp.exp(-n * s)) / s - (1 - mp.exp(-n * d)) / d


if __name__ == "__main__":
    for x in [1e-8, 1e-4, 0.01, 0.3, 0.999, 1.0, 1.001, 2.5, 10, 40]:
        print("{%r, %.17g}," % (x, float(e3(x))))
    for x, F in [(1e-6, 1), (0.3, 1.25), (1.0, 1), (2.5, 1), (2.5, 1.5), (30, 1.25)]:
        print("{%r, %r, %.17g}," % (x, F, float(interaction(x, F))))
    for a in [(0.03, 10, 5, 0.7), (0.03, 10, 30, 0.2), (0.03, 10, 5, -0.4), (0.5, 2, 7, 0.001), (0.03, 10, 5, 0.5)]:
        print("{%r, %r, %r, %r, %.17g}," % (a + (float(slab(*a)),)))
    print("mu -> 0: %.17g" % float((1 - mp.exp(-mp.mpf("0.03") * 10)) / 10))
