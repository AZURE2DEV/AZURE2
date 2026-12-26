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


def edge(n, s, sp, mu, D, Rs, Rb):
    """The disk's edge term Q(mu) from its definition (III D.4 on a disk face-on to a beam of radius R0 = min(Rs, Rb)):
    (n / pi R0^2) int dS int_0^1 dt e^{-n s t} (1/pi) int_0^pi dphi [e^{-n s' h/|mu|} - e^{-n s' min(h/|mu|, l/(D sin))}],
    h = 1 - t forward, t backward, l = -rho cos(phi) + sqrt(Rs^2 - rho^2 sin^2 phi); the t integral in closed form over
    h > u = l |mu| / (D sin) (where the side is reached first), rho and phi by mp.quad cut where u reaches 1.  For
    R0 < Rs (the beam spot clear of the rim, a smooth integrand); a beam as wide as the sample needs cuts toward the rim."""
    n, s, sp, mu, D, Rs, Rb = map(mp.mpf, (n, s, sp, mu, D, Rs, Rb))
    R0 = min(Rs, Rb)
    m, sin = abs(mu), mp.sqrt(1 - mu * mu)
    a, g, c = n * s, n * sp / m, m / (D * sin)
    inv = 1 / c

    def h_int(u):
        if u >= 1:
            return mp.mpf(0)
        # int_{h=u}^{1} w(h) (e^{-g h} - e^{-g u}) dh, w(h) = e^{-a (1 - h)} forward, e^{-a h} backward (30 digits)
        if mu > 0:
            first = (mp.exp(-g) - mp.exp(-a * (1 - u) - g * u)) / (a - g) if a != g else mp.exp(-g) * (1 - u)
            return first - mp.exp(-g * u) * (1 - mp.exp(-a * (1 - u))) / a
        return ((mp.exp(-(a + g) * u) - mp.exp(-(a + g))) / (a + g) - mp.exp(-g * u) * (mp.exp(-a * u) - mp.exp(-a)) / a)

    def over_phi(rho):
        if Rs - rho >= inv:
            return mp.mpf(0)
        if Rs + rho <= inv:
            phic = mp.pi
        else:
            phic = mp.acos((Rs * Rs - rho * rho - inv * inv) / (2 * rho * inv))
        return mp.quad(lambda f: h_int(c * (-rho * mp.cos(f) + mp.sqrt(Rs * Rs - (rho * mp.sin(f)) ** 2))), [0, phic])
    cuts = sorted({mp.mpf(0), R0} | {x for x in (Rs - inv, inv - Rs) if 0 < x < R0})
    return 2 * n * mp.quad(lambda r: r * over_phi(r), cuts) / (mp.pi * R0 * R0)


if __name__ == "__main__":
    for x in [1e-8, 1e-4, 0.01, 0.3, 0.999, 1.0, 1.001, 2.5, 10, 40]:
        print("{%r, %.17g}," % (x, float(e3(x))))
    for x, F in [(1e-6, 1), (0.3, 1.25), (1.0, 1), (2.5, 1), (2.5, 1.5), (30, 1.25)]:
        print("{%r, %r, %.17g}," % (x, F, float(interaction(x, F))))
    for a in [(0.03, 10, 5, 0.7), (0.03, 10, 30, 0.2), (0.03, 10, 5, -0.4), (0.5, 2, 7, 0.001), (0.03, 10, 5, 0.5)]:
        print("{%r, %r, %r, %r, %.17g}," % (a + (float(slab(*a)),)))
    print("mu -> 0: %.17g" % float((1 - mp.exp(-mp.mpf("0.03") * 10)) / 10))
    for a in [(0.0382, 10, 12, 0.5, 0.58, 2.1, 1.8), (0.0382, 0.5, 0.3, 0.1, 0.58, 2.1, 1.0),
              (0.03, 10, 5, 0.05, 0.5, 2.0, 1.5), (0.03, 10, 5, -0.05, 0.5, 2.0, 1.5)]:
        print("{%r, %r, %r, %r, %r, %r, %r, %.17g}," % (a + (float(edge(*a)),)))
    # the lens: beam = sample = R, chord distribution at x = R: 1 - (2 pi/3 - sqrt(3)/2)/pi
    print("P(R; R, R): %.17g" % float(mp.mpf(1) / 3 + mp.sqrt(3) / (2 * mp.pi)))
