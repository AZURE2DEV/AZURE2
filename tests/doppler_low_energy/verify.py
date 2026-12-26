#!/usr/bin/env python3
"""Independent truth for tests/doppler_low_energy: SAMMY's free-gas Doppler broadening (manual III.B.1, FGM),

    sigma_D(E) = 1/(u sqrt(pi) v^2) int_0^inf [exp(-(v - w)^2/u^2) - exp(-(v + w)^2/u^2)] w^2 sigma(w^2) dw,

v = sqrt(E), E the lab-equivalent energy (E_cm (m + M)/M), u^2 = kT m/M, of the Reich-Moore cross section of the
model's s-wave levels written out (S = B = 0: U = e^{-2i rho}(1 + i rho R)/(1 - i rho R), R = sum gamma^2/(E_l - E -
i gamma_g^2)), integrated with scipy's adaptive quadrature (breakpoints at the resonances, epsrel 1e-10).

el, cap, tot = el + cap (both broadened, the fold is linear), or trans:N = exp(-N sigma_tot) (the transmission of a
sample of N atoms/b: Doppler first, then the transform, as SAMMY).

bare: the unbroadened cross section.  window: the integral over the engine's window only, w = v -+ 5 u/sqrt(2) (the
kernel's +-5 standard deviations, kConvolutionRange; KernelDoppler.cpp DopplerWindow) instead of +-8 u, so that what
is compared is the window's placement and its quadrature, not the tail the engine leaves out by design; the full-tail
difference is printed beside it.

spread:S: the Doppler-broadened value under a Gaussian beam spread of standard deviation S (MeV, lab) as well, the
resolution after the Doppler: int G(E' - E) sigma_D(E') dE' / int G over E' within +-5 S of E and above 0 (the
engine's kConvolutionRange and its normalisation of the kernel over the part it reaches).

usage: verify.py <model.azr> <AZUREOut .extrap> el|cap|tot|trans:N <temperature K> <rel tol> [bare|window|spread:S]"""
import cmath
import math
import re
import sys

from scipy.integrate import quad

UCONV, HBARC, KB = 931.49410242, 197.3269804, 8.617333262e-11


def model(path):
    text = open(path).read()
    lines = re.search(r"<levels>\n(.*?)</levels>", text, re.S).group(1).split("\n")
    lev, kin = {}, None
    for line in filter(None, lines):
        f = line.split()
        ident = int(f[8])
        if f[26] == "10":
            lev[ident][2] = float(f[11])
        else:
            kin = (float(f[17]), float(f[18]), float(f[27]))
            lev[ident] = [float(f[2]) - float(f[21]), float(f[11]), 0.0]
    return list(lev.values()), kin


def sigma(levels, kin, e_cm, kind):
    mn, mu, a = kin
    k = math.sqrt(2.0 * mn * mu / (mn + mu) * UCONV * e_cm) / HBARC
    rho = k * a
    r = sum(g * g / (el - e_cm - 1j * gg * gg) for el, g, gg in levels)
    u = cmath.exp(-2j * rho) * (1 + 1j * rho * r) / (1 - 1j * rho * r)
    c = math.pi / k ** 2 * 0.01
    return c * abs(1 - u) ** 2 if kind == "el" else c * (1 - abs(u) ** 2)


def doppler(levels, kin, e_cm, kind, temperature, window=False):
    if kind == "cap" and all(gg == 0.0 for _, _, gg in levels):
        return 0.0  # no photon width: no capture (a relative tolerance cannot converge on an integral of 0)
    mn, mu, _ = kin
    cm = mu / (mn + mu)                          # E_cm / E_lab
    u = math.sqrt(KB * temperature * mn / mu)    # sqrt(MeV)
    v = math.sqrt(e_cm / cm)

    def f(w):
        if w <= 0.0:
            return 0.0
        k = math.exp(-(v - w) ** 2 / u ** 2) - math.exp(-(v + w) ** 2 / u ** 2)
        return k * w * w * sigma(levels, kin, cm * w * w, kind)

    reach = 5.0 * u / math.sqrt(2.0) if window else 8 * u
    lo, hi = max(0.0, v - reach), v + reach
    points = [math.sqrt(el / cm) for el, _, _ in levels if el > 0 and lo < math.sqrt(el / cm) < hi]
    total = quad(f, lo, hi, points=points or None, epsrel=1e-10, epsabs=0.0, limit=500)[0]
    return total / (u * math.sqrt(math.pi) * v * v)


def value_of(levels, kin, e_cm, kind, temperature, bare, window=False):
    """The truth of one kind; Doppler broadening unless bare (over the engine's window only if window)."""
    one = ((lambda k: sigma(levels, kin, e_cm, k)) if bare else
           (lambda k: doppler(levels, kin, e_cm, k, temperature, window)))
    if kind in ("el", "cap"):
        return one(kind)
    total = one("el") + one("cap")
    return total if kind == "tot" else math.exp(-float(kind.split(":")[1]) * total)


def spread_of(levels, kin, e_cm, kind, temperature, s_lab):
    """The Doppler-broadened value folded with a Gaussian of standard deviation s_lab (MeV, lab) in the lab energy."""
    cm = kin[1] / (kin[0] + kin[1])
    e0 = e_cm / cm
    lo, hi = max(e0 - 5.0 * s_lab, 1.0e-6 * e0), e0 + 5.0 * s_lab

    def g(e):
        return math.exp(-0.5 * ((e - e0) / s_lab) ** 2)

    num = quad(lambda e: g(e) * value_of(levels, kin, cm * e, kind, temperature, False), lo, hi, epsrel=1e-8,
               epsabs=0.0, limit=400)[0]
    return num / quad(g, lo, hi, epsrel=1e-12, epsabs=0.0)[0]


def main():
    azr, out, kind, temperature, tol = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
    bare = len(sys.argv) > 6 and sys.argv[6] == "bare"
    window = len(sys.argv) > 6 and sys.argv[6] == "window"
    spread = float(sys.argv[6].split(":")[1]) if len(sys.argv) > 6 and sys.argv[6].startswith("spread:") else 0.0
    levels, kin = model(azr)
    worst, at, rows, moved, tail = 0.0, None, 0, 0.0, 0.0
    for line in open(out):
        f = line.split()
        if len(f) < 4:
            continue
        e_cm, value = float(f[0]), float(f[3])
        plain = value_of(levels, kin, e_cm, kind, temperature, True)
        t = plain if bare else value_of(levels, kin, e_cm, kind, temperature, False, window)
        if spread:
            t = spread_of(levels, kin, e_cm, kind, temperature, spread)
        d = abs(value - t) / abs(t)
        if d > worst:
            worst, at = d, e_cm
        if window:
            full = value_of(levels, kin, e_cm, kind, temperature, False)
            tail = max(tail, abs(value / full - 1))
        # a transmission's bare value can be ~0 at a peak: there the change is taken relative to the larger of the two
        moved = max(moved, abs(t - plain) / max(abs(t), abs(plain)) if kind.startswith("trans") else abs(t / plain - 1))
        rows += 1
    ok = rows > 20 and worst <= tol
    print("%-4s %s %d energies, max |rel diff| %.2e at E_cm %.4g eV (tol %.0e; Doppler moves the value by up to %.0f%%%s):"
          " %s" % (kind, "bare" if bare else "%g K" % temperature + (" (+-5 sigma window)" if window else ""), rows,
                   worst, (at or 0) * 1e6, tol, 100 * moved,
                   "; against the full tail %.2e" % tail if window else "", "ok" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
