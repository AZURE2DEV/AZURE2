#!/usr/bin/env python3
"""Independent truth for tests/rmc_total: the Reich-Moore R-function of one neutron channel (s wave, so S = B = 0)
with the capture eliminated, from the level lines of a model,

    R = sum_l gamma_l^2 / (E_l - E - i gamma_g,l^2),   U = e^{-2i rho} (1 + i rho R) / (1 - i rho R),

sigma_tot = (2 pi/k^2) g (1 - Re U), sigma_el = (pi/k^2) g |1 - U|^2, sigma_cap = (pi/k^2) g (1 - |U|^2), and on a
sample n atoms/b thick T = exp(-n sigma_tot), Y0 = (sigma_cap/sigma_tot)(1 - exp(-n sigma_tot)).

usage: verify.py <model.azr> <AZUREOut .extrap> tot|el|cap|trans|yield <rel tol>"""
import cmath
import math
import re
import sys

UCONV, HBARC = 931.49410242, 197.3269804


def model(path):
    text = open(path).read()
    lines = re.search(r"<levels>\n(.*?)</levels>", text, re.S).group(1).split("\n")
    lev, mn, mu, sep, a = {}, None, None, None, None
    for line in filter(None, lines):
        f = line.split()
        ident, amp = int(f[8]), float(f[11])
        if f[26] == "10":
            lev[ident][2] = amp
        else:
            mn, mu, sep, a = float(f[17]), float(f[18]), float(f[21]), float(f[27])
            lev[ident] = [float(f[2]) - sep, amp, 0.0]
    m = re.search(r"areal_density (\S+) atoms/b", text)
    return list(lev.values()), mn, mu, a, (float(m.group(1)) if m else None)


def truth(levels, mn, mu, a, e_cm, kind, n):
    k = math.sqrt(2.0 * mn * mu / (mn + mu) * UCONV * e_cm) / HBARC
    rho = k * a
    r = sum(g * g / (el - e_cm - 1j * gg * gg) for el, g, gg in levels)
    u = cmath.exp(-2j * rho) * (1 + 1j * rho * r) / (1 - 1j * rho * r)
    c = math.pi / k ** 2 * 0.01              # fm^2 -> b; g = 1 (J = 1/2, spins 1/2 and 0)
    st, se, sc = 2 * c * (1 - u.real), c * abs(1 - u) ** 2, c * (1 - abs(u) ** 2)
    return {"tot": st, "el": se, "cap": sc, "trans": math.exp(-n * st if n else 0.0),
            "yield": (sc / st) * -math.expm1(-n * st) if n else 0.0}[kind]


def main():
    azr, out, kind, tol = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    levels, mn, mu, a, n = model(azr)
    worst, rows = 0.0, 0
    for line in open(out):
        f = line.split()
        if len(f) < 4:
            continue
        e_cm, value = float(f[0]), float(f[3])
        t = truth(levels, mn, mu, a, e_cm, kind, n)
        worst = max(worst, abs(value - t) / abs(t))
        rows += 1
    ok = rows > 20 and worst <= tol
    print("%-6s %d energies, max |rel diff| %.2e (tol %.0e): %s" % (kind, rows, worst, tol, "ok" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
