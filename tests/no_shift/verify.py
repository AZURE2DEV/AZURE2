#!/usr/bin/env python3
"""Independent truth for tests/no_shift: the formal one-channel R-matrix of each J^pi group of a model with the capture
eliminated (Reich-Moore), written out:

    R = sum gamma^2 / (E_l - E - i gamma_g^2),   L = S_l(E) - B + i P_l(E),
    U = e^{-2i phi} (1 - L* R) / (1 - L R),      sigma_el = (pi/k^2) g |1 - U|^2,  sigma_cap = (pi/k^2) g (1 - |U|^2)

with S_0 = 0 above threshold and -kappa a below, S_1 = -1/(1 + rho^2), P_0 = rho, P_1 = rho^3/(1 + rho^2),
phi_0 = rho, phi_1 = rho - atan(rho).  shift0: S - B = 0 (SAMMY, ENDF Reich-Moore); shift1: B = S_l(E of the group's
lowest level).  formal: the level lines hold gamma and gamma_g (MeV^1/2) and E_x; observed: Gamma_n and Gamma_g (eV),
gamma^2 = Gamma_n/(2 P(E_r)), gamma_g^2 = Gamma_g/2 (with S - B = 0 there is no shift and no S' to divide by).

usage: verify.py <model.azr> <AZUREOut .extrap> el|cap shift0|shift1 formal|observed <rel tol>"""
import cmath
import math
import re
import sys

UCONV, HBARC = 931.49410242, 197.3269804


def model(path, observed):
    text = open(path).read()
    rows = [l.split() for l in re.search(r"<levels>\n(.*?)</levels>", text, re.S).group(1).split("\n") if l.strip()]
    groups, kin = {}, None
    for f in rows:
        key, ident = (float(f[0]), int(f[1])), int(f[8])
        g = groups.setdefault(key, {"l": None, "levels": {}})
        lev = g["levels"].setdefault(ident, [None, 0.0, 0.0])
        if f[26] == "10":
            lev[2] = float(f[11])
        else:
            mn, mu, sep, a = float(f[17]), float(f[18]), float(f[21]), float(f[27])
            kin = (mn, mu, a)
            g["l"] = int(f[7]) // 2
            lev[0], lev[1] = float(f[2]) - sep, float(f[11])
    mn, mu, a = kin
    for g in groups.values():
        for lev in g["levels"].values():
            if observed:      # eV -> gamma^2 at E_r (MeV), gamma_g^2 = Gamma_g/2
                p = functions(g["l"], lev[0], mn, mu, a)[1]
                lev[1] = math.sqrt(lev[1] * 1e-6 / (2.0 * p))
                lev[2] = math.sqrt(lev[2] * 1e-6 / 2.0)
    return groups, kin


def functions(l, e, mn, mu, a):
    """(S, P, phi, k) of a neutron channel of orbital l at c.m. energy e (MeV)."""
    k = math.sqrt(2.0 * mn * mu / (mn + mu) * UCONV * abs(e)) / HBARC
    rho = k * a
    if e < 0:
        if l != 0:
            raise ValueError("only s-wave levels below threshold")
        return -rho, 0.0, 0.0, k
    if l == 0:
        return 0.0, rho, rho, k
    return -1.0 / (1 + rho * rho), rho ** 3 / (1 + rho * rho), rho - math.atan(rho), k


def cross_sections(groups, kin, e, shift):
    mn, mu, a = kin
    el = cap = 0.0
    for (j, _), g in groups.items():
        l, lev = g["l"], list(g["levels"].values())
        s, p, phi, k = functions(l, e, mn, mu, a)
        b = functions(l, min(x[0] for x in lev), mn, mu, a)[0] if shift else 0.0
        if not shift:
            s = 0.0
        r = sum(gm * gm / (el_ - e - 1j * gg * gg) for el_, gm, gg in lev)
        L = complex(s - b, p)
        u = cmath.exp(-2j * phi) * (1 - L.conjugate() * r) / (1 - L * r)
        c = math.pi / k ** 2 * 0.01 * (2 * j + 1) / 2.0      # g = (2J+1)/((2*1/2+1)(2*0+1))
        el += c * abs(1 - u) ** 2
        cap += c * (1 - abs(u) ** 2)
    return el, cap


def main():
    azr, out, kind, conv, form, tol = sys.argv[1:7]
    groups, kin = model(azr, form == "observed")
    worst, rows = 0.0, 0
    for line in open(out):
        f = line.split()
        if len(f) < 4:
            continue
        t = cross_sections(groups, kin, float(f[0]), conv == "shift1")[0 if kind == "el" else 1]
        worst = max(worst, abs(float(f[3]) - t) / abs(t))
        rows += 1
    ok = rows > 20 and worst <= float(tol)
    print("%-4s %s %s: %d energies, max |rel diff| %.2e (tol %s): %s" % (kind, conv, form, rows, worst, tol,
                                                                         "ok" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
