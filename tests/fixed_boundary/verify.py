#!/usr/bin/env python3
"""Independent truth for tests/fixed_boundary: the formal one-channel R-matrix of each J^pi group of a model, written
out (n + a 0+ target: one neutron channel per J^pi):

    R = sum_l gamma_l^2 / (E_l - E - i gamma_g,l^2),   L = S_l(E) - B + i P_l(E),
    U = e^{-2i phi} (1 - L* R) / (1 - L R),   sigma_el = (pi/k^2) g |1 - U|^2,   sigma_cap = (pi/k^2) g (1 - |U|^2)

(gamma_g^2 = Gamma_g/2 the eliminated width of Reich-Moore; 0 for a model without photon channels).  For one level
1 - L R = [E_l - E - gamma^2 (S(E) - B) - i (gamma^2 P + Gamma_g/2)] / (E_l - E - i Gamma_g/2): the single-level
denominator.  Closed forms, rho = k a:

    l = 0:  S = 0 (-kappa a below threshold),  P = rho,                   phi = rho
    l = 1:  S = -1/(1 + rho^2),                P = rho^3/(1 + rho^2),     phi = rho - atan(rho)
    l = 2:  S = -(18 + 3 rho^2)/d,             P = rho^5/d,               phi = rho - atan(3 rho/(3 - rho^2)),
            d = 9 + 3 rho^2 + rho^4

The boundary value B of a group:
    fixed    the model's boundary_condition records (the most specific of l and l + J), else S_l at the lowest level
    lowest   S_l at the group's lowest level, whatever the records say (the engine's default)
    noshift  S - B = 0 (use_shift=0)
    minus-l  B = -l, whatever the records say

usage: verify.py <model.azr> <AZUREOut .extrap> el|cap fixed|lowest|noshift|minus-l <rel tol>
       verify.py --same <file a> <file b> <rel tol>     (two outputs, column 4, point by point)"""
import cmath
import math
import re
import sys

UCONV, HBARC = 931.49410242, 197.3269804


def functions(l, e, mn, mt, a):
    """(S, P, phi, k) of a neutron channel of orbital l at c.m. energy e (MeV)."""
    k = math.sqrt(2.0 * mn * mt / (mn + mt) * UCONV * abs(e)) / HBARC
    rho = k * a
    if e < 0:
        if l != 0:
            raise ValueError("only s-wave levels below threshold")
        return -rho, 0.0, 0.0, k
    if l == 0:
        return 0.0, rho, rho, k
    if l == 1:
        return -1.0 / (1 + rho * rho), rho ** 3 / (1 + rho * rho), rho - math.atan(rho), k
    d = 9 + 3 * rho ** 2 + rho ** 4
    return -(18 + 3 * rho ** 2) / d, rho ** 5 / d, rho - math.atan2(3 * rho, 3 - rho ** 2), k


def model(path):
    text = open(path).read()
    rows = [l.split() for l in re.search(r"<levels>\n(.*?)</levels>", text, re.S).group(1).split("\n") if l.strip()]
    groups, kin = {}, None
    for f in rows:
        key, ident = (float(f[0]), int(f[1])), int(f[8])
        g = groups.setdefault(key, {"l": None, "levels": {}, "B": None})
        lev = g["levels"].setdefault(ident, [None, 0.0, 0.0])
        if f[26] == "10":
            lev[2] = float(f[11])
        else:
            kin = (float(f[17]), float(f[18]), float(f[27]))
            g["l"] = int(f[7]) // 2
            lev[0], lev[1] = float(f[2]) - float(f[21]), float(f[11])
    block = re.search(r"<boundaryConditions>\n(.*?)</boundaryConditions>", text, re.S)
    records = []
    for rec in re.split(r"^boundary_condition .*\n", block.group(1), flags=re.M)[1:] if block else []:
        fields = dict(line.split(None, 1) for line in rec.strip().split("\n"))
        j = fields.get("J")
        if j is not None:  # "3/2" or "1"
            j = float(j.split("/")[0]) / float(j.split("/")[1]) if "/" in j else float(j)
        records.append((int(fields["l"]), j, float(fields["value"])))
    for (j, _), g in groups.items():
        best = None
        for l, rj, value in records:
            if l == g["l"] and (rj is None or rj == j) and (best is None or rj is not None):
                best = value
        g["B"] = best
    return groups, kin


def cross_sections(groups, kin, e, convention):
    mn, mt, a = kin
    el = cap = 0.0
    for (j, _), g in groups.items():
        l, lev = g["l"], list(g["levels"].values())
        s, p, phi, k = functions(l, e, mn, mt, a)
        lowest = functions(l, min(x[0] for x in lev), mn, mt, a)[0]
        if convention == "noshift":
            s = b = 0.0
        elif convention == "lowest":
            b = lowest
        elif convention == "minus-l":
            b = -float(l)
        else:
            b = lowest if g["B"] is None else g["B"]
        r = sum(gm * gm / (el_ - e - 1j * gg * gg) for el_, gm, gg in lev)
        L = complex(s - b, p)
        u = cmath.exp(-2j * phi) * (1 - L.conjugate() * r) / (1 - L * r)
        c = math.pi / k ** 2 * 0.01 * (2 * j + 1) / 2.0      # fm^2 -> b; g = (2J + 1)/((2 * 1/2 + 1)(2 * 0 + 1))
        el += c * abs(1 - u) ** 2
        cap += c * (1 - abs(u) ** 2)
    return el, cap


def column(path):
    return [(float(f[0]), float(f[3])) for f in (line.split() for line in open(path)) if len(f) >= 4]


def main():
    if sys.argv[1] == "--same":
        a, b, tol = column(sys.argv[2]), column(sys.argv[3]), float(sys.argv[4])
        worst = max((abs(x[1] - y[1]) / abs(y[1]) for x, y in zip(a, b)), default=1.0)
        ok = len(a) == len(b) > 20 and worst <= tol
        print("%d energies, max |rel diff| %.2e (tol %g): %s" % (len(a), worst, tol, "ok" if ok else "FAIL"))
        return 0 if ok else 1
    azr, out, kind, convention, tol = sys.argv[1:6]
    groups, kin = model(azr)
    worst, rows = 0.0, 0
    for e, value in column(out):
        t = cross_sections(groups, kin, e, convention)[0 if kind == "el" else 1]
        worst = max(worst, abs(value - t) / abs(t))
        rows += 1
    ok = rows > 20 and worst <= float(tol)
    print("%-3s B %s: %d energies, max |rel diff| %.2e (tol %s): %s" % (kind, convention, rows, worst, tol,
                                                                       "ok" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
