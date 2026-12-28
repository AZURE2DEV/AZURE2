#!/usr/bin/env python3
"""Independent truth for tests/phase_radius: the formal one-channel R-matrix of each J^pi group of a neutron + 0+
model with the capture eliminated (Reich-Moore), written out with TWO radii per channel:

    R = sum gamma^2 / (E_l - E - i gamma_g^2),   L = S_l(E; a) - B + i P_l(E; a),
    U = e^{-2i phi_l(E; a_phi)} (1 - L* R) / (1 - L R),
    sigma_el = (pi/k^2) g |1 - U|^2,  sigma_cap = (pi/k^2) g (1 - |U|^2) = (pi/k^2) g 4 P Im R / |1 - L R|^2,
    g = (2J+1)/2  (the second form of sigma_cap has no cancellation where capture is 1e-9 of unitarity)

S_0 = 0 above threshold and -kappa a below, S_1 = -1/(1 + rho^2), P_0 = rho, P_1 = rho^3/(1 + rho^2) with rho = k a
(the channel radius of channel_radius `radius`), and phi_0 = rho', phi_1 = rho' - atan(rho') with rho' = k a_phi (its
`phase_radius`, else a; or its `phase_radius_table`, pairs (c.m. energy in MeV, radius in fm), linear between two
points and the end values outside).  Every J^pi with l <= maxOrbitalMomentum scatters (includeAllJPi=1); a group with no level has
R = 0.  shift0: S - B = 0; shift1: B = S_l(E of the group's lowest level; a).  The level lines hold gamma and gamma_g
(MeV^1/2) and E_x (transform=0).

usage: verify.py <model.azr> <AZUREOut .extrap> el|cap shift0|shift1 <rel tol>"""
import cmath
import math
import re
import sys

UCONV, HBARC = 931.49410242, 197.3269804


def model(path):
    text = open(path).read()
    rows = [l.split() for l in re.search(r"<levels>\n(.*?)</levels>", text, re.S).group(1).split("\n") if l.strip()]
    lmax = int(re.search(r"maxOrbitalMomentum=(\d+)", text).group(1))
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
    for l in range(lmax + 1):                    # target 0+, s = 1/2: J = l -+ 1/2, parity (-1)^l
        for twoj in {abs(2 * l - 1), 2 * l + 1}:
            groups.setdefault((twoj / 2.0, 1 if l % 2 == 0 else -1), {"l": l, "levels": {}})
    radii = {}
    block = re.search(r"<channelRadii>\n(.*?)</channelRadii>", text, re.S)
    for rec in re.split(r"\nchannel_radius ", "\n" + block.group(1)) if block else []:
        f = dict(line.split(None, 1) for line in rec.split("\n")[1:] if line.strip())
        if "l" in f:
            a = float(f["radius"].split()[0])
            aphi = float(f["phase_radius"].split()[0]) if "phase_radius" in f else a
            if "phase_radius_table" in f:
                t = [float(x) for x in f["phase_radius_table"].split()]
                aphi = list(zip(t[0::2], t[1::2]))
            radii[int(f["l"])] = (a, aphi)
    return groups, kin, radii


def at(table, e):
    """The radius of a table [(energy, radius)] at e: linear between two points, the end values outside."""
    if e <= table[0][0]:
        return table[0][1]
    for (e0, a0), (e1, a1) in zip(table, table[1:]):
        if e <= e1:
            return a0 + (a1 - a0) * (e - e0) / (e1 - e0)
    return table[-1][1]


def functions(l, e, mn, mu, a, aphi):
    """(S, P, phi, k) of a neutron channel of orbital l at c.m. energy e (MeV): S and P at a, phi at aphi (a radius,
    or a table of it against e)."""
    if isinstance(aphi, list):
        aphi = at(aphi, e)
    k = math.sqrt(2.0 * mn * mu / (mn + mu) * UCONV * abs(e)) / HBARC
    rho, rhop = k * a, k * aphi
    if e < 0:
        if l != 0:
            raise ValueError("only s-wave levels below threshold")
        return -rho, 0.0, 0.0, k
    if l == 0:
        return 0.0, rho, rhop, k
    return -1.0 / (1 + rho * rho), rho ** 3 / (1 + rho * rho), rhop - math.atan(rhop), k


def cross_sections(groups, kin, radii, e, shift):
    mn, mu, apair = kin
    el = cap = 0.0
    for (j, _), g in groups.items():
        l, lev = g["l"], list(g["levels"].values())
        a, aphi = radii.get(l, (apair, apair))
        s, p, phi, k = functions(l, e, mn, mu, a, aphi)
        b = functions(l, min(x[0] for x in lev), mn, mu, a, aphi)[0] if (shift and lev) else 0.0
        if not shift:
            s = 0.0
        r = sum(gm * gm / (el_ - e - 1j * gg * gg) for el_, gm, gg in lev)
        L = complex(s - b, p)
        u = cmath.exp(-2j * phi) * (1 - L.conjugate() * r) / (1 - L * r)
        c = math.pi / k ** 2 * 0.01 * (2 * j + 1) / 2.0
        el += c * abs(1 - u) ** 2
        cap += c * 4.0 * p * r.imag / abs(1 - L * r) ** 2   # = 1 - |U|^2, without its cancellation where |U| ~ 1
    return el, cap


def main():
    azr, out, kind, conv, tol = sys.argv[1:6]
    groups, kin, radii = model(azr)
    worst, rows = 0.0, 0
    for line in open(out):
        f = line.split()
        if len(f) < 4:
            continue
        t = cross_sections(groups, kin, radii, float(f[0]), conv == "shift1")[0 if kind == "el" else 1]
        worst = max(worst, abs(float(f[3]) - t) / abs(t))
        rows += 1
    ok = rows > 20 and worst <= float(tol)
    print("%-4s %s: %d energies, max |rel diff| %.2e (tol %s): %s" % (kind, conv, rows, worst, tol, "ok" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
