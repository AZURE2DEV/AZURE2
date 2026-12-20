#!/usr/bin/env python3
"""Independent truth for tests/external_r: the formal one-channel R-matrix of each J^pi group of a neutron + 0+ model
with the capture eliminated (Reich-Moore) and an external R-function added to R, written out directly -- not through
the fold of the engine's rows (physics/ExternalR.h), so the fold is what is tested:

    R = sum gamma^2 / (E_l - E - i gamma_g^2) + R_ext(E),   L = S_l(E) - B + i P_l(E),
    U = e^{-2i phi_l} [1 + 2i P R / (1 - R L)],
    sigma_el = (pi/k^2) g |1 - U|^2,  sigma_cap = (pi/k^2) g 4 P Im R / |1 - L R|^2,  g = (2J+1)/2,
    R_ext(E) = r_con + r_lin E + r_q E^2 - s_lin (e_up - e_down) - (s_con + s_lin E) ln[(e_up - E)/(E - e_down)]

(ENDF-102 eq. D.77), E the neutron's lab energy E_cm (m_n + M)/M in the record's unit.  A record applies to every
group of its l (or only its J, where given).  S_0 = 0, P_0 = rho, phi_0 = rho; S_1 = -1/(1 + rho^2),
P_1 = rho^3/(1 + rho^2), phi_1 = rho - atan(rho); shift0: S - B = 0; shift1: B = S_l(E of the group's lowest level),
0 for a group with no level.  Every J^pi with l <= maxOrbitalMomentum scatters (includeAllJPi=1).

usage: verify.py <model.azr> <AZUREOut .extrap> el|cap shift0|shift1 <rel tol> [--no-log | --no-rext]
  --no-log: the truth without the logarithmic terms; --no-rext: without R_ext (mutations the output must fail)"""
import cmath
import math
import re
import sys

UCONV, HBARC = 931.49410242, 197.3269804
UNIT = {"eV": 1e6, "keV": 1e3, "MeV": 1.0}


def model(path):
    text = open(path).read()
    rows = [l.split() for l in re.search(r"<levels>\n(.*?)</levels>", text, re.S).group(1).split("\n") if l.strip()]
    lmax = int(re.search(r"maxOrbitalMomentum=(\d+)", text).group(1))
    groups, kin = {}, None
    for f in rows:
        g = groups.setdefault((float(f[0]), int(f[1])), {"l": None, "levels": {}})
        lev = g["levels"].setdefault(int(f[8]), [None, 0.0, 0.0])
        if f[26] == "10":
            lev[2] = float(f[11])
        else:
            kin = (float(f[17]), float(f[18]), float(f[27]))
            g["l"] = int(f[7]) // 2
            lev[0], lev[1] = float(f[2]) - float(f[22]), float(f[11])
    for l in range(lmax + 1):
        for twoj in {abs(2 * l - 1), 2 * l + 1}:
            groups.setdefault((twoj / 2.0, 1 if l % 2 == 0 else -1), {"l": l, "levels": {}})
    records = []
    block = re.search(r"<externalR>\n(.*?)</externalR>", text, re.S)
    for rec in re.split(r"\nexternal_r ", "\n" + block.group(1))[1:] if block else []:
        f = dict(line.split(None, 1) for line in rec.split("\n")[1:] if line.strip())
        j = f.get("J")
        records.append({"l": int(f["l"]), "J": eval(j) if j else None, "unit": UNIT[f["unit"]],
                        **{k: float(f.get(k, 0.0)) for k in ("e_down", "e_up", "r_con", "r_lin", "r_q", "s_con", "s_lin")}})
    return groups, kin, records


def r_ext(rec, e_lab_MeV, log=True):
    e = e_lab_MeV * rec["unit"]
    v = rec["r_con"] + rec["r_lin"] * e + rec["r_q"] * e * e
    if log:
        v -= rec["s_lin"] * (rec["e_up"] - rec["e_down"])
        v -= (rec["s_con"] + rec["s_lin"] * e) * math.log((rec["e_up"] - e) / (e - rec["e_down"]))
    return v


def functions(l, e, mn, mu, a):
    k = math.sqrt(2.0 * mn * mu / (mn + mu) * UCONV * abs(e)) / HBARC
    rho = k * a
    if e < 0:
        return -rho, 0.0, 0.0, k                 # an s-wave level below threshold
    if l == 0:
        return 0.0, rho, rho, k
    return -1.0 / (1 + rho * rho), rho ** 3 / (1 + rho * rho), rho - math.atan(rho), k


def cross_sections(groups, kin, records, e, shift, mode):
    mn, mu, a = kin
    el = cap = 0.0
    for (j, _), g in groups.items():
        l, lev = g["l"], list(g["levels"].values())
        s, p, phi, k = functions(l, e, mn, mu, a)
        b = functions(l, min(x[0] for x in lev), mn, mu, a)[0] if (shift and lev) else 0.0
        if not shift:
            s = 0.0
        r = sum(gm * gm / (el_ - e - 1j * gg * gg) for el_, gm, gg in lev)
        rec = [x for x in records if x["l"] == l and x["J"] in (None, j)]
        if rec and mode != "no-rext":
            r += r_ext(rec[0], e * (mn + mu) / mu, mode != "no-log")
        L = complex(s - b, p)
        u = cmath.exp(-2j * phi) * (1 + 2j * p * r / (1 - r * L))
        c = math.pi / k ** 2 * 0.01 * (2 * j + 1) / 2.0
        el += c * abs(1 - u) ** 2
        cap += c * 4.0 * p * r.imag / abs(1 - L * r) ** 2
    return el, cap


def main():
    azr, out, kind, conv, tol = sys.argv[1:6]
    mode = sys.argv[6][2:] if len(sys.argv) > 6 else ""
    groups, kin, records = model(azr)
    worst, rows = 0.0, 0
    for line in open(out):
        f = line.split()
        if len(f) < 4:
            continue
        t = cross_sections(groups, kin, records, float(f[0]), conv == "shift1", mode)[0 if kind == "el" else 1]
        worst = max(worst, abs(float(f[3]) - t) / abs(t))
        rows += 1
    ok = rows > 20 and worst <= float(tol)
    print("%-4s %s: %d energies, max |rel diff| %.2e (tol %s): %s" % (kind, conv, rows, worst, tol, "ok" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
