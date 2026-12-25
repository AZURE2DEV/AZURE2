#!/usr/bin/env python3
"""Independent truth for tests/fission: the formal R-matrix of ONE J^pi group of a neutron + 0+ model with a neutron
channel n (l = 0), fission channels f_1, f_2, ... (pair type 30; their l is only a label) and the capture eliminated
(Reich-Moore), written out as a matrix (ENDF-102 D.1.3; SAMMY manual II B1.1-B1.5):

    R_cc' = sum_lambda gamma_lc gamma_lc' / (E_lambda - E - i gamma_lg^2)     (c, c' in {n, f_1, f_2, ...})
    L = diag(i P_n, i, i, ...)          (use_shift=0: S - B = 0; a fission channel has P = 1 and S - B = 0)
    Omega = diag(e^{-i rho}, 1, 1, ...)  (a fission channel has no hard-sphere and no Coulomb phase)
    U = Omega [1 + 2i P^1/2 (1 - R L)^-1 R P^1/2] Omega,   P_n = rho = k a
    sigma_el = (pi/k^2) g |1 - U_nn|^2,  sigma_f = (pi/k^2) g sum_f |U_nf|^2,  sigma_cap = (pi/k^2) g (1 - sum_c |U_nc|^2)

The eliminated capture is written out as one explicit photon channel g_lambda per level (P = 1, L = i, coupled to
level lambda alone): its level matrix is the Reich-Moore one (gamma_lg gamma_l'g = 0 for lambda != lambda' leaves
exactly i gamma_lg^2 on the diagonal), and sigma_cap = (pi/k^2) g sum_lambda |U_n,g_lambda|^2 has no cancellation
(1 - sum |U_nc|^2 loses 1e-6 where capture is 1e-9 of unitarity, at 10 keV here).

with g = (2J+1)/2.  The level lines hold E_x and the formal amplitudes (MeV^1/2): pair type 0 gamma_n, 10 gamma_g, 30
gamma_f (its 2l column the label).  The output's first column is the c.m. energy (MeV), the fourth the cross section.

usage: verify.py <model.azr> <AZUREOut .extrap> el|cap|fis <rel tol> [--flip-label L] [--cap-without-fission]
  --flip-label L: the truth with the sign of fission channel L flipped in the SECOND level (a mutation that the
                  engine's output must fail);  --cap-without-fission: capture with the fission exits counted in it
                  (1 - |U_nn|^2: the fission exits not subtracted; a mutation)"""
import cmath
import math
import re
import sys

UCONV, HBARC = 931.49410242, 197.3269804


def model(path, flip=None):
    text = open(path).read()
    rows = [l.split() for l in re.search(r"<levels>\n(.*?)</levels>", text, re.S).group(1).split("\n") if l.strip()]
    levels, labels, kin, J = {}, set(), None, None
    for f in rows:
        lev = levels.setdefault(int(f[8]), {"f": {}})
        J = float(f[0])
        if f[26] == "0":
            kin = (float(f[17]), float(f[18]), float(f[27]))
            lev["E"], lev["n"] = float(f[2]) - float(f[22]), float(f[11])
        elif f[26] == "10":
            lev["g"] = float(f[11])
        elif f[26] == "30":
            label = int(f[7]) // 2
            labels.add(label)
            lev["f"][label] = float(f[11]) * (-1.0 if (flip is not None and label == flip and int(f[8]) == 2) else 1.0)
    return [levels[k] for k in sorted(levels)], sorted(labels), kin, J


def solve(a, b):
    """x with a x = b (complex, Gaussian elimination with partial pivoting); b a list of columns."""
    n = len(a)
    m = [list(a[i]) + [b[j][i] for j in range(len(b))] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(m[r][c]))
        m[c], m[p] = m[p], m[c]
        for r in range(n):
            if r != c:
                q = m[r][c] / m[c][c]
                m[r] = [x - q * y for x, y in zip(m[r], m[c])]
    return [[m[i][n + j] / m[i][i] for i in range(n)] for j in range(len(b))]


def cross_sections(levels, labels, kin, J, e, cap_without_fission=False):
    mn, mu, a = kin
    k = math.sqrt(2.0 * mn * mu / (mn + mu) * UCONV * e) / HBARC
    rho = k * a
    nf, nl = len(labels), len(levels)
    P = [rho] + [1.0] * (nf + nl)                    # n, the fission channels, one photon channel per level
    amps = [[lev["n"]] + [lev["f"].get(l, 0.0) for l in labels] + [lev["g"] if m == i else 0.0 for m in range(nl)]
            for i, lev in enumerate(levels)]
    n = len(P)
    R = [[sum(g[c] * g[d] / (lev["E"] - e) for g, lev in zip(amps, levels)) for d in range(n)] for c in range(n)]
    A = [[(1.0 if c == d else 0.0) - R[c][d] * 1j * P[d] for d in range(n)] for c in range(n)]
    X = solve(A, [[R[c][d] for c in range(n)] for d in range(n)])     # X[d][c] = ((1 - R L)^-1 R)_cd
    omega = [cmath.exp(-1j * rho)] + [1.0] * (n - 1)
    U = [omega[0] * ((1.0 if d == 0 else 0.0) + 2j * math.sqrt(P[0] * P[d]) * X[d][0]) * omega[d] for d in range(n)]
    c = math.pi / k ** 2 * 0.01 * (2 * J + 1) / 2.0
    el = c * abs(1 - U[0]) ** 2
    fis = c * sum(abs(u) ** 2 for u in U[1:1 + nf])
    cap = c * sum(abs(u) ** 2 for u in U[1 + nf:]) + (fis if cap_without_fission else 0.0)
    return {"el": el, "cap": cap, "fis": fis}


def main():
    args = sys.argv[1:]
    flip = int(args[args.index("--flip-label") + 1]) if "--flip-label" in args else None
    azr, out, kind, tol = args[:4]
    levels, labels, kin, J = model(azr, flip)
    worst, rows = 0.0, 0
    for line in open(out):
        f = line.split()
        if len(f) < 4:
            continue
        t = cross_sections(levels, labels, kin, J, float(f[0]), "--cap-without-fission" in args)[kind]
        worst = max(worst, abs(float(f[3]) - t) / abs(t))
        rows += 1
    ok = rows > 20 and worst <= float(tol)
    print("%-4s %d fission channels: %d energies, max |rel diff| %.2e (tol %s): %s" %
          (kind, len(labels), rows, worst, tol, "ok" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
