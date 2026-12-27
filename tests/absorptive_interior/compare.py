#!/usr/bin/env python3
"""Compare a run of models/absorb.azr (or a variant with the same extrapolations) with data/reference.csv
(make_reference.py) or with another run.  AZUREOut_*.extrap has one block per extrapolation, in the record order: the
phase shifts of (l, 2J) = (0,1) (1,1) (1,3) (2,3) (2,5) (3,5) (3,7) at 0.5 1 2 4 MeV c.m. (28 rows; columns E_cm, E_x,
angle, value), then dsigma/dOmega at 40, 90, 140 deg c.m. for each energy (12 rows).  Standard library only.

    compare.py EXTRAP REFERENCE.csv TOL_DEG TOL_REL          phases = arg(S)/2 within TOL_DEG, cross sections within TOL_REL
    compare.py EXTRAP EXTRAP2 --same  [EMAX]                 the two runs' rows identical as text (up to E_cm <= EMAX)
    compare.py EXTRAP EXTRAP2 --differ EMIN                  every cross section above EMIN differs by > 1e-6 relative
"""
import cmath
import math
import sys

WAVES = [(0, 1), (1, 1), (1, 3), (2, 3), (2, 5), (3, 5), (3, 7)]


def rows(path):
    r = [ln.split() for ln in open(path) if ln.strip() and not ln.lstrip().startswith("#")]
    if len(r) != 40:
        raise SystemExit(f"{path}: expected 40 rows (28 phases, 12 cross sections), got {len(r)}")
    return r


def wrap(d):
    while d > 90.0:
        d -= 180.0
    while d <= -90.0:
        d += 180.0
    return d


def against_reference(run, path, tol_deg, tol_rel):
    S, X = {}, {}
    for ln in open(path).read().split("\n")[1:]:
        f = ln.split(",")
        if f[0] == "S":
            S[((int(f[1]), int(f[2])), round(float(f[3]), 6))] = complex(float(f[4]), float(f[5]))
        elif f[0] == "X":
            X[(round(float(f[1]), 6), round(float(f[2]), 3))] = float(f[3])
    worst_deg = worst_rel = 0.0
    for i, r in enumerate(run[:28]):
        s = S[(WAVES[i // 4], round(float(r[0]), 6))]
        worst_deg = max(worst_deg, abs(wrap(float(r[3]) - math.degrees(cmath.phase(s) / 2.0))))
    for r in run[28:]:
        x = X[(round(float(r[0]), 6), round(float(r[2]), 3))]
        worst_rel = max(worst_rel, abs(float(r[3]) / x - 1.0))
    print(f"phases within {worst_deg:.2e} deg, cross sections within {worst_rel:.2e} relative")
    return 0 if worst_deg <= tol_deg and worst_rel <= tol_rel else 1


def main():
    a = rows(sys.argv[1])
    if sys.argv[3] == "--same":
        emax = float(sys.argv[4]) if len(sys.argv) > 4 else float("inf")
        b = rows(sys.argv[2])
        n = [i for i in range(40) if float(a[i][0]) <= emax]
        bad = [i for i in n if a[i] != b[i]]
        print(f"{len(n)} rows compared, {len(bad)} differ")
        return 1 if bad or not n else 0
    if sys.argv[3] == "--differ":
        emin = float(sys.argv[4])
        b = rows(sys.argv[2])
        n = [i for i in range(28, 40) if float(a[i][0]) > emin]
        same = [i for i in n if abs(float(a[i][3]) / float(b[i][3]) - 1.0) <= 1e-6]
        print(f"{len(n)} cross sections above {emin} MeV, {len(same)} unchanged")
        return 1 if same or not n else 0
    return against_reference(a, sys.argv[2], float(sys.argv[3]), float(sys.argv[4]))


if __name__ == "__main__":
    sys.exit(main())
