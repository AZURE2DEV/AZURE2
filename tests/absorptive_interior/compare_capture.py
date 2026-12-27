#!/usr/bin/env python3
"""Compare four runs of models/capture.azr with data/reference_capture.csv (make_capture_reference.py).

    compare_capture.py REAL TERMS LEVEL LEVEL_TERMS REFERENCE.csv TOL_TERMS TOL_LEVEL

Each run's AZUREOut_*.extrap has the capture cross section (column 4) at the reference's energies (column 1).  The
ratios TERMS/REAL, LEVEL/REAL and LEVEL_TERMS/REAL must equal the reference's within TOL_TERMS (the first; relative)
and TOL_LEVEL (the other two), and LEVEL_TERMS/LEVEL -- the effect of the terms on the level, in which the reference's
and the engine's common treatment of the level cancels -- within TOL_TERMS x 5.  Standard library only.
"""
import sys


def sigma(path):
    return [(float(f[0]), float(f[3])) for f in (ln.split() for ln in open(path)) if len(f) >= 4 and f[0][0] != "#"]


def main():
    runs = [sigma(p) for p in sys.argv[1:5]]
    ref = [[float(x) for x in ln.split(",")] for ln in open(sys.argv[5]) if ln.strip() and ln[0] != "#"]
    tol_terms, tol_level = float(sys.argv[6]), float(sys.argv[7])
    if any(len(r) != len(ref) for r in runs):
        raise SystemExit(f"rows: {[len(r) for r in runs]} against {len(ref)} of the reference")
    worst = [0.0, 0.0, 0.0]
    for i, row in enumerate(ref):
        if any(abs(r[i][0] - row[0]) > 1e-9 for r in runs):
            raise SystemExit(f"row {i + 1}: energies {[r[i][0] for r in runs]}, reference {row[0]}")
        real, terms, level, both = (r[i][1] for r in runs)
        worst[0] = max(worst[0], abs(terms / real / row[1] - 1.0))
        worst[1] = max(worst[1], abs(level / real / row[2] - 1.0), abs(both / real / row[3] - 1.0))
        worst[2] = max(worst[2], abs((both / level) / (row[3] / row[2]) - 1.0))
    text = f"terms {worst[0]:.1e}, level {worst[1]:.1e}, terms on the level {worst[2]:.1e} (relative)"
    if worst[0] > tol_terms or worst[1] > tol_level or worst[2] > 5.0 * tol_terms:
        raise SystemExit("differs: " + text)
    print(text)


if __name__ == "__main__":
    main()
