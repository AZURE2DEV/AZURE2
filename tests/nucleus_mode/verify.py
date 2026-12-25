#!/usr/bin/env python3
"""tests/nucleus_mode: an extrapolation of a project against a weighted sum of others, point by point.

usage: verify.py <rel tol> <file>:<block> <weight>:<file>:<block> [<weight>:<file>:<block> ...]

A file is an AZUREOut_aa=<key>_R=<key>.extrap; it holds one block per extrapolation of its pairs in the order of
<extrapolations>, blank lines between (a sum is written with its first term's pairs); the cross section is column 4.
The blocks are compared row by row: every project of the suite has the same lab energies (column 1 is the c.m. energy
of the block's entrance pair, compared only between one block and one other).
Prints the number of energies and the largest |first / sum - 1|; exit status 0 when it is within the tolerance at
more than 40 energies, 1 otherwise (2: a file or a block that is not there)."""
import sys


def column(spec):
    path, _, block = spec.rpartition(":")
    blocks, cur = [], []
    try:
        lines = open(path).read().split("\n")
    except OSError:
        print(f"no file {path}")
        sys.exit(2)
    for line in lines + [""]:
        f = line.split()
        if len(f) >= 4:
            cur.append((float(f[0]), float(f[3])))
        elif cur:
            blocks.append(cur)
            cur = []
    if int(block) >= len(blocks):
        print(f"{path} has {len(blocks)} block(s), not block {block}")
        sys.exit(2)
    return blocks[int(block)]


def main(argv):
    tol, first = float(argv[1]), column(argv[2])
    terms = []
    for spec in argv[3:]:
        w, _, rest = spec.partition(":")
        terms.append((float(w), column(rest)))
    if any(len(t) != len(first) for _, t in terms):
        print("the blocks have different numbers of energies: %s" % ([len(first)] + [len(t) for _, t in terms],))
        return 1
    worst = 0.0
    for i, (e, value) in enumerate(first):
        ref = sum(w * t[i][1] for w, t in terms)
        if (len(terms) == 1 and abs(terms[0][1][i][0] - e) > 1e-9 * abs(e)) or ref == 0.0:
            print(f"row {i + 1}: another energy, or a reference of zero")
            return 1
        worst = max(worst, abs(value / ref - 1.0))
    ok = len(first) > 40 and worst <= tol
    print("%d energies, max |rel diff| %.2e (tol %g): %s" % (len(first), worst, tol, "ok" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
