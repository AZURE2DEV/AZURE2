#!/usr/bin/env python3
"""Numbers for tests/shared_doppler_temperature/check.sh.

  same A B          the output files AZUREOut_* of run directories A and B: the largest relative difference of their
                    numbers, the number of files, the number of numbers, and how many files are equal byte for byte
                    -> "<max rel> <files> <numbers> <identical files>"
  data RUN OUT N    the data of the fit that must recover a temperature: every N-th point of the extrapolations
                    x1, x2, x3 of run directory RUN (make_models.py recover_own) as d1.dat, d2.dat, d3.dat in
                    OUT/data (E_lab from make_models.py, 1 % errors), and the project OUT/t.azr (recover_text)
                    -> "<points written>"
"""
import glob
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def numbers(path):
    out = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            for token in line.split():
                try:
                    out.append(float(token))
                except ValueError:
                    pass
    return out


def same(a, b):
    files = sorted(glob.glob(os.path.join(a, "output", "AZUREOut_*")))
    if not files:
        raise SystemExit("no output files in " + a)
    worst, count, identical = 0.0, 0, 0
    for f in files:
        g = os.path.join(b, "output", os.path.basename(f))
        if not os.path.isfile(g):
            raise SystemExit("missing " + g)
        with open(f, "rb") as x, open(g, "rb") as y:
            identical += x.read().replace(b"\r", b"") == y.read().replace(b"\r", b"")
        u, v = numbers(f), numbers(g)
        if len(u) != len(v) or not u:
            raise SystemExit("different shapes: " + f)
        for p, q in zip(u, v):
            if p != p or q != q:
                raise SystemExit("nan in " + f)
            worst = max(worst, abs(p - q) / max(abs(p), abs(q), 1e-300))
        count += len(u)
    print("%.3e %d %d %d" % (worst, len(files), count, identical))


def data(run, out, step):
    spec = importlib.util.spec_from_file_location("shared_models", os.path.join(HERE, "make_models.py"))
    mm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mm)
    rows = []
    with open(os.path.join(run, "output", "AZUREOut_aa=1_R=1.extrap")) as f:
        for line in f:
            c = line.split()
            if len(c) >= 4 and not line.startswith("#"):
                rows.append(float(c[3]))
    energies = {"d1": mm.E1, "d2": mm.E2, "d3": mm.E3}
    if len(rows) != sum(len(e) for e in energies.values()):
        raise SystemExit("%d rows, expected %d" % (len(rows), sum(len(e) for e in energies.values())))
    os.makedirs(os.path.join(out, "data"), exist_ok=True)
    k = written = 0
    for name in ("d1", "d2", "d3"):
        with open(os.path.join(out, "data", name + ".dat"), "w") as f:
            for i, e in enumerate(energies[name]):
                if i % step == 0:
                    f.write("%.10e 0 %.10e %.4e\n" % (e * 1e-6, rows[k], 0.01 * rows[k]))
                    written += 1
                k += 1
    with open(os.path.join(out, "t.azr"), "w") as f:
        f.write(mm.recover_text())
    print(written)


if __name__ == "__main__":
    if sys.argv[1] == "same":
        same(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "data":
        data(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    else:
        raise SystemExit(__doc__)
