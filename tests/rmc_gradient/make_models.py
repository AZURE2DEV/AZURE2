#!/usr/bin/env python3
"""Models for tests/rmc_gradient, written at run time into <workdir>: the n + 238U Reich-Moore model of
tests/rmc_total (two s-wave 1/2+ levels at E_n = 6.674 and 20.871 eV, use_rmc=1, transform=0) with every level
energy and reduced width free, a third level at 36.68 eV held fixed (three levels, two channels: the channel-space
route of the solve and the gradient, where Reich-Moore makes the level energies complex), and five data sets on 24
energies from 3 to 30 eV lab:

  tot   sigma_total (b)          el    sigma of (n,n) (b)        cap   sigma of (n,g) (b): the Reich-Moore capture
  trans transmission on sample S yield neutron_yield on S

    python3 make_models.py <workdir>             placeholder data (1 +- 0.1 for every point)
    python3 make_models.py <workdir> <calcdir>   data = the model of a calculation of the placeholder project in
                                                 <calcdir> times 1 + 0.04 sin(1.7 i + 3 k), errors 3 % of the model
                                                 (chi^2 of order N, so the finite differences of the check keep
                                                 their digits)

(Reich-Moore takes the formal parameters only: use_rmc=1 with use_brune=1 is refused.)"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "rmc_total"))
import make_models as rmc  # noqa: E402  (tests/rmc_total: the levels and the sample)

ENERGIES = sorted(set([round(3.0 * 10.0 ** (i / 15.0), 5) for i in range(16)] +
                      [6.5, 6.62, 6.674, 6.73, 6.9, 20.7, 20.871, 21.05]))    # eV lab
DATA = {  # name: (reaction, quantity, unit, value, error, target)
    "tot": ("238U(n,n)238U", "sigma_total", "b", 20.0, 2.0, None),
    "el": ("238U(n,n)238U", "sigma", "b", 10.0, 1.0, None),
    "cap": ("238U(n,g)239U", "sigma", "b", 1.0, 0.1, None),
    "trans": ("238U(n,n)238U", "transmission", "1", 0.5, 0.05, "S"),
    "yield": ("238U(n,g)239U", "neutron_yield", "1", 0.1, 0.01, "S"),
}


def record(header, fields):
    return header + "\n" + "".join("    %-14s %s\n" % kv for kv in fields if kv[1] is not None) + "\n"


def free(line):
    """A <levels> line with its energy (field 4) and width (field 11) free."""
    f = line.split()
    f[3], f[10] = "0", "0"
    return " ".join(f)


def levels():
    """rmc_total's two levels, free, and the 36.68 eV resonance (Gamma_gamma 22.9, Gamma_n 34 meV) fixed."""
    two = rmc.RES
    rmc.RES = two + [(36.68, 22.9e-3, 34.0e-3)]
    try:
        lines = rmc.levels()
    finally:
        rmc.RES = two
    return [free(l) for l in lines[:4]] + lines[4:]


def model_values(calc):
    """The fit column of a calculation's AZUREOut files, per data set: the sets of one exit pair share a file, in the
    order of <data>, one block each (blocks separated by blank lines)."""
    out = {}
    for pair in (1, 2):
        names = [n for n, d in DATA.items() if (d[0].endswith("239U")) == (pair == 2)]
        blocks, cur = [], []
        for line in open(os.path.join(calc, "output", "AZUREOut_aa=1_R=%d.out" % pair)):
            f = line.split()
            if f:
                cur.append(float(f[3]))
            elif cur:
                blocks.append(cur)
                cur = []
        if cur:
            blocks.append(cur)
        if len(blocks) != len(names) or any(len(b) != len(ENERGIES) for b in blocks):
            sys.exit("make_models: %d blocks in pair %d, want %d of %d" % (len(blocks), pair, len(names), len(ENERGIES)))
        out.update(zip(names, blocks))
    return out


def main(work, calc=None):
    os.makedirs(os.path.join(work, "data"), exist_ok=True)
    model = model_values(calc) if calc else None
    data = ""
    for k, (name, (reaction, quantity, unit, value, err, tgt)) in enumerate(DATA.items()):
        with open(os.path.join(work, "data", name + ".dat"), "w") as f:
            for i, e in enumerate(ENERGIES):
                if model:
                    m = model[name][i]
                    value, err = m * (1.0 + 0.04 * math.sin(1.7 * i + 3 * k)), 0.03 * abs(m)
                f.write("%.10g 0 %.10g %.10g\n" % (e * 1e-6, value, err))
        data += record("dataset " + name, [
            ("reaction", reaction), ("quantity", quantity), ("unit", unit), ("file", "data/%s.dat" % name),
            ("columns", "E_lab[MeV] _ value error"), ("energy_window", "2e-06 4e-05 MeV"), ("norm", "1 fixed"),
            ("target", tgt)])
    sample = [("kind", "sample"), ("active", "238U"), ("areal_density", "%g atoms/b fixed" % rmc.N_SAMPLE)]
    targets = record("target S", sample)
    text = ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 + "format=3\nuse_rmc=1\nuse_brune=0\ntransform=0\n"
            "</config>\n<levels>\n" + "\n".join(levels()) +
            "\n</levels>\n<data>\n" + data + "</data>\n<extrapolations>\n</extrapolations>\n<targets>\n" + targets +
            "</targets>\n")
    with open(os.path.join(work, "rmc.azr"), "w") as f:
        f.write(text)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
