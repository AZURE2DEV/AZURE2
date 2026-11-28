#!/usr/bin/env python3
"""Make the SYNTHETIC data of this example (x errors: energy uncertainties of the data points).

The model is test project T1 (tests/upgrade/T1, p + 12C -> 13N with known parameters): radiative capture to the
ground state across the 1/2+ level at E_x = 2.365 MeV (Gamma_p = 33 keV).  Every level but that one is fixed, and of
that level the energy, Gamma_p and Gamma_gamma0 are free.  40 points between E_lab = 0.38 and 0.54 MeV; each point's
true beam energy differs from its nominal one by a Gaussian scatter of sigma_E = 2 keV (lab), point to point and
uncorrelated; the value is the model at the true energy with 4 % Gaussian noise, the error column 4 % of the model.
The data file states the nominal energy and sigma_E = 2 keV in a fifth column.  Two projects are written:
x_errors_synthetic.azr reads the column (energy_error column), x_errors_off.azr does not.

Run from this folder with pyazr importable:  python3 generate.py   (seed fixed: the files of the repository)
"""
import os
import shutil
import tempfile

import numpy as np
from pyazr import Session

HERE = os.path.dirname(os.path.abspath(__file__))
T1 = os.path.join(HERE, "..", "..", "tests", "upgrade", "T1", "T1.azr")
SIGMA_KEV, NOISE, SEED = 2.0, 0.04, 2026
E = np.linspace(0.38, 0.54, 40)

text = open(T1).read()
lines = []
for line in text[text.index("<levels>"):text.index("</levels>")].split("\n"):
    f = line.split()
    if len(f) > 20:
        if f[2] != "2.365" or f[5] == "3":  # fix every other level, and the 2.365 level's capture to the 1.0 MeV state
            f[3], f[10] = "1", "1"
        line = " ".join(f)
    lines.append(line)
levels = "\n".join(lines)


def project(path, datafile, with_field):
    record = ("# SYNTHETIC data (generate.py): T1's capture to the ground state, energy scatter sigma_E = 2 keV\n"
              "dataset capture\n"
              "    reaction       12C(p,g)13N\n"
              "    quantity       sigma\n"
              "    unit           b\n"
              f"    file           {datafile}\n"
              "    columns        E_lab[MeV] _ value error energy_error[keV]\n"
              "    energy_window  0.3 0.7 MeV\n"
              "    norm           1 fixed\n" + ("    energy_error   column\n" if with_field else ""))
    t = text[:text.index("<levels>")] + levels + text[text.index("</levels>"):]
    t = t[:t.index("<data>") + len("<data>\n")] + record + t[t.index("</data>"):]
    t = t[:t.index("<extrapolations>") + len("<extrapolations>\n")] + t[t.index("</extrapolations>"):]
    open(path, "w").write(t)


def model_at(energies):
    """T1's capture cross section (b, c.m.) at these lab energies, from a session on a scratch copy."""
    tmp = tempfile.mkdtemp()
    try:
        for d in ("data", "output", "checks"):
            os.makedirs(os.path.join(tmp, d))
        with open(os.path.join(tmp, "data", "e.dat"), "w") as fh:
            for e in energies:
                fh.write(f"{e:.9f} 0 1 1 0\n")
        project(os.path.join(tmp, "e.azr"), "data/e.dat", False)
        return np.asarray(Session(os.path.join(tmp, "e.azr")).evaluate().data[0].model, float)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


rng = np.random.default_rng(SEED)
true_energy = E + SIGMA_KEV * 1e-3 * rng.standard_normal(E.size)
f = model_at(true_energy)
y = f * (1.0 + NOISE * rng.standard_normal(E.size))
with open(os.path.join(HERE, "data", "capture_synthetic.dat"), "w") as fh:
    fh.write("# SYNTHETIC data, made by generate.py (not a measurement): 12C(p,g)13N to the ground state from test project\n"
             "# T1's parameters at true lab energies scattered by sigma_E = 2 keV about the nominal ones; 4 % noise.\n"
             "# E_lab (MeV, nominal)  angle (unused)  sigma (b, lab = c.m. for an integrated cross section)  error (b)\n"
             "# sigma_E (keV, lab)\n")
    for e, v, d in zip(E, y, NOISE * np.abs(f)):
        fh.write(f"{e:.6f} 0 {v:.6e} {d:.4e} {SIGMA_KEV:.1f}\n")
project(os.path.join(HERE, "x_errors_synthetic.azr"), "data/capture_synthetic.dat", True)
project(os.path.join(HERE, "x_errors_off.azr"), "data/capture_synthetic.dat", False)
print("wrote data/capture_synthetic.dat, x_errors_synthetic.azr, x_errors_off.azr")
