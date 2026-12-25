#!/usr/bin/env python3
"""Models for tests/shared_doppler_temperature, built at run time (check.sh) into a work directory (project format 3).

The nuclei, levels and record writers are those of tests/sample_mixture_doppler/make_models.py (n + 238U with levels
at 6.674, 20.871 and 2000 eV, n + 12C with invented levels at 11.5 and 2030 eV; formal Reich-Moore), imported from
there.  This file writes the Doppler field of a sample either with its own temperature or with the name of a
temperature record, and the temperature records.

Four samples of different areal densities:
    S1   238U + 12C, N1 atoms/b          transmission at the eV resonances (Doppler alone)
    S2   238U + 12C, N2, a beam spread   transmission around 2 keV (Doppler, then the Gaussian)
    S3   238U alone, N3                  transmission at the eV resonances
    S4   238U alone, N4                  capture yield (neutron_yield) at the eV resonances

  FIXED (extrapolations x1..x4 on S1..S4; S1 also carries areal_density_spread gaussian 8 %)
    own_fixed       every sample 'doppler free_gas 300 K fixed'
    shared_fixed    'temperature TS / value 300 K fixed', every sample 'doppler free_gas TS'
    mixed_fixed     S1 and S2 name TS, S3 and S4 carry their own 300 K
    own_cold        every sample its own 150 K (the temperature is in what is compared)
    unused_fixed    own_fixed plus a temperature record nobody names;  unused_norm: plus a normalization nobody names
  FITTED (data sets d1..d3 on S1..S3, every width free; the temperature starts at T_START, prior T_PRIOR +- T_SIGMA)
    fit_own         every sample 'doppler free_gas 310 K fit prior 300 5'
    fit_shared      TS 'value 310 K fit prior 300 5', the three samples name it
    fit_mixed       S1 and S2 name TS, S3 carries its own (the same numbers)
    fit_two_folds   fit_shared with a fourth data set on S1 through the beam: one target folded two ways
    recover_own     x1..x3 at T_TRUE, own temperatures: the source of the data of 'recover'
    recover         (written by check.sh from recover_own's output, see recover_text) TS free from 300 K without a
                    prior, widths fixed: the fit must come back to T_TRUE
  REFUSED (stored as *.azr.in: refused when read)
    r_unknown       a sample names a record that does not exist
    r_kind          a sample names the beam record
    r_unit          a temperature record in MeV
    r_zero          a temperature record at 0 K
    r_extra         'doppler free_gas TS fit' (the mode belongs to the record)
    r_novalue       'doppler free_gas K fixed': a value left out is not the name of a record (E_NOT_A_NUMBER, as
                    before the record kind existed; tests/doppler_fgm (e))
    r_section       a temperature record in <data>
    r_grid          grid_max below the value
    r_fold_own      one target with its own fitted temperature through two folds (refused before this feature too)

    python3 make_models.py <workdir>
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("mixture_models", os.path.join(HERE, "..", "sample_mixture_doppler", "make_models.py"))
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

W = base.W
N1, N2, N3, N4 = 4.0e-4, 4.0e-3, 9.0e-4, 2.5e-4   # atoms/b
T_START, T_PRIOR, T_SIGMA, T_TRUE = 310.0, 300.0, 5.0, 330.0
E1 = sorted(set(base.frange(6.44, 6.90, 0.04) + base.frange(10.9, 12.1, 0.1) + base.frange(20.5, 21.2, 0.07)))
E2 = base.frange(1985.0, 2045.0, 2.5)
E3 = sorted(set(base.frange(6.40, 6.94, 0.03) + base.frange(20.4, 21.3, 0.06)))
E4 = base.frange(6.50, 6.85, 0.025)
E_DATA = {"d1": [6.6, 6.674, 6.75, 11.3, 11.5, 11.7, 20.8, 20.871],
          "d2": [1998.0, 2002.0, 2026.0, 2030.0, 2036.0],
          "d3": [6.55, 6.65, 6.70, 6.80, 20.85, 20.9],
          "d4": [1996.0, 2000.0, 2004.0, 2028.0, 2032.0]}
OWN = "%g K fit prior %g %g" % (T_START, T_PRIOR, T_SIGMA)
BOTH, U = ["238U", "12C"], ["238U"]
ONE = {"238U": 1.0}


def temperature(name, value):
    return "temperature %s\n    value %s\n\n" % (name, value)


def sample(name, n, weights, doppler, spread=None):
    """base.sample with the text of the Doppler field after 'free_gas' given (a nuisance, or a record's name)."""
    lines = base.sample(name, n, weights, doppler="fixed").rstrip("\n").split("\n")
    at = next(i for i, line in enumerate(lines) if line.strip().startswith("doppler "))
    lines[at] = "    doppler free_gas " + doppler
    if spread:
        lines.insert(at, "    areal_density_spread " + spread)
    return "\n".join(lines) + "\n\n"


def samples(doppler):
    """S1..S4; doppler: {sample: text}."""
    return (sample("S1", N1, W, doppler["S1"], "gaussian 8 %") + sample("S2", N2, W, doppler["S2"]) +
            sample("S3", N3, ONE, doppler["S3"]) + sample("S4", N4, ONE, doppler["S4"]))


def extrapolations(which=("x1", "x2", "x3", "x4")):
    out = {"x1": base.extrapolation("x1", BOTH, E1, target="S1"),
           "x2": base.extrapolation("x2", BOTH, E2, target="S2", beam="B"),
           "x3": base.extrapolation("x3", U, E3, target="S3"),
           "x4": ("extrapolation x4\n    reaction 238U(n,g)239U\n    quantity neutron_yield\n    unit 1\n    energies " +
                  base.elist(E4) + "\n    target S4\n    quadrature points 400\n\n")}
    return "".join(out[k] for k in which)


def datasets(which=("d1", "d2", "d3")):
    out = {"d1": base.dataset("d1", BOTH, "d1.dat", "S1"), "d2": base.dataset("d2", BOTH, "d2.dat", "S2", "B"),
           "d3": base.dataset("d3", U, "d3.dat", "S3"), "d4": base.dataset("d4", BOTH, "d4.dat", "S1", "B")}
    return "".join(out[k] for k in which)


def all_(text):
    return {k: text for k in ("S1", "S2", "S3", "S4")}


def recover_text(start="300 K fit grid_max 700"):
    """The project of the fit that must find T_TRUE: d1..d3 (data files written by check.sh), one free temperature."""
    targets = temperature("TS", start) + samples(all_("TS")) + base.BEAM
    return ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 + "format=3\nuse_rmc=1\nuse_brune=0\ntransform=0\n"
            "</config>\n<levels>\n" + "\n".join(base.levels(False)) + "\n</levels>\n<data>\n" + datasets() +
            "</data>\n<extrapolations>\n</extrapolations>\n<targets>\n" + targets + "</targets>\n")


def main(work):
    os.makedirs(os.path.join(work, "data"), exist_ok=True)
    for name, energies in E_DATA.items():
        with open(os.path.join(work, "data", name + ".dat"), "w") as f:
            for k, e in enumerate(energies):
                f.write("%.10e 0 %.3f 0.02\n" % (e * 1e-6, 0.8 - 0.01 * k))

    def fixed(name, targets, **kw):
        base.project(work, name, extrapolations=extrapolations(), targets=targets + base.BEAM, **kw)

    ts = temperature("TS", "300 K fixed")
    fixed("own_fixed", samples(all_("300 K fixed")))
    fixed("shared_fixed", ts + samples(all_("TS")))
    fixed("mixed_fixed", samples({"S1": "TS", "S2": "TS", "S3": "300 K fixed", "S4": "300 K fixed"}) + ts)
    fixed("own_cold", samples(all_("150 K fixed")))
    fixed("unused_fixed", samples(all_("300 K fixed")) + temperature("TU", "77 K fit prior 77 1"))
    base.project(work, "unused_norm", extrapolations=extrapolations(), targets=samples(all_("300 K fixed")) + base.BEAM,
                 data="normalization NU\n    value 1 fit prior 1 5%\n\n")
    base.project(work, "recover_own", extrapolations=extrapolations(("x1", "x2", "x3")),
                 targets=samples(all_("%g K fixed" % T_TRUE)) + base.BEAM)

    def fitted(name, targets, which=("d1", "d2", "d3")):
        base.project(work, name, data=datasets(which), targets=targets + base.BEAM, free=True)

    tfit = temperature("TS", OWN)
    fitted("fit_own", samples(all_(OWN)))
    fitted("fit_shared", tfit + samples(all_("TS")))
    fitted("fit_mixed", tfit + samples({"S1": "TS", "S2": "TS", "S3": OWN, "S4": OWN}))
    fitted("fit_two_folds", tfit + samples(all_("TS")), which=("d1", "d2", "d3", "d4"))

    def refused(name, targets, data="", which=("d1", "d2", "d3")):
        base.project(work, name, data=data + datasets(which), targets=targets + base.BEAM)
        os.replace(os.path.join(work, name + ".azr"), os.path.join(work, name + ".azr.in"))

    refused("r_unknown", tfit + samples({"S1": "TS", "S2": "TX", "S3": "TS", "S4": "TS"}))
    refused("r_kind", tfit + samples({"S1": "TS", "S2": "B", "S3": "TS", "S4": "TS"}))
    refused("r_unit", temperature("TS", "0.0259 MeV fixed") + samples(all_("TS")))
    refused("r_zero", temperature("TS", "0 K fixed") + samples(all_("TS")))
    refused("r_extra", tfit + samples({"S1": "TS fit", "S2": "TS", "S3": "TS", "S4": "TS"}))
    refused("r_novalue", tfit + samples({"S1": "K fixed", "S2": "TS", "S3": "TS", "S4": "TS"}))
    refused("r_section", samples(all_("TS")), data=tfit)
    refused("r_grid", temperature("TS", "310 K fit grid_max 200") + samples(all_("TS")))
    refused("r_fold_own", samples(all_(OWN)), which=("d1", "d2", "d3", "d4"))


if __name__ == "__main__":
    main(sys.argv[1])
