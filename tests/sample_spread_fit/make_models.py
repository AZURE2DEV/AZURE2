#!/usr/bin/env python3
"""Models for tests/sample_spread_fit, built at run time (check.sh, tests/pyazr/spread_fit_test.py) into a work
directory (project format 3): the width of the distribution of a sample's areal density as a fit parameter (target
field ``areal_density_spread gaussian|uniform <value> atoms/b|atoms/cm2|% fit|fixed [prior <centre> <width>[%]]``,
parameter ``<target>.areal_density_spread`` of kind thickness_spread).

Two families, each built with the generator of an existing test:

MIXTURE (tests/sample_mixture_doppler: n + 238U and n + 12C in one sample, formal Reich-Moore).  Two transmission
data sets, ``lo`` (eV resonances, free-gas Doppler 300 K) on sample SL and ``hi`` (keV resonances, Doppler and a
Gaussian beam spread) on sample SH, for the derivative of the model with respect to the width:

    name   SL                       SH
    A      gaussian 20 %            uniform 0.3 n, in atoms/b
    B      uniform 30 %             gaussian 0.2 n, in atoms/b
    C      gaussian 0.2 n atoms/b   uniform 30 %
    D      uniform 0.3 n atoms/cm2  gaussian 20 %

  j_A .. j_D    the two widths the only free parameters (areal densities, temperatures, abundances, levels fixed)
  jn_A .. jn_D  with both areal densities, both temperatures and both 12C abundances free as well (jn_A: every
                width of the levels too)

N12C (tests/transmission_yield on tests/reaction_rate/models/n12C.azr; Brune parameters, so a saved fit reopens).
One transmission of a 12C sample N_S atoms/b thick, 0.30 .. 0.65 MeV:

  truth_g, truth_gfixed   'gaussian 12 %' and 'gaussian 12 % fixed' (the same run: the mode left out is fixed)
  truth_u                 'uniform 0.15 atoms/b'
  refusals                r_*.azr.in (refused when read)

and, once truth_g and truth_u have been calculated (``fitdata``: their values become the data, 1 % errors, and
5 % errors for the prior fits), with every level parameter fixed:

  fit_g       'gaussian 5 % fit' on the gaussian data              -> 12 %
  fit_gabs    'gaussian 0.03 atoms/b fit'                          -> 0.12 N_S atoms/b
  fit_u       'uniform 6e22 atoms/cm2 fit' on the uniform data     -> 0.15 atoms/b
  fit_shared  the gaussian data as two data sets (two energy windows) on one sample: one parameter
  fit_n       the areal density free too (start 0.9 N_S), 'gaussian 5 % fit'
  fit_prior   'gaussian 5 % fit prior 5 1' on the 5 % data: held between 5 % and 12 %
  fit_tight   'gaussian 5 % fit prior 5 0.001' on the 5 % data: stays at 5 %
  fixed_prior 'gaussian 5 % fixed prior 5 1': a parameter, fixed, without a penalty
  limit_g     the sample entered at N_LIMIT, a third too thick (fixed), 'gaussian 20 % fit': the data want a width
              above the limit n/3 of the Gaussian; limit_gabs the same from 'gaussian 0.1 atoms/b fit' (limit
              N_LIMIT/3 atoms/b); limit_u: three times too thick, 'uniform 50 % fit' (limit n)

    python3 make_models.py <n12C.azr> <workdir>
    python3 make_models.py fitdata <n12C.azr> <truth_g run dir> <truth_u run dir> <workdir>
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name, *path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, "..", *path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


mix = _load("mixture_models", "sample_mixture_doppler", "make_models.py")
ty = _load("ty_models", "transmission_yield", "make_models.py")

N_S = 0.6                   # atoms/b, the 12C sample (n sigma_t up to 4)
G_TRUE, U_TRUE = 0.12, 0.15  # the gaussian rms as a fraction of N_S; the uniform half-width in atoms/b
G_START = 0.05
N_LIMIT = 0.8
SIGMA_PRIOR, SIGMA_TIGHT = 0.01, 1.0e-5   # 'prior 5 1' and 'prior 5 0.001', as fractions
N_LOW, N_HIGH = mix.N_LOW, mix.N_HIGH
# the widths of the mixture's samples: (SL, SH), each (text, shape, relative, value in the parameter's unit)
COMBOS = {
    "A": (("gaussian 20 %", "gaussian", True, 0.20), ("uniform %.10g atoms/b" % (0.3 * N_HIGH), "uniform", False, 0.3 * N_HIGH)),
    "B": (("uniform 30 %", "uniform", True, 0.30), ("gaussian %.10g atoms/b" % (0.2 * N_HIGH), "gaussian", False, 0.2 * N_HIGH)),
    "C": (("gaussian %.10g atoms/b" % (0.2 * N_LOW), "gaussian", False, 0.2 * N_LOW), ("uniform 30 %", "uniform", True, 0.30)),
    "D": (("uniform %.10g atoms/cm2" % (0.3 * N_LOW * 1e24), "uniform", False, 0.3 * N_LOW), ("gaussian 20 %", "gaussian", True, 0.20)),
}


def mixture_sample(name, n, spread, form):
    """mix.sample with the field areal_density_spread after the areal density; form: 'fit' or 'fixed' for n, T, w."""
    lines = mix.sample(name, n, mix.W, doppler=form, n_form=form, w_form=form).rstrip("\n").split("\n")
    at = next(i for i, line in enumerate(lines) if line.strip().startswith("areal_density "))
    lines.insert(at + 1, "    areal_density_spread " + spread)
    return "\n".join(lines) + "\n\n"


def mixture_models(work):
    os.makedirs(os.path.join(work, "data"), exist_ok=True)
    both = ["238U", "12C"]
    for dat, energies in (("low.dat", mix.E_GRAD_LOW), ("high.dat", mix.E_GRAD_HIGH)):
        with open(os.path.join(work, "data", dat), "w") as f:
            for e in energies:
                f.write("%.10e 0 0.8 0.02\n" % (e * 1e-6))
    data = mix.dataset("lo", both, "low.dat", "SL") + mix.dataset("hi", both, "high.dat", "SH", "B")
    for combo, (low, high) in COMBOS.items():
        for prefix, form in (("j_", "fixed"), ("jn_", "fit")):
            targets = (mixture_sample("SL", N_LOW, low[0] + " fit", form) + mixture_sample("SH", N_HIGH, high[0] + " fit", form) +
                       mix.BEAM)
            mix.project(work, prefix + combo, data=data, targets=targets, free=(prefix + combo == "jn_A"))


def carbon_sample(name, n, spread, fit="fixed", kind="sample"):
    rec = ty.sample(name, n, fit)
    if kind != "sample":
        rec = ty.record("target " + name, [("kind", kind)])
    return rec + ["    %-14s %s" % ("areal_density_spread", spread)]


def carbon_models(src, work):
    head, _, _, _, tail = ty.split(open(src).read())
    head = ty.fix_all(head)
    os.makedirs(os.path.join(work, "data"), exist_ok=True)
    with open(os.path.join(work, "data", "d.dat"), "w") as f:
        for e in ty.E_DATA:
            f.write("%.6f 0 0.5 0.05\n" % e)
    with open(os.path.join(work, "data", "g.dat"), "w") as f:
        for e in ty.E_DATA:
            f.write("%.6f 0 1.0e-7 1.0e-8\n" % e)

    def model(name, data, targets, suffix=".azr"):
        ty.write(os.path.join(work, name + suffix), ty.project(head, tail, data, (), targets))

    d = [ty.dataset("d", "T", "d.dat", "S")]
    model("truth_g", d, [carbon_sample("S", N_S, "gaussian %g %%" % (100 * G_TRUE))])
    model("truth_gfixed", d, [carbon_sample("S", N_S, "gaussian %g %% fixed" % (100 * G_TRUE))])
    model("truth_u", d, [carbon_sample("S", N_S, "uniform %g atoms/b" % U_TRUE)])

    def refused(name, spread, data=d, kind="sample"):
        model(name, data, [carbon_sample("S", N_S, spread, kind=kind)], suffix=".azr.in")

    refused("r_g40", "gaussian 40 % fit")
    refused("r_u120", "uniform %g atoms/b fit" % (1.2 * N_S))
    refused("r_zero", "gaussian 0 % fit")
    refused("r_zeroprior", "uniform 0 atoms/b fixed prior 0.01 0.01")
    refused("r_gridmax", "gaussian 5 % fit grid_max 20")
    refused("r_nomode", "gaussian 5 % prior 5 1")
    refused("r_mode", "gaussian 5 % free")
    refused("r_unit", "gaussian 5 b fit")
    refused("r_width", "gaussian 5 % fit prior 5 -1")
    refused("r_yield", "gaussian 5 % fit", data=[ty.dataset("g", "Y", "g.dat", "S")])
    refused("r_none", "gaussian 5 % fit", kind="none")


def fitdata(src, truth_g, truth_u, work):
    head, _, _, _, tail = ty.split(open(src).read())
    head = ty.fix_all(head)
    for name, run in (("tg", truth_g), ("tu", truth_u)):
        rows = []
        for line in open(os.path.join(run, "output", "AZUREOut_aa=1_R=1.out")):
            f = line.split()
            if len(f) >= 4 and not line.startswith("#"):
                rows.append(float(f[3]))
        if len(rows) != len(ty.E_DATA):
            sys.exit("make_models fitdata: %d values in %s, want %d" % (len(rows), run, len(ty.E_DATA)))
        for suffix, err in (("", 0.01), ("w", 0.05)):
            with open(os.path.join(work, "data", name + suffix + ".dat"), "w") as f:
                for e, v in zip(ty.E_DATA, rows):
                    f.write("%.6f 0 %.10e %.10e\n" % (e, v, err * v))

    def model(name, data, targets):
        ty.write(os.path.join(work, name + ".azr"), ty.project(head, tail, data, (), targets))

    start = "gaussian %g %%" % (100 * G_START)
    g = [ty.dataset("d", "T", "tg.dat", "S")]
    gw = [ty.dataset("d", "T", "tgw.dat", "S")]
    model("fit_g", g, [carbon_sample("S", N_S, start + " fit")])
    model("fit_gabs", g, [carbon_sample("S", N_S, "gaussian 0.03 atoms/b fit")])
    model("fit_u", [ty.dataset("d", "T", "tu.dat", "S")], [carbon_sample("S", N_S, "uniform 6e22 atoms/cm2 fit")])
    model("fit_shared", [ty.dataset("d1", "T", "tg.dat", "S", window="0.29 0.47"), ty.dataset("d2", "T", "tg.dat", "S", window="0.47 0.66")],
          [carbon_sample("S", N_S, start + " fit")])
    model("fit_n", g, [carbon_sample("S", 0.9 * N_S, start + " fit", fit="fit")])
    model("fit_prior", gw, [carbon_sample("S", N_S, start + " fit prior %g %g" % (100 * G_START, 100 * SIGMA_PRIOR))])
    model("fit_tight", gw, [carbon_sample("S", N_S, start + " fit prior %g %g" % (100 * G_START, 100 * SIGMA_TIGHT))])
    model("limit_g", g, [carbon_sample("S", N_LIMIT, "gaussian 20 % fit")])
    model("limit_gabs", g, [carbon_sample("S", N_LIMIT, "gaussian 0.1 atoms/b fit")])
    model("limit_u", g, [carbon_sample("S", 3 * N_S, "uniform 50 % fit")])
    model("fixed_prior", gw, [carbon_sample("S", N_S, start + " fixed prior %g %g" % (100 * G_START, 100 * SIGMA_PRIOR))])


if __name__ == "__main__":
    if sys.argv[1] == "fitdata":
        fitdata(*sys.argv[2:6])
        sys.exit(0)
    os.makedirs(sys.argv[2], exist_ok=True)
    mixture_models(sys.argv[2])
    carbon_models(sys.argv[1], sys.argv[2])
