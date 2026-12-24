#!/usr/bin/env python3
"""Models for tests/sample_thickness_spread, built at run time (check.sh) into a work directory (project format 3).

The nuclei, levels and record writers are those of tests/sample_mixture_doppler/make_models.py (n + 238U with levels
at 6.674, 20.871 and 2000 eV, n + 12C with invented levels at 11.5 and 2030 eV; formal Reich-Moore), imported from
there; this file adds the field areal_density_spread to the sample and the energies and thicknesses of its cases.

  PLAIN (no Doppler, no resolution; 238U alone, E around the 6.674 eV level, sigma up to 2.4e4 b)
    p_none            n = N_P, no spread: sigma = -ln(T)/n for the closed forms
    p_zero            the same with 'areal_density_spread gaussian 0 %' (must be byte-identical to p_none)
    p_g54             gaussian 5.4 %          p_gabs   the same rms in atoms/b
    p_g30             gaussian 30 % (the cut at zero thickness is felt: z = n/d - d sigma down to 0.5)
    p_u9              uniform 9 %             p_ucm2   the same half-width in atoms/cm2
    p_black_none, p_black_g54, p_black_u50    n = N_BLACK (n sigma up to 1200: beyond n sigma = (n/d)^2 = 343 the
                      untruncated Gaussian form grows), no spread / gaussian 5.4 % / uniform 50 %
  ORDER (238U alone, around the 2000 eV level, n = N_ORDER: n sigma = 19 at the peak)
    o_res             uniform 60 %, Gaussian beam spread SIGMA_LAB         o_res_none  the same without the spread
    o_fine            no spread, no effect, on a fine grid (the test averages over n and folds itself)
    od_res, od_fine   the same with Doppler 300 K (od_fine: Doppler alone)
  MIXTURE (238U 0.6 + 12C 0.4)
    m_low             LOW energies, Doppler 300 K, gaussian 10 %;  mu_low, mc_low: one nucleus each on n w_k, no spread
    m_res             around 2000 / 2030 eV, Doppler + Gaussian beam spread, uniform 40 % of n = N_MIX
    mu_fine, mc_fine  one nucleus each, Doppler alone, fine grid
  grad                data sets on the mixture (LOW: Doppler, gaussian 8 %; HIGH: Doppler + beam spread, uniform with
                      an absolute half-width) with every width, the thicknesses, the 12C abundances and the
                      temperatures free, for the gradient check
  refusals            written as *.azr.in (refused when read): r_g40, r_u120, r_neg, r_fit, r_unit, r_yield, r_none

    python3 make_models.py <workdir>
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("mixture_models", os.path.join(HERE, "..", "sample_mixture_doppler", "make_models.py"))
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

N_P, N_BLACK = 4.0e-4, 0.05            # atoms/b
N_ORDER, N_MIX = 0.015, 0.02
W = base.W
E_PLAIN = sorted(set(base.frange(5.0, 6.4, 0.2) + base.frange(6.44, 6.90, 0.01) + base.frange(7.0, 9.0, 0.25)))
E_RES = base.frange(1985.0, 2015.0, 1.25)
E_RES_MIX = base.frange(1985.0, 2045.0, 2.5)
E_FINE = base.frange(1960.0, 2040.0, 0.02)
E_FINE_MIX = base.frange(1955.0, 2075.0, 0.05)
E_GRAD_LOW = [6.6, 6.674, 6.75, 11.3, 11.5, 11.7, 20.8, 20.871]
E_GRAD_HIGH = [1998.0, 2002.0, 2026.0, 2030.0, 2036.0]


def sample(name, n, weights, spread=None, **kw):
    """base.sample with the field areal_density_spread after the areal density."""
    text = base.sample(name, n, weights, **kw)
    if spread is None:
        return text
    lines = text.rstrip("\n").split("\n")
    at = next(i for i, line in enumerate(lines) if line.strip().startswith("areal_density "))
    lines.insert(at + 1, "    areal_density_spread " + spread)
    return "\n".join(lines) + "\n\n"


def main(work):
    os.makedirs(os.path.join(work, "data"), exist_ok=True)
    u, both = ["238U"], ["238U", "12C"]
    one = {k: {k: 1.0} for k in W}

    def x(nuclei, energies, **kw):
        return base.extrapolation("x", nuclei, energies, **kw)

    def plain(name, n, spread):
        base.project(work, name, extrapolations=x(u, E_PLAIN, points=0),
                     targets=sample("S", n, one["238U"], spread, doppler=None))

    plain("p_none", N_P, None)
    plain("p_zero", N_P, "gaussian 0 %")
    plain("p_g54", N_P, "gaussian 5.4 %")
    plain("p_gabs", N_P, "gaussian %.10g atoms/b" % (0.054 * N_P))
    plain("p_g30", N_P, "gaussian 30 %")
    plain("p_u9", N_P, "uniform 9 %")
    plain("p_ucm2", N_P, "uniform %.10g atoms/cm2" % (0.09 * N_P * 1e24))
    plain("p_black_none", N_BLACK, None)
    plain("p_black_g54", N_BLACK, "gaussian 5.4 %")
    plain("p_black_u50", N_BLACK, "uniform 50 %")

    # ORDER: the average over n at each energy, then the resolution
    for name, doppler in (("o", None), ("od", "fixed")):
        base.project(work, name + "_res", extrapolations=x(u, E_RES, beam="B"),
                     targets=sample("S", N_ORDER, one["238U"], "uniform 60 %", doppler=doppler) + base.BEAM)
        base.project(work, name + "_fine", extrapolations=x(u, E_FINE, points=400 if doppler else 0),
                     targets=sample("S", N_ORDER, one["238U"], doppler=doppler))
    base.project(work, "o_res_none", extrapolations=x(u, E_RES, beam="B"),
                 targets=sample("S", N_ORDER, one["238U"], doppler=None) + base.BEAM)

    # MIXTURE: sigma is the abundance-weighted sum of the Doppler-broadened cross sections
    base.project(work, "m_low", extrapolations=x(both, base.E_LOW), targets=sample("S", base.N_LOW, W, "gaussian 10 %"))
    for k, name in (("238U", "mu"), ("12C", "mc")):
        base.project(work, name + "_low", extrapolations=x([k], base.E_LOW), targets=sample("S", base.N_LOW * W[k], one[k]))
        base.project(work, name + "_fine", extrapolations=x([k], E_FINE_MIX), targets=sample("S", N_MIX * W[k], one[k]))
    base.project(work, "m_res", extrapolations=x(both, E_RES_MIX, beam="B"),
                 targets=sample("S", N_MIX, W, "uniform 40 %") + base.BEAM)

    # gradient check
    for dat, energies in (("low.dat", E_GRAD_LOW), ("high.dat", E_GRAD_HIGH)):
        with open(os.path.join(work, "data", dat), "w") as f:
            for e in energies:
                f.write("%.10e 0 0.8 0.02\n" % (e * 1e-6))
    base.project(work, "grad",
                 data=base.dataset("lo", both, "low.dat", "SL") + base.dataset("hi", both, "high.dat", "SH", "B"),
                 targets=(sample("SL", base.N_LOW, W, "gaussian 8 %", doppler="fit", n_form="fit", w_form="fit") +
                          sample("SH", base.N_HIGH, W, "uniform %.10g atoms/b" % (0.3 * base.N_HIGH), doppler="fit",
                                 n_form="fit", w_form="fit") + base.BEAM), free=True)

    # refusals (read by the test as r_*.azr.in -> t.azr)
    def refused(name, spread, quantity="transmission", kind=None):
        target = sample("S", N_P, one["238U"], spread, doppler=None)
        if kind:
            target = target.replace("kind sample", "kind " + kind)
        if quantity == "neutron_yield":
            extrap = ("extrapolation x\n    reaction 238U(n,g)239U\n    quantity neutron_yield\n    unit 1\n    energies " +
                      base.elist(E_PLAIN[:5]) + "\n    target S\n\n")
        else:
            extrap = base.extrapolation("x", u, E_PLAIN[:5], quantity=quantity, points=0)
        base.project(work, name, extrapolations=extrap, targets=target)
        os.replace(os.path.join(work, name + ".azr"), os.path.join(work, name + ".azr.in"))

    refused("r_g40", "gaussian 40 %")
    refused("r_u120", "uniform 120 %")
    refused("r_neg", "gaussian -1 %")
    refused("r_fit", "gaussian 5 % fit")
    refused("r_unit", "gaussian 5 b")
    refused("r_yield", "gaussian 5 %", quantity="neutron_yield")
    refused("r_none", "gaussian 5 %", kind="none")


if __name__ == "__main__":
    main(sys.argv[1])
