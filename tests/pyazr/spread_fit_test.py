#!/usr/bin/env python3
"""The fitted width of the distribution of a sample's areal density (target field ``areal_density_spread
gaussian|uniform <value> atoms/b|atoms/cm2|% fit|fixed [prior <centre> <width>[%]]``; parameter
``<target>.areal_density_spread`` of kind ``thickness_spread``) through pyazr, on the models of
tests/sample_spread_fit (make_models.py).

Mixture projects (238U + 12C; one transmission under Doppler broadening, one under Doppler and a Gaussian
resolution), Gaussian and uniform widths, each in % and in atoms/b (atoms/cm2):

- the records: kind, name, value in the parameter's unit, bounds (0 .. 1/3 or 1 for a fraction, n/3 or n in atoms/b),
  shape, relative or not, the data set;
- objective().residuals_and_jacobian: the width's column against central differences of the residuals extrapolated
  from two steps (1e-7 of the column's largest entry), alone and with the areal densities, temperatures and
  abundances free; the areal density's column as well (for a relative width it carries the width's term);
  objective().value_and_grad against central differences of chi^2;
- what a wrong derivative would give: the column times 2 fails the same comparison (the comparison can fail).

n + 12C projects (a transmission calculated with 'gaussian 12 %' or 'uniform 0.15 atoms/b' as data):

- fit_with_engine (lm and migrad-gradient) from 5 % returns 12 %; from 6e22 atoms/cm2, 0.15 atoms/b; with the areal
  density free as well, both;
- a prior: terms["thickness-spread priors"] = ((d - d0)/sigma)^2 at any d, objective() = chi2 + that, the fit under
  'prior 5 1' ends between 5 % and 12 % and under 'prior 5 0.001' at 5 %; 'fixed prior' is a fixed parameter;
- save_fit (verified by the reopening it does itself) writes the fitted width into the field in the unit it was
  written in (per cent, atoms/b, atoms/cm2) and keeps the mode and the prior; the reopened project has the same
  fit vector and the same chi-squared;
- a fit against the limit ends on it (1/3), inside the bounds;
- refusals when the project is read: a start above the limit, a start of 0, grid_max, a neutron_yield's sample, a
  target that is not a sample.

Needs the compiled module and skips cleanly without it.

Run from anywhere:  python3 tests/pyazr/spread_fit_test.py
"""
import importlib.util
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
SUITE = os.path.join(ROOT, "tests", "sample_spread_fit")
N12C = os.path.join(ROOT, "tests", "reaction_rate", "models", "n12C.azr")
sys.path.insert(0, ROOT)

try:
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    import numpy as np
    import pyazr
    from pyazr import Session
    from pyazr import _azure2  # noqa: F401
except Exception as err:
    print(f"skip: {type(err).__name__}: {err}")
    sys.exit(77)

failures = []
KIND = "thickness_spread"


def check(name, ok, detail="", quiet=False):
    """One result line; the detail of a passing check is left out with quiet (long texts)."""
    print(("  ok    " if ok else "  FAIL  ") + name + (f"  ({detail})" if detail != "" and not (ok and quiet) else ""))
    if not ok:
        failures.append(name)


def run_dir(tmp, name, model=None):
    """A work directory with the model as t.azr and a copy of the data."""
    work = os.path.join(tmp, name)
    os.makedirs(os.path.join(work, "output"))
    os.makedirs(os.path.join(work, "checks"))
    src = os.path.join(tmp, "models", (model or name) + ".azr")
    shutil.copy(src if os.path.exists(src) else src + ".in", os.path.join(work, "t.azr"))
    shutil.copytree(os.path.join(tmp, "models", "data"), os.path.join(work, "data"))
    return work


def open_model(tmp, name, model=None, **kw):
    work = run_dir(tmp, name, model)
    return Session(os.path.join(work, "t.azr"), cwd=work, **kw)


def central(f, x, i, h):
    xp, xn = x.copy(), x.copy()
    xp[i] += h
    xn[i] -= h
    return (np.asarray(f(xp), float) - np.asarray(f(xn), float)) / (2 * h)


def richardson(f, x, i, h):
    """The central difference with its h^2 term removed."""
    return (4 * central(f, x, i, h / 2) - central(f, x, i, h)) / 3


def spread_of(s):
    return [p for p in s.parameters if p.kind == KIND]


tmp = tempfile.mkdtemp(prefix="pyazr_spread_fit_")
try:
    spec = importlib.util.spec_from_file_location("spread_fit_models", os.path.join(SUITE, "make_models.py"))
    mm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mm)
    models = os.path.join(tmp, "models")
    os.makedirs(models)
    mm.mixture_models(models)
    mm.carbon_models(N12C, models)

    row = pyazr.kinds()["parameters"].get(KIND, {})
    check("pyazr.kinds()['parameters'] has the kind: its own prior, a segment field, varied from the project",
          row.get("own_prior") is True and row.get("segment_field") is True and row.get("vary_from_project") is True, row, quiet=True)

    # --- the records and the derivative -------------------------------------------------------------------------
    n_of = {"SL": mm.N_LOW, "SH": mm.N_HIGH}
    mutation = None
    for combo, (low, high) in mm.COMBOS.items():
        for prefix in ("j_", "jn_"):
            name = prefix + combo
            with open_model(tmp, name, replace_grids=False) as s:
                sp = {p.name.split(".")[0]: p for p in spread_of(s)}
                free = [p for p in s.parameters if not p.fixed]
                kinds = sorted(p.kind for p in free)
                want_kinds = [KIND] * 2 if prefix == "j_" else None
                ok = sorted(sp) == ["SH", "SL"] and all(not p.fixed for p in sp.values())
                for target, (_, shape, relative, value) in (("SL", low), ("SH", high)):
                    p = sp.get(target)
                    if p is None:
                        ok = False
                        continue
                    top = (1.0 if shape == "uniform" else 1.0 / 3.0) * (1.0 if relative else n_of[target])
                    ok = (ok and p.name == target + ".areal_density_spread" and abs(p.value - value) <= 1e-12 * value and
                          p.spread_shape == shape and p.spread_relative == relative and p.spread_sample == target and
                          p.bounds[0] == 0.0 and abs(p.bounds[1] - top) <= 1e-12 * top and len(p.spread_segments) == 1 and
                          p.prior_sigma == 0.0)
                check(f"{name}: two parameters of kind {KIND} (name, value, shape, relative, bounds 0 .. the limit)",
                      ok and (want_kinds is None or kinds == want_kinds),
                      [(p.name, p.value, p.bounds, p.spread_shape, p.spread_relative) for p in sp.values()] + kinds, quiet=True)
                if not ok:
                    continue
                x = np.asarray(s.parameters.x0, float)
                obj = s.objective()
                r0, J = (np.asarray(a, float) for a in obj.residuals_and_jacobian(x))

                def residuals(v):
                    return obj.residuals_and_jacobian(v)[0]
                worst = {}
                for p in free:
                    if p.kind not in (KIND, "thickness"):
                        continue
                    i = p.free_index
                    fd = richardson(residuals, x, i, 2e-3 * abs(x[i]))
                    scale = float(np.max(np.abs(fd)))
                    w = float(np.max(np.abs(J[:, i] - fd)) / scale)
                    worst[p.kind] = max(worst.get(p.kind, 0.0), w)
                    if p.kind == KIND and mutation is None:
                        mutation = float(np.max(np.abs(2 * J[:, i] - fd)) / scale)
                    if p.kind == KIND and not scale * abs(x[i]) > 0.1:  # residuals are in standard deviations
                        check(f"{name}: the width of {p.name} moves the residuals (x dr/dx > 0.1)", False, scale * abs(x[i]))
                check(f"{name}: the Jacobian's columns of the widths = central differences of the residuals (1e-7)",
                      worst.get(KIND, 1.0) < 1e-7, "%.2e" % worst.get(KIND, float("nan")))
                if prefix == "jn_":
                    check(f"{name}: the areal densities' columns with the widths free (1e-7)",
                          worst.get("thickness", 1.0) < 1e-7, "%.2e" % worst.get("thickness", float("nan")))
                c, g = obj.value_and_grad(x)
                g = np.asarray(g, float)
                w = 0.0
                for p in sp.values():
                    i = p.free_index
                    fd = float(richardson(obj, x, i, 2e-3 * abs(x[i])))
                    w = max(w, abs(g[i] - fd) / abs(fd))
                check(f"{name}: value_and_grad of the widths = central differences of chi^2 (1e-7 of each)", w < 1e-7,
                      "%.2e" % w)
    check("a column twice too large fails that comparison (by 1.0)", mutation is not None and abs(mutation - 1.0) < 1e-6,
          mutation)

    # --- fits on calculated data ------------------------------------------------------------------------------
    for name in ("truth_g", "truth_u"):
        with open_model(tmp, name) as s:
            s.write_outputs()
    mm.fitdata(N12C, os.path.join(tmp, "truth_g"), os.path.join(tmp, "truth_u"), models)

    def fitted(name, method, model=None):
        """(session parameters by name -> fitted value, the result, chi2 at the start)."""
        with open_model(tmp, name, model) as s:
            x0 = np.asarray(s.parameters.x0, float)
            start = float(s.objective()(x0))
            r = s.fit_with_engine(method)
            values = {p.name: float(r.x[p.free_index]) for p in s.parameters if not p.fixed}
            return values, r, start

    P = "S.areal_density_spread"
    for method in ("lm", "migrad-gradient"):
        tag = method.replace("-", "_")
        for model, want, what in (("fit_g", mm.G_TRUE, "gaussian 5 % -> 12 %"),
                                  ("fit_gabs", mm.G_TRUE * mm.N_S, "gaussian 0.03 -> 0.072 atoms/b"),
                                  ("fit_u", mm.U_TRUE, "uniform 6e22 atoms/cm2 -> 0.15 atoms/b"),
                                  ("fit_shared", mm.G_TRUE, "two data sets, one parameter")):
            values, r, start = fitted(f"{model}_{tag}", method, model)
            check(f"{method}, {what}: the fit returns the width of the data",
                  list(values) == [P] and abs(values[P] - want) < 1e-4 * want and start > 100 and r.objective < 1e-4,
                  (values, start, r.objective, r.status))
        values, r, start = fitted(f"fit_n_{tag}", method, "fit_n")
        check(f"{method}: areal density (0.54 -> 0.6) and width (5 % -> 12 %) fitted together",
              abs(values.get("S.areal_density", 0) - mm.N_S) < 1e-4 * mm.N_S and abs(values.get(P, 0) - mm.G_TRUE) < 2e-3 * mm.G_TRUE,
              values)
        values, r, start = fitted(f"fit_prior_{tag}", method, "fit_prior")
        d = values.get(P, 0.0)
        check(f"{method}, prior 5 +- 1 %: the width ends between the prior and the data", 0.055 < d < 0.10, values)
        held = d
        values, r, start = fitted(f"fit_tight_{tag}", method, "fit_tight")
        check(f"{method}, prior 5 +- 0.001 %: the width stays at 5 %", abs(values.get(P, 0.0) - 0.05) < 1e-5 * 0.05, values)
        values, r, start = fitted(f"limit_g_{tag}", method, "limit_g")
        check(f"{method}: a sample entered too thick: the width ends on its limit 1/3, not beyond",
              abs(values.get(P, 0.0) - 1.0 / 3.0) < 1e-6 and values.get(P, 1.0) <= 1.0 / 3.0 * (1 + 1e-12), values)

    # the prior's term by hand
    with open_model(tmp, "prior_terms", "fit_prior") as s:
        p = spread_of(s)[0]
        x = np.asarray(s.parameters.x0, float)
        check("the prior's record: centre 0.05, sigma 0.01 (a fraction: 'prior 5 1' in per cent)",
              abs(p.prior_centre - mm.G_START) < 1e-15 and abs(p.prior_sigma - mm.SIGMA_PRIOR) < 1e-15 and
              abs(p.value - mm.G_START) < 1e-15, (p.prior_centre, p.prior_sigma, p.value))
        obj = s.objective()
        worst, by_hand = 0.0, []
        for d in (0.05, 0.062, 0.03, 0.2):
            xm = x.copy()
            xm[p.free_index] = d
            e = s.evaluate(xm)
            term = e.terms["thickness-spread priors"]
            want = ((d - mm.G_START) / mm.SIGMA_PRIOR) ** 2
            by_hand.append((d, term, want))
            worst = max(worst, abs(term - want) / (want + 1e-12), abs(obj(xm) - e.chi2 - want) / (want + 1.0))
        check("terms['thickness-spread priors'] = ((d - 0.05)/0.01)^2 at d = 0.05, 0.062, 0.03, 0.2; objective() "
              "carries it", worst < 1e-9 and by_hand[0][1] == 0.0, by_hand)
        i = p.free_index
        c, g = obj.value_and_grad(xm)
        fd = float(richardson(obj, xm, i, 1e-3 * xm[i]))
        check("value_and_grad with the prior = central differences", abs(np.asarray(g)[i] - fd) < 1e-7 * abs(fd),
              (np.asarray(g)[i], fd))
    with open_model(tmp, "fixed_prior") as s:
        p = spread_of(s)
        e = s.evaluate(np.asarray(s.parameters.x0, float))
        check("'fixed prior': one fixed parameter, no free one, no penalty",
              len(p) == 1 and p[0].fixed and not any(not q.fixed for q in s.parameters) and
              e.terms["thickness-spread priors"] == 0.0, (len(p), e.terms))
    with open_model(tmp, "no_parameter", "truth_gfixed") as s:
        check("'gaussian 12 % fixed' (and no mode): no parameter", spread_of(s) == [], spread_of(s))

    # --- save_fit: the fitted vector written into the project and read back --------------------------------
    for model, moved, expect in (("fit_g", {P: 0.1234}, "areal_density_spread gaussian 12.34 % fit"),
                                 ("fit_u", {P: 0.1357}, "areal_density_spread uniform 1.357e+23 atoms/cm2 fit"),
                                 ("fit_gabs", {P: 0.0654}, "areal_density_spread gaussian 0.0654 atoms/b fit"),
                                 ("fit_n", {P: 0.0876, "S.areal_density": 0.5678}, "areal_density_spread gaussian 8.76 % fit"),
                                 ("fit_prior", {P: 0.0611}, "areal_density_spread gaussian 6.11 % fit prior 5 1")):
        with open_model(tmp, "save_" + model, model) as s:
            x = np.asarray(s.parameters.x0, float)
            for p in s.parameters:
                if p.name in moved:
                    x[p.free_index] = moved[p.name]
            chi2 = float(s.objective()(x))
            out = os.path.join(tmp, "save_" + model, "written.azr")
            try:
                s.save_fit(out, x)
                saved = ""
            except Exception as err:  # noqa: BLE001
                saved = f"{type(err).__name__}: {err}"
        check(f"{model}: save_fit writes and verifies the snapshot", saved == "", saved[:400])
        if saved:
            continue
        lines = [line.split() for line in open(out) if "areal_density_spread" in line]
        want = expect.split()
        # the same words, the number to 1e-12 (it is written with the digits that read back exactly)
        same = (len(lines) == 1 and len(lines[0]) == len(want) and lines[0][:2] + lines[0][3:] == want[:2] + want[3:] and
                abs(float(lines[0][2]) - float(want[2])) <= 1e-12 * float(want[2]))
        check(f"{model}: the field reads '{expect}'", same, lines)
        with Session(out, cwd=os.path.join(tmp, "save_" + model)) as s:
            x2 = np.asarray(s.parameters.x0, float)
            back = float(s.objective()(x2))
            worst = float(np.max(np.abs(x2 - x) / np.abs(x))) if x2.shape == x.shape else float("nan")
            check(f"{model}: reopened, the same fit vector (1e-12) and the same chi-squared (1e-9)",
                  worst < 1e-12 and abs(back - chi2) <= 1e-9 * chi2, (worst, chi2, back))

    # --- refusals ---------------------------------------------------------------------------------------------
    for model, code, what in (("r_g40", "E_OUT_OF_RANGE", "a fitted Gaussian rms starting above n/3"),
                              ("r_u120", "E_OUT_OF_RANGE", "a fitted uniform half-width starting above n"),
                              ("r_zero", "E_OUT_OF_RANGE", "a start of exactly 0 with 'fit'"),
                              ("r_zeroprior", "E_OUT_OF_RANGE", "a start of exactly 0 with a prior"),
                              ("r_gridmax", "E_OUT_OF_RANGE", "grid_max on the width"),
                              ("r_yield", "E_FIELD_NOT_APPLICABLE", "a fitted width on a neutron_yield's sample"),
                              ("r_none", "E_FIELD_NOT_APPLICABLE", "a fitted width on a target that is not a sample")):
        try:
            with open_model(tmp, model):
                said = "opened"
        except Exception as err:  # noqa: BLE001
            said = str(err)
        check(f"refused when read ({code}): {what}", "areal_density_spread: error " + code in said, said[:300], quiet=True)
finally:
    shutil.rmtree(tmp, ignore_errors=True)

if failures:
    print(f"FAIL: {len(failures)} check(s)")
    sys.exit(1)
print("PASS: pyazr fitted sample thickness spread")
