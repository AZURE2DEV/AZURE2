#!/usr/bin/env python3
"""A Doppler temperature shared by several targets (a ``temperature`` record named by ``doppler free_gas <record>``)
through pyazr, on the fitted projects of tests/shared_doppler_temperature (make_models.py: three transmissions on
three samples of different areal densities, one of them a 238U + 12C mixture with a spread of its areal density, one
under a beam spread; every width free; the temperature starts at 310 K with a prior 300 +- 5 K).

  fit_shared   the three samples name the record TS         fit_own   each sample has its own temperature
  fit_mixed    two samples name TS, the third has its own

The sub-point grids are held (``Session(replace_grids=False)``): a difference quotient in the temperature is rough
when the grids are laid out again at each step.

- one parameter of kind ``doppler``, ``TS.value``, with the record's prior; fit_own has three, fit_mixed two;
- the residuals of the data are those of fit_own, and the objective has ONE prior row for the temperature where
  fit_own has three: chi^2(own) - chi^2(shared) = 2 ((310 - 300)/5)^2 = 8;
- the Jacobian column of TS.value over the data rows = the sum of the three columns of fit_own (1e-12 of the
  largest), and = central differences of the residuals (1e-6 of the largest); its prior row is 1/sigma;
- every other column is the one of fit_own;
- value_and_grad: d chi2 / d TS.value = the sum of fit_own's three minus the two priors it does not have, and =
  central differences of chi^2;
- fit_mixed: the column of TS.value = the sum of the two samples that name it;
- save_fit at a moved temperature writes it into the record's ``value`` (the targets still name the record), and
  the snapshot reopens with that temperature and the record's prior.

Needs the compiled module and skips cleanly without it.

Run from anywhere:  python3 tests/pyazr/shared_temperature_test.py
"""
import importlib.util
import os
import re
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
SUITE = os.path.join(ROOT, "tests", "shared_doppler_temperature")
sys.path.insert(0, ROOT)

try:
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    import numpy as np
    from pyazr import Session
    from pyazr import _azure2  # noqa: F401
except Exception as err:
    print(f"skip: {type(err).__name__}: {err}")
    sys.exit(77)

failures = []


def check(name, ok, detail=""):
    print(("  ok    " if ok else "  FAIL  ") + name + (f"  ({detail})" if detail != "" else ""))
    if not ok:
        failures.append(name)


def run_dir(tmp, name):
    work = os.path.join(tmp, name)
    os.makedirs(os.path.join(work, "output"))
    os.makedirs(os.path.join(work, "checks"))
    shutil.copy(os.path.join(tmp, "models", name + ".azr"), os.path.join(work, "t.azr"))
    shutil.copytree(os.path.join(tmp, "models", "data"), os.path.join(work, "data"))
    return work


def opened(tmp, name):
    work = run_dir(tmp, name)
    return Session(os.path.join(work, "t.azr"), cwd=work, replace_grids=False)


def state(s):
    """x0, the free parameters by name, the residuals and the Jacobian at x0, chi^2 and its gradient."""
    x = np.asarray(s.parameters.x0, float)
    free = {p.name: p for p in s.parameters if not p.fixed}
    obj = s.objective()
    r, J = (np.asarray(a, float) for a in obj.residuals_and_jacobian(x))
    c, g = obj.value_and_grad(x)
    return x, free, r, J, float(c), np.asarray(g, float)


tmp = tempfile.mkdtemp(prefix="pyazr_shared_temperature_")
try:
    spec = importlib.util.spec_from_file_location("shared_models", os.path.join(SUITE, "make_models.py"))
    mm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mm)
    mm.main(os.path.join(tmp, "models"))
    ndata = sum(len(mm.E_DATA[d]) for d in ("d1", "d2", "d3"))
    pull = (mm.T_START - mm.T_PRIOR) / mm.T_SIGMA

    with opened(tmp, "fit_own") as s:
        x_o, free_o, r_o, J_o, c_o, g_o = state(s)
        own = [p for p in s.parameters if p.kind == "doppler"]
        check("fit_own: three temperatures S1.doppler, S2.doppler, S3.doppler",
              sorted(p.name for p in own) == ["S1.doppler", "S2.doppler", "S3.doppler"], [p.name for p in own])
    with opened(tmp, "fit_mixed") as s:
        x_m, free_m, r_m, J_m, c_m, g_m = state(s)
        check("fit_mixed: two temperatures, TS.value and S3.doppler",
              sorted(p.name for p in s.parameters if p.kind == "doppler") == ["S3.doppler", "TS.value"])

    with opened(tmp, "fit_shared") as s:
        x, free, r, J, c, g = state(s)
        temps = [p for p in s.parameters if p.kind == "doppler"]
        check("fit_shared: ONE temperature, TS.value, free, at 310 K with the record's prior 300 +- 5 K",
              len(temps) == 1 and temps[0].name == "TS.value" and not temps[0].fixed and
              abs(temps[0].value - mm.T_START) < 1e-12 and temps[0].prior_centre == mm.T_PRIOR and
              temps[0].prior_sigma == mm.T_SIGMA,
              [(p.name, p.value, p.prior_centre, p.prior_sigma) for p in temps])
        t = free["TS.value"].free_index
        t_own = [free_o[n].free_index for n in ("S1.doppler", "S2.doppler", "S3.doppler")]
        check("two parameters fewer than fit_own; the others have the same names",
              len(free) == len(free_o) - 2 and set(free) - {"TS.value"} == set(free_o) - {"S1.doppler", "S2.doppler", "S3.doppler"},
              (len(free), len(free_o)))

        # rows: the data, then the priors (one here, three in fit_own)
        check("the rows: the data and ONE prior row (fit_own: three)",
              len(r) == ndata + 1 and len(r_o) == ndata + 3, (len(r), len(r_o), ndata))
        check("the residuals of the data are fit_own's (the same temperature in every sample)",
              np.array_equal(r[:ndata], r_o[:ndata]), float(np.max(np.abs(r[:ndata] - r_o[:ndata]))))
        check("the prior row is (T - centre)/sigma = 2, once; its derivative 1/sigma",
              abs(abs(r[ndata]) - pull) < 1e-12 and abs(abs(J[ndata, t]) - 1.0 / mm.T_SIGMA) < 1e-12 and
              np.count_nonzero(J[ndata]) == 1, (r[ndata], J[ndata, t]))
        check("chi^2(fit_own) - chi^2(fit_shared) = the two priors fit_shared does not have (8)",
              abs((c_o - c) - 2.0 * pull ** 2) < 1e-9 * c, c_o - c)

        col = J[:ndata, t]
        summed = sum(J_o[:ndata, i] for i in t_own)
        scale = float(np.max(np.abs(col)))
        w = float(np.max(np.abs(col - summed)) / scale)
        check("Jacobian column of TS.value = the sum of fit_own's three temperature columns (1e-12 of the largest)",
              scale > 0 and w < 1e-12, "%.2e" % w)
        each = [float(np.max(np.abs(J_o[:ndata, i]))) / scale for i in t_own]
        check("each of the three samples carries part of the column (largest entries, relative)",
              all(e > 1e-3 for e in each), ["%.3g" % e for e in each])
        worst = 0.0
        for name, p in free.items():
            if name == "TS.value":
                continue
            a, b = J[:ndata, p.free_index], J_o[:ndata, free_o[name].free_index]
            worst = max(worst, float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300)))
        check("every other column is fit_own's (1e-12 of each column's largest)", worst < 1e-12, "%.2e" % worst)

        obj = s.objective()
        for rel in (1e-4, 1e-5, 1e-6):
            h = rel * x[t]
            xp, xn = x.copy(), x.copy()
            xp[t] += h
            xn[t] -= h
            fd = (np.asarray(obj.residuals_and_jacobian(xp)[0], float) - np.asarray(obj.residuals_and_jacobian(xn)[0], float)) / (2 * h)
            w = float(np.max(np.abs(J[:, t] - fd)) / np.max(np.abs(fd)))
            fdc = (obj(xp) - obj(xn)) / (2 * h)
            wc = abs(g[t] - fdc) / abs(fdc)
            if rel == 1e-5:
                check("Jacobian column of TS.value = central differences of the residuals, step 1e-5 T, grids held "
                      "(1e-6 of the largest)", w < 1e-6, "%.2e" % w)
                check("d chi2 / d TS.value = central differences of chi^2, step 1e-5 T (1e-6)", wc < 1e-6, "%.2e" % wc)
            else:
                print("    step %g T: column vs differences %.2e, gradient vs differences %.2e" % (rel, w, wc))

        prior_grad = 2.0 * pull / mm.T_SIGMA
        expect = sum(g_o[i] for i in t_own) - 2.0 * prior_grad
        check("d chi2 / d TS.value = the sum of fit_own's three gradients minus the two priors' (1e-10)",
              abs(g[t] - expect) < 1e-10 * max(abs(g_o[i]) for i in t_own), (g[t], expect))

        # fit_mixed: TS.value carries S1 and S2, S3 its own
        tm, t3 = free_m["TS.value"].free_index, free_m["S3.doppler"].free_index
        two = J_o[:ndata, t_own[0]] + J_o[:ndata, t_own[1]]
        w = float(np.max(np.abs(J_m[:ndata, tm] - two)) / np.max(np.abs(two)))
        w3 = float(np.max(np.abs(J_m[:ndata, t3] - J_o[:ndata, t_own[2]])) / np.max(np.abs(J_o[:ndata, t_own[2]])))
        check("fit_mixed: the column of TS.value = the sum of the two samples naming it; S3.doppler = fit_own's",
              w < 1e-12 and w3 < 1e-12 and len(r_m) == ndata + 2, ("%.2e" % w, "%.2e" % w3, len(r_m)))

        # the fitted value is written into the record.  verify=False: save_fit's own check does not pass on this
        # project with or without the record (the levels of a formal Reich-Moore project re-read to other
        # parameters, fit_own alike); the snapshot is reopened here instead.
        moved = x.copy()
        moved[t] = 317.25
        out = os.path.join(tmp, "fit_shared", "written.azr")
        s.save_fit(out, moved, param_sav=False, verify=False)
    with open(out) as f:
        text = f.read()
    record = re.search(r"^temperature TS\n\s+value\s+(\S+) K fit prior 300 5\s*$", text, re.M)
    check("save_fit writes the temperature into the record's value; the targets still name the record",
          record is not None and abs(float(record.group(1)) - 317.25) < 1e-9 and
          len(re.findall(r"^\s+doppler\s+free_gas TS\s*$", text, re.M)) == 4,
          record.group(0) if record else "no record 'temperature TS' with the moved value")
    with Session(out, cwd=os.path.join(tmp, "fit_shared"), replace_grids=False) as s:
        temps = [p for p in s.parameters if p.kind == "doppler"]
        r2 = np.asarray(s.objective().residuals_and_jacobian(np.asarray(s.parameters.x0, float))[0], float)
        check("the snapshot reopens with TS.value = 317.25 K, the prior still 300 +- 5 K (its row 3.45)",
              len(temps) == 1 and temps[0].name == "TS.value" and abs(temps[0].value - 317.25) < 1e-9 and
              temps[0].prior_centre == mm.T_PRIOR and abs(abs(r2[ndata]) - 17.25 / mm.T_SIGMA) < 1e-9,
              [(p.name, p.value, p.prior_centre) for p in temps])
finally:
    shutil.rmtree(tmp, ignore_errors=True)

if failures:
    print(f"FAIL: {len(failures)} check(s)")
    sys.exit(1)
print("PASS: pyazr shared Doppler temperature")
