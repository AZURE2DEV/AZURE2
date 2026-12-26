#!/usr/bin/env python3
"""boundary_condition records (a fixed boundary value B_c of the formal level matrix): the analytic derivatives of
the objective against central differences, and the level matrix the session returns.

Models: tests/fixed_boundary/models/rm_fixed.azr (n + 58Ni, formal Reich-Moore, B = -1, -0.5, -2 on l = 1, l = 1 with
J = 3/2, l = 2) and el_fixed.azr (the same without an eliminated width).  The extrapolations become data sets: the
model's own cross sections scaled by 1 + 0.05 cos(1.7 i), 2 % errors, so that the residuals are a few sigma and every
free parameter has a gradient.  Every level energy and amplitude is freed.

  (a) the residual Jacobian equals central differences of the residuals, column by column (each column against its
      largest element, 1e-5), in both models;
  (b) the gradient of chi2 equals 2 J^T r of that Jacobian (1e-9; measured 6e-13), and central differences of chi2
      (each component against the larger of its size and 1e-3 of the largest, 1e-4: the difference of chi2 is good to
      1e-5 only -- 1.1e-5 at this step, 7e-5 at a step ten times smaller, 5e-5 at one ten times larger -- so the
      sharp statement is the Jacobian's, 5e-7);
  (c) the same checks on rm_default.azr (no record: B = S at the lowest level), so that a difference between the two
      is seen as one: the adjoint is the same code;
  (d) the model values of rm_fixed and rm_default differ (> 1e-3): the records are in the session's calculation.

Exits 77 (skipped) without the compiled engine module.  Run from anywhere:
  python3 tests/pyazr/fixed_boundary_gradient_test.py
"""
import os
import shutil
import sys
import tempfile
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
try:
    import numpy as np
    import pyazr
    from pyazr import _azure2 as A  # noqa: F401  (the compiled engine)
except ImportError as e:
    print(f"skip: {e}")
    sys.exit(77)

warnings.simplefilter("ignore")
MODELS = os.path.join(ROOT, "tests", "fixed_boundary", "models")
TMP = tempfile.mkdtemp(prefix="fixed_boundary_grad_")
failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {str(detail)[:500]}"))
    if not ok:
        failures.append(name)


def with_data(model):
    """The model in a directory of its own with its extrapolations as data sets and every level parameter free;
    returns (project path, the model values the data were made from)."""
    work = os.path.join(TMP, model)
    for d in ("output", "checks", "data"):
        os.makedirs(os.path.join(work, d))
    path = os.path.join(work, model + ".azr")
    shutil.copy(os.path.join(MODELS, model + ".azr"), path)
    with pyazr.Session(path, extrapolations=True, cwd=work) as s:
        ev = s.evaluate()
        curves = [(None, np.asarray(d.model, float)) for d in ev.data]
    p = pyazr.Project.open(path)
    names = [n for n, r in p.records().items() if r.record_kind == "extrapolation"]
    lab = [float(x) for x in p.records()[names[0]].get("energies").split()[1:-2]]
    for name, (_, y) in zip(names, curves):
        rec = p.records()[name]
        scale = 1.0 + 0.05 * np.cos(1.7 * np.arange(len(y)))
        with open(os.path.join(work, "data", name + ".dat"), "w") as f:
            for e, v, k in zip(lab, y, scale):
                f.write(f"{e:.9e} 0 {v * k:.9e} {0.02 * v:.9e}\n")
        p.add("dataset", "d_" + name, reaction=rec.get("reaction"), quantity="sigma", unit="b",
              file=f"data/{name}.dat", columns="E_lab[MeV] _ value error", norm="1 fixed")
        p.remove(name)
    for lv in p.levels():
        p.set_level(lv, fixed=False)
        for c in lv.channels:
            p.set_channel(lv.label, c.pair, c.l, c.s, fixed=False)
    p.save()
    return path, work, curves


def derivatives(model):
    path, work, curves = with_data(model)
    with pyazr.Session(path, cwd=work) as s:
        f = s.objective()
        x = np.array(f.x0, float)
        kinds = [p.kind for p in s.parameters if not p.fixed]
        r0, jac = f.residuals_and_jacobian(x)
        _, grad = f.value_and_grad(x)
        grad = np.asarray(grad, float)
        from_rows = 2.0 * jac.T @ r0
        rows_worst = float(np.max(np.abs(grad - from_rows) / np.maximum(np.abs(from_rows), 1e-3 * np.max(np.abs(from_rows)))))
        fd = np.zeros_like(jac)
        gfd = np.zeros_like(grad)
        for i in range(len(x)):
            # level energies ~9 MeV with widths of 0.05 to 5 keV: a step of 1e-9 MeV; amplitudes: 1e-5 relative
            h = 1e-9 if kinds[i] == "energy" else 1e-5 * abs(x[i])
            xp, xm = x.copy(), x.copy()
            xp[i] += h
            xm[i] -= h
            fd[:, i] = (f.residuals(xp) - f.residuals(xm)) / (2 * h)
            gfd[i] = (f(xp) - f(xm)) / (2 * h)
    col = np.max(np.abs(fd), axis=0)
    jac_worst = float(np.max(np.max(np.abs(jac - fd), axis=0) / col))
    scale = np.maximum(np.abs(gfd), 1e-3 * np.max(np.abs(gfd)))
    return len(x), len(r0), float(np.min(col)), jac_worst, float(np.max(np.abs(grad - gfd) / scale)), curves, rows_worst


results = {}
for model in ("rm_fixed", "el_fixed", "rm_default"):
    try:
        results[model] = n, rows, smallest, jw, gw, _, rw = derivatives(model)
    except Exception as e:  # noqa: BLE001
        check(f"{model}: derivatives computed", False, f"{type(e).__name__}: {e}")
        continue
    label = "(c) no record" if model == "rm_default" else "(a)"
    check(f"{label} {model}: Jacobian ({rows} rows x {n} free parameters, every column nonzero: smallest largest "
          f"element {smallest:.1e}) = central differences, worst column {jw:.1e} (<= 1e-5)",
          jw <= 1e-5 and smallest > 0.0, (jw, smallest))
    check(f"{'(c) no record' if model == 'rm_default' else '(b)'} {model}: chi2 gradient = 2 J^T r, worst component "
          f"{rw:.1e} (<= 1e-9); = central differences of chi2, {gw:.1e} (<= 1e-4)", rw <= 1e-9 and gw <= 1e-4, (rw, gw))
if "rm_fixed" in results and "rm_default" in results:
    d = max(float(np.max(np.abs(a[1] / b[1] - 1.0))) for a, b in zip(results["rm_fixed"][5], results["rm_default"][5]))
    check(f"(d) the session's cross sections with and without the records differ ({d:.1e} > 1e-3)", d > 1e-3, d)

shutil.rmtree(TMP, ignore_errors=True)
print("PASS" if not failures else f"FAIL: {len(failures)} check(s): {failures}")
sys.exit(1 if failures else 0)
