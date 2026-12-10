#!/usr/bin/env python3
"""rmfit.trsolve (2026-12-08): TRF's trust-region step from the Gram matrix against scipy's thin SVD (engine-free).
1. decomposition and TRF steps on random tall matrices of condition 1e2 .. 1e7, over trust radii from tiny to the
   full Gauss-Newton step;  2. a bounded nonlinear fit (sum of Breit-Wigner peaks, resonance-like, 24 parameters)
   with both solvers from the same starts: same minimum;  3. the patch is restored after the block and after an
   exception; $RMFIT_TR_SOLVER parsing."""
import os, sys
sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
import numpy as np
from scipy.linalg import svd
from scipy.optimize import least_squares
from scipy.optimize._lsq import trf as _trf
from scipy.optimize._lsq.common import solve_lsq_trust_region
from rmfit import trsolve

fails = []


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + (f"  ({info})" if info else ""), flush=True)
    if not ok:
        fails.append(name)


rng = np.random.default_rng(20261208)

# 1. decomposition + steps
for cond in (1e2, 1e4, 1e6, 1e7):
    m, n = 3000, 120
    Q1, _ = np.linalg.qr(rng.standard_normal((m, n)))
    Q2, _ = np.linalg.qr(rng.standard_normal((n, n)))
    sv = np.logspace(0, -np.log10(cond), n)
    A = (Q1 * sv) @ Q2.T
    f = rng.standard_normal(m)
    U, s, Vt = svd(A, full_matrices=False); V = Vt.T; uf = U.T @ f
    Ug, sg, Vgt = trsolve.gram_svd(A); Vg = Vgt.T; ufg = Ug.T.dot(f)
    big = s > 1e-6 * s[0]
    # through G = A^T A the relative error of s_i is ~ eps (s_max / s_i)^2: check that bound (x 100), not a flat tolerance
    rel = np.abs(sg[big] - s[big]) / s[big]; bound = 100 * np.finfo(float).eps * (s[0] / s[big]) ** 2
    rel_s = np.max(rel / bound)
    check(f"cond {cond:.0e}: singular values above 1e-6 s_max within 100 eps (s_max/s_i)^2", rel_s < 1.0,
          f"max rel {np.max(rel):.2e}, worst / bound {rel_s:.2e}")
    pg = -V @ (uf / s); dgn = np.linalg.norm(pg)
    worst = 0.0
    for frac in (1e-4, 1e-3, 1e-2, 0.1, 0.3, 0.7, 0.99):
        D = frac * dgn
        p1 = solve_lsq_trust_region(n, m, uf, s, V, D)[0]
        p2 = solve_lsq_trust_region(n, m, ufg, sg, Vg, D)[0]
        worst = max(worst, np.linalg.norm(p1 - p2) / np.linalg.norm(p1))
    # the regularized step is solved to TRF's own rtol (0.01 on the radius), so agreement is judged at that level
    lim = 2e-2 if cond <= 1e6 else 5e-2
    check(f"cond {cond:.0e}: trust-region steps (radius 1e-4 .. 0.99 of the Gauss-Newton step) agree", worst < lim,
          f"worst rel diff {worst:.2e}")
    # model reduction of each solver's step, judged on the exact model: the gram step must reduce it as well
    D = 0.3 * dgn
    for nm, (u_, s_, V_) in (("svd", (uf, s, V)), ("gram", (ufg, sg, Vg))):
        p = solve_lsq_trust_region(n, m, u_, s_, V_, D)[0]
        pred = -(f @ (A @ p)) - 0.5 * np.sum((A @ p) ** 2)
        if nm == "svd":
            pred_svd = pred
    check(f"cond {cond:.0e}: predicted reduction of the gram step within 1 % of the svd step's",
          abs(pred - pred_svd) <= 1e-2 * abs(pred_svd), f"{pred:.6g} vs {pred_svd:.6g}")

# 2. bounded nonlinear fit
E = np.linspace(0.0, 10.0, 4000)


def model(p):
    out = np.full_like(E, p[-1])
    for k in range(0, p.size - 1, 3):
        a, e0, g = p[k:k + 3]
        out += a * (g / 2) ** 2 / ((E - e0) ** 2 + (g / 2) ** 2)
    return out


ptrue = []
for k, e0 in enumerate(np.linspace(0.8, 9.2, 8)):
    ptrue += [1.0 + 0.3 * k, e0, 0.05 + 0.4 * (k % 3)]
ptrue = np.array(ptrue[:23] + [0.2])
sig = 0.02 + 0.01 * model(ptrue)
y = model(ptrue) + sig * rng.standard_normal(E.size)
lb = np.array([0.0, 0.0, 1e-3] * 8)[:23].tolist() + [0.0]
ub = np.array([20.0, 10.0, 3.0] * 8)[:23].tolist() + [5.0]
lb, ub = np.array(lb), np.array(ub)
res_fun = lambda p: (model(p) - y) / sig
for trial in range(3):
    p0 = np.clip(ptrue * (1 + 0.15 * rng.standard_normal(ptrue.size)), lb + 1e-6, ub - 1e-6)
    r1 = least_squares(res_fun, p0, bounds=(lb, ub), method="trf", x_scale="jac", max_nfev=400)
    with trsolve.gram_trf():
        r2 = least_squares(res_fun, p0, bounds=(lb, ub), method="trf", x_scale="jac", max_nfev=400)
    c1, c2 = 2 * r1.cost, 2 * r2.cost
    check(f"Breit-Wigner fit start {trial}: same minimum (chi2 {c1:.4f} svd / {c2:.4f} gram; nfev {r1.nfev} / {r2.nfev})",
          abs(c1 - c2) <= 1e-6 * c1 + 1e-6 or c2 < c1, f"rel {abs(c1 - c2) / c1:.2e}")

# 3. patch hygiene
orig = _trf.svd
with trsolve.gram_trf():
    check("inside the block trf.svd is gram_svd", _trf.svd is trsolve.gram_svd)
check("restored after the block", _trf.svd is orig)
try:
    with trsolve.gram_trf():
        raise RuntimeError("x")
except RuntimeError:
    pass
check("restored after an exception", _trf.svd is orig)
with trsolve.gram_trf(False):
    check("gram_trf(False) changes nothing", _trf.svd is orig)
check("this scipy's trf is supported", trsolve._unsupported(_trf) is None)
_saved = _trf.trf_no_bounds
def _fake_trf_no_bounds(*a, **k):      # stands in for a restructured scipy: no svd( call
    return None
_trf.trf_no_bounds = _fake_trf_no_bounds
import warnings as _w
with _w.catch_warnings(record=True) as _ws:
    _w.simplefilter("always")
    with trsolve.gram_trf() as _on:
        check("restructured trf -> falls back to the exact solve", (not _on) and _trf.svd is orig)
check("... with a RuntimeWarning", any(issubclass(x.category, RuntimeWarning) for x in _ws))
_trf.trf_no_bounds = _saved
check("trf restored", trsolve._unsupported(_trf) is None)
os.environ.pop("RMFIT_TR_SOLVER", None)
check("default solver is exact", trsolve.solver() == "exact")
os.environ["RMFIT_TR_SOLVER"] = "GRAM"
check("RMFIT_TR_SOLVER=GRAM -> gram", trsolve.solver() == "gram")
os.environ["RMFIT_TR_SOLVER"] = "qr"
try:
    trsolve.solver(); check("unknown solver refused", False)
except ValueError:
    check("unknown solver refused", True)

print("ALL OK" if not fails else f"{len(fails)} FAILED: {fails}")
sys.exit(1 if fails else 0)
