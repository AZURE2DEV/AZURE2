#!/usr/bin/env python3
"""NUTS on the posterior of an AZURE2 fit, with the analytic gradient, in coordinates whitened at the MAP.

The target is the program's: log p(x) = Objective.log_prob(x) / T = -objective(x) / (2T), -inf outside the fit's
limits of every parameter kind and where Park's overlap J of a level is negative (the engine sampler's rule); its
gradient is -grad objective / (2T) (Objective.value_and_grad).  The priors are those of the project
(<parameterSettings>, nuisance priors, a prior covariance): a direction neither data nor priors close shows as a
non-positive eigenvalue of the diagonally scaled Hessian and stops the run (add a prior; do not sample an open
direction).

Whitening: x = x_map + L z with L = D^-1/2 V diag(mu^-1/2), where H/2 is the Hessian of -log p at x_map (T = 1), D its
diagonal and D^-1/2 (H/2) D^-1/2 = V diag(mu) V^T.  Scaling first keeps the parameters' units out of both the
open-direction test and the accuracy of L.  The Hessian: --hessian exact (central differences of the analytic
gradient, 2n gradients; the metric to sample with) or gauss-newton (2 J^T J of the rows, one Jacobian; cheap, for a
first look), or one computed elsewhere (--hessian-file, an .npy of H or an .npz with H, of the objective, not of
-log p).  The exact Hessian steps each parameter by --hessian-step (1e-3) times its Gauss-Newton error, and at least
0.03 of it for the kinds whose gradient the engine itself takes by central differences (shift, shift_sqrt, shift_fn,
density: Objective.grad): their inner step, 1e-6 (|x| + 1) halved until the shifted points stay inside their planned
nodes (InsideShiftStep), is of the order of 1e-3 sigma for an energy scale known to a keV, and the difference of two
such differences was off by 20 % (15N fit, 2026-12-12: a spurious negative eigenvalue; 0.03 to 1 sigma agreed with the
second differences of the objective and with 2 J^T r to 0.3 %).  In z the posterior is close to N(0, I) where the Laplace approximation holds, and NUTS (nuts.py) needs
few gradients per draw.

Reads:  the project; the MAP (or best fit) from --x-json ("x") or --sav, else the project's start.
Writes: --out NPZ: x (chains, draws, parameters), z, logp, divergent, depth, ngrad, names, x_map, L, laplace_sigma;
        a summary on standard output: per parameter mean, sd, the Laplace sd, R-hat and ESS; divergences and
        gradients per draw.

    python3 sample_nuts.py fit.azr --x-json fit.json --chains 4 --warmup 300 --draws 500 --out nuts.npz

Run chains as separate one-thread processes for speed (--chains 1 --seed k each, then merge the files); one
process runs its chains one after the other.
Exit status: 0 done and every R-hat < 1.01, 1 done with R-hat >= 1.01 or divergences above 1 %, 2 bad arguments,
3 engine error or an open direction at x_map.
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nuts import run_chain          # noqa: E402
from mcmc_stats import split_rhat, ess   # noqa: E402


NUMERIC_GRADIENT_KINDS = ("shift", "shift_sqrt", "shift_fn", "density")
NUMERIC_KIND_STEP = 0.03


def hessian(f, x, kind="exact", rel_step=1e-3, kinds=None):
    """Hessian of the objective at x: central differences of the analytic gradient, steps rel_step times the
    Gauss-Newton error of each parameter (at least NUMERIC_KIND_STEP of it for a parameter whose kind, in `kinds`, is
    one of NUMERIC_GRADIENT_KINDS); or 2 J^T J."""
    _, J = f.residuals_and_jacobian(x)
    H_gn = 2 * J.T @ J
    if kind == "gauss-newton":
        return H_gn
    sig = 1 / np.sqrt(np.clip(np.diag(H_gn) / 2, 1e-300, None))
    H = np.zeros((len(x), len(x)))
    for j in range(len(x)):
        numeric = kinds is not None and kinds[j] in NUMERIC_GRADIENT_KINDS
        h = (max(rel_step, NUMERIC_KIND_STEP) if numeric else rel_step) * sig[j]
        e = np.zeros(len(x))
        e[j] = h
        H[:, j] = (f.grad(x + e) - f.grad(x - e)) / (2 * h)
    return 0.5 * (H + H.T)


def load_hessian(path, n):
    """The n x n Hessian H of the objective stored in `path` (.npy, or .npz with an array H), symmetrized."""
    a = np.load(path)
    H = np.asarray(a["H"] if hasattr(a, "files") else a, float)
    if H.shape != (n, n) or not np.all(np.isfinite(H)):
        raise ValueError(f"{path}: H must be a finite {n} x {n} array (the free parameters), not {H.shape}")
    return 0.5 * (H + H.T)


def whitening(H, temperature=1.0, floor=1e-8):
    """(L, eigenvalues of the scaled H/2) with x = x_map + L z; refuses a direction that is not closed (ValueError).

    H/2 is scaled by its diagonal first, D^-1/2 (H/2) D^-1/2 = V diag(mu) V^T, and L = D^-1/2 V diag(mu^-1/2): the floor
    then tests the correlation form, which the parameters' units do not change (a norm of 1e-5 beside level energies in
    MeV puts the raw eigenvalues twelve decades apart in a closed fit), and L is accurate to rounding (the raw
    eigenvectors of such an H/2 whitened it to only 1e-4)."""
    d = np.diag(H) / 2
    bad = np.flatnonzero(~(d > 0))
    if bad.size:
        raise ValueError(f"the Hessian at x_map has curvature {d[bad[0]]:.3g} along parameter {bad[0]}: a direction "
                         "the data and priors do not close, or x_map is not a minimum")
    s = 1 / np.sqrt(d)
    mu, V = np.linalg.eigh((H / 2) * np.outer(s, s))
    if mu.min() <= floor * mu.max():
        raise ValueError(f"the Hessian at x_map, scaled by its diagonal, has eigenvalue {mu.min():.3g} (largest "
                         f"{mu.max():.3g}): a direction the data and priors do not close, or x_map is not a minimum")
    return s[:, None] * V / np.sqrt(mu) * np.sqrt(temperature), mu


def target(f, x_map, L, temperature=1.0):
    """logp_grad(z) of the whitened posterior; -inf where the engine's sampler excludes x or the engine fails."""
    import pyazr
    lo = np.array([b[0] for b in f.bounds])
    hi = np.array([b[1] for b in f.bounds])

    def logp_grad(z):
        x = x_map + L @ z
        if np.any(x < lo) or np.any(x > hi):
            return -np.inf, np.zeros_like(z)
        try:
            if not np.isfinite(f.log_prob(x)):
                return -np.inf, np.zeros_like(z)
            v, g = f.value_and_grad(x)
        except pyazr.Error:
            return -np.inf, np.zeros_like(z)
        return -v / (2 * temperature), L.T @ (-g / (2 * temperature))
    return logp_grad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("project")
    ap.add_argument("--x-json")
    ap.add_argument("--sav")
    ap.add_argument("--hessian", choices=("exact", "gauss-newton"), default="exact")
    ap.add_argument("--hessian-step", type=float, default=1e-3,
                    help="exact Hessian: step / Gauss-Newton error (at least 0.03 for shift-like kinds)")
    ap.add_argument("--hessian-file", help="a precomputed Hessian of the objective (.npy, or .npz with H) instead")
    ap.add_argument("--temperature", type=float, default=1.0, help="T: 1, or chi2/nu to inflate as a Birge ratio")
    ap.add_argument("--chains", type=int, default=4)
    ap.add_argument("--warmup", type=int, default=300)
    ap.add_argument("--draws", type=int, default=500)
    ap.add_argument("--max-depth", type=int, default=8)
    ap.add_argument("--metric", choices=("auto", "dense", "diag", "identity"), default="auto")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True, help="NPZ of the draws")
    a = ap.parse_args(argv)
    import pyazr
    try:
        s = pyazr.Session(a.project, parameter_file=a.sav)
        f = s.objective()
        x_map = f.x0
        if a.x_json:
            with open(a.x_json) as fh:
                x_map = np.asarray(json.load(fh)["x"], float)
        if a.hessian_file:
            H = load_hessian(a.hessian_file, len(x_map))
        else:
            H = hessian(f, x_map, a.hessian, a.hessian_step, list(s.parameters.free.kinds))
        L, lam = whitening(H, a.temperature)
    except (pyazr.Error, ValueError) as e:
        print(f"sample_nuts: {e}", file=sys.stderr)
        return 3
    logp_grad = target(f, x_map, L, a.temperature)
    chains = []
    for c in range(a.chains):
        print(f"chain {c}", flush=True)
        chains.append(run_chain(logp_grad, len(x_map), a.warmup, a.draws, seed=[a.seed, c], max_depth=a.max_depth,
                                metric=a.metric, log=print))
    z = np.array([c["z"] for c in chains])
    x = x_map + z @ L.T
    div = np.array([c["divergent"] for c in chains])
    ngrad = np.array([c["ngrad"] for c in chains])
    lap = np.sqrt(np.diag(L @ L.T))
    rh = [split_rhat(x[:, :, j]) for j in range(x.shape[2])]
    es = [ess(x[:, :, j]) for j in range(x.shape[2])]
    for j, n in enumerate(f.names):
        print(f"{n:28s} mean {x[:, :, j].mean():12.6g}  sd {x[:, :, j].std():10.4g}  Laplace sd {lap[j]:10.4g}  "
              f"R-hat {rh[j]:6.3f}  ESS {es[j]:7.0f}")
    print(f"divergences {div.sum()} of {div.size}; gradients per draw {ngrad.mean():.1f}")
    np.savez(a.out, x=x, z=z, logp=np.array([c["logp"] for c in chains]), divergent=div, ngrad=ngrad,
             depth=np.array([c["depth"] for c in chains]), names=np.array(f.names), x_map=x_map, L=L,
             laplace_sigma=lap)
    s.close()
    return 0 if max(rh) < 1.01 and div.mean() <= 0.01 else 1


if __name__ == "__main__":
    sys.exit(main())
