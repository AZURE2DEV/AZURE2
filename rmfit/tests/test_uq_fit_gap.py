"""rmfit.uq.fit_gap: the draws of a sampler against the fit it started from (engine-free)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from rmfit.uq import fit_gap  # noqa: E402

fails = []


def check(name, ok, extra=""):
    print(("  ok   " if ok else "  FAIL ") + name + (f"  -- {extra}" if extra and not ok else ""))
    if not ok:
        fails.append(name)


rng = np.random.default_rng(3)
n = 15
mu = rng.normal(size=n)
sd = np.exp(rng.normal(size=n))


def logp_x(x):                                   # a Gaussian posterior with its maximum 0 at mu
    return -0.5 * np.sum(((x - mu) / sd) ** 2, axis=-1)


X = mu + sd * rng.normal(size=(2, 300, n))
free = (np.full(n, -np.inf), np.full(n, np.inf))

g = fit_gap(X, logp_x(X), *free, logp0=0.0)
check("fit at the maximum: no draw is above it", g["best"] <= 0, str(g))
check("fit at the maximum: the draws' mean is about n above it", abs(g["mean"] - n) < 1.5, str(g["mean"]))

x_fit = mu + 5.0 * sd / np.sqrt(n)               # a fit 25 above the minimum in -2 log p
lp0 = float(logp_x(x_fit))
g = fit_gap(X, logp_x(X), *free, logp0=lp0)
check("fit 25 above the minimum: -2 log p0 is 25", abs(-2 * lp0 - 25.0) < 1e-9, str(-2 * lp0))
# (in 15 dimensions the best of 600 draws is itself a few units above the true minimum)
check("the best draw is below the fit by 25 minus its own height", abs(g["best"] - (25.0 + 2 * logp_x(X).max())) < 1e-9 and 10 < g["best"] <= 25, str(g))
check("the mean of the draws is below the fit (25 - n)", abs(-g["mean"] - (25 - n)) < 1.5, str(g["mean"]))
k = np.unravel_index(np.argmax(logp_x(X)), X.shape[:2])
check("chain and draw of the best draw", (g["chain"], g["draw"]) == tuple(int(i) for i in k), str(g))

# bounded entries: the sampler's log density carries the log Jacobian of x = c + h tanh(u); it must be taken out
lo, hi = free[0].copy(), free[1].copy()
for i in (2, 7):
    lo[i], hi[i] = mu[i] - 8 * sd[i], mu[i] + 6 * sd[i]
b = np.isfinite(lo)
h, c = 0.5 * (hi[b] - lo[b]), 0.5 * (hi[b] + lo[b])
jac = np.sum(np.log(h * (1 - ((X[..., b] - c) / h) ** 2)), axis=-1)
gb = fit_gap(X, logp_x(X) + jac, lo, hi, logp0=lp0)
check("bounded: same answer once the Jacobian is removed", abs(gb["best"] - g["best"]) < 1e-9 and abs(gb["mean"] - g["mean"]) < 1e-9, str((gb, g)))
raw = fit_gap(X, logp_x(X) + jac, *free, logp0=lp0)
check("bounded: without the removal the answer would differ", abs(raw["best"] - g["best"]) > 1.0, str(raw))

check("no log density of the fit: None", fit_gap(X, logp_x(X), *free, logp0=None) is None)
bad = logp_x(X).copy()
bad[0, :10] = -np.inf
check("non-finite draws are skipped", np.isfinite(fit_gap(X, bad, *free, logp0=0.0)["mean"]))

print("test_uq_fit_gap: " + ("PASS" if not fails else f"FAILED {len(fails)}: " + ", ".join(fails)))
sys.exit(1 if fails else 0)
