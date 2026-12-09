"""The emulator of a surrogate: a smooth map from whitened inputs z (d) to the objective's rows (m).

The recipe validated on the d+t models of the DOE Genesis work (3H+d/11-23-26_Genesis_calcs, 12-8-26_genesis_wide):

1. standardise the rows over the training set and keep the leading principal components (PCA by SVD) that hold
   all but ``1e-9`` of the variance (between ``min_components`` and ``max_components``);
2. per component, a quadratic polynomial in z fitted by ridge least squares;
3. per component, a thin-plate spline (kernel r^2 log r with a linear polynomial) interpolating what the quadratic
   leaves, so the emulator reproduces every training point to rounding.

Numpy only.  The interpolation solves one dense (n + d + 1) system for all components at once: about 1.2 GB and a few
minutes for n = 12,000 training points.  Derivatives are analytic.
"""
import numpy as np

from ..errors import ParameterError

_CHUNK = 256      # query points per block of the kernel matrix


def _quad(z):
    """[1, z_a, z_a z_b (a <= b)] per row of z (n, d)."""
    n, d = z.shape
    iu = np.triu_indices(d)
    return np.hstack([np.ones((n, 1)), z, (z[:, :, None] * z[:, None, :])[:, iu[0], iu[1]]])


def _dquad(z):
    """d quad / d z at one point z (d): (q, d)."""
    d = len(z)
    iu = np.triu_indices(d)
    q = 1 + d + len(iu[0])
    out = np.zeros((q, d))
    out[1:1 + d] = np.eye(d)
    for j, (a, b) in enumerate(zip(*iu)):
        out[1 + d + j, a] += z[b]
        out[1 + d + j, b] += z[a]
    return out


def _tps(r):
    out = np.zeros_like(r)
    m = r > 0
    out[m] = r[m] * r[m] * np.log(r[m])
    return out


def _dist(a, b):
    d2 = np.sum(a * a, 1)[:, None] + np.sum(b * b, 1)[None, :] - 2.0 * a @ b.T
    return np.sqrt(np.maximum(d2, 0.0))


class Emulator:
    """PCA + quadratic + thin-plate spline, fitted by :meth:`fit`.  ``predict(z)`` gives rows (k, m) at whitened
    inputs z (k, d); ``predict_with_jacobian(z)`` the rows at one z and d rows / d z (m, d)."""

    def __init__(self):
        self.fitted = False

    def fit(self, z, rows, min_components=10, max_components=100, variance_tol=1e-9, ridge=1e-8):
        z = np.atleast_2d(np.asarray(z, float))
        y = np.atleast_2d(np.asarray(rows, float))
        n, d = z.shape
        if len(y) != n:
            raise ParameterError(f"Emulator.fit: {n} points but {len(y)} row vectors.")
        q = 1 + d + d * (d + 1) // 2
        if n < q + d + 2:
            raise ParameterError(f"Emulator.fit: {n} training points are too few for {d} inputs (the quadratic alone has "
                                 f"{q} coefficients); use at least {q + d + 2}, in practice several times more.")
        self.ym = y.mean(axis=0)
        self.ys = y.std(axis=0)
        self.ys[self.ys == 0] = 1.0                    # a row the inputs never move: kept as its mean
        ystd = (y - self.ym) / self.ys
        _, s, vt = np.linalg.svd(ystd, full_matrices=False)
        ev = s ** 2 / max(np.sum(s ** 2), 1e-300)
        k = int(np.searchsorted(np.cumsum(ev), 1.0 - variance_tol) + 1)
        k = int(min(max(k, min_components), max_components, len(s)))
        self.V = vt[:k]
        self.variance_kept = float(np.sum(ev[:k]))
        c = ystd @ self.V.T                             # (n, k)
        Q = _quad(z)
        self.beta = np.linalg.solve(Q.T @ Q + ridge * np.eye(q), Q.T @ c)
        resid = c - Q @ self.beta
        P = np.hstack([np.ones((n, 1)), z])
        A = np.zeros((n + d + 1, n + d + 1))
        A[:n, :n] = _tps(_dist(z, z))
        A[:n, n:] = P
        A[n:, :n] = P.T
        rhs = np.vstack([resid, np.zeros((d + 1, k))])
        try:
            sol = np.linalg.solve(A, rhs)
        except np.linalg.LinAlgError:
            raise ParameterError("Emulator.fit: the interpolation system is singular (two training points coincide); "
                                 "remove duplicate points.") from None
        self.centers = z.copy()
        self.w = sol[:n]
        self.poly = sol[n:]
        self.d, self.k = d, k
        self.fitted = True
        return self

    def components(self, z):
        """Principal-component scores (k_points, k) at whitened inputs z (k_points, d)."""
        z = np.atleast_2d(np.asarray(z, float))
        out = np.empty((len(z), self.k))
        for i in range(0, len(z), _CHUNK):
            zz = z[i:i + _CHUNK]
            out[i:i + _CHUNK] = (_quad(zz) @ self.beta + _tps(_dist(zz, self.centers)) @ self.w
                                 + np.hstack([np.ones((len(zz), 1)), zz]) @ self.poly)
        return out

    def predict(self, z):
        """Rows (k_points, m) at whitened inputs z (k_points, d)."""
        return (self.components(z) @ self.V) * self.ys + self.ym

    def predict_with_jacobian(self, z):
        """(rows (m), d rows / d z (m, d)) at one whitened point z (d)."""
        z = np.asarray(z, float).reshape(-1)
        c = self.components(z[None, :])[0]
        diff = z[None, :] - self.centers
        r = np.sqrt(np.sum(diff * diff, axis=1))
        g = np.zeros_like(r)
        m = r > 0
        g[m] = 2.0 * np.log(r[m]) + 1.0
        dc = self.beta.T @ _dquad(z) + self.w.T @ (g[:, None] * diff) + self.poly[1:].T      # (k, d)
        rows = (c @ self.V) * self.ys + self.ym
        jac = self.ys[:, None] * (self.V.T @ dc)
        return rows, jac

    def state(self):
        return {"ym": self.ym, "ys": self.ys, "V": self.V, "beta": self.beta, "centers": self.centers, "w": self.w,
                "poly": self.poly, "variance_kept": np.array(self.variance_kept)}

    @classmethod
    def from_state(cls, arrays):
        e = cls()
        for k in ("ym", "ys", "V", "beta", "centers", "w", "poly"):
            setattr(e, k, np.asarray(arrays[k], float))
        e.variance_kept = float(arrays["variance_kept"])
        e.d, e.k = e.centers.shape[1], e.V.shape[0]
        e.fitted = True
        return e

    def describe(self):
        return {"kind": "PCA + quadratic ridge + thin-plate spline", "components": int(self.k),
                "variance_kept": self.variance_kept, "training_points": int(len(self.centers)), "inputs": int(self.d)}
