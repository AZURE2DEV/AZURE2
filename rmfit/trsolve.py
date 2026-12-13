"""Trust-region subproblem of scipy's TRF from the Gram matrix instead of a thin SVD (2026-12-08, opt-in).

Why: ``least_squares(method="trf", tr_solver="exact")`` takes a thin SVD of the scaled (and, with bounds, augmented)
Jacobian A (m x n, m >> n) at every iteration, in the master process while the shard workers wait.  On a large
merged fit (m = 54,772 rows, n = 2,837 free) that SVD is ~20 s on 8 threads against a 26 s sharded Jacobian
(2026-12-04 and 12-09 measurements).  TRF uses only three things from the
SVD A = U S V^T: the singular values s, V, and uf = U^T f.  All three follow from the n x n Gram matrix
G = A^T A = V S^2 V^T and the vector A^T f:

    s = sqrt(eig(G)),   V = eigenvectors,   uf = S^-1 V^T (A^T f).

Cost: G is one BLAS-3 product (2 m n^2 flops, well threaded), the eigendecomposition is O(n^3) on n x n; no m x n
orthogonal factor is formed.  Price: G squares the condition number, so singular values below ~sqrt(eps) * s_max
(~1e-8 relative) are not resolved; those directions are floored at FLOOR * s_max (= sqrt(eps), see FLOOR).  In TRF's regularized step
p(alpha) = -V diag(s / (s^2 + alpha)) uf = -V diag(1 / (s^2 + alpha)) V^T g_h, so an unresolved small s only matters
when alpha is below s^2 there, i.e. for a nearly full Gauss-Newton step along a direction the data barely constrain.
Whether that changes the polish path is what the tests measure (tests/test_trsolve.py; the 2026-12-09 test below).

Use: ``with gram_trf():`` around ``least_squares`` (polish does this when $RMFIT_TR_SOLVER is "gram"; default "exact"
= scipy's own SVD, unchanged).  The patch replaces the name ``svd`` inside scipy.optimize._lsq.trf only, for the
duration of the block, and is restored after (also on an exception)."""
import contextlib
import os
import warnings

import numpy as np
from scipy.linalg import eigh

FLOOR = 1e-8           # relative floor of the singular values recovered from G, = sqrt(eps): below it G does not resolve s.
# 2026-12-09, a real Jacobian of that merged fit (cond 5.8e13, 475 of 2,837 values below 1e-8 s_max): with a floor of 1e-12 the Gram step's predicted reduction turned NEGATIVE from 1e-4 x the
# Gauss-Newton step on (uf = V^T A^T f / s is noise for the unresolved s); with 1e-8 the step equals the 1e-12 one up to
# 1e-6 x GN (TRF's initial radius there: 9.5e-7 x GN) and keeps 77-100 % of the SVD step's predicted reduction beyond,
# i.e. it acts as Levenberg damping s_floor^2 on the unresolved directions.  Truncating them instead (uf = 0) was no
# better where TRF operates.  A 40-evaluation polish of that fit followed the SVD polish's path to 0.05 in chi2
# (569,400.62 vs 569,400.67 at the end) in 28.5 instead of 46.9 min (43 vs 70 s per iteration).


class _UT:
    """Stands in for U^T: ``dot(f)`` returns S^-1 V^T (A^T f) without forming U."""

    def __init__(self, A, V, s):
        self._A, self._V, self._s = A, V, s

    def dot(self, f):
        return (self._V.T @ (self._A.T @ f)) / self._s


class _U:
    def __init__(self, A, V, s):
        self.T = _UT(A, V, s)


def gram_svd(A, full_matrices=False, **_):
    """(U-proxy, s, V^T) of A from its Gram matrix; s in descending order like LAPACK's."""
    A = np.asarray(A, float)
    G = A.T @ A
    lam, V = eigh(G, overwrite_a=True, check_finite=False)
    lam, V = lam[::-1], V[:, ::-1]
    s = np.sqrt(np.clip(lam, 0.0, None))
    smax = s[0] if s.size and s[0] > 0 else 1.0
    s = np.maximum(s, FLOOR * smax)
    return _U(A, V, s), s, V.T


def solver():
    """The trust-region solver chosen by $RMFIT_TR_SOLVER: "exact" (default) or "gram"."""
    v = os.environ.get("RMFIT_TR_SOLVER", "exact").strip().lower() or "exact"
    if v not in ("exact", "gram"):
        raise ValueError(f"RMFIT_TR_SOLVER={v!r}: expected 'exact' or 'gram'")
    return v


@contextlib.contextmanager
def gram_trf(enabled=True):
    """Within the block scipy's TRF ('exact' tr_solver) takes its decomposition from :func:`gram_svd`."""
    if not enabled:
        yield False
        return
    from scipy.optimize._lsq import trf as _trf
    why = _unsupported(_trf)
    if why:                      # a scipy whose trf no longer has this shape: plain SVD, said once per polish
        warnings.warn(f"rmfit.trsolve: {why}; using scipy's own SVD", RuntimeWarning, stacklevel=3)
        yield False
        return
    orig = _trf.svd
    _trf.svd = gram_svd
    try:
        yield True
    finally:
        _trf.svd = orig


@contextlib.contextmanager
def threaded_svd(n=None):
    """Within the block the decomposition TRF calls (scipy's ``svd``, or :func:`gram_svd` under :func:`gram_trf`) runs with
    the master's OpenBLAS at ``n`` threads (default ``rmfit.blas.wanted()``: $RMFIT_MASTER_BLAS_THREADS, else $NSLOTS),
    and only it: the threads go back to their old count before TRF calls the residuals and the Jacobian again
    (2026-12-12).  rmfit.blas.master_threads around the whole least_squares (2026-12-04..12-12) left the master at the job's
    slot count during the sharded evaluations too, where idle OpenBLAS threads compete with the shard workers: on the
    a model of 554 free parameters (4 shards, 20 slots) 41 evaluations took 137 s at 20 threads against 80 s at 1, and a drive's polish rounds
    5x longer per iteration.  Nest inside :func:`gram_trf` so that the wrapper wraps whichever decomposition is in force.
    Yields the thread count used (0: nothing changed)."""
    from .blas import master_threads, wanted
    n = wanted() if n is None else int(n)
    if n <= 0:
        yield 0
        return
    from scipy.optimize._lsq import trf as _trf
    if not callable(getattr(_trf, "svd", None)):
        warnings.warn("rmfit.trsolve: scipy.optimize._lsq.trf has no module-level svd; the master's BLAS threads stay as "
                      "they are", RuntimeWarning, stacklevel=3)
        yield 0
        return
    inner = _trf.svd

    def svd_threaded(*a, **k):
        with master_threads(n):
            return inner(*a, **k)

    _trf.svd = svd_threaded
    try:
        yield n
    finally:
        _trf.svd = inner


def _unsupported(trf_module):
    """Why the patch cannot be applied to this scipy (None if it can).  Written for scipy 1.18 (svd called in
    trf_bounds and trf_no_bounds, U only as U.T.dot(f)); checked again at every use so that a scipy that renames or
    restructures trf.py falls back to the exact solve instead of failing or silently doing something else
    (AZURE2 development session 2026-12-09).  The patch is process-wide while the block runs: use it only in a process
    that runs one least_squares at a time (rmfit's polish master)."""
    import inspect
    if not callable(getattr(trf_module, "svd", None)):
        return "scipy.optimize._lsq.trf has no module-level svd"
    try:
        src = {n: inspect.getsource(getattr(trf_module, n)) for n in ("trf_bounds", "trf_no_bounds")}
    except (AttributeError, OSError, TypeError) as e:
        return f"cannot read scipy's trf source ({e.__class__.__name__})"
    for n, s in src.items():
        if "svd(" not in s:
            return f"scipy's {n} does not call svd"
        for line in s.splitlines():
            if "svd(" in line and "full_matrices=False" not in line:
                return f"scipy's {n} calls svd differently: {line.strip()}"
        if "U.T.dot(" not in s or ("U @" in s or "U.dot(" in s or "U[" in s):
            return f"scipy's {n} uses U other than as U.T.dot(f)"
    return None
