"""BLAS threads of the master process during the trust-region solve (2026-12-04).

A campaign's job sets OMP_NUM_THREADS 1 for everything so that the shard workers (one engine each) do not oversubscribe the
node.  The master's OpenBLAS is then single-threaded too, and scipy's least_squares (trf, dense Jacobian) does an SVD of
the whole Jacobian every iteration: on a fit of 51,456 rows and 2,817 free parameters, 74 s per iteration of which the
engine took 8.3 s; the SVD alone took 60.7 s on one thread and 18.8 s on eight (measured by the AZURE2 development
session).  The workers are idle while the master solves, so the master may use the job's slots then -- for the
decomposition only (rmfit.trsolve.threaded_svd, 2026-12-12): held over the whole least_squares, the idle threads slowed
the sharded evaluations (a model of 554 free parameters on 4 shards and 20 slots: 137 s for 41 evaluations at 20 threads, 80 s at 1).

``master_threads()`` raises the thread count of every OpenBLAS the process has loaded (numpy's and scipy's), for the
duration of a ``with`` block, and puts it back after.  How many: $RMFIT_MASTER_BLAS_THREADS, else the SGE slot count
$NSLOTS (on a login node, neither: nothing changes).  The shard workers are separate processes and keep their own setting.
OpenBLAS is reached through ctypes (no threadpoolctl in the engine's Python); a library without the call is left alone."""
import contextlib
import ctypes
import os
import re

_SET = ("openblas_set_num_threads", "scipy_openblas_set_num_threads64_", "scipy_openblas_set_num_threads",
        "openblas_set_num_threads64_")
_GET = ("openblas_get_num_threads", "scipy_openblas_get_num_threads64_", "scipy_openblas_get_num_threads",
        "openblas_get_num_threads64_")


def _libs():
    """[(set, get)] for every OpenBLAS mapped into this process."""
    out = []
    try:
        paths = sorted({ln.split()[-1] for ln in open("/proc/self/maps") if re.search(r"openblas[^/]*\.so", ln)})
    except OSError:
        return out
    for p in paths:
        try:
            L = ctypes.CDLL(p)
        except OSError:
            continue
        s = next((getattr(L, n) for n in _SET if hasattr(L, n)), None)
        g = next((getattr(L, n) for n in _GET if hasattr(L, n)), None)
        if s is not None and g is not None:
            g.restype = ctypes.c_int
            out.append((s, g))
    return out


def wanted() -> int:
    """The thread count to use, 0 for "leave it"."""
    for name in ("RMFIT_MASTER_BLAS_THREADS", "NSLOTS"):
        v = os.environ.get(name, "").strip()
        if v.isdigit() and int(v) > 0:
            return int(v)
    return 0


def current() -> list:
    return [int(g()) for s, g in _libs()]


@contextlib.contextmanager
def master_threads(n=None):
    """Raise the OpenBLAS threads to ``n`` (default :func:`wanted`) inside the block; restore them after."""
    n = wanted() if n is None else int(n)
    libs = _libs() if n > 0 else []
    old = []
    try:
        for s, g in libs:
            old.append((s, int(g())))
            s(int(n))
        yield n if libs else 0
    finally:
        for s, k in old:
            try:
                s(int(k))
            except Exception:
                pass
