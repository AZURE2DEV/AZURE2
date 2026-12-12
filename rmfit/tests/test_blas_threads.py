#!/usr/bin/env python3
"""rmfit.blas.master_threads (2026-12-04): the master's OpenBLAS threads raised inside the block and restored after;
nothing changes without $RMFIT_MASTER_BLAS_THREADS / $NSLOTS (engine-free)."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
os.environ.pop("NSLOTS", None)
os.environ.pop("RMFIT_MASTER_BLAS_THREADS", None)
sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
import numpy as np, scipy.linalg  # noqa: E401,F401  (load both OpenBLAS copies)
from rmfit import blas

fails = []


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  -- {info}"))
    if not ok:
        fails.append(name)


before = blas.current()
if not before:
    print("SKIP: no OpenBLAS with a thread call in this process")
    sys.exit(77)
check("starts at one thread (OMP_NUM_THREADS 1)", all(n == 1 for n in before), str(before))
check("no env: wanted() is 0 and the block changes nothing", blas.wanted() == 0)
with blas.master_threads() as n:
    check("no env: inside, unchanged", n == 0 and blas.current() == before, str(blas.current()))
os.environ["NSLOTS"] = "3"
with blas.master_threads() as n:
    check("NSLOTS 3: three threads inside", n == 3 and all(k == 3 for k in blas.current()), str(blas.current()))
check("restored after the block", blas.current() == before, str(blas.current()))
os.environ["RMFIT_MASTER_BLAS_THREADS"] = "2"
with blas.master_threads():
    check("RMFIT_MASTER_BLAS_THREADS overrides NSLOTS", all(k == 2 for k in blas.current()), str(blas.current()))
try:
    with blas.master_threads():
        raise RuntimeError("x")
except RuntimeError:
    pass
check("restored after an exception", blas.current() == before, str(blas.current()))
# threaded_svd (2026-12-12): the threads are raised inside trf's svd only, and the patch is undone after the block
from scipy.optimize._lsq import trf as _trf
from rmfit.trsolve import threaded_svd, gram_trf
orig = _trf.svd
seen = []
_trf.svd = lambda *a, **k: (seen.append(blas.current()), orig(*a, **k))[1]
spy = _trf.svd
os.environ["RMFIT_MASTER_BLAS_THREADS"] = "3"
with threaded_svd() as n:
    check("threaded_svd: 3 threads requested", n == 3, str(n))
    check("threaded_svd: unchanged outside the decomposition", blas.current() == before, str(blas.current()))
    _trf.svd(np.eye(4), full_matrices=False)
    check("threaded_svd: 3 threads inside the decomposition", seen and all(k == 3 for k in seen[-1]), str(seen))
    check("threaded_svd: back after the decomposition", blas.current() == before, str(blas.current()))
check("threaded_svd: trf.svd restored after the block", _trf.svd is spy)
with gram_trf(True), threaded_svd() as n:
    check("threaded_svd nested in gram_trf wraps the Gram decomposition", _trf.svd is not spy and n == 3)
check("both patches undone", _trf.svd is spy)
os.environ.pop("RMFIT_MASTER_BLAS_THREADS")
os.environ.pop("NSLOTS")
with threaded_svd() as n:
    check("no env: threaded_svd leaves trf.svd alone", n == 0 and _trf.svd is spy)
_trf.svd = orig
# a real least_squares through the patched decomposition gives the same answer
from scipy.optimize import least_squares
A = np.random.default_rng(0).normal(size=(40, 5)); y = A @ np.arange(5.0)
r0 = least_squares(lambda x: A @ x - y, np.zeros(5), method="trf", bounds=(-10, 10)).x
os.environ["RMFIT_MASTER_BLAS_THREADS"] = "2"
with threaded_svd():
    r1 = least_squares(lambda x: A @ x - y, np.zeros(5), method="trf", bounds=(-10, 10)).x
check("least_squares through threaded_svd: same solution", np.allclose(r0, r1) and np.allclose(r1, np.arange(5.0), atol=1e-6), str(r1))
check("restored at the end", blas.current() == before and _trf.svd is orig, str(blas.current()))
print(f"FAILED {len(fails)}: " + ", ".join(fails) if fails else "all ok")
sys.exit(1 if fails else 0)
