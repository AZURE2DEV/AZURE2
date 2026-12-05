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
print(f"FAILED {len(fails)}: " + ", ".join(fails) if fails else "all ok")
sys.exit(1 if fails else 0)
