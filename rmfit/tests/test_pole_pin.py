#!/usr/bin/env python3
"""PoleGuard pin_bound (2026-11-30, at the evaluator's request): the decision logic of PoleGuard.worse /
pinned_moved on hand-made pole lists (no engine).  A spurious bound zero present at the start may rise, not sink into
[lo, hi); a new one in the band, or one that jumps below lo, is worse; without pin_bound nothing changes."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit.poleguard import PoleGuard, DEFAULTS
failures = []
def check(name, ok):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}", flush=True)
    if not ok:
        failures.append(name)
def guard(pin):
    g = object.__new__(PoleGuard)
    g.cfg = dict(DEFAULTS, bound_min=-30.0, **({"pin_bound": pin} if pin else {}))
    g.e_min = 4.15
    g.bound_test = True
    return g
B = lambda j, e: (j, e, 0.0, 8.466)
start = [B("7/2+", 4.037), B("3/2+", -27.0)]
P = {"lo": 0.0, "hi": 4.15, "tol": 0.001}
g0, g = guard(None), guard(P)
cases = [
    ("same as start", start, False, False),
    ("7/2+ rises 4.037 -> 4.10", [B("7/2+", 4.10), B("3/2+", -27.0)], False, False),
    ("7/2+ sinks to 0.26 (the wpopP case)", [B("7/2+", 0.26), B("3/2+", -27.0)], False, True),
    ("7/2+ sinks within tol (4.0365)", [B("7/2+", 4.0365), B("3/2+", -27.0)], False, False),
    ("7/2+ jumps below lo to -0.08", [B("7/2+", -0.08), B("3/2+", -27.0)], False, True),
    ("new 5/2- zero in band at 3.0 (count also up)", start + [B("5/2-", 3.0)], True, True),
    ("3/2+ deep zero moves -27 -> -29 (outside band)", [B("7/2+", 4.037), B("3/2+", -29.0)], False, False),
    ("3/2+ deep zero rises into band at 1.0", [B("7/2+", 4.037), B("3/2+", 1.0)], False, True),
    ("7/2+ zero vanishes (rose into continuum or merged)", [B("3/2+", -27.0)], False, False),
]
for name, trial, w0, w in cases:
    check(f"no pin: {name} -> worse={w0}", g0.worse(trial, start) == w0)
    check(f"pin   : {name} -> worse={w}", g.worse(trial, start) == w)
g.bound_test = "continuum"
check("pin under PolePush mode: sink still worse", g.worse([B("7/2+", 0.26), B("3/2+", -27.0)], start))
print("FAILED: " + ", ".join(failures) if failures else "all ok")
sys.exit(1 if failures else 0)
