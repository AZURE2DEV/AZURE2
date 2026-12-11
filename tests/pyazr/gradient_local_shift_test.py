#!/usr/bin/env python3
"""The energy-shift part of Objective.value_and_grad: segment-local, exact, and cheap (2026-12-10).

Until 2026-12-10 the API's gradient (AZUREAPI::CalculateChi2GradRWA) took every free energy shift by a central
difference of the WHOLE chi-squared, two objectives per shift: 516 s per gradient with 57 shifts on a 15N fit against
63 s for the residual Jacobian.  A shift whose data sets are
self-contained now goes through LocalShiftDerivative, as the CLI's gradient does: a central difference of those data
sets' chi-squared alone, without their shift priors, which the objective adds itself.

On tests/13N with four free shift offsets with priors, one on a thick-target yield (artemov) and three on elastic
cross sections (meyer_84, _114, _144), at a point 2 % off the start so that the priors are not at their centres:

  1. value_and_grad[0] = objective(x), to 1e-12;
  2. each shift component = the central difference of the whole objective (step 1e-6 (|x| + 1)), to 1e-5 of THAT
     component (a prior counted twice or left out is off by order 1 of its own part);
  3. the other components = the same differences, to 1e-5 of the largest component;
  4. the gradient with the four shifts free costs less than one objective per shift more than with them fixed (the
     whole difference took two each): the least of five timings, one thread.

Needs the compiled engine; skips cleanly without it.  Run from anywhere:  python3 tests/pyazr/gradient_local_shift_test.py
"""
import os
import re
import shutil
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
SHIFTED = ("artemov", "meyer_84", "meyer_114", "meyer_144")
SHIFT_LINE = "    shift          offset 0.001 MeV fit prior 0 0.003"

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


def with_shifts(text):
    """13N.azr with a free shift offset (and its prior) after the norm line of each data set in SHIFTED."""
    out, current = [], None
    for line in text.split("\n"):
        m = re.match(r"dataset (\S+)", line)
        if m:
            current = m.group(1)
        out.append(line)
        if current in SHIFTED and line.strip().startswith("norm "):
            out.append(SHIFT_LINE)
            current = None
    return "\n".join(out)


def least_time(call, repeats=5):
    best = float("inf")
    for _ in range(repeats):
        t = time.perf_counter()
        call()
        best = min(best, time.perf_counter() - t)
    return best


os.environ["OMP_NUM_THREADS"] = "1"
try:
    sys.path.insert(0, ROOT)
    from pyazr import Session
except ImportError as e:
    print(f"SKIP: {e}")
    sys.exit(77)

work = tempfile.mkdtemp(prefix="gradient_local_shift.")
try:
    d = os.path.join(work, "13N")
    shutil.copytree(os.path.join(ROOT, "tests", "13N"), d, ignore=shutil.ignore_patterns("output", "checks"))
    for sub in ("output", "checks"):
        os.makedirs(os.path.join(d, sub), exist_ok=True)
    with open(os.path.join(d, "13N.azr")) as f:
        text = f.read()
    with open(os.path.join(d, "13N_shift.azr"), "w") as f:
        f.write(with_shifts(text))

    s = Session(os.path.join(d, "13N_shift.azr"), cwd=d)
    obj = s.objective()
    names = obj.names
    shifts = [i for i, n in enumerate(names) if n.endswith(".shift.offset")]
    check(f"the four shifts are free ({[names[i] for i in shifts]})", len(shifts) == len(SHIFTED), names)
    x0 = obj.x0
    x = x0 + 0.02 * (np.abs(x0) + 1e-3) * np.where(np.arange(x0.size) % 2 == 0, 1.0, -1.0)

    f = obj(x)
    f2, g = obj.value_and_grad(x)
    check(f"value_and_grad[0] = objective ({f:.12g})", abs(f - f2) <= 1e-12 * max(1.0, abs(f)), f"{f} vs {f2}")

    fd = np.empty(x.size)
    for i in range(x.size):
        h = 1e-6 * (abs(x[i]) + 1.0)
        xp, xm = x.copy(), x.copy()
        xp[i] += h
        xm[i] -= h
        fd[i] = (obj(xp) - obj(xm)) / (2 * h)
    for i in shifts:
        rel = abs(g[i] - fd[i]) / max(abs(fd[i]), 1e-300)
        check(f"{names[i]}: {g[i]:.10g} = whole-objective difference {fd[i]:.10g} ({rel:.1e} of itself)", rel <= 1e-5,
              f"{rel:.3e}")
    others = [i for i in range(x.size) if i not in shifts]
    scale = max(np.max(np.abs(g)), 1e-12)
    worst = max(abs(g[i] - fd[i]) for i in others)
    check(f"the other {len(others)} components = the differences ({worst / scale:.1e} of the largest)",
          worst <= 1e-5 * scale, f"{worst / scale:.3e}")

    # 4. the cost: the same project with the shifts fixed
    s0 = Session(os.path.join(d, "13N.azr"), cwd=d)
    obj0 = s0.objective()
    x00 = obj0.x0
    t_f = least_time(lambda: obj(x))
    t_g = least_time(lambda: obj.value_and_grad(x))
    t_g0 = least_time(lambda: obj0.value_and_grad(x00))
    extra = (t_g - t_g0) / t_f
    check(f"four free shifts add {extra:.2f} objectives to the gradient (objective {t_f * 1e3:.1f} ms, gradient "
          f"{t_g0 * 1e3:.1f} -> {t_g * 1e3:.1f} ms; the whole difference took 8)", extra < len(shifts), f"{extra:.2f}")
finally:
    shutil.rmtree(work, ignore_errors=True)

print("PASS" if not failures else f"FAIL: {len(failures)}")
sys.exit(1 if failures else 0)
