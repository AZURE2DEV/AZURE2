#!/usr/bin/env python3
"""The spread of a sample's areal density (target field areal_density_spread) through pyazr, on the gradient project
of tests/sample_thickness_spread (make_models.py: two transmissions of a 238U + 12C sample, one under Doppler
broadening with 'gaussian 8 %', one under Doppler and a beam spread with a uniform spread of absolute half-width;
every width, both thicknesses, both 12C abundances and both temperatures free).

- objective().residuals_and_jacobian: every column (widths, thicknesses, abundances, temperatures) against central
  differences of the residuals, to 1e-6 of the column's largest entry.  The abundance's column is the check of its
  derivative (its chi^2 gradient is a difference quotient on this base);
- the same project without the field has other residuals and another Jacobian (the field is in what is tested);
- objective().value_and_grad: the widths, thicknesses and temperatures against central differences of chi^2, each
  as x dchi2/dx against the largest (every parameter alone is checked by its Jacobian column).

Needs the compiled module and skips cleanly without it.

Run from anywhere:  python3 tests/pyazr/thickness_spread_test.py
"""
import importlib.util
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
SUITE = os.path.join(ROOT, "tests", "sample_thickness_spread")
sys.path.insert(0, ROOT)

try:
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    import numpy as np
    from pyazr import Session
    from pyazr import _azure2  # noqa: F401
except Exception as err:
    print(f"skip: {type(err).__name__}: {err}")
    sys.exit(77)

failures = []


def check(name, ok, detail=""):
    print(("  ok    " if ok else "  FAIL  ") + name + (f"  ({detail})" if detail != "" else ""))
    if not ok:
        failures.append(name)


def run_dir(tmp, name, text):
    work = os.path.join(tmp, name)
    os.makedirs(os.path.join(work, "output"))
    os.makedirs(os.path.join(work, "checks"))
    with open(os.path.join(work, "t.azr"), "w") as f:
        f.write(text)
    shutil.copytree(os.path.join(tmp, "models", "data"), os.path.join(work, "data"))
    return work


tmp = tempfile.mkdtemp(prefix="pyazr_thickness_spread_")
try:
    spec = importlib.util.spec_from_file_location("spread_models", os.path.join(SUITE, "make_models.py"))
    mm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mm)
    mm.main(os.path.join(tmp, "models"))
    with open(os.path.join(tmp, "models", "grad.azr")) as f:
        text = f.read()
    plain = "\n".join(line for line in text.split("\n") if "areal_density_spread" not in line)
    check("the project has the field on both samples", text.count("areal_density_spread") == 2 and plain != text)

    with Session(os.path.join(run_dir(tmp, "plain", plain), "t.azr"), cwd=os.path.join(tmp, "plain")) as s:
        x0 = np.asarray(s.parameters.x0, float)
        r_plain, j_plain = (np.asarray(a, float) for a in s.objective().residuals_and_jacobian(x0))

    with Session(os.path.join(run_dir(tmp, "spread", text), "t.azr"), cwd=os.path.join(tmp, "spread")) as s:
        x = np.asarray(s.parameters.x0, float)
        free = [p for p in s.parameters if not p.fixed]
        kinds = {}
        for p in free:
            kinds[p.kind] = kinds.get(p.kind, 0) + 1
        print("    free parameters by kind: " + ", ".join(f"{k} {v}" for k, v in sorted(kinds.items())))
        check("16 free parameters: thicknesses, abundances and temperatures among them",
              len(free) == 16 and kinds.get("thickness") == 2 and kinds.get("abundance") == 2 and kinds.get("doppler") == 2,
              kinds)
        obj = s.objective()
        r0, J = (np.asarray(a, float) for a in obj.residuals_and_jacobian(x))
        check("same parameters as without the field", x.shape == x0.shape and np.array_equal(x, x0))
        moved = float(np.max(np.abs(r0 - r_plain)))
        jmoved = float(np.max(np.abs(J - j_plain)) / np.max(np.abs(J)))
        check("the field moves the residuals and the Jacobian", moved > 0.05 and jmoved > 1e-3, (moved, jmoved))

        worst = {}
        for p in free:
            i = p.free_index
            h = 1e-5 * abs(x[i])
            xp, xn = x.copy(), x.copy()
            xp[i] += h
            xn[i] -= h
            rp = np.asarray(obj.residuals_and_jacobian(xp)[0], float)
            rn = np.asarray(obj.residuals_and_jacobian(xn)[0], float)
            fd = (rp - rn) / (2 * h)
            w = float(np.max(np.abs(J[:, i] - fd)) / np.max(np.abs(fd)))
            worst[p.kind] = max(worst.get(p.kind, 0.0), w)
        for kind in sorted(worst):
            check(f"Jacobian columns of kind {kind} = central differences of the residuals (1e-6 of the largest)",
                  worst[kind] < 1e-6, "%.2e" % worst[kind])

        c, g = obj.value_and_grad(x)
        g = np.asarray(g, float)
        worst = 0.0
        for p in free:
            if p.kind == "abundance":
                continue
            i = p.free_index
            h = 1e-5 * abs(x[i])
            xp, xn = x.copy(), x.copy()
            xp[i] += h
            xn[i] -= h
            fd = (obj(xp) - obj(xn)) / (2 * h)
            # in units of the logarithmic derivative x dchi2/dx: a difference of chi^2 (3e3) in double precision
            # resolves a parameter whose x dchi2/dx is 0.1 (the 2 keV level's capture width) to 1e-6 only
            worst = max(worst, abs(g[i] - fd) * abs(x[i]))
        largest = max(abs(g[p.free_index] * x[p.free_index]) for p in free)
        check("value_and_grad = central differences of chi^2 (widths, thicknesses, temperatures; x dchi2/dx to 1e-8 "
              "of the largest)", worst < 1e-8 * largest, "%.2e" % (worst / largest))
finally:
    shutil.rmtree(tmp, ignore_errors=True)

if failures:
    print(f"FAIL: {len(failures)} check(s)")
    sys.exit(1)
print("PASS: pyazr sample thickness spread")
