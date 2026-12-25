#!/usr/bin/env python3
"""The gradient of the objective in a fitted isotopic abundance is the analytic one, not a difference of step 1e-6.

The adjoint gives an abundance's derivative (the weighted terms' cotangents and the abundance term), and the residual
Jacobian has always used it.  The gradient of chi^2 (pyazr objective().value_and_grad, and the program's --use-gradient)
replaced it until 2026-12-21 by a central difference of the whole chi^2 with the absolute step 1e-6: right for a cross
section that is linear in the abundance, 0.15 % off for a trace abundance under a thick transmission sample, where
exp(-n w sigma) is strongly curved in w (found on a uranium sample with n sigma of 1e5 per unit abundance), and two
objectives per abundance at every gradient.

The model: tests/natural_neon's three neon nuclei as one transmission sample of 1e4 atoms/b, 20Ne and 22Ne fixed at
1e-6, 21Ne fitted from 0 (n sigma of about 1e4 to 1e5 per unit abundance), synthetic data.  Checked: the gradient equals
2 J^T r of the rows and Jacobian to 1e-9, and central differences of the objective at step 1e-8 to 1e-5; the difference
at step 1e-6 is NOT the gradient (more than 1e-6 away), which is what the old gradient returned.

  python3 tests/pyazr/abundance_gradient_test.py
Needs the compiled engine; skips (exit 77) without it.
"""
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))

try:
    sys.path.insert(0, ROOT)
    import numpy as np
    import pyazr
    from pyazr import _azure2  # noqa: F401
except ImportError as e:
    print(f"SKIP: {e}")
    sys.exit(77)

failures = 0


def check(what, ok):
    global failures
    print(("  ok    " if ok else "  FAIL  ") + what)
    failures += 0 if ok else 1


def main():
    work = tempfile.mkdtemp(prefix="abundance_gradient.")
    os.chdir(work)
    for d in ("data", "output", "checks"):
        os.makedirs(d, exist_ok=True)
    with open("data/t.dat", "w") as f:
        for e in np.linspace(0.05, 0.25, 21):
            f.write(f"{e:.6f} 0 0.5 0.01\n")
    p = pyazr.Project.new("p.azr", nuclear_part=os.path.join(ROOT, "tests", "natural_neon", "natural_neon.azr"))
    p.add("target", "S", kind="sample", active="20Ne", areal_density="1e4 atoms/b fixed",
          isotope=["20Ne 1e-6 fixed", "22Ne 1e-6 fixed", "21Ne 0 fit"], isotope_sum="none")
    p.add("dataset", "t", reaction="20Ne(n,n)20Ne + 22Ne(n,n)22Ne + 21Ne(n,n)21Ne", quantity="transmission", unit="1",
          file="data/t.dat", columns="E_lab[MeV] _ value error", norm="1 fixed", target="S")
    p.save()
    with pyazr.Session("p.azr") as s:
        f = s.objective()
        x = np.array(f.x0, float)
        i = [k for k, n in enumerate(f.names) if "isotope" in n]
        check(f"one fitted abundance among the {len(x)} free parameters ({[f.names[k] for k in i]})", len(i) == 1)
        i = i[0]
        v, g = f.value_and_grad(x)
        r, J = f.residuals_and_jacobian(x)
        gj = 2.0 * np.asarray(J).T @ np.asarray(r)

        def fd(h):
            xp, xm = x.copy(), x.copy()
            xp[i] += h
            xm[i] -= h
            return (f.value_and_grad(xp)[0] - f.value_and_grad(xm)[0]) / (2.0 * h)

        rel = abs(g[i] / gj[i] - 1.0)
        check(f"gradient {g[i]:.10e} = 2 J^T r {gj[i]:.10e} (rel. {rel:.1e} <= 1e-9)", rel <= 1e-9)
        small, coarse = abs(g[i] / fd(1e-8) - 1.0), abs(g[i] / fd(1e-6) - 1.0)
        check(f"gradient = central difference at step 1e-8 (rel. {small:.1e} <= 1e-5)", small <= 1e-5)
        check(f"the difference at step 1e-6 is not the gradient (rel. {coarse:.1e} > 1e-6): the model is curved enough "
              "to tell them apart", coarse > 1e-6)
    print("PASS" if failures == 0 else f"FAIL ({failures})")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
