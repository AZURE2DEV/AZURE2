#!/usr/bin/env python3
"""x errors (a data set's ``energy_error``) as pyazr sees them.

Model: tests/upgrade/T1, the capture data set cap_g0 given ``energy_error constant 3 keV`` (user guide x_errors.rst,
src/EffectiveVariance.cpp).
  1. the record: Project.set adds the field with the engine's grammar, None removes it and the file is byte for byte
     the original (round trip); a wrong value (a negative or unitless sigma) is refused and leaves the project as it was;
  2. the session: evaluate(x).data[cap_g0].extra holds energy_error (c.m. MeV, sigma_lab x m2/(m1+m2)), x_error and
     effective_error with effective_error^2 = errors^2 + x_error^2; the other data sets carry none of them; the
     residuals are (model - n y)/(n effective_error);
  3. CLI and pyazr agree with the option on: the program's chiSquared.out and AZUREOut columns (sigma_E, sqrt(V_x),
     the effective error) against the session's evaluation at the project's values;
  4. refresh_x_errors: the variances are frozen -- evaluate(x) at another x keeps them; refresh_x_errors(x) moves them
     and the chi^2 with them;
  5. fit_with_engine reports its passes (x_error_passes >= 1, x_error_last_change finite) and the same objective as
     the program's fit with --use-gradient.
Shown to fail: with the x_error row of PointOutputs reading W without its square root, case 2 fails.

Run from anywhere:  python3 tests/pyazr/x_errors_test.py
"""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


try:
    import numpy as np
    from pyazr import Project, Session, FormatError
except Exception as err:
    print(f"skip: pyazr not importable ({type(err).__name__}: {err})")
    sys.exit(77)

T1 = os.path.join(ROOT, "tests", "upgrade", "T1")
work = tempfile.mkdtemp(prefix="x_errors_py_")
try:
    shutil.copytree(os.path.join(T1, "data"), os.path.join(work, "data"))
    for d in ("output", "checks"):
        os.makedirs(os.path.join(work, d))
    base = os.path.join(work, "t.azr")
    shutil.copy(os.path.join(T1, "T1.azr"), base)
    original = open(base, "rb").read()

    print("1. the record")
    p = Project.open(base)
    p.set("cap_g0", energy_error="constant 3 keV")
    check("energy_error added", p["cap_g0"]["energy_error"] == "constant 3 keV", p["cap_g0"].fields)
    p.set("cap_g0", energy_error=None)
    check("removed again: the text byte for byte the original", p.to_bytes() == original)
    for bad in ("constant -3 keV", "constant 3", "percent -1"):
        try:
            p.set("cap_g0", energy_error=bad)
            check(f"'{bad}' refused", False, "accepted")
        except (FormatError, ValueError):
            check(f"'{bad}' refused, the project unchanged", p.to_bytes() == original)
    p.set("cap_g0", energy_error="constant 3 keV")
    p.save()

    print("\n2. the session's per-point values")
    s = Session(base)
    ev = s.evaluate()
    cap = [d for d in ev.data if d.name == "cap_g0"][0]
    others = [d for d in ev.data if d.name != "cap_g0"]
    m1, m2 = 1.00782503223, 12.0
    check("energy_error = 3 keV x m2/(m1 + m2), c.m.",
          np.allclose(cap.extra.get("energy_error", np.zeros(1)), 0.003 * m2 / (m1 + m2), rtol=1e-12, atol=0),
          cap.extra.get("energy_error"))
    eff, xe = cap.extra["effective_error"], cap.extra["x_error"]
    check("effective_error^2 = errors^2 + x_error^2", np.allclose(eff ** 2, cap.errors ** 2 + xe ** 2, rtol=1e-12, atol=0))
    check("the x contribution is not zero", np.all(xe > 0), xe[:3])
    check("no other data set carries them", all("x_error" not in d.extra for d in others))
    check("residuals = (model - n y)/(n effective_error)",
          np.allclose(cap.residuals, (cap.model - cap.norm * cap.values) / (cap.norm * eff), rtol=1e-9, atol=1e-12))

    print("\n3. CLI and pyazr agree")
    binary = os.environ.get("AZURE2_BIN")
    if binary:
        r = subprocess.run([binary, "calculate", "--no-gui", "t.azr"], cwd=work, capture_output=True, text=True,
                           stdin=subprocess.DEVNULL)
        chi = {}
        for line in open(os.path.join(work, "output", "chiSquared.out")):
            f = line.split(",")
            if f[0].strip().isdigit():
                chi[int(f[0])] = float(f[1])
        check("cap_g0's chi^2: chiSquared.out = Evaluation (6 digits)",
              abs(chi.get(7, -1) - cap.chi2) <= 1e-5 * cap.chi2, (chi.get(7), cap.chi2))
        rows = []
        for line in open(os.path.join(work, "output", "AZUREOut_aa=1_R=2.out")):
            if not line.strip():
                if rows:
                    break
                continue
            rows.append([float(v) for v in line.split()])
        a = np.array(rows)
        check("AZUREOut: 12 columns, sigma_E, sqrt(V_x), effective error = the session's (10 digits)",
              a.shape == (cap.n, 12) and np.allclose(a[:, 9], cap.extra["energy_error"], rtol=1e-9) and
              np.allclose(a[:, 10], xe, rtol=1e-9) and np.allclose(a[:, 11], eff, rtol=1e-9), a.shape)
    else:
        print("  skip  AZURE2_BIN not set")

    print("\n4. frozen until refreshed")
    x0 = s.parameters.x0
    x1 = np.array(x0, float)
    x1[0] *= 1.02
    before = s.evaluate(x1)
    xb = [d for d in before.data if d.name == "cap_g0"][0].extra["x_error"]
    check("evaluate at another x keeps the frozen variances", np.array_equal(xb, xe))
    info = s.refresh_x_errors(x1)
    after = s.evaluate(x1)
    xa = [d for d in after.data if d.name == "cap_g0"][0].extra["x_error"]
    check("refresh_x_errors(x) reports the data set and its points", info["data_sets"] == 1 and info["points"] == cap.n, info)
    check("refresh_x_errors(x) moves them and the chi^2", not np.array_equal(xa, xe) and after.chi2 != before.chi2)
    s.refresh_x_errors(x0)
    back = [d for d in s.evaluate().data if d.name == "cap_g0"][0].extra["x_error"]
    check("refresh at x0 gives the first values back", np.allclose(back, xe, rtol=1e-12, atol=0))

    print("\n5. fit passes")
    fit = s.fit_with_engine("migrad-gradient")
    check("fit_with_engine: passes and the last change", fit.x_error_passes >= 1 and np.isfinite(fit.x_error_last_change),
          (fit.x_error_passes, fit.x_error_last_change))
    check("a notice says how many passes ran", any("fit pass(es)" in n for n in fit.notices), fit.notices)
    if binary:
        r = subprocess.run([binary, "fit", "--use-gradient", "--no-gui", "t.azr"], cwd=work, capture_output=True,
                           text=True, stdin=subprocess.DEVNULL)
        total = [l for l in r.stdout.splitlines() if l.startswith("Total Chi-Squared:")]
        cli = float(total[-1].split(":")[1]) if total else float("nan")
        check("the program's fit ends at the session's objective (1e-6)", abs(cli - fit.objective) <= 1e-6 * cli,
              (cli, fit.objective))
finally:
    shutil.rmtree(work, ignore_errors=True)

print("\nx_errors_test:", "FAILED" if failures else "passed")
sys.exit(1 if failures else 0)
