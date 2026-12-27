#!/usr/bin/env python3
"""The quantity gamma_profile: Doppler-broadened gamma-ray profiles as data of a fit.

Models written here: 12C(alpha, alpha')12C(4.44, 2+) with two interfering levels (3- and 1-) and 15N(p, alpha1)12C(4.44)
with two entrance channel spins.

  (a) the engine's value at each gamma-ray energy against pyazr.doppler_profile (an independent quadrature over the
      primary's directions), detectors at 0, 45, 90 and 135 deg;
  (b) the same value from two detectors that share the engine's amplitudes, and from each detector alone;
  (c) the analytic Jacobian and gradient against central differences of the rows, with and without a target;
  (d) a thin target: the folded profile against the average of the unfolded ones over the beam's energy loss;
  (e) a joint fit of a profile and an angle-integrated cross section, started off, recovers the widths of the model that
      made the data, with the profile's normalization free;
  (f) the projects the reader refuses.

Run from anywhere:  python3 tests/pyazr/gamma_profile_data_test.py
"""
import os
import shutil
import sys
import tempfile
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


try:
    import pyazr  # noqa: E402
    from pyazr import doppler_profile as dp  # noqa: E402
except ImportError as exc:
    print(f"SKIP: pyazr not importable ({exc})")
    sys.exit(77)

EG, FWHM = 4.43982, 0.006
HEAD = """<config>
true #Perform A-Matrix Calculation
output/ #Full Path to Output Directory
checks/ #Full Path to Checks Directory
none #Compond Nucleus Check
none #Boundary Condition Check
none #Data Check
none #Lo-Matrix and Penetrability Check
none #Legendre Polynomial Check
none #Coulomb Amplitudes Check
none #Reaction Pathway Check
none #Angular Distributions Check
format=3
</config>
<levels>
"""
LINE = "L 2 Ic 0 energy 4.43982 MeV detector {det} deg resolution 6 keV"
PROFILE = """dataset {name}
    reaction       {reaction}
    quantity       gamma_profile
    unit           {unit}
    gamma_line     {line}
    file           data/{name}.dat
    columns        E_lab[MeV] E_gamma[keV] value error
    energy_window  0.1 20 MeV
    norm           {norm}
{extra}"""
SIGMA = """dataset sig
    reaction       {reaction}
    quantity       sigma
    unit           b
    file           data/sig.dat
    columns        E_lab[MeV] _ value error
    energy_window  0.1 20 MeV
    norm           1 fixed
"""
TARGET = """target foil
    kind            layer
    active          12C
    areal_density   3e18 atoms/cm2 fixed
    stopping        formula "a0+0*x" a0=2e-20 MeV*cm2/atom
    straggling      none
"""


def c12_level(J, pi, ex, l, lp, g_in, g_out, free=True):
    """A level of 16O with alpha + 12C(g.s.) in l and alpha + 12C(4.44, 2+) in l', channel spin 2."""
    tail = "2  6  7.16192  7.16192  0  0  0.0  0  5.4  0  0  0"
    f = 0 if free else 1
    return (f"{J}  {pi}  {ex}  {f}  1  1  0  {2 * l}  1  1  {f}  {g_in}  0  1  0  1  0  4.0026  12.0  {tail}\n"
            f"{J}  {pi}  {ex}  {f}  1  2  4  {2 * lp}  1  1  {f}  {g_out}  0  1  2  1  {EG}  4.0026  12.0  {tail}\n")


def n15_level():
    p = "0.5  1  0.5  -1  0  1.00783  15.0001  1  7  7.16192  12.1276  0  0  0.0  0  5.0  0  0  0"
    a = f"0  1  2  1  {EG}  4.0026  12.0  2  6  7.16192  7.16192  0  0  0.0  0  5.4  0  0  0"
    return (f"2  -1  12.97  0  1  1  2  4  1  1  0  2000.0  {p}\n2  -1  12.97  0  1  1  0  4  1  1  0  -900.0  {p}\n"
            f"2  -1  12.97  0  1  2  4  2  1  1  0  3000.0  {a}\n2  -1  12.97  0  1  2  4  6  1  1  0  100.0  {a}\n")


def carbon(g=(50000.0, 50000.0, 90000.0, 2000.0), energies=(14.0, 14.3)):
    return c12_level(3, -1, energies[0], 3, 1, g[0], g[1]) + "\n" + c12_level(1, -1, energies[1], 1, 3, g[2], g[3])


AA = "12C(a,a)12C[4.43982]"


def write(tmp, name, levels, data, targets=""):
    path = os.path.join(tmp, name + ".azr")
    with open(path, "w") as f:
        f.write(HEAD + levels + "\n</levels>\n<data>\n" + data + "</data>\n<extrapolations>\n</extrapolations>\n<targets>\n"
                + targets + "</targets>\n")
    return path


def rows(tmp, name, e_lab, x, value=None, error=None):
    value = np.ones(len(x)) if value is None else value
    error = np.full(len(x), 0.1) if error is None else error
    with open(os.path.join(tmp, "data", name + ".dat"), "w") as f:
        for v in zip(np.broadcast_to(e_lab, len(x)), x, value, error):
            f.write("%.10g %.10g %.10g %.10g\n" % v)


def profile(name, det=0, reaction=AA, unit="b/sr/MeV", norm="1 fixed", extra="", line=None):
    return PROFILE.format(name=name, reaction=reaction, unit=unit, norm=norm, extra=extra, line=line or LINE.format(det=det))


def jacobian_error(session):
    """The largest deviation of the analytic Jacobian from central differences, per column's largest entry; and the
    gradient's from 2 J^T r."""
    f = session.objective()
    x = f.x0
    r, J = f.residuals_and_jacobian(x)
    worst = 0.0
    for i in range(len(x)):
        best = np.inf
        for scale in (1e-5, 1e-7):  # a width's round-off and the truncation at a 5 keV level's energy want different steps
            h = scale * max(abs(x[i]), 0.1)
            up, dn = x.copy(), x.copy()
            up[i] += h
            dn[i] -= h
            num = (f.residuals(up) - f.residuals(dn)) / (2 * h)
            best = min(best, np.max(np.abs(num - J[:, i])) / max(np.max(np.abs(J[:, i])), 1e-30))
        worst = max(worst, best)
    g = f.grad(x)
    return worst, np.max(np.abs(g - 2 * J.T @ r)) / np.max(np.abs(g))


tmp = tempfile.mkdtemp(prefix="gamma_profile_data_")
try:
    for sub_dir in ("output", "checks", "data"):
        os.makedirs(os.path.join(tmp, sub_dir))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        eg = np.linspace(4370.0, 4530.0, 41)
        dets = (0, 45, 90, 135)
        # ---- (a), (b), (c)
        for label, levels, reaction, e_lab, to_ex in (
                ("12C(a,a')", carbon(), AA, 9.25, lambda e: 7.16192 + e * 12.0 / 16.0026),
                ("15N(p,a1)", n15_level(), "15N(p,a)12C[4.43982]", 0.90, lambda e: 12.1276 + e * 15.0001 / 16.00793)):
            names = [f"d{d}" for d in dets]
            for n in names:
                rows(tmp, n, e_lab, eg)
            with pyazr.Session(write(tmp, "all", levels, "".join(profile(n, d, reaction) for n, d in zip(names, dets)))) as s:
                together = [np.asarray(d.model, float) for d in s.evaluate().data]
                for d, m in zip(dets, together):
                    ref = dp.doppler_profile(s, 1, 2, to_ex(e_lab), EG, 2, 0.0, detector_angle=d, resolution=FWHM,
                                             energies=eg / 1000.0, n_theta=128)["profile"]
                    dev = np.max(np.abs(m - ref)) / np.max(ref)
                    check(f"(a) {label}, detector at {d} deg: the data set's model = doppler_profile (max {dev:.1e} of the "
                          "peak)", dev < 2e-5 and np.max(ref) > 0, str(dev))
                worst, grad = jacobian_error(s)
                check(f"(c) {label}: the analytic Jacobian = central differences (worst column {worst:.1e}), the gradient = "
                      f"2 J^T r ({grad:.1e})", worst < 1e-5 and grad < 1e-8)
            for n, d, m in zip(names, dets, together):
                with pyazr.Session(write(tmp, "one", levels, profile(n, d, reaction))) as s:
                    alone = np.asarray(s.evaluate().data[0].model, float)
                dev = np.max(np.abs(alone - m)) / np.max(m)
                check(f"(b) {label}: the detector at {d} deg alone = with the others ({dev:.1e})", dev < 1e-13)
        # ---- (d) the target: linear stopping loss of 60 keV in the layer
        rows(tmp, "thin", 9.25, eg)
        with pyazr.Session(write(tmp, "target", carbon(), profile("thin", 45, extra="    target         foil\n    quadrature     points 60\n"), TARGET)) as s:
            folded = np.asarray(s.evaluate().data[0].model, float)
            worst, grad = jacobian_error(s)
            check(f"(c) with a target: the analytic Jacobian = central differences ({worst:.1e}), the gradient = 2 J^T r "
                  f"({grad:.1e})", worst < 1e-5 and grad < 1e-8)
        nodes, weights = np.polynomial.legendre.leggauss(8)
        e_lab = 9.25 - 0.5 * (nodes + 1.0) * 3e18 * 2e-20
        for k, e in enumerate(e_lab):
            rows(tmp, f"n{k}", e, eg)
        with pyazr.Session(write(tmp, "nodes", carbon(), "".join(profile(f"n{k}", 45) for k in range(8)))) as s:
            mean = sum(0.5 * w * np.asarray(d.model, float) for w, d in zip(weights, s.evaluate().data))
        dev = np.max(np.abs(folded - mean)) / np.max(mean)
        check(f"(d) a 60 keV layer: the folded profile = the mean over the energy loss (max {dev:.1e} of the peak)", dev < 1e-3,
              str(dev))
        # ---- (e) recovery
        truth, scale = carbon(), 0.8
        es = np.linspace(8.6, 10.2, 33)
        zero = np.zeros(len(es))
        rows(tmp, "sig", es, zero)
        fits = profile("p0", 0) + profile("p90", 90) + SIGMA.format(reaction=AA)
        for n in ("p0", "p90"):
            rows(tmp, n, 9.25, eg)
        with pyazr.Session(write(tmp, "truth", truth, fits)) as s:
            made = [np.asarray(d.model, float) for d in s.evaluate().data]
            x_true, names = s.parameters.x0, list(s.parameters.free.names)
        for n, m in zip(("p0", "p90"), made):
            # a data set's norm multiplies its data
            rows(tmp, n, 9.25, eg, m / scale, np.full(len(eg), 0.02 * m.max() / scale))
        rows(tmp, "sig", es, zero, made[2], 0.03 * made[2])
        fits = (profile("p0", 0, unit="arbitrary", norm="1 fit") + profile("p90", 90, norm="1 fit") + SIGMA.format(reaction=AA))
        off = carbon((40000.0, 65000.0, 70000.0, 3000.0), (14.02, 14.27))
        with pyazr.Session(write(tmp, "fit", off, fits)) as s:
            from scipy.optimize import least_squares
            f = s.objective()
            start = f(f.x0)
            sol = least_squares(f.residuals, f.x0, jac=f.jacobian, x_scale="jac", xtol=1e-14, ftol=1e-14, gtol=1e-14)
            got = dict(zip(f.names, sol.x))
        norms = [v for k, v in got.items() if k.endswith(".norm")]
        dev = max(abs(abs(got[k]) / abs(v) - 1.0) for k, v in zip(names, x_true))
        check(f"(e) profiles at 0 and 90 deg with a cross section: chi2 {start:.0f} -> {2 * sol.cost:.1e}, the {len(names)} level "
              f"parameters recovered ({dev:.1e}), the profiles' norms {np.round(norms, 6)}",
              start > 100 and 2 * sol.cost < 1e-6 and dev < 1e-4 and len(norms) == 2
              and max(abs(n - scale) for n in norms) < 1e-4, f"{got}")
        # ---- (f) refusals
        rows(tmp, "bad", 9.25, eg)
        good = LINE.format(det=0)
        for what, data, word in (
                ("elastic scattering", profile("bad", reaction="12C(a,a)12C"), "excited residual nucleus"),
                ("a multipolarity that does not couple 2+ to 0+", profile("bad", line=good.replace("L 2", "L 1")), "does not lead"),
                ("a mixture whose L + 1 does not couple", profile("bad", line=good + " delta 0.1"), "does not lead"),
                ("an energy above the excitation", profile("bad", line=good.replace("4.43982", "6.1")), "is not that of a decay"),
                ("no gamma_line", profile("bad").replace("    gamma_line     " + good + "\n", ""), "gamma_line"),
                ("an angle column", profile("bad").replace("E_gamma[keV]", "theta_lab[deg]"), "E_gamma"),
                ("the unit b/sr", profile("bad", unit="b/sr"), "unit")):
            try:
                with pyazr.Session(write(tmp, "bad", carbon(), data)) as s:
                    said = "accepted"
            except Exception as exc:  # noqa: BLE001 -- the text is what is checked
                said = str(exc)
            check(f"(f) refused: {what}", said != "accepted" and word in said, said[:400])
finally:
    if os.environ.get("KEEP_WORK"):
        print("kept", tmp)
    else:
        shutil.rmtree(tmp, ignore_errors=True)

if failures:
    print(f"FAIL: {len(failures)} check(s)")
    sys.exit(1)
print("PASS")
