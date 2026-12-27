#!/usr/bin/env python3
"""nucleus_mode records (the calculation mode of a compound nucleus: use_rmc, use_shift, use_mlbw, use_slbw; the
other options and what a record does not state are <config>'s) in a session, on the models of tests/nucleus_mode
(59Ni from n + 58Ni and 61Ni from n + 60Ni in one project; make_models.py there):

  (a) a_mixed (Reich-Moore 59Ni, multilevel Breit-Wigner 61Ni), b_mixed (formal R-matrix: 59Ni with the shift
      function, 61Ni with S - B = 0) and c_mixed (Reich-Moore: 59Ni use_shift=1, 61Ni use_shift=0): the elastic,
      capture and total cross section of each nucleus equal those of the one-nucleus project with that mode in
      <config>, and the three sums on the target `natural` equal 0.7 sigma(58Ni) + 0.3 sigma(60Ni) of the two
      one-nucleus projects (1e-12 relative, session values, no file in between);
  (b) with the record removed the same project gives other values for the record's nucleus (> 1e-3) and the same
      for the other one (1e-12): the record acts, and on its nucleus only;
  (c) the session says it: Session.describe()["nucleus_modes"], the pair records' use_rmc, use_shift, use_mlbw,
      use_slbw (the mode of the pair's nucleus), pyazr.describe's lines; Project.add_nucleus_mode writes a record
      the engine reads, and a second one for the same nucleus is refused (E_NUCLEUS_MODE_TWICE);
  (d) derivatives of the objective, the extrapolations turned into data sets and every level parameter freed:
      b_mixed and c_mixed, the residual Jacobian against central differences column by column (1e-5) and the chi2
      gradient against 2 J^T r (1e-9) and central differences of chi2 (1e-4); a_mixed, whose Breit-Wigner nucleus
      makes the whole evaluation differentiate by finite differences: the session has no analytic Jacobian (it says
      so, as for use_mlbw=1 in <config>), and the chi2 gradient equals central differences of chi2 with the engine's
      own step, 1e-6 (|x| + 1) (1e-6: the same differences).  That step is 9 eV on a level energy, coarse for this
      model's narrowest levels (widths from 50 eV): the gradient's energy components are those of the step, in the
      one-nucleus Breit-Wigner project as well, and the difference from a 1e-9 MeV step is printed, not tested.

Exits 77 (skipped) without the compiled engine module.  Run from anywhere:
  python3 tests/pyazr/nucleus_mode_test.py
"""
import os
import shutil
import sys
import tempfile
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
try:
    import numpy as np
    import pyazr
    from pyazr import _azure2 as A  # noqa: F401  (the compiled engine)
except ImportError as e:
    print(f"skip: {e}")
    sys.exit(77)

warnings.simplefilter("ignore")
MODELS = os.path.join(ROOT, "tests", "nucleus_mode", "models")
TMP = tempfile.mkdtemp(prefix="nucleus_mode_")
W = {"1": 0.7, "2": 0.3}          # the abundances of the target `natural` (make_models.py)
TOL = 1e-12
failures = []
measured = {}


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {str(detail)[:700]}"))
    if not ok:
        failures.append(name)


def place(model, tag="", edit=None):
    """A copy of the model in a directory of its own (its text through ``edit``); returns (path, directory)."""
    work = os.path.join(TMP, model + tag)
    for d in ("output", "checks", "data"):
        os.makedirs(os.path.join(work, d))
    path = os.path.join(work, model + ".azr")
    text = open(os.path.join(MODELS, model + ".azr")).read()
    with open(path, "w") as f:
        f.write(edit(text) if edit else text)
    return path, work


def curves(model, tag="", edit=None):
    """{extrapolation name: model values} of the model's extrapolations."""
    path, work = place(model, tag, edit)
    with pyazr.Session(path, extrapolations=True, cwd=work) as s:
        ev = s.evaluate()
        return {d.name: np.asarray(d.model, float) for d in ev.data}


def worst(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b)) and np.all(b != 0.0)):
        return float("inf")
    return float(np.max(np.abs(a / b - 1.0)))


def without_record(text):
    head, rest = text.split("<nucleusModes>\n")
    return head + rest.split("</nucleusModes>\n")[1]


# ------------------------------------------------------------------------- (a), (b) mixed against one by one
SINGLES = {"a": ("a_59Ni", "a_61Ni"), "b": ("b_59Ni", "b_61Ni"), "c": ("a_59Ni", "c_61Ni")}
WHAT = {"a": "use_rmc=1 with use_mlbw=1", "b": "use_shift=1 with use_shift=0 (formal R-matrix)",
        "c": "use_rmc=1: use_shift=1 with use_shift=0"}
RECORD_ON = {"a": "2", "b": "2", "c": "1"}   # the nucleus (1: 59Ni, 2: 61Ni) the model's nucleus_mode record names
for case in "abc":
    print(f"({case}) {WHAT[case]}")
    try:
        mixed = curves(case + "_mixed")
        alone = {str(k): curves(m, "_alone" + case) for k, m in enumerate(SINGLES[case], 1)}
        plain = curves(case + "_mixed", "_norecord", without_record)
    except Exception as e:  # noqa: BLE001
        check(f"({case}) the projects are computed", False, f"{type(e).__name__}: {e}")
        continue
    own = {f"{q}{k}": worst(mixed[f"{q}{k}"], alone[k][q]) for k in "12" for q in ("el", "cap", "tot")}
    sums = {q: worst(mixed["s_" + q], W["1"] * alone["1"][q] + W["2"] * alone["2"][q]) for q in ("el", "cap", "tot")}
    n = len(mixed["el1"])
    measured[case] = max(max(own.values()), max(sums.values()))
    check(f"(a) {case}_mixed: each nucleus's elastic, capture and total at {n} energies = its one-nucleus project, "
          f"max rel. diff {max(own.values()):.1e} (<= {TOL:g})", max(own.values()) <= TOL and n > 40, own)
    check(f"(a) {case}_mixed: the sums on the natural target = 0.7 sigma(58Ni) + 0.3 sigma(60Ni) of the one-nucleus "
          f"projects, elastic {sums['el']:.1e}, capture {sums['cap']:.1e}, total {sums['tot']:.1e} (<= {TOL:g})",
          max(sums.values()) <= TOL, sums)
    k, other = RECORD_ON[case], "2" if RECORD_ON[case] == "1" else "1"
    moved = {q: worst(plain[f"{q}{k}"], mixed[f"{q}{k}"]) for q in ("el", "cap", "tot")}
    kept = {q: worst(plain[f"{q}{other}"], mixed[f"{q}{other}"]) for q in ("el", "cap", "tot")}
    check(f"(b) {case}_mixed without its record: the record's nucleus differs (elastic {moved['el']:.1e}, capture "
          f"{moved['cap']:.1e}, total {moved['tot']:.1e}; the largest > 1e-3), the other nucleus does not "
          f"({max(kept.values()):.1e} <= {TOL:g})", max(moved.values()) > 1e-3 and max(kept.values()) <= TOL,
          (moved, kept))

# ------------------------------------------------------------------------------------- (c) what a session says
print("(c) the modes in a session and in a project")
path, work = place("a_mixed", "_describe")
with pyazr.Session(path, extrapolations=True, cwd=work) as s:
    d = s.describe()
    modes = {(m["Z"], m["A"]): m for m in d.get("nucleus_modes", [])}
    by_pair = {q.key: (q.use_rmc, q.use_shift, q.use_mlbw, q.use_slbw) for q in s.pairs}
check("Session.describe()['nucleus_modes']: 59Ni use_rmc, 61Ni use_mlbw without use_rmc, both use_shift",
      set(modes) == {(28, 59), (28, 61)}
      and [modes[(28, 59)][k] for k in ("use_rmc", "use_shift", "use_mlbw", "use_slbw")] == [True, True, False, False]
      and [modes[(28, 61)][k] for k in ("use_rmc", "use_shift", "use_mlbw", "use_slbw")] == [False, True, True, False],
      d.get("nucleus_modes"))
check("the pair records carry the mode of their nucleus (pairs 1, 2: 59Ni; 3, 4: 61Ni)",
      by_pair == {1: (True, True, False, False), 2: (True, True, False, False),
                  3: (False, True, True, False), 4: (False, True, True, False)}, by_pair)
text = pyazr.describe(path)
text = text if isinstance(text, str) else str(text)
check("pyazr.describe: 'calculation mode of a compound nucleus' with 61Ni (mode_61Ni): use_rmc = 0 ... use_mlbw = 1",
      "calculation mode of a compound nucleus (nucleus_mode record):" in text
      and "61Ni (mode_61Ni): use_rmc = 0, use_shift = 1, use_mlbw = 1, use_slbw = 0" in text, text[-900:])
path, work = place("plain", "_edit")
p = pyazr.Project.open(path)
p.add_nucleus_mode("m61", nucleus="61Ni", use_rmc=0, use_mlbw=1)
p.save()
rec = pyazr.Project.open(path).records()["m61"]
with pyazr.Session(path, extrapolations=True, cwd=work) as s:
    edited = {d.name: np.asarray(d.model, float) for d in s.evaluate().data}
reference = curves("a_mixed", "_ref")
check("Project.add_nucleus_mode on plain.azr (61Ni: use_rmc 0, use_mlbw 1): read back, and the session's values are "
      "a_mixed's", rec.record_kind == "nucleus_mode" and rec.get("nucleus") == "61Ni"
      and str(rec.get("use_mlbw")) == "1" and all(worst(edited[k], reference[k]) == 0.0 for k in reference),
      (rec, edited.keys()))
try:
    p.add_nucleus_mode("m61b", nucleus="61Ni", use_shift=0)
    check("a second record for 61Ni is refused", False, "nothing raised")
except ValueError as e:
    check("a second record for 61Ni is refused: E_NUCLEUS_MODE_TWICE", "E_NUCLEUS_MODE_TWICE" in str(e), e)


# ------------------------------------------------------------------------------------------- (d) derivatives
def with_data(model):
    """The model with its extrapolations as data sets (the model's own values scaled by 1 + 0.05 cos(1.7 i), 2 %
    errors) and every level parameter free; returns (path, directory)."""
    path, work = place(model, "_data")
    with pyazr.Session(path, extrapolations=True, cwd=work) as s:
        values = {d.name: np.asarray(d.model, float) for d in s.evaluate().data}
    p = pyazr.Project.open(path)
    names = [n for n, r in p.records().items() if r.record_kind == "extrapolation"]
    for name in names:
        rec = p.records()[name]
        lab = [float(x) for x in rec.get("energies").split()[1:-2]]
        y = values[name]
        scale = 1.0 + 0.05 * np.cos(1.7 * np.arange(len(y)))
        with open(os.path.join(work, "data", name + ".dat"), "w") as f:
            for e, v, k in zip(lab, y, scale):
                f.write(f"{e:.9e} 0 {v * k:.9e} {0.02 * v:.9e}\n")
        more = {"target": rec.get("target")} if rec.get("target") else {}
        p.add("dataset", "d_" + name, reaction=rec.get("reaction"), quantity=rec.get("quantity"), unit="b",
              file=f"data/{name}.dat", columns="E_lab[MeV] _ value error", norm="1 fixed", **more)
        p.remove(name)
    for lv in p.levels():
        p.set_level(lv, fixed=False)
        for c in lv.channels:
            p.set_channel(lv.label, c.pair, c.l, c.s, fixed=False)
    p.save()
    return path, work


def step(kind, value):
    # level energies ~9 MeV with widths of 0.05 to 5 keV: a step of 1e-9 MeV; amplitudes: 1e-5 relative
    return 1e-9 if kind == "energy" else 1e-5 * abs(value)


def gradient_only(model):
    """(free parameters, the refusal of the analytic Jacobian, worst chi2-gradient component against central
    differences with the engine's step, the largest component, the same against the small steps of `step`) of a
    model with a Breit-Wigner nucleus."""
    path, work = with_data(model)
    with pyazr.Session(path, cwd=work) as s:
        f = s.objective()
        x = np.array(f.x0, float)
        kinds = [p.kind for p in s.parameters if not p.fixed]
        try:
            f.residuals_and_jacobian(x)
            refusal = ""
        except Exception as e:  # noqa: BLE001
            refusal = str(e)
        _, grad = f.value_and_grad(x)
        grad = np.asarray(grad, float)
        gfd, fine = np.zeros_like(grad), np.zeros_like(grad)
        for i in range(len(x)):
            for out, h in ((gfd, 1e-6 * (abs(x[i]) + 1.0)), (fine, step(kinds[i], x[i]))):
                xp, xm = x.copy(), x.copy()
                xp[i] += h
                xm[i] -= h
                out[i] = (f(xp) - f(xm)) / (2 * h)
    scale = np.maximum(np.abs(gfd), 1e-3 * np.max(np.abs(gfd)))
    return (len(x), refusal, float(np.max(np.abs(grad - gfd) / scale)), float(np.max(np.abs(gfd))),
            float(np.max(np.abs(grad - fine) / scale)))


def derivatives(model):
    path, work = with_data(model)
    with pyazr.Session(path, cwd=work) as s:
        f = s.objective()
        x = np.array(f.x0, float)
        kinds = [p.kind for p in s.parameters if not p.fixed]
        r0, jac = f.residuals_and_jacobian(x)
        _, grad = f.value_and_grad(x)
        grad = np.asarray(grad, float)
        from_rows = 2.0 * jac.T @ r0
        rows_worst = float(np.max(np.abs(grad - from_rows) /
                                  np.maximum(np.abs(from_rows), 1e-3 * np.max(np.abs(from_rows)))))
        fd = np.zeros_like(jac)
        gfd = np.zeros_like(grad)
        for i in range(len(x)):
            h = step(kinds[i], x[i])
            xp, xm = x.copy(), x.copy()
            xp[i] += h
            xm[i] -= h
            fd[:, i] = (f.residuals(xp) - f.residuals(xm)) / (2 * h)
            gfd[i] = (f(xp) - f(xm)) / (2 * h)
    col = np.max(np.abs(fd), axis=0)
    jac_worst = float(np.max(np.max(np.abs(jac - fd), axis=0) / col))
    scale = np.maximum(np.abs(gfd), 1e-3 * np.max(np.abs(gfd)))
    return len(x), len(r0), float(np.min(col)), jac_worst, float(np.max(np.abs(grad - gfd) / scale)), rows_worst


print("(d) derivatives of the objective")
for model, jtol, rtol, gtol in (("b_mixed", 1e-5, 1e-9, 1e-4), ("c_mixed", 1e-5, 1e-9, 1e-4)):
    try:
        n, rows, smallest, jw, gw, rw = derivatives(model)
    except Exception as e:  # noqa: BLE001
        check(f"(d) {model}: derivatives computed", False, f"{type(e).__name__}: {e}")
        continue
    measured["grad_" + model] = (jw, rw, gw)
    check(f"(d) {model}: Jacobian ({rows} rows x {n} free parameters, every column nonzero: smallest largest element "
          f"{smallest:.1e}) = central differences, worst column {jw:.1e} (<= {jtol:g})",
          jw <= jtol and smallest > 0.0, (jw, smallest))
    check(f"(d) {model}: chi2 gradient = 2 J^T r, worst component {rw:.1e} (<= {rtol:g}); = central differences of "
          f"chi2, {gw:.1e} (<= {gtol:g})", rw <= rtol and gw <= gtol, (rw, gw))

try:
    n, refusal, gw, size, small = gradient_only("a_mixed")
    measured["grad_a_mixed"] = gw
    check("(d) a_mixed (one Breit-Wigner nucleus): no analytic Jacobian, said so", "no analytic Jacobian" in refusal,
          refusal)
    check(f"(d) a_mixed: chi2 gradient ({n} free parameters, largest component {size:.1e}) = central differences of "
          f"chi2 with the engine's step 1e-6 (|x| + 1), {gw:.1e} (<= 1e-6)", gw <= 1e-6 and size > 0.0, (gw, size))
    print(f"  info  (d) a_mixed: against a 1e-9 MeV step the worst component differs by {small:.1e} (the engine's "
          "step on narrow levels; not a check)")
except Exception as e:  # noqa: BLE001
    check("(d) a_mixed: gradient computed", False, f"{type(e).__name__}: {e}")

shutil.rmtree(TMP, ignore_errors=True)
print("PASS" if not failures else f"FAIL: {len(failures)} check(s): {failures}")
sys.exit(1 if failures else 0)
