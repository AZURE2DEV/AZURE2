#!/usr/bin/env python3
"""pyazr.surrogate on tests/13N (14 free parameters, external capture, 593 objective rows).

(a) The coordinate maps (no engine): u(x) and x(u) are inverse and du/dx is their derivative, for no, two, a lower
    and an upper bound; Design.inside is false on and beyond a bound.
(b) A surrogate fitted with every principal component reproduces the engine's rows at its training points (1e-8 of the
    rows' scale), and stays close at held-out points (validate: largest row error <= 0.3 sigma, gates pass).
(c) SurrogateObjective has the calls of pyazr.Objective: f(x) = sum(residuals(x)**2); value_and_grad and jacobian
    against central differences; log_prob = -0.5 f; values / log_prob_batch agree with the single-point calls.
(d) save and load give the same rows and keep the design's coordinates; load refuses a session of a changed project file (SurrogateMismatch).
(e) reweight on a stand-in whose objective is the surrogate's plus 2 t.(x - c): the weighted mean of Gaussian draws
    moves by Sigma t, as it must (exp(t.(x - c)) times N(c, Sigma) is N(c + Sigma t, Sigma)); with t = 0 every weight
    is equal; refine_points returns the draws with the largest objective differences, with their engine rows; the
    driver hooks (inputs=, objective=) with the default's objective reproduce the default's weights and statistics.
(f) The same seed gives the same design points; one worker and two give the same rows; two shards joined by
    TrainingSet.load equal one generate call, and a shard already written is reused.

Run: python3 tests/pyazr/surrogate_test.py
"""
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
TESTS = os.path.join(ROOT, "tests")

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


try:
    sys.path.insert(0, ROOT)
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    import numpy as np
    import pyazr
    import pyazr.surrogate as ps
    from pyazr.surrogate import design as dmod
    pyazr.kinds()
except Exception as err:  # engine not built
    print(f"skip: engine not available ({type(err).__name__}: {err})")
    sys.exit(77)

# (a) maps, no engine
lo = np.array([-np.inf, -1.0, 0.5, -np.inf])
hi = np.array([np.inf, 2.0, np.inf, 3.0])
kind = dmod._kinds(list(zip(lo, hi)))[2]
x = np.array([[0.3, 1.7, 0.6, 2.9], [-5.0, -0.99, 40.0, -7.0]])
u = dmod.to_unbounded(x, lo, hi, kind)
check("(a) x(u(x)) = x for the four map kinds", np.allclose(dmod.from_unbounded(u, lo, hi, kind), x, rtol=1e-12, atol=1e-12),
      dmod.from_unbounded(u, lo, hi, kind) - x)
h = 1e-6
fd = (dmod.to_unbounded(x + h, lo, hi, kind) - dmod.to_unbounded(x - h, lo, hi, kind)) / (2 * h)
check("(a) du/dx against a central difference", np.allclose(dmod.dudx(x, lo, hi, kind), fd, rtol=1e-6),
      dmod.dudx(x, lo, hi, kind) / fd - 1)

work = tempfile.mkdtemp(prefix="surrogate_test_")
try:
    src = os.path.join(TESTS, "13N")
    proj = os.path.join(work, "13N")
    shutil.copytree(src, proj, ignore=shutil.ignore_patterns("output", "checks"))
    for d in ("output", "checks"):
        os.makedirs(os.path.join(proj, d))
    s = pyazr.Session(os.path.join(proj, "13N.azr"))
    f = s.objective()
    x0 = f.x0
    ref = ps.Reference.from_laplace(f, x0)
    design = ps.Design(f, ref, scale=1.0, seed=11)
    fake = ps.Design.__new__(ps.Design)
    fake.lo, fake.hi = lo, hi
    check("(a) inside is false on and beyond a bound",
          list(ps.Design.inside(fake, np.array([[0, 0, 1, 0], [0, 2.0, 1, 0], [0, 0, 0.4, 0], [0, 0, 1, 3.5]]))) ==
          [True, False, False, False])

    # (a) coordinates: the parameters by default (draws outside the bounds redrawn), maps on request
    class Box:
        names = ["p0", "p1", "p2", "p3"]
        bounds = [(-np.inf, np.inf), (-1.0, 1.0), (0.5, np.inf), (-np.inf, 3.0)]
    bref = ps.Reference(Box.names, np.array([0.0, 0.8, 1.0, 0.0]), cov=np.diag([1.0, 0.04, 0.09, 1.0]))
    dp = ps.Design(Box, bref, scale=2.5, seed=3)
    pp = dp.points(500)
    check("(a) default coordinates: the parameters, no maps", dp.coordinates == "parameters" and
          dp.describe()["maps"] == ["identity"] * 4, dp.describe()["maps"])
    check("(a) default coordinates: every point inside the bounds, reproducible",
          bool(np.all(dp.inside(pp))) and len(pp) == 500 and np.array_equal(pp, dp.points(500)))
    check("(a) default coordinates: z is linear in x", np.allclose(dp.z_of(pp[:5]), (pp[:5] - dp.mu) @ dp.Li.T))
    du = ps.Design(Box, bref, scale=2.5, seed=3, coordinates="unbounded")
    check("(a) coordinates='unbounded': atanh and log maps", du.describe()["maps"] ==
          ["identity", "atanh", "log (lower bound)", "log (upper bound)"], du.describe()["maps"])
    far = ps.Design(Box, ps.Reference(Box.names, np.array([0.0, 0.0, 1.0, 0.0]), cov=np.diag([1.0, 4.0e6, 0.09, 1.0])),
                    scale=2.5, seed=3)
    try:
        far.points(1000)
        refused = False
    except pyazr.ParameterError as e:
        refused = "coordinates='unbounded'" in str(e)
    check("(a) default coordinates: a design mostly outside the bounds is refused, naming the way out", refused)

    # (b) training points and held-out points
    train = ps.generate(s, design.points(200))
    sur = ps.fit(design, train, variance_tol=0.0, max_components=1000)
    rs = sur.rows(design.inputs_of(train.x))
    scale = np.max(np.abs(train.rows))
    err = np.max(np.abs(rs - train.rows)) / scale
    check("(b) every training point reproduced (all components)", err < 1e-8, f"max error / scale {err:.3g}")
    test = design.points(40, scale=0.5, seed=12)
    rep = ps.validate(sur, s, test)
    check("(b) held-out points: gates pass", rep.passed, rep.describe())
    check("(b) the report is kept on the surrogate", sur.validation == rep.describe())

    # (c) the objective's calls
    g = sur.objective()
    xt = design.inputs_of(test[3])
    r = g.residuals(xt)
    check("(c) f(x) = sum(residuals(x)**2)", abs(g(xt) - float(r @ r)) <= 1e-10 * max(1.0, g(xt)))
    v, grad = g.value_and_grad(xt)
    step = 1e-4 * np.sqrt(np.diag(ref.cov))
    fdg = np.array([(g(xt + e) - g(xt - e)) / (2 * e[k]) for k, e in enumerate(np.diag(step))])
    check("(c) gradient against central differences", np.allclose(grad, fdg, rtol=1e-5, atol=1e-6 * np.abs(fdg).max()),
          np.max(np.abs(grad - fdg) / np.abs(fdg).max()))
    jac = g.jacobian(xt)
    fdj = np.column_stack([(g.residuals(xt + e) - g.residuals(xt - e)) / (2 * e[k]) for k, e in enumerate(np.diag(step))])
    check("(c) Jacobian against central differences", np.allclose(jac, fdj, rtol=1e-5, atol=1e-6 * np.abs(fdj).max()),
          np.max(np.abs(jac - fdj)) / np.abs(fdj).max())
    check("(c) log_prob = -0.5 f", g.log_prob(xt) == -0.5 * g(xt))
    X = design.inputs_of(test[:5])
    check("(c) values and log_prob_batch agree with the single-point calls",
          np.allclose(g.values(X), [g(xx) for xx in X], rtol=1e-14) and
          np.allclose(g.log_prob_batch(X), [g.log_prob(xx) for xx in X], rtol=1e-14))
    check("(c) names, bounds, x0, errordef", g.names == f.names and len(g.bounds) == 14 and np.array_equal(g.x0, x0)
          and g.errordef == 1.0)

    # (d) save, load, refusal
    path = os.path.join(work, "sur.npz")
    sur.save(path)
    back = ps.load(path, s)
    check("(d) load gives the same rows", np.array_equal(back.rows(X), sur.rows(X)))
    check("(d) describe is plain data", isinstance(__import__("json").dumps(back.describe()), str))
    check("(d) the design's coordinates survive save and load", back.design.coordinates == sur.design.coordinates ==
          "parameters" and back.describe()["design"]["coordinates"] == "parameters")
    proj2 = os.path.join(work, "13N_changed")
    shutil.copytree(proj, proj2, ignore=shutil.ignore_patterns("output", "checks"))
    for d in ("output", "checks"):
        os.makedirs(os.path.join(proj2, d))
    with open(os.path.join(proj2, "13N.azr"), "a") as fh:
        fh.write("\n")
    s2 = pyazr.Session(os.path.join(proj2, "13N.azr"))
    try:
        ps.load(path, s2)
        check("(d) a changed project is refused", False, "no error")
    except ps.SurrogateMismatch as err:
        check("(d) a changed project is refused", "project_sha256" in str(err), str(err))
    s2.close()

    # (e) reweighting with a known answer
    class StandIn:
        def __init__(self, base, t, c):
            self.design, self.provenance, self._b, self._t, self._c = base.design, base.provenance, base, t, c

        def values(self, xin):
            return self._b.values(xin) + 2.0 * (np.asarray(xin) - self._c) @ self._t

    c = design.center[design.index]
    rng = np.random.default_rng(5)
    zd = rng.standard_normal((400, 14)) * 0.3
    draws = c + zd @ design.L.T
    rw0 = ps.reweight(StandIn(sur, np.zeros(14), c), s, draws, m=400)
    check("(e) t = 0: ESS = M (the surrogate matches the engine there)", rw0.ess_fraction > 0.99, rw0.describe()["ess"])
    a = np.full(14, 0.05) / 0.3 ** 2                         # mean shift 0.05 per whitened axis for draws of sd 0.3
    t = design.Li.T @ a
    rw = ps.reweight(StandIn(sur, t, c), s, draws, m=400)
    zbar = rw.weights @ zd
    zexp0 = zd.mean(axis=0)                                  # the unweighted mean, the sampling noise's start
    shift = zbar - zexp0
    se = 0.3 / np.sqrt(rw.ess)
    check("(e) the weighted mean moves by Sigma t", np.all(np.abs(shift - 0.05) < 5 * se + 0.02),
          f"shift {shift.round(3)}, expected 0.05, se {se:.3f}")
    top = ps.refine_points(rw, 5)
    df = rw.f_surrogate - rw.f_engine
    check("(e) refine_points: the largest differences, engine rows included",
          len(top) == 5 and np.isclose(np.abs(df - np.median(df)).max(),
                                       np.abs(df - np.median(df))[np.all(rw.points == top.x[0], axis=1)][0])
          and np.allclose(np.sum(top.rows ** 2, axis=1), rw.f_engine[np.argsort(-np.abs(df - np.median(df)))[:5]]))

    # (e) the driver hooks: draws with an extra column and an explicit objective give the default's weights
    extra = np.column_stack([draws[:100], np.linspace(0.9, 1.1, 100)])
    rw_d = ps.reweight(sur, s, draws[:100], m=100)
    rw_h = ps.reweight(sur, s, extra, m=100, inputs=lambda a: a[:, :14],
                       objective=lambda rows, a: np.sum(rows * rows, axis=1) + 0.0 * a[:, 14])
    check("(e) inputs= and objective= hooks reproduce the default reweighting",
          np.allclose(rw_h.weights, rw_d.weights, rtol=1e-12, atol=1e-15) and rw_h.draws.shape[1] == 15
          and rw_h.names[-1] == "column_14")
    rep_h = ps.validate(sur, s, test[:10], objective=lambda rows, x: np.sum(rows * rows, axis=1))
    rep_d = ps.validate(sur, s, test[:10])
    check("(e) validate's objective= hook reproduces the default", rep_h.stats == rep_d.stats)

    # (f) determinism, workers, shards
    p1, p2 = design.points(8, seed=3), design.points(8, seed=3)
    check("(f) the same seed gives the same points", np.array_equal(p1, p2))
    one = ps.generate(s, p1, workers=1)
    two = ps.generate(s, p1, workers=2)
    check("(f) one worker and two give the same rows", np.allclose(one.rows, two.rows, rtol=1e-13, atol=0),
          float(np.max(np.abs(one.rows - two.rows))))
    out = os.path.join(work, "shards")
    ps.generate(s, p1, out=out, shard=(1, 2))
    ps.generate(s, p1, out=out, shard=(2, 2))
    joined = ps.TrainingSet.load(out)
    check("(f) two shards joined equal one call", np.array_equal(joined.x, p1) and np.allclose(joined.rows, one.rows,
                                                                                               rtol=1e-13, atol=0))
    m0 = os.path.getmtime(os.path.join(out, "shard_1_of_2.npz"))
    ps.generate(s, p1, out=out, shard=(1, 2))
    check("(f) a shard already written is reused", os.path.getmtime(os.path.join(out, "shard_1_of_2.npz")) == m0)
    s.close()
finally:
    shutil.rmtree(work, ignore_errors=True)

if failures:
    print(f"FAIL: {len(failures)} check(s): {failures}")
    sys.exit(1)
print("ok: surrogate")
