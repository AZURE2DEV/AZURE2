"""How well a surrogate stands for the engine, and the correction that makes its posterior the engine's.

:func:`validate` compares the surrogate with engine evaluations at points it was not trained on: the error of every
row (the rows are residuals in units of the data errors, so an error of 0.3 is 0.3 sigma of that datum) and of the
objective.  :func:`reweight` takes draws of a posterior sampled on the surrogate, evaluates M of them with the engine
and weights each by exp(-(f_engine - f_surrogate)/2): weighted quantiles are then quantiles of the engine's posterior,
up to the effective sample size ESS = 1/sum(w^2) (weights normalised), which is reported with them.  An ESS/M below the
threshold (0.5 by default) means the surrogate is not good enough where the posterior lives: add training points
there (:func:`refine_points`) and fit again.  Numbers of the posterior are reported from a reweighting that passed.
"""
import numpy as np

from ..errors import ParameterError
from .generate import SessionSpec, evaluate_rows, rows_at, _check_finite
from .provenance import provenance_of, check_provenance

GATES = {"row_error_max": 0.3, "objective_median_abs": 0.1}     # the DOE Genesis wide-model gates (2026-12-08)


def _engine_rows(surrogate, session, xfull, workers, scratch):
    check_provenance(surrogate.provenance, provenance_of(session), "surrogate")
    if workers <= 1:
        rows = rows_at(session, xfull)
        _check_finite(rows, len(xfull))
        return rows
    return evaluate_rows(SessionSpec.of(session), xfull, workers, scratch)


class ValidationReport:
    """The result of :func:`validate`: per-gate value, limit and pass, and the error statistics (``describe()``)."""

    def __init__(self, stats, gates):
        self.stats = stats
        self.gates = {k: {"value": stats[k], "limit": float(v), "passed": bool(stats[k] <= v)} for k, v in gates.items()}
        self.passed = all(g["passed"] for g in self.gates.values())

    def describe(self):
        return {"passed": self.passed, "gates": self.gates, "stats": self.stats}

    def __repr__(self):
        g = ", ".join(f"{k} {v['value']:.3g} <= {v['limit']:g}: {'pass' if v['passed'] else 'FAIL'}"
                      for k, v in self.gates.items())
        return f"ValidationReport({g})"


def _sum_squares(rows, points):
    return np.sum(rows * rows, axis=1)


def validate(surrogate, session, points, gates=None, workers=1, scratch=None, objective=None):
    """Compare ``surrogate`` with the engine at ``points`` (full free vectors; their input columns are used, the other
    parameters held at the reference centre as in the surrogate).  ``gates``: limits on the statistics (default
    :data:`GATES`: the largest row error 0.3 sigma, the median |objective difference| 0.1).  ``objective``: a callable
    ``objective(rows, points) -> f`` (rows (k, m), points (k, n_free), f (k)) for a driver whose objective adds terms
    computed outside the engine; default the sum of squares of the rows, the engine's objective.  The report is also
    kept in ``surrogate.validation``."""
    d = surrogate.design
    xin = d.inputs_of(np.atleast_2d(np.asarray(points, float)))
    xfull = d.full(xin)
    re = _engine_rows(surrogate, session, xfull, workers, scratch)
    rs = surrogate.rows(xin)
    err = np.abs(rs - re)
    obj = _sum_squares if objective is None else objective
    df = np.asarray(obj(rs, xfull), float) - np.asarray(obj(re, xfull), float)
    stats = {"points": int(len(xin)), "row_error_median": float(np.median(err)),
             "row_error_p99": float(np.percentile(err, 99)), "row_error_max": float(err.max()),
             "objective_median": float(np.median(df)), "objective_median_abs": float(np.median(np.abs(df))),
             "objective_max_abs": float(np.max(np.abs(df)))}
    gates = dict(GATES if gates is None else gates)
    unknown = [k for k in gates if k not in stats]
    if unknown:
        raise ParameterError(f"validate: unknown gate(s) {unknown}; gates are limits on {sorted(stats)}.")
    rep = ValidationReport(stats, gates)
    surrogate.validation = rep.describe()
    return rep


def _wquantile(x, w, q):
    o = np.argsort(x)
    cw = np.cumsum(w[o])
    cw = (cw - 0.5 * w[o]) / cw[-1]
    return np.interp(q, cw, x[o])


class Reweighting:
    """Engine-weighted draws (:func:`reweight`): ``draws`` (M, p) as given, ``points`` their full free vectors,
    ``rows`` their engine rows, ``f_engine``, ``f_surrogate``, normalised ``weights``, ``ess``, ``ess_fraction`` = ESS/M, ``passed``
    (ess_fraction >= threshold); ``quantiles(q)``, ``mean()``, ``sd()`` weighted, per column of the draws."""

    def __init__(self, names, draws, points, rows, f_engine, f_surrogate, threshold, provenance):
        self.names = list(names)
        self.draws, self.points, self.rows = draws, points, rows
        self.provenance = dict(provenance)
        self.f_engine, self.f_surrogate = f_engine, f_surrogate
        lw = -0.5 * (f_engine - f_surrogate)
        lw -= lw.max()
        w = np.exp(lw)
        self.weights = w / w.sum()
        self.ess = float(1.0 / np.sum(self.weights ** 2))
        self.ess_fraction = self.ess / len(draws)
        self.threshold = float(threshold)
        self.passed = bool(self.ess_fraction >= self.threshold)

    def quantiles(self, q=(0.16, 0.5, 0.84)):
        """Weighted quantiles (len(q), d) of each input."""
        q = np.atleast_1d(np.asarray(q, float))
        return np.array([[_wquantile(self.draws[:, j], self.weights, qq) for j in range(self.draws.shape[1])]
                         for qq in q])

    def mean(self):
        return self.weights @ self.draws

    def sd(self):
        m = self.mean()
        return np.sqrt(self.weights @ (self.draws - m) ** 2)

    def describe(self):
        df = self.f_surrogate - self.f_engine
        return {"draws": int(len(self.draws)), "ess": self.ess, "ess_fraction": self.ess_fraction,
                "threshold": self.threshold, "passed": self.passed,
                "objective_difference_median": float(np.median(df)), "objective_difference_max_abs": float(np.max(np.abs(df))),
                "mean": dict(zip(self.names, self.mean().tolist())), "sd": dict(zip(self.names, self.sd().tolist()))}

    def __repr__(self):
        return (f"Reweighting({len(self.draws)} draws, ESS {self.ess:.0f} ({self.ess_fraction:.2f} of M), "
                f"{'passed' if self.passed else 'FAILED'})")


def reweight(surrogate, session, draws, m=2000, seed=0, threshold=0.5, workers=1, scratch=None, inputs=None,
             objective=None, names=None):
    """Correct draws of a surrogate posterior to the engine's posterior: ``m`` of them chosen at random (seed ``seed``;
    all if there are no more than m) are evaluated with the engine and weighted by exp(-(f_engine - f_surrogate)/2).

    Parameters
    ----------
    draws : (k, p) posterior draws: the surrogate's input vectors (p = d), or a driver's vectors with more columns.
    inputs : a callable ``inputs(draws) -> (k, d)`` input vectors, for draws with more columns than the inputs (a
        driver's own nuisances); default the draws themselves.
    objective : a callable ``objective(rows, draws) -> f`` (rows (k, m), f (k)) for a driver whose objective adds
        terms computed outside the engine; default the sum of squares of the rows.  The same callable is applied to
        the engine's rows and to the surrogate's.
    names : column names of the draws (default the inputs' names when p = d).

    Returns a :class:`Reweighting`."""
    draws = np.atleast_2d(np.asarray(draws, float))
    d = surrogate.design
    xin_of = (lambda a: a) if inputs is None else inputs
    if len(draws) > m:
        draws = draws[np.sort(np.random.default_rng(seed).choice(len(draws), int(m), replace=False))]
    xin = np.atleast_2d(np.asarray(xin_of(draws), float))
    if xin.shape != (len(draws), len(d.inputs)):
        raise ParameterError(f"reweight: the input vectors have shape {xin.shape}; ({len(draws)}, {len(d.inputs)}) is "
                             f"needed (one column per input: {d.inputs}); pass inputs=callable for draws with other "
                             "columns.")
    if names is None:
        names = d.inputs if draws.shape[1] == len(d.inputs) else [f"column_{j}" for j in range(draws.shape[1])]
    obj = _sum_squares if objective is None else (lambda r, x: np.asarray(objective(r, draws), float))
    xfull = d.full(xin)
    re = _engine_rows(surrogate, session, xfull, workers, scratch)
    fe = obj(re, xfull)
    fs = surrogate.values(xin) if objective is None else obj(surrogate.rows(xin), xfull)
    return Reweighting(names, draws, xfull, re, fe, fs, threshold, surrogate.provenance)


def refine_points(reweighting, n):
    """A :class:`TrainingSet` of the ``n`` draws of a :class:`Reweighting` where the surrogate's objective is furthest
    from the engine's (largest |difference - median difference|), with the engine rows already computed: append it to
    the training set (``TrainingSet.extend``) and fit again.  No engine evaluation is made."""
    from .generate import TrainingSet
    df = reweighting.f_surrogate - reweighting.f_engine
    o = np.argsort(-np.abs(df - np.median(df)))[:int(n)]
    return TrainingSet(reweighting.points[o], reweighting.rows[o], reweighting.provenance)
