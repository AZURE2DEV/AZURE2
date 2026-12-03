"""Fit settings of a project's records that are not fit parameters of the engine, by refitting at each trial value.

A potential record's depth, radius and diffuseness, and a partial wave's depth, boundary constant and interior charge
(the ``wave`` fields of docs/upgrade/potential_background.md) are inputs of the engine: its channel functions and
capture integrals are made from them at set-up.  :func:`fit_record_settings` minimises over such settings from
outside: for each trial value it writes the value into a copy of the project, opens a session, runs the engine's fit
of the project's own free parameters and takes the objective there.  The result is the profile of the objective over
the settings, its minimum, and on request the interval of each setting over which the profile rises by ``delta``
(1: one standard deviation of one setting).  It holds no formula; every number is the engine's.

    from pyazr.record_fit import Setting, fit_record_settings
    r = fit_record_settings("c12ag.azr", [
            Setting("a12C", "wave", match="l 1", keyword="charge_e1", start=-0.03, step=0.005),
            Setting("a12C", "wave", match="l 0", keyword="depth", start=54.1, step=0.2),
            Setting("a12C", "central", keyword="radius", start=3.55, step=0.05)],
        intervals=True)
    r.values, r.objective, r.intervals

Each trial costs one set-up and one fit, so this suits projects whose fit takes seconds.  Needs scipy.

:func:`fit_record_settings_jointly` minimises over the settings and the project's free parameters together, as one
least-squares problem: the engine's analytic Jacobian columns for the free parameters, a forward difference (one
session) per setting.  One set-up per residual and one per setting per Jacobian, no inner fits: the way to fit
several potential numbers of a large project (docs/upgrade/potential_background.md section 14.4).

A setting may carry a Gaussian prior (``prior=(centre, sigma)``: one more least-squares row (value - centre)/sigma, in
both functions), may write one value into several ``wave`` lines (``match`` a tuple: a tie, e.g. one radius for
several partial waves), and may be fitted as ``tan_scale * tan(theta)`` (``tan_scale``: a background's boundary
constant, which passes through infinity between solutions).
"""
import math
import os
from dataclasses import dataclass, field
from typing import Optional

import numpy as np

__all__ = ["Setting", "RecordFitResult", "JointFitResult", "fit_record_settings", "fit_record_settings_jointly"]


@dataclass
class Setting:
    """One number in one field of one record.

    ``record`` and ``field`` name the field.  For a field given more than once (a potential's ``wave``), ``match``
    picks the one line whose text begins with these words (``"l 0 J 1/2"``); it is required there.  The number is

    - with ``keyword``: the word after ``keyword`` in the field's present text (``"depth"`` in ``woods_saxon depth
      45.9 MeV radius ...``, ``"charge_e1"`` in a ``wave``), replaced by ``text.format(value)``; the rest of the
      line stays as written, so several settings may share one line;
    - without: the whole field, written as ``text.format(value)`` (a structured field names its other values in
      ``text``).

    ``text`` is the number's format (default ``"{:.12g}"``).  ``start`` is the first trial, ``step`` the size of the
    first move (default 5 % of the start, or 0.01 at 0), ``lower`` and ``upper`` optional limits (a trial outside
    them is not evaluated).

    ``match`` may be a tuple of line beginnings: the one value is then written into each of those lines (a tie).
    ``prior=(centre, sigma)``: a Gaussian prior on the value, one least-squares row (value - centre)/sigma added to the
    objective.  ``tan_scale=s``: the value is s tan(theta) and theta is what is fitted (``step`` is then in radians,
    default 0.05; no ``lower``/``upper``), so that the value can pass through +-infinity, as a background's boundary
    constant B_bg does between two solutions."""
    record: str
    field: str
    text: str = "{:.12g}"
    start: float = 0.0
    step: Optional[float] = None
    lower: Optional[float] = None
    upper: Optional[float] = None
    match: object = None
    keyword: Optional[str] = None
    prior: Optional[tuple] = None
    tan_scale: Optional[float] = None

    def __post_init__(self):
        if self.prior is not None:
            if len(self.prior) != 2 or not float(self.prior[1]) > 0.0:
                raise ValueError(f"record_fit: {self.record}.{self.field}: prior is (centre, sigma) with sigma > 0, "
                                 f"not {self.prior!r}.")
        if self.tan_scale is not None:
            if not float(self.tan_scale) > 0.0:
                raise ValueError(f"record_fit: {self.record}.{self.field}: tan_scale must be positive.")
            if self.lower is not None or self.upper is not None:
                raise ValueError(f"record_fit: {self.record}.{self.field}: tan_scale takes no lower or upper limit.")

    def first_step(self):
        """The first move, in the fitted coordinate (radians with ``tan_scale``)."""
        if self.step:
            return abs(float(self.step))
        if self.tan_scale:
            return 0.05
        return 0.05 * abs(self.start) if self.start else 0.01

    def coordinate(self, value):
        """The fitted coordinate of a value: theta = atan(value / tan_scale), or the value itself."""
        return math.atan(float(value) / self.tan_scale) if self.tan_scale else float(value)

    def value(self, coordinate):
        """The value of a fitted coordinate (the inverse of :meth:`coordinate`)."""
        return self.tan_scale * math.tan(float(coordinate)) if self.tan_scale else float(coordinate)

    def slope(self, coordinate):
        """d value / d coordinate at ``coordinate`` (1, or tan_scale / cos^2 theta)."""
        return self.tan_scale / math.cos(float(coordinate)) ** 2 if self.tan_scale else 1.0

    def prior_row(self, value):
        """The prior's least-squares row at ``value``, or None without a prior."""
        if self.prior is None:
            return None
        return (float(value) - float(self.prior[0])) / float(self.prior[1])

    def written(self, present, value):
        """The field's texts with this setting's value: ``present`` is the field's text now, or the list of them."""
        repeated = isinstance(present, list)
        lines = list(present) if repeated else [present]
        matches = list(self.match) if isinstance(self.match, (list, tuple)) else [self.match]
        targets = []
        if repeated or self.match is not None:
            for match in matches:
                words = (match or "").split()
                hits = [i for i, line in enumerate(lines) if line is not None and words and line.split()[:len(words)] == words]
                if len(hits) != 1:
                    raise ValueError(f"record_fit: {self.record}.{self.field} is given {len(lines)} times; match={match!r} "
                                     f"picks {len(hits)} of them (it must begin exactly one).")
                if hits[0] in targets:
                    raise ValueError(f"record_fit: {self.record}.{self.field}: match={self.match!r} names one line twice.")
                targets.append(hits[0])
        else:
            targets = [0]
        number = self.text.format(float(value))
        for at in targets:
            if self.keyword is None:
                lines[at] = number
                continue
            if lines[at] is None:
                raise ValueError(f"record_fit: the record {self.record} has no field {self.field}.")
            parts = lines[at].split()
            if parts.count(self.keyword) != 1 or parts.index(self.keyword) + 1 >= len(parts):
                raise ValueError(f"record_fit: {self.record}.{self.field} '{lines[at]}' has no single '{self.keyword} <number>'.")
            parts[parts.index(self.keyword) + 1] = number
            lines[at] = " ".join(parts)
        return lines if repeated else lines[0]


@dataclass
class RecordFitResult:
    """What :func:`fit_record_settings` returns: ``values`` of the settings at the lowest objective found (their
    order), ``objective`` there (the engine's, after its fit of the project's free parameters), ``fit`` that fit's
    :class:`pyazr.session_fit.EngineFitResult` (``None`` for a project without free parameters), ``intervals`` one
    ``(lower, upper)`` per setting where the profile over the other settings rises by ``delta`` (``None`` on a side
    without a crossing inside the limits or within 60 steps; empty unless asked for), ``errors`` and ``covariance``
    of the settings from the Jacobian of the profiled least-squares rows at the minimum (linear errors, by central
    differences of a tenth of each step; ``None`` when the rows are fewer than the settings), ``evaluations`` every trial
    as ``(values, objective, outcome)`` in order, ``converged`` whether the outer minimiser met its tolerance,
    ``project`` the path of the project written with the values (``write=``), else ``None``."""
    values: np.ndarray
    objective: float
    fit: object
    converged: bool
    errors: Optional[np.ndarray] = None
    covariance: Optional[np.ndarray] = None
    intervals: list = field(default_factory=list)
    evaluations: list = field(default_factory=list)
    project: Optional[str] = None


def _crossing(rise, centre, stride, at_centre, lower=None, upper=None, xtol=1e-6):
    """The value nearest ``centre`` at which ``rise`` changes from <= 0 to > 0, walking in steps of ``stride``;
    None when a bound or 60 steps come first.

    Every value of ``rise`` is kept and used again.  ``rise`` is a profile fit, and a second fit at the same
    value can end elsewhere (its start follows the best vector found so far): asked twice, the end of a bracket
    could change sign, and the root finder then refused the bracket ("f(a) and f(b) must have different signs").
    ``at_centre`` is the value at ``centre`` itself, known without a fit."""
    from scipy import optimize
    seen = {float(centre): float(at_centre)}

    def kept(v):
        v = float(v)
        if v not in seen:
            seen[v] = float(rise(v))
        return seen[v]

    inside = float(centre)
    for k in range(1, 61):
        outside = float(centre + stride * k)
        if (lower is not None and outside < lower) or (upper is not None and outside > upper):
            return None
        if kept(outside) > 0.0:
            return float(optimize.brentq(kept, inside, outside, xtol=xtol, maxiter=60))
        inside = outside
    return None


def fit_record_settings(project, settings, *, method="migrad", session=None, starts=("project", "best"),
                        tolerance=1e-3, max_evaluations=400,
                        intervals=False, delta=1.0, write=None, progress=None):
    """Minimise the fitted objective of the project ``project`` (a path) over ``settings`` (:class:`Setting`).

    Parameters
    ----------
    method : the engine fitter of each trial (:meth:`Session.fit_with_engine`).
    session : keyword arguments of :class:`pyazr.Session` for every trial (``use_brune``, ``ignore_externals``, ...);
        the default is the session's own defaults except ``ignore_externals=False``: a setting of a potential
        usually acts through the computed capture.
    starts : where each trial's fit starts: ``"project"`` (the project's own values) and/or ``"best"`` (the fitted
        vector of the lowest trial so far).  With both, the default, each trial runs both fits and keeps the lower:
        a fit with several minima otherwise follows the path of the trials (seen on 12C(a,g): 143 from the warm
        start alone against 114 from the project's values).  ``("best",)`` halves the cost where the fit has one
        minimum.
    tolerance : the outer minimiser (Gauss-Newton on the objective's least-squares rows after each trial's fit,
        ``scipy.optimize.least_squares``) stops when the settings, in units of their steps, move by less than this.
    max_evaluations : the limit of Gauss-Newton steps of the minimisation (each takes one trial and two more per
        setting for the Jacobian).
    intervals : also find, for each setting, where the profile over the others rises by ``delta``.
    write : a path; the project with the best values is written there (the project's own free parameters keep their
        written values: the fit's are in ``fit``).
    progress : called with ``(values, objective, outcome)`` after each trial.

    A trial whose value the engine refuses (a diagnostic of the record) or whose fit does not end at a minimum
    counts as +infinity, with the reason as its outcome.  The project file is not changed; trials are written beside
    it (``.<name>.recordfit.<pid>.azr``, removed at the end) so that its relative paths hold.
    """
    from scipy import optimize  # not a dependency of pyazr itself

    from . import Session
    from .errors import Error
    from .project import Project

    settings = list(settings)
    starts = tuple(starts)
    if not starts or any(k not in ("project", "best") for k in starts):
        raise ValueError('fit_record_settings: starts is "project" and/or "best".')
    if not settings:
        raise ValueError("fit_record_settings: no settings.")
    path = os.path.abspath(project)
    directory = os.path.dirname(path)
    trial_path = os.path.join(directory, f".{os.path.basename(path)}.recordfit.{os.getpid()}.azr")
    options = {"ignore_externals": False}
    options.update(session or {})
    steps = np.array([s.first_step() for s in settings])
    evaluations = []
    best = {"objective": math.inf, "values": None, "coordinates": None, "fit": None, "x": None}

    def apply(values, target):
        edited = Project.open(path)
        for s, v in zip(settings, values):
            edited.set(s.record, **{s.field: s.written(edited[s.record].fields.get(s.field), v)})
        edited.save(target)

    def trial(coordinates):
        """The fitted objective at the settings' fitted ``coordinates`` (the values themselves unless ``tan_scale``)
        and its least-squares rows there, the settings' prior rows last (``None`` for a failed trial)."""
        coordinates = np.atleast_1d(np.asarray(coordinates, float))
        values = np.array([s.value(c) for s, c in zip(settings, coordinates)])
        outcome, objective, fit, rows = "ok", math.inf, None, None
        if any((s.lower is not None and v < s.lower) or (s.upper is not None and v > s.upper)
               for s, v in zip(settings, values)):
            outcome = "outside the limits"
        else:
            try:
                apply(values, trial_path)
                S = Session(trial_path, cwd=directory, **options)
                x = np.asarray(S.parameters.x0, float)
                if len(S.parameters.free.names):
                    warm = best["x"] if best["x"] is not None and len(best["x"]) == len(S.parameters.free.names) else None
                    vectors = [None] if "project" in starts or warm is None else []
                    if "best" in starts and warm is not None:
                        vectors.append(warm)
                    ended = []
                    for x0 in vectors:
                        candidate = S.fit_with_engine(method, x0=x0)
                        ended.append(candidate.outcome)
                        if candidate.outcome == "converged" and math.isfinite(candidate.objective) and candidate.objective < objective:
                            objective, fit, x = candidate.objective, candidate, candidate.x
                    if fit is None:
                        outcome = "fit " + ", ".join(ended)
                else:
                    objective = float(S.evaluate().objective)
                    if not math.isfinite(objective):
                        objective, outcome = math.inf, "objective not finite"
                if math.isfinite(objective):
                    rows = S.objective().residuals(x)
                    priors = [s.prior_row(v) for s, v in zip(settings, values) if s.prior is not None]
                    if priors:
                        rows = np.concatenate([np.asarray(rows, float), priors])
                        objective += float(np.sum(np.square(priors)))
            except Error as e:
                outcome = f"refused: {str(e).splitlines()[0][:200]}"
        evaluations.append((values.copy(), objective, outcome))
        if objective < best["objective"]:
            best.update(objective=objective, values=values.copy(), coordinates=coordinates.copy(), fit=fit,
                        x=None if fit is None else fit.x)
        if progress is not None:
            progress(values.copy(), objective, outcome)
        return objective, rows

    state = {"rows": None}

    def minimise(free, fixed_values, limit):
        """The minimum over the settings ``free`` (indices) with the others at ``fixed_values``: (values, objective,
        converged, the least_squares result or None).  The unknowns are (value - first value)/step."""
        fixed_values = np.array(fixed_values, float)

        def full(u):
            v = fixed_values.copy()
            v[free] = fixed_values[free] + np.atleast_1d(u) * steps[free]
            return v

        if len(free) == 0:
            objective, _ = trial(fixed_values)
            return fixed_values, objective, True, None

        def rows_of(u):
            objective, rows = trial(full(u))
            if rows is None:  # a failed trial: far worse than any other, the same length as the others
                n = len(state["rows"]) if state["rows"] is not None else max(len(free), 1)
                return np.full(n, 1e8)
            state["rows"] = rows
            return rows

        lower = np.array([-np.inf if settings[i].lower is None else (settings[i].lower - fixed_values[i]) / steps[i] for i in free])
        upper = np.array([np.inf if settings[i].upper is None else (settings[i].upper - fixed_values[i]) / steps[i] for i in free])
        first = rows_of(np.zeros(len(free)))
        if state["rows"] is None:
            return fixed_values, math.inf, False, None
        if len(first) < len(free):  # fewer rows than unknowns: no Gauss-Newton; the simplex on the objective
            r = optimize.minimize(lambda u: trial(full(u))[0], np.zeros(len(free)), method="Nelder-Mead",
                                  options={"xatol": tolerance, "fatol": tolerance, "maxfev": limit})
            return full(r.x), float(r.fun), bool(r.success), None
        def jacobian(u):
            # Central differences of a tenth of each setting's step (one-sided at a limit).  scipy's own differences
            # take a step of 1e-8 where the unknown is 0, which it is at the start: far below the scatter the
            # trials' fits leave in the rows.
            u = np.atleast_1d(np.asarray(u, float))
            columns = []
            for k in range(len(free)):
                up, down = u.copy(), u.copy()
                up[k] = min(u[k] + 0.1, upper[k])
                down[k] = max(u[k] - 0.1, lower[k])
                columns.append((rows_of(up) - rows_of(down)) / (up[k] - down[k]) if up[k] > down[k] else np.zeros(len(first)))
            return np.column_stack(columns)

        r = optimize.least_squares(rows_of, np.zeros(len(free)), jac=jacobian, bounds=(lower, upper), xtol=tolerance,
                                   ftol=1e-12, gtol=1e-12, max_nfev=limit)
        return full(r.x), float(2.0 * r.cost), bool(r.status > 0), r

    try:
        start = np.array([s.coordinate(s.start) for s in settings], float)
        _, _, converged, solution = minimise(list(range(len(settings))), start, max_evaluations)
        if best["values"] is None:
            reasons = sorted({e[2] for e in evaluations})
            raise RuntimeError("fit_record_settings: no trial gave a finite objective (" + "; ".join(reasons) + ").")
        errors = covariance = None
        if solution is not None and solution.jac.shape[0] >= len(settings):
            jtj = solution.jac.T @ solution.jac
            if np.linalg.matrix_rank(jtj) == len(settings):
                slopes = np.array([s.slope(c) for s, c in zip(settings, best["coordinates"])])
                covariance = np.linalg.inv(jtj) * np.outer(steps * slopes, steps * slopes)
                errors = np.sqrt(np.diag(covariance))
        found = []
        if intervals:
            floor = best["objective"]
            centre = best["coordinates"].copy()
            others = lambda i: [k for k in range(len(settings)) if k != i]

            def rise(i, v):
                fixed = centre.copy()
                fixed[i] = v
                return minimise(others(i), fixed, 200)[1] - floor - delta

            for i, s in enumerate(settings):
                ends = [_crossing(lambda v, i=i: rise(i, v), centre[i], sign * 0.5 * steps[i], -delta,
                                  s.lower, s.upper, 1e-3 * tolerance * steps[i]) for sign in (-1.0, 1.0)]
                found.append(tuple(None if e is None else s.value(e) for e in ends))
        written = None
        if write is not None:
            written = os.path.abspath(write)
            apply(best["values"], written)
        return RecordFitResult(values=best["values"], objective=best["objective"], fit=best["fit"], converged=converged,
                               errors=errors, covariance=covariance, intervals=found, evaluations=evaluations, project=written)
    finally:
        if os.path.exists(trial_path):
            os.remove(trial_path)


@dataclass
class JointFitResult:
    """What :func:`fit_record_settings_jointly` returns: ``values`` of the settings and ``x`` of the project's free
    parameters (named ``names``) at the end, ``objective`` there (the engine's objective plus the settings' priors),
    ``prior`` the settings' share of it, ``errors`` and ``covariance`` of the settings and ``x_errors`` of the free
    parameters (linear, from the joint Jacobian; ``None`` when it is singular), ``converged``, ``message`` and
    ``evaluations`` (residual calls) of scipy's ``least_squares``, ``sessions`` the number of set-ups, ``project`` the
    snapshot written with the values and the fitted parameters (``write=``), else ``None``."""
    values: np.ndarray
    x: np.ndarray
    names: list
    objective: float
    prior: float
    converged: bool
    message: str
    evaluations: int
    sessions: int
    errors: Optional[np.ndarray] = None
    covariance: Optional[np.ndarray] = None
    x_errors: Optional[np.ndarray] = None
    project: Optional[str] = None


def fit_record_settings_jointly(project, settings, *, session=None, difference=1e-3, max_evaluations=60,
                                xtol=1e-10, ftol=1e-8, gtol=1e-10, write=None, progress=None):
    """Minimise the objective of ``project`` (a path) over ``settings`` and the project's free parameters together.

    One least-squares problem (``scipy.optimize.least_squares``, trust region, ``x_scale="jac"``): the rows are the
    engine's objective rows at the free vector x with the settings written into a copy of the project, then one row
    per setting's prior; the Jacobian is the engine's analytic one in x (``Objective.residuals_and_jacobian``) beside
    a forward difference per setting, of ``difference`` times the setting's first step (in its fitted coordinate), at
    fixed x.  So a Jacobian costs one set-up per setting plus one, a residual one, and no fit runs inside: this is
    the joint fit the profile of :func:`fit_record_settings` approximates by refitting at every trial, and it is the
    one to use when several numbers are free (a 2414-point, six-wave 12C(a,a) case converged in ten steps where
    outer loops around inner fits stopped hundreds short in chi2; theory/12-1-26_radius_hybrid_claude, section 13).

    The settings are those of :func:`fit_record_settings` (``prior``, ties and ``tan_scale`` included); ``lower`` and
    ``upper`` are bounds of the problem.  ``session``: keyword arguments of every :class:`pyazr.Session` (default:
    the session's own, except ``ignore_externals=False``).  A set-up the engine refuses gives rows of 1e3 (the step
    is then not taken); the free parameters must be the same in every set-up.  ``progress`` is called with
    ``(values, objective)`` after each Jacobian.  ``write``: a path; the project with the final values and fitted
    parameters is written there (:meth:`Session.save_fit`, without a ``.sav``).  The project file itself is not
    changed; trials are written beside it (``.<name>.jointfit.<pid>.azr``, removed at the end).

    Needs scipy and a project whose data sets all have the engine's analytic Jacobian (refused otherwise, with the
    profile fit named as the alternative).
    """
    from scipy import optimize

    from . import Session
    from .errors import Error
    from .project import Project

    settings = list(settings)
    if not settings:
        raise ValueError("fit_record_settings_jointly: no settings.")
    path = os.path.abspath(project)
    directory = os.path.dirname(path)
    trial_path = os.path.join(directory, f".{os.path.basename(path)}.jointfit.{os.getpid()}.azr")
    options = {"ignore_externals": False}
    options.update(session or {})
    count = {"sessions": 0, "rows": None}

    def values_of(c):
        return np.array([s.value(v) for s, v in zip(settings, c)])

    def opened(c):
        edited = Project.open(path)
        for s, v in zip(settings, values_of(c)):
            edited.set(s.record, **{s.field: s.written(edited[s.record].fields.get(s.field), v)})
        edited.save(trial_path)
        count["sessions"] += 1
        return Session(trial_path, cwd=directory, **options)

    def priors(c):
        return np.array([s.prior_row(v) for s, v in zip(settings, values_of(c)) if s.prior is not None], float)

    c0 = np.array([s.coordinate(s.start) for s in settings], float)
    steps = np.array([s.first_step() for s in settings], float)
    try:
        with opened(c0) as S:
            f = S.objective()
            names, x0 = list(f.names), np.asarray(f.x0, float)
            xlo = np.array([b[0] for b in f.bounds], float)
            xhi = np.array([b[1] for b in f.bounds], float)
            try:
                rows0 = f.residuals_and_jacobian(x0)[0] if len(names) else f.residuals(x0)
            except Error as e:
                if "no analytic Jacobian" in str(e):
                    raise RuntimeError("fit_record_settings_jointly: a data set of this project has no analytic "
                                       "Jacobian in the engine; use fit_record_settings (the profile fit) instead.") from e
                raise
        nx = len(names)
        count["rows"] = len(rows0)
        lo = np.concatenate([xlo, [-np.inf if s.lower is None else s.coordinate(s.lower) for s in settings]])
        hi = np.concatenate([xhi, [np.inf if s.upper is None else s.coordinate(s.upper) for s in settings]])
        z0 = np.concatenate([x0, c0])
        # least_squares wants a start strictly inside its bounds
        room = 1e-9 * (1.0 + np.abs(z0))
        z0 = np.clip(z0, np.where(np.isfinite(lo), lo + room, -np.inf), np.where(np.isfinite(hi), hi - room, np.inf))

        def engine_rows(S, x):
            f = S.objective()
            if list(f.names) != names:
                raise RuntimeError("fit_record_settings_jointly: the free parameters changed with the settings "
                                   f"({names} -> {list(f.names)}).")
            rows = np.asarray(f.residuals(x), float)
            if len(rows) != count["rows"] or not np.all(np.isfinite(rows)):
                raise ValueError("rows")
            return rows

        def residuals(z):
            try:
                with opened(z[nx:]) as S:
                    rows = engine_rows(S, z[:nx])
            except (Error, ValueError):
                rows = np.full(count["rows"], 1e3)
            return np.concatenate([rows, priors(z[nx:])])

        def jacobian(z):
            x, c = z[:nx], z[nx:]
            with opened(c) as S:
                f = S.objective()
                if nx:
                    rows, J = f.residuals_and_jacobian(x)
                else:
                    rows, J = f.residuals(x), np.zeros((count["rows"], 0))
            rows, J = np.asarray(rows, float), np.asarray(J, float)
            columns = []
            for k in range(len(settings)):
                h = difference * steps[k]
                moved = c.copy()
                moved[k] += h
                try:
                    with opened(moved) as S:
                        columns.append((engine_rows(S, x) - rows) / h)
                except (Error, ValueError):
                    columns.append(np.zeros(len(rows)))
            top = np.hstack([J, np.column_stack(columns)])
            bottom = np.zeros((len(priors(c)), nx + len(settings)))
            q = 0
            for k, s in enumerate(settings):
                if s.prior is not None:
                    bottom[q, nx + k] = s.slope(c[k]) / float(s.prior[1])
                    q += 1
            if progress is not None:
                p = priors(c)
                progress(values_of(c), float(rows @ rows + p @ p))
            return np.vstack([top, bottom])

        r = optimize.least_squares(residuals, z0, jac=jacobian, bounds=(lo, hi), x_scale="jac",
                                   max_nfev=max_evaluations, xtol=xtol, ftol=ftol, gtol=gtol)
        z = r.x
        p = priors(z[nx:])
        J = r.jac
        errors = covariance = x_errors = None
        if J.shape[0] >= J.shape[1] and np.linalg.matrix_rank(J.T @ J) == J.shape[1]:
            full = np.linalg.inv(J.T @ J)
            slopes = np.array([s.slope(v) for s, v in zip(settings, z[nx:])])
            covariance = full[nx:, nx:] * np.outer(slopes, slopes)
            errors = np.sqrt(np.diag(covariance))
            x_errors = np.sqrt(np.diag(full[:nx, :nx]))
        written = None
        if write is not None:
            with opened(z[nx:]) as S:
                written = S.save_fit(os.path.abspath(write), z[:nx], param_sav=False)[0]
        return JointFitResult(values=values_of(z[nx:]), x=z[:nx].copy(), names=names, objective=float(2.0 * r.cost),
                              prior=float(p @ p), converged=bool(r.status > 0), message=str(r.message),
                              evaluations=int(r.nfev), sessions=count["sessions"], errors=errors,
                              covariance=covariance, x_errors=x_errors, project=written)
    finally:
        if os.path.exists(trial_path):
            os.remove(trial_path)
