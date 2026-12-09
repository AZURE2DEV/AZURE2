"""The surrogate: a fitted emulator of the objective's rows, and an objective with the interface of
:class:`pyazr.Objective`, so that a minimiser or sampler written for the engine runs on it unchanged.

``fit(design, training_set)`` makes a :class:`Surrogate`; ``Surrogate.objective()`` its
:class:`SurrogateObjective`, whose free vector is the design's inputs (the other free parameters held at the
reference centre).  Its value is ``sum(rows**2)`` of the emulated rows, as the engine's objective is the sum of
squares of its rows.  A posterior drawn on it is an approximation until :func:`pyazr.surrogate.reweight` has
corrected it with engine evaluations.
"""
import json

import numpy as np

from ..errors import ParameterError
from .design import Design
from .emulator import Emulator
from .provenance import provenance_of, check_provenance

FORMAT = 2        # the layout of a saved surrogate (Surrogate.save); 2: the design records its coordinates


class Surrogate:
    """A fitted emulator with its design and provenance.  Make it with :func:`fit`; read one with :func:`load`."""

    BUILT_BY = "pyazr.surrogate.fit(design, training_set) or pyazr.surrogate.load(path, session)"

    def __init__(self, design, emulator, provenance, training_points, validation=None):
        self.design = design
        self.emulator = emulator
        self.provenance = dict(provenance)
        self.training_points = int(training_points)
        self.validation = validation           # the last validate() report, plain data

    @property
    def names(self):
        """The surrogate's free vector: the design's inputs."""
        return list(self.design.inputs)

    def rows(self, xin):
        """Emulated rows (k, m) at input vectors (k, d)."""
        xin = np.atleast_2d(np.asarray(xin, float))
        return self.emulator.predict(self.design.z_of(xin))

    def values(self, xin):
        """The emulated objective (k) at input vectors (k, d)."""
        r = self.rows(xin)
        return np.sum(r * r, axis=1)

    def rows_and_jacobian(self, xin):
        """(rows (m), d rows / d x (m, d)) at one input vector."""
        xin = np.asarray(xin, float).reshape(-1)
        rows, jz = self.emulator.predict_with_jacobian(self.design.z_of(xin))
        return rows, jz @ self.design.dz_dx(xin)

    def objective(self):
        """A :class:`SurrogateObjective` on this surrogate."""
        return SurrogateObjective(self)

    def save(self, path):
        """Write the surrogate to ``path`` (one ``.npz``: the arrays and a JSON record of the design, the emulator and
        the provenance)."""
        meta = {"format": FORMAT, "names": self.design.names, "inputs": self.design.inputs,
                "bounds_all": self.design.bounds_all, "scale": self.design.scale, "seed": self.design.seed,
                "coordinates": self.design.coordinates,
                "reference": self.design.reference, "provenance": self.provenance,
                "training_points": self.training_points, "validation": self.validation}
        arrays = {f"design_{k}": v for k, v in self.design.state().items()}
        arrays.update({f"emulator_{k}": v for k, v in self.emulator.state().items()})
        np.savez(path, meta=json.dumps(meta, sort_keys=True, default=_plain), **arrays)

    def describe(self):
        return {"design": self.design.describe(), "emulator": self.emulator.describe(),
                "training_points": self.training_points, "provenance": dict(self.provenance),
                "validation": self.validation}

    def __repr__(self):
        return (f"Surrogate({len(self.design.inputs)} inputs, {self.emulator.k} components, "
                f"{self.training_points} training points, {self.provenance.get('project')!r})")


def _plain(v):
    if isinstance(v, np.generic):
        return v.item()
    if isinstance(v, np.ndarray):
        return v.tolist()
    raise TypeError(f"not JSON-serialisable: {type(v).__name__}")


def fit(design, training_set, min_components=10, max_components=100, variance_tol=1e-9, ridge=1e-8):
    """Fit a :class:`Surrogate` to ``training_set`` (:func:`generate`) in the coordinates of ``design``.

    ``variance_tol``: the share of the rows' standardised variance the principal components may leave out
    (0 keeps every component, so the surrogate reproduces each training point).  Raises
    :class:`pyazr.ParameterError` when the training set's free parameters differ from the design's."""
    if training_set.provenance.get("free_parameters") != design.names:
        raise ParameterError("surrogate.fit: the training set's free parameters differ from the design's; generate it "
                             "on the session the design was made on.")
    xin = design.inputs_of(training_set.x)
    em = Emulator().fit(design.z_of(xin), training_set.rows, min_components, max_components, variance_tol, ridge)
    return Surrogate(design, em, training_set.provenance, len(training_set))


def load(path, session):
    """Read a saved surrogate and check it against ``session`` (project and data checksums, engine module, options,
    free parameters).  Raises :class:`pyazr.surrogate.SurrogateMismatch` naming what differs."""
    with np.load(path, allow_pickle=False) as z:
        meta = json.loads(str(z["meta"]))
        if meta.get("format") != FORMAT:
            raise ParameterError(f"surrogate.load: {path} has format {meta.get('format')}; this pyazr reads {FORMAT}.")
        design = Design.from_state(meta["names"], meta["inputs"], meta["bounds_all"], meta["scale"], meta["seed"],
                                   meta["reference"], {k[7:]: z[k] for k in z.files if k.startswith("design_")},
                                   coordinates=meta["coordinates"])
        em = Emulator.from_state({k[9:]: z[k] for k in z.files if k.startswith("emulator_")})
    check_provenance(meta["provenance"], provenance_of(session), f"surrogate.load({path!r})")
    return Surrogate(design, em, meta["provenance"], meta["training_points"], meta.get("validation"))


class SurrogateObjective:
    """The objective of a surrogate, with the calls of :class:`pyazr.Objective` (``__call__``, ``value_and_grad``,
    ``grad``, ``residuals``, ``jacobian``, ``residuals_and_jacobian``, ``log_prob``, ``x0``, ``names``, ``bounds``,
    ``errordef``, ``describe``) and two batch calls for vectorised samplers (``values``, ``log_prob_batch``).
    The free vector is the surrogate's inputs; ``log_prob`` is ``-inf`` outside their bounds."""

    errordef = 1.0
    BUILT_BY = "Surrogate.objective()"

    def __init__(self, surrogate):
        self._s = surrogate
        d = surrogate.design
        self.names = list(d.inputs)
        self.bounds = [d.bounds_all[i] for i in d.index]
        self._x0 = d.center[d.index].copy()

    @property
    def x0(self):
        """A copy of the reference centre of the inputs."""
        return self._x0.copy()

    def _vector(self, x, call):
        x = np.asarray(x, float).reshape(-1)
        if x.shape != (len(self.names),) or not np.all(np.isfinite(x)):
            raise ParameterError(f"{call}: x must be {len(self.names)} finite numbers, one per input ({self.names}).")
        return x

    def __call__(self, x):
        """The emulated objective at x."""
        return float(self._s.values(self._vector(x, "SurrogateObjective(x)")[None, :])[0])

    def residuals(self, x):
        """The emulated rows at x (``sum(r**2) == f(x)``)."""
        return self._s.rows(self._vector(x, "SurrogateObjective.residuals")[None, :])[0]

    def residuals_and_jacobian(self, x, skip=None):
        """(rows, d rows / d x); ``skip`` is accepted for the interface and ignored (the Jacobian is analytic)."""
        return self._s.rows_and_jacobian(self._vector(x, "SurrogateObjective.residuals_and_jacobian"))

    def jacobian(self, x, skip=None):
        return self.residuals_and_jacobian(x, skip)[1]

    def value_and_grad(self, x):
        """(f(x), gradient), exact for the emulator."""
        r, j = self.residuals_and_jacobian(x)
        return float(r @ r), 2.0 * (j.T @ r)

    def grad(self, x):
        return self.value_and_grad(x)[1]

    def values(self, X):
        """The emulated objective at input vectors X (k, d)."""
        return self._s.values(np.atleast_2d(np.asarray(X, float)))

    def log_prob_batch(self, X):
        """-0.5 f at input vectors X (k, d), -inf outside the bounds (``emcee.EnsembleSampler(..., vectorize=True)``)."""
        X = np.atleast_2d(np.asarray(X, float))
        out = np.full(len(X), -np.inf)
        ok = self._s.design.inside(X) & np.all(np.isfinite(X), axis=1)
        if ok.any():
            out[ok] = -0.5 * self._s.values(X[ok])
        return out

    def log_prob(self, x):
        """-0.5 f(x), or -inf outside the bounds."""
        return float(self.log_prob_batch(np.asarray(x, float)[None, :])[0])

    def describe(self):
        rows = [{"name": n, "bounds": list(b), "start": float(v)} for n, b, v in zip(self.names, self.bounds, self._x0)]
        return {"parameters": rows, "errordef": self.errordef, "surrogate": self._s.describe()}

    def __repr__(self):
        return f"SurrogateObjective({len(self.names)} inputs of {self._s.provenance.get('project')!r})"
