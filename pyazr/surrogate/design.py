"""Where a surrogate is trained: the emulated inputs, their unbounded coordinates and the whitened design.

A :class:`Design` fixes three things before any engine evaluation:

- the **inputs**: the free parameters the surrogate varies (all of the session's free parameters by default); the
  others stay at the reference centre;
- the **coordinates**: by default (``coordinates="parameters"``) the parameters themselves; design points outside an
  input's bounds are drawn again (rejection) and a sampler on the surrogate gets -inf there.  With
  ``coordinates="unbounded"`` each input with finite bounds is mapped to an unbounded variable u (``atanh`` between two
  bounds, ``log`` against one).  The map is steep near a bound, so where the posterior lies close to one (a width near
  its Wigner limit) it makes the emulated rows much harder to fit: on the d+t models of 2026-12-08 the held-out row
  error was about ten times larger with the maps than without (``ML_development/12-8-26_pyazr_surrogate_bench``);
- the **whitening**: z = L^-1 (u - mu), with mu and L L^T the mean and covariance of a :class:`Reference` in u (u = x
  in the default coordinates).

Training points are z ~ N(0, scale^2) (``scale`` 2.5 by default: the training box reaches well past the posterior);
test points use scale 1 (where the posterior lives).  Every number is drawn from a ``numpy.random.Generator`` with an
explicit seed, so a design is reproducible.  No engine call is made here except to read the objective's names,
bounds and start.
"""
import numpy as np

from ..errors import ParameterError

# the maps of one input, by which of its bounds are finite
_FREE, _BOTH, _LOWER, _UPPER = 0, 1, 2, 3
_EDGE = 1e-12          # a value on a bound is moved inside by this fraction of the interval (or of 1) before mapping


def _kinds(bounds):
    lo = np.array([b[0] for b in bounds], float)
    hi = np.array([b[1] for b in bounds], float)
    kind = np.full(len(lo), _FREE)
    kind[np.isfinite(lo) & np.isfinite(hi)] = _BOTH
    kind[np.isfinite(lo) & ~np.isfinite(hi)] = _LOWER
    kind[~np.isfinite(lo) & np.isfinite(hi)] = _UPPER
    return lo, hi, kind


def to_unbounded(x, lo, hi, kind):
    """u(x) for parameter values ``x`` (..., n) with bounds ``lo``, ``hi`` and map kinds ``kind`` (n): identity,
    atanh between two bounds, log against one.  A value on a bound is moved inside by a relative 1e-12 first."""
    x = np.asarray(x, float)
    u = x.copy()
    b = kind == _BOTH
    if b.any():
        w = hi[b] - lo[b]
        t = np.clip(2.0 * (x[..., b] - lo[b]) / w - 1.0, -1.0 + _EDGE, 1.0 - _EDGE)
        u[..., b] = np.arctanh(t)
    m = kind == _LOWER
    if m.any():
        u[..., m] = np.log(np.maximum(x[..., m] - lo[m], _EDGE * np.maximum(1.0, np.abs(lo[m]))))
    m = kind == _UPPER
    if m.any():
        u[..., m] = -np.log(np.maximum(hi[m] - x[..., m], _EDGE * np.maximum(1.0, np.abs(hi[m]))))
    return u


def from_unbounded(u, lo, hi, kind):
    """x(u), the inverse of :func:`to_unbounded`."""
    u = np.asarray(u, float)
    x = u.copy()
    b = kind == _BOTH
    if b.any():
        x[..., b] = lo[b] + 0.5 * (hi[b] - lo[b]) * (np.tanh(u[..., b]) + 1.0)
    m = kind == _LOWER
    if m.any():
        x[..., m] = lo[m] + np.exp(u[..., m])
    m = kind == _UPPER
    if m.any():
        x[..., m] = hi[m] - np.exp(-u[..., m])
    return x


def dudx(x, lo, hi, kind):
    """du/dx per input at ``x`` (..., n) (the map is diagonal)."""
    x = np.asarray(x, float)
    d = np.ones_like(x)
    b = kind == _BOTH
    if b.any():
        w = hi[b] - lo[b]
        t = np.clip(2.0 * (x[..., b] - lo[b]) / w - 1.0, -1.0 + _EDGE, 1.0 - _EDGE)
        d[..., b] = (2.0 / w) / (1.0 - t * t)
    m = kind == _LOWER
    if m.any():
        d[..., m] = 1.0 / np.maximum(x[..., m] - lo[m], _EDGE * np.maximum(1.0, np.abs(lo[m])))
    m = kind == _UPPER
    if m.any():
        d[..., m] = 1.0 / np.maximum(hi[m] - x[..., m], _EDGE * np.maximum(1.0, np.abs(hi[m])))
    return d


class Reference:
    """The centre and spread the design is whitened with, over all of a session's free parameters.

    Make it with :meth:`from_chain` (draws of an MCMC, the better choice: its spread is the posterior's, bounds and
    non-Gaussian shapes included) or :meth:`from_laplace` (the Gauss-Newton covariance (J^T J)^-1 of the objective's
    rows at a best fit, for a model with no chain yet).  ``names`` are the free parameters' names in the session's
    order; ``mean`` (n) and either ``draws`` (k, n) or ``cov`` (n, n) are in the parameters' own units.
    """

    BUILT_BY = "Reference.from_chain(names, draws) or Reference.from_laplace(objective, x)"

    def __init__(self, names, mean, cov=None, draws=None):
        self.names = [str(n) for n in names]
        self.mean = np.asarray(mean, float).copy()
        self.cov = None if cov is None else np.asarray(cov, float).copy()
        self.draws = None if draws is None else np.asarray(draws, float).copy()
        n = len(self.names)
        if self.mean.shape != (n,):
            raise ParameterError(f"Reference: mean has shape {self.mean.shape}; one value per name ({n}) is needed.")
        if self.cov is None and self.draws is None:
            raise ParameterError("Reference: give cov (n x n) or draws (k x n); use Reference.from_chain or "
                                 "Reference.from_laplace.")
        if self.cov is not None and self.cov.shape != (n, n):
            raise ParameterError(f"Reference: cov has shape {self.cov.shape}; ({n}, {n}) is needed.")
        if self.draws is not None and (self.draws.ndim != 2 or self.draws.shape[1] != n):
            raise ParameterError(f"Reference: draws have shape {self.draws.shape}; (k, {n}) is needed.")

    @classmethod
    def from_chain(cls, names, draws):
        """From posterior draws (k, n), one column per free parameter in ``names``' order."""
        draws = np.asarray(draws, float)
        if draws.ndim != 2 or len(draws) < 2:
            raise ParameterError("Reference.from_chain: draws must be a (k, n) array with k >= 2.")
        return cls(names, draws.mean(axis=0), draws=draws)

    @classmethod
    def from_laplace(cls, objective, x):
        """The Gauss-Newton covariance (J^T J)^-1 of ``objective``'s rows at ``x`` (a best fit), centred on ``x``.
        Raises :class:`pyazr.ParameterError` when J^T J is singular (a parameter the data do not determine)."""
        x = np.asarray(x, float)
        _, jac = objective.residuals_and_jacobian(x)
        h = jac.T @ jac
        try:
            cov = np.linalg.inv(h)
            np.linalg.cholesky(cov)
        except np.linalg.LinAlgError:
            raise ParameterError("Reference.from_laplace: J^T J is singular at x (a free parameter the objective does "
                                 "not determine); fix it, or use Reference.from_chain.") from None
        return cls(objective.names, x, cov=cov)

    def describe(self):
        return {"names": list(self.names), "mean": self.mean.tolist(),
                "source": "chain" if self.draws is not None else "covariance",
                "draws": None if self.draws is None else int(len(self.draws))}


class Design:
    """The emulated inputs, their coordinates and the whitened sampling of training points.

    Parameters
    ----------
    objective : the session's :class:`pyazr.Objective` (``session.objective()``): names, bounds of the free vector.
    reference : a :class:`Reference` over the same free parameters (same names, same order).
    inputs : names of the free parameters the surrogate varies; ``None`` = all of them.  The others are held at the
        reference mean.
    scale : the spread of training points in whitened units (z ~ N(0, scale^2)); 2.5 by default.
    seed : the seed of :meth:`points` when no seed is given there.
    coordinates : ``"parameters"`` (default: the parameters themselves, points outside the bounds drawn again) or
        ``"unbounded"`` (``atanh`` / ``log`` maps of the bounded inputs).
    """

    BUILT_BY = "pyazr.surrogate.Design(objective, reference, inputs=None, scale=2.5, seed=0, coordinates='parameters')"
    COORDINATES = ("parameters", "unbounded")
    MIN_ACCEPTANCE = 1e-3      # points(): below this fraction of draws inside the bounds, give up

    def __init__(self, objective, reference, inputs=None, scale=2.5, seed=0, coordinates="parameters"):
        if coordinates not in self.COORDINATES:
            raise ParameterError(f"Design: coordinates must be one of {self.COORDINATES}, not {coordinates!r}.")
        self.coordinates = coordinates
        names = list(objective.names)
        if list(reference.names) != names:
            raise ParameterError("Design: the reference's names differ from the objective's free parameters "
                                 f"({reference.names[:3]}... vs {names[:3]}...); build the reference on this session.")
        inputs = names if inputs is None else [str(n) for n in inputs]
        missing = [n for n in inputs if n not in names]
        if missing or len(set(inputs)) != len(inputs) or not inputs:
            raise ParameterError(f"Design: inputs must be distinct free parameters of the session; not free: {missing}. "
                                 f"Free: {names}.")
        self.names = names                                     # every free parameter, session order
        self.inputs = [n for n in names if n in inputs]        # emulated ones, session order
        self.index = np.array([names.index(n) for n in self.inputs], int)
        self.bounds_all = [tuple(map(float, b)) for b in objective.bounds]
        self.lo, self.hi, self.kind = _kinds([self.bounds_all[i] for i in self.index])
        if coordinates == "parameters":
            self.kind = np.full(len(self.index), _FREE)        # bounds kept (inside, points), no map
        self.scale = float(scale)
        self.seed = int(seed)
        self.center = reference.mean.copy()                    # the full vector the fixed parameters keep
        if reference.draws is not None:
            u = to_unbounded(reference.draws[:, self.index], self.lo, self.hi, self.kind)
            self.mu = u.mean(axis=0)
            cu = np.atleast_2d(np.cov(u.T))
        else:
            xi = reference.mean[self.index]
            d = dudx(xi, self.lo, self.hi, self.kind)
            self.mu = to_unbounded(xi, self.lo, self.hi, self.kind)
            cu = d[:, None] * reference.cov[np.ix_(self.index, self.index)] * d[None, :]
        try:
            self.L = np.linalg.cholesky(cu)
        except np.linalg.LinAlgError:
            raise ParameterError("Design: the reference covariance of the inputs is not positive definite; drop the "
                                 "inputs it does not determine, or use more draws.") from None
        self.Li = np.linalg.inv(self.L)
        self.reference = reference.describe()

    # --- maps between the surrogate's vector (the inputs), the full free vector and z ---
    def full(self, xin):
        """Full free vectors (..., n_free) from input vectors (..., n_inputs): the others at the reference mean."""
        xin = np.asarray(xin, float)
        out = np.broadcast_to(self.center, xin.shape[:-1] + (len(self.names),)).copy()
        out[..., self.index] = xin
        return out

    def inputs_of(self, x):
        """The input columns of full free vectors ``x`` (..., n_free)."""
        return np.asarray(x, float)[..., self.index]

    def z_of(self, xin):
        """Whitened coordinates z (..., d) of input vectors (..., d)."""
        u = to_unbounded(xin, self.lo, self.hi, self.kind)
        return (u - self.mu) @ self.Li.T

    def x_of(self, z):
        """Input vectors from whitened coordinates."""
        u = self.mu + np.asarray(z, float) @ self.L.T
        return from_unbounded(u, self.lo, self.hi, self.kind)

    def dz_dx(self, xin):
        """dz/dx (d, d) at one input vector."""
        return self.Li * dudx(np.asarray(xin, float), self.lo, self.hi, self.kind)[None, :]

    def inside(self, xin):
        """True where input vectors (..., d) lie strictly inside the inputs' bounds."""
        xin = np.asarray(xin, float)
        return np.all((xin > self.lo) & (xin < self.hi), axis=-1)

    def points(self, n, scale=None, seed=None):
        """``n`` full free vectors drawn at z ~ N(0, scale^2) (``scale`` default: the design's), reproducible from
        ``seed`` (default: the design's seed).  In the default coordinates a draw outside the inputs' bounds is
        replaced by the next one inside; raises :class:`pyazr.ParameterError` when fewer than 1 in 1000 draws lie
        inside (a reference far from the bounds' interior, or a scale too large for them)."""
        rng = np.random.default_rng(self.seed if seed is None else seed)
        s = self.scale if scale is None else float(scale)
        n, d = int(n), len(self.inputs)
        if self.coordinates == "unbounded":
            return self.full(self.x_of(s * rng.standard_normal((n, d))))
        kept, drawn, have = [], 0, 0
        while have < n:
            k = max(2 * (n - have), 64)
            x = self.x_of(s * rng.standard_normal((k, d)))
            drawn += k
            x = x[self.inside(x)]
            kept.append(x)
            have += len(x)
            if drawn >= 1000 and have < self.MIN_ACCEPTANCE * drawn:
                raise ParameterError(f"Design.points: only {have} of {drawn} draws at scale {s:g} lie inside the inputs' "
                                     "bounds; use a smaller scale, a reference inside the bounds, or "
                                     "coordinates='unbounded'.")
        return self.full(np.concatenate(kept)[:n])

    def state(self):
        """The arrays that rebuild this design (for saving)."""
        return {"index": self.index, "lo": self.lo, "hi": self.hi, "kind": self.kind, "mu": self.mu, "L": self.L,
                "center": self.center}

    @classmethod
    def from_state(cls, names, inputs, bounds_all, scale, seed, reference, arrays, coordinates="parameters"):
        d = cls.__new__(cls)
        d.coordinates = coordinates
        d.names, d.inputs, d.bounds_all = list(names), list(inputs), [tuple(b) for b in bounds_all]
        d.scale, d.seed, d.reference = float(scale), int(seed), reference
        d.index = np.asarray(arrays["index"], int)
        d.lo, d.hi, d.kind = (np.asarray(arrays[k], float) for k in ("lo", "hi", "kind"))
        d.kind = d.kind.astype(int)
        d.mu, d.L, d.center = (np.asarray(arrays[k], float) for k in ("mu", "L", "center"))
        d.Li = np.linalg.inv(d.L)
        return d

    def describe(self):
        maps = {_FREE: "identity", _BOTH: "atanh", _LOWER: "log (lower bound)", _UPPER: "log (upper bound)"}
        return {"inputs": list(self.inputs), "fixed": [n for n in self.names if n not in self.inputs],
                "coordinates": self.coordinates, "maps": [maps[int(k)] for k in self.kind], "scale": self.scale,
                "seed": self.seed,
                "reference": self.reference}
