"""The Oak Ridge (ORELA) time-of-flight resolution function of SAMMY, written as a table the engine reads.

SAMMY describes the resolution of an ORELA measurement as the convolution, in flight time, of four components (SAMMY
manual, ORNL/TM-9179, chapter "Experimental conditions", section "Oak Ridge Resolution Function (ORR)"; input: the
``ORRES`` lines of the parameter file, card set 9).  This module computes that function from the same parameters and
writes it in SAMMY's user-defined-resolution (UDR) format, which the engine folds through the ``udr`` field of a
``detector`` record (``docs/source/user_guide/experimental_effects.rst``): nothing in the engine is specific to ORELA.

Components (manual subsection "Individual components of the ORR resolution function"; time t in ns, length l in mm):

1. **Electron burst**: a square of width p, ``I1(t) = 1/p`` on 0 < t < p (``burst``).
2. **Neutron source**, one of
   a. water moderator (:class:`WaterModerator`): ``I2a(l) = l^m exp(-l/Lambda) / (m! Lambda^(m+1))``, a chi-square
      distribution of 2(m+1) degrees of freedom in the flight-path length, ``Lambda = L0 + L1 ln E + L2 ln^2 E`` (mm, E
      in eV), m an integer from 1 to 10;
   b. tantalum target (:class:`TantalumTarget`): ``u(l) + v(l)`` on x1 < l < x2, ``u(l) + w(l)`` on x2 < l < x3,
      ``w(l)`` beyond x3, zero below x1, with ``u = exp(-a^2 (l - x0)^2)``, ``v = alpha (l/x2) exp(-w (l - x2))`` and
      ``w = alpha exp(-w (l - x2))``, normalised to one (the height of u: :class:`TantalumTarget`, ``u_height``).
3. **Channel width**: a square of width c, which may differ between energy regions (``channel``).
4. **Detector**, one of
   a. NE110 (:class:`Ne110Detector`): ``I4a(l) ~ exp(-lambda sigma(E) l)`` on 0 < l < delta (thickness delta);
   b. lithium glass (:class:`LithiumGlassDetector`): ``I4b(t) = D g`` on 0 < t < d and ``D exp(-f (t - d))`` beyond.

A distribution in length becomes one in time with ``l = b t``, ``b = sqrt(2E/m_n)`` the neutron's velocity at the
nominal energy (manual subsection "Converting length to time dependence"): x_i = x_i'/b, d = delta/b,
f = lambda sigma b, a = b/Lambda.

The convolution (manual subsection "Convolution of the components"; the manual gives its form, not its coefficients)
is done here as follows.  Burst, channel and detector are convolved in closed form: the n-fold antiderivative A_n of
the detector function is elementary, and a convolution with a square of width w is the difference
``[A(t) - A(t - w)]/w`` of the next antiderivative.  The source distribution is then convolved numerically (Gauss-
Legendre panels that end at every breakpoint of either factor and at marks along each exponential scale).  The table
holds the averages of the function over the cells of a uniform grid, from differences of its cumulative distribution,
so that its integral and mean are those of the function whatever the grid.

SAMMY displaces the function by its mean delay <t>, which it takes as part of the flight time: use ``centred yes`` in
the ``udr`` field (the engine re-centres each tabulated function on its centroid) with ``burst 0 ns channel 0 ns``
(both are already in the table).

Not implemented, and refused rather than approximated:

- the "old" form of the ``ORRES`` lines (a detector line directly after one ``WATER`` line, detector times in
  microseconds), in :func:`from_sammy_cards`;
- parameter uncertainties and fit flags of the ``ORRES`` lines are read and dropped: the table is of fixed
  parameters (no resolution parameter is fitted through a UDR table);
- neutrons from the tantalum target and the water moderator together (SAMMY does not model the mixture either).

SAMMY's RPI, GELINA and n_TOF resolution functions (card set 14) are another function and are not this module's.
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Optional, Sequence, Tuple, Union

import numpy as np

from .errors import DomainError

__all__ = ["OrelaResolution", "WaterModerator", "TantalumTarget", "Ne110Detector", "LithiumGlassDetector",
           "from_sammy_cards", "neutron_velocity", "SAMMY_NE110_CROSS_SECTION", "SAMMY_NE110_DENSITY"]

NEUTRON_REST_ENERGY_EV = 939.56542052e6       # CODATA 2018
SPEED_OF_LIGHT_MM_PER_US = 299792.458
#: SAMMY's default moderation distance of the ORELA water moderator, Lambda0, Lambda1, Lambda2 in mm (its values when
#: the ``WATER`` line gives Lambda0 = 0).
WATER_DEFAULT_LAMBDA = (3.614, -0.089, 0.037)
#: SAMMY's built-in total cross section of the NE110 detector material, (energy in eV, barns per molecule): the 17
#: points it uses when the ``NE110`` line gives none, with its density 0.0047 molecules/(mm b).  Copied unchanged
#: from SAMMY 8.2 (subroutine Reador, arrays Ene110 and Sne110), Copyright 2020 UT-Battelle, LLC, under the SAMMY 8.2
#: open source license, whose text is ``pyazr/data/SAMMY-LICENSE.txt``; put into Python form for AZURE2 by
#: R. J. deBoer, University of Notre Dame, 2026.
SAMMY_NE110_DENSITY = 0.0047
SAMMY_NE110_CROSS_SECTION = (
    (10.0, 27.200), (1000.0, 27.17), (2000.0, 27.02), (5000.0, 26.60), (10000.0, 25.91), (20000.0, 24.69),
    (50000.0, 21.77), (100000.0, 18.51), (200000.0, 14.80), (300000.0, 11.999), (400000.0, 11.24), (700000.0, 8.72),
    (1000000.0, 7.28), (2000000.0, 4.89), (5000000.0, 3.02), (10000000.0, 2.22), (20000000.0, 2.03))
_TAIL = 23.0                                  # an exponential tail is cut at exp(-23) = 1e-10
_SCALE_MARKS = np.array([0.5, 1.0, 2.0, 3.5, 5.5, 8.0, 11.0, 15.0, 19.0, _TAIL])
_GL_X, _GL_W = np.polynomial.legendre.leggauss(10)
_GL_X = 0.5 * (1.0 + _GL_X)
_GL_W = 0.5 * _GL_W


def _refuse(what, allowed, fix):
    raise DomainError(f"{what}; allowed: {allowed}; {fix}", what=what, allowed=allowed, fix=fix)


def neutron_velocity(energy_eV, relativistic=False):
    """The neutron's velocity in mm/microsecond at a laboratory kinetic energy in eV: ``sqrt(2E/m)`` as SAMMY uses
    (the default), or the relativistic velocity."""
    x = np.asarray(energy_eV, float) / NEUTRON_REST_ENERGY_EV
    if relativistic:
        return SPEED_OF_LIGHT_MM_PER_US * np.sqrt(x * (2.0 + x)) / (1.0 + x)
    return SPEED_OF_LIGHT_MM_PER_US * np.sqrt(2.0 * x)


def _phi(n, x):
    """phi_n(x) = sum_k (-x)^k / (k + n)!  for n = 1, 2, 3: (1 - e^-x)/x, (x - 1 + e^-x)/x^2,
    (x^2/2 - x + 1 - e^-x)/x^3, without the cancellation of those forms at small x."""
    x = np.asarray(x, float)
    small = np.abs(x) < 0.5
    xs = np.where(small, x, 0.0)
    series = np.zeros_like(x)
    term = np.full_like(x, 1.0 / math.factorial(n))
    for k in range(24):
        series += term
        term = -term * xs / (k + n + 1)
    xl = np.where(small, 1.0, x)
    value = -np.expm1(-xl) / xl
    for j in range(1, n):
        value = (1.0 / math.factorial(j) - value) / xl
    return np.where(small, series, value)


def _log_polynomial(coefficients, energy_eV):
    c0, c1, c2 = coefficients
    y = math.log(energy_eV)
    return c0 + y * (c1 + c2 * y)


@dataclass(frozen=True)
class WaterModerator:
    """The ORELA water moderator (component 2a): the moderation distance ``Lambda = lambda0 + lambda1 ln E +
    lambda2 ln^2 E`` in mm (E in eV) and the integer ``m`` (1 to 10) of the chi-square distribution with 2(m+1)
    degrees of freedom.  The defaults are SAMMY's."""
    lambda0: float = WATER_DEFAULT_LAMBDA[0]
    lambda1: float = WATER_DEFAULT_LAMBDA[1]
    lambda2: float = WATER_DEFAULT_LAMBDA[2]
    m: int = 4

    def __post_init__(self):
        if int(self.m) != self.m or not 1 <= self.m <= 10:
            _refuse(f"water moderator: m = {self.m!r}", "an integer from 1 to 10", "SAMMY's default is 4")

    def _at(self, energy_eV, b):
        lam = _log_polynomial((self.lambda0, self.lambda1, self.lambda2), energy_eV)
        if not lam > 0.0:
            _refuse(f"water moderator: Lambda = {lam:g} mm at {energy_eV:g} eV", "a positive moderation distance",
                    "check lambda0, lambda1, lambda2 (mm, with ln E of E in eV)")
        return _Water(b / lam, int(self.m))


class _Water:
    def __init__(self, a, m):
        self.a, self.m = a, m
        self.lo, self.hi = 0.0, (26.0 + 3.0 * m) / a
        marks = np.array([0.5, 1, 2, 3, 4.5, 6, 8, 10, 13, 16, 20, 25, 31, 38, 47]) / a
        self.marks = marks[marks < self.hi]
        self.mean = (m + 1.0) / a
        self._log_norm = math.log(a) - math.lgamma(m + 1.0)

    def pdf(self, s):
        x = self.a * np.clip(s, 1e-300, None)
        return np.where((s > 0.0) & (s <= self.hi), np.exp(self._log_norm + self.m * np.log(x) - x), 0.0)


@dataclass(frozen=True)
class TantalumTarget:
    """The ORELA tantalum target (component 2b), SAMMY's ``TANTA`` lines: ``a`` (1/mm, the Gaussian's inverse width;
    0 for a flat u), ``w`` (1/mm, the exponential's slope), ``x1 <= x2 <= x3`` and ``x0`` (mm), ``alpha`` (the
    strength of the exponential pieces relative to the Gaussian).

    ``u_height``: ``"manual"`` (the default) is the manual's equation, u of unit height at x0.  ``"sammy"`` divides u
    by ``a (x3 - x1)`` (for a > 0): the weight that SAMMY's own convolution gives the Gaussian piece, found by
    comparing with the total function its program SAMORT lists (docs/upgrade/orela_resolution.md, section 4).  The
    two differ by that factor in the strength of u relative to the exponential pieces; parameters fitted with SAMMY
    describe the second."""
    a: float
    w: float
    x1: float
    x2: float
    x3: float
    x0: float
    alpha: float
    u_height: str = "manual"

    def __post_init__(self):
        if not (0.0 <= self.x1 <= self.x2 <= self.x3):
            _refuse(f"tantalum target: x1, x2, x3 = {self.x1!r}, {self.x2!r}, {self.x3!r}", "0 <= x1 <= x2 <= x3 (mm)",
                    "order them (SAMMY raises x2 to x1 and x3 to x2 silently)")
        if self.a < 0.0 or self.alpha < 0.0 or self.w < 0.0:
            _refuse(f"tantalum target: a, w, alpha = {self.a!r}, {self.w!r}, {self.alpha!r}", "non-negative values",
                    "check the TANTA lines")
        if self.alpha > 0.0 and not self.w > 0.0:
            _refuse("tantalum target: alpha > 0 with w = 0", "w > 0 when alpha > 0",
                    "give the exponential's slope w (1/mm)")
        if self.u_height not in ("manual", "sammy"):
            _refuse(f"tantalum target: u_height = {self.u_height!r}", '"manual" or "sammy"', "see TantalumTarget")
        if self.alpha == 0.0 and self.x1 == self.x3:
            _refuse("tantalum target: alpha = 0 and x1 = x3 leave no distribution", "alpha > 0 or x1 < x3",
                    "check the TANTA lines")

    def _at(self, energy_eV, b):
        a, x1, x3 = self.a * b, self.x1 / b, self.x3 / b
        height = 1.0 / (a * (x3 - x1)) if self.u_height == "sammy" and a > 0.0 and x3 > x1 else 1.0
        return _Tantalum(a, self.w * b, x1, self.x2 / b, x3, self.x0 / b, self.alpha, height)


class _Tantalum:
    def __init__(self, a, w, x1, x2, x3, x0, alpha, height=1.0):
        self.a, self.w, self.x1, self.x2, self.x3, self.x0, self.alpha = a, w, x1, x2, x3, x0, alpha
        self.height = height
        self.lo = x1
        self.hi = max(x3, x2 + _TAIL / w) if alpha > 0.0 else x3
        marks = [x1, x2, x3]
        if a > 0.0:
            marks += [x0 + k / a for k in (-3, -2, -1, -0.5, 0, 0.5, 1, 2, 3)]
        if alpha > 0.0:
            marks += list(x2 + _SCALE_MARKS / w) + list(x3 + _SCALE_MARKS / w)
        marks = np.unique(np.array(marks))
        self.marks = marks[(marks > self.lo) & (marks < self.hi)]
        if x3 > x1:  # the integral of u over (x1, x3)
            norm = (x3 - x1) if a == 0.0 else \
                height * 0.5 * math.sqrt(math.pi) / a * (math.erf(a * (x3 - x0)) - math.erf(a * (x1 - x0)))
        else:
            norm = 0.0
        if alpha > 0.0:  # v over (x1, x2) and w over (x2, infinity)
            if x2 > x1:
                norm += alpha * ((1.0 + w * x1) * math.exp(w * (x2 - x1)) - (1.0 + w * x2)) / (w * w * x2)
            norm += alpha / w
        self.norm = norm
        lo, hi = np.array([self.lo]), np.array([self.hi])
        self.mean = float(_panels(lambda s, _row: s * self.pdf(s), lo, hi, self.marks[None, :])[0])

    def pdf(self, s):
        s = np.asarray(s, float)
        value = np.zeros_like(s)
        inside = (s >= self.x1) & (s <= self.x3)
        if self.x3 > self.x1:
            value = np.where(inside, self.height * np.exp(-(self.a * (s - self.x0)) ** 2), 0.0)
        if self.alpha > 0.0:
            tail = self.alpha * np.exp(-self.w * np.clip(s - self.x2, -700.0 / self.w, _TAIL * 2.0 / self.w))
            if self.x2 > 0.0:
                value = value + np.where((s >= self.x1) & (s <= self.x2), tail * s / self.x2, 0.0)
            value = value + np.where((s > self.x2) & (s <= self.hi), tail, 0.0)
        return value / self.norm


@dataclass(frozen=True)
class Ne110Detector:
    """The NE110 recoil-proton detector (component 4a): ``thickness`` delta in mm, ``density`` lambda in molecules
    per mm-barn (0.0047 for NE110) and ``cross_section``, the total cross section of the detector material as
    (energy in eV, barns) points, linear between them and continued along the first or last segment outside them
    (as SAMMY does).  Without ``cross_section``: SAMMY's built-in table, :data:`SAMMY_NE110_CROSS_SECTION`."""
    thickness: float
    cross_section: Optional[Sequence[Tuple[float, float]]] = None
    density: float = SAMMY_NE110_DENSITY

    def __post_init__(self):
        if self.cross_section is None:
            object.__setattr__(self, "cross_section", SAMMY_NE110_CROSS_SECTION)
        if len(self.cross_section) < 2:
            _refuse("NE110 detector with fewer than two points of its total cross section",
                    "cross_section=[(energy_eV, barns), ...] of at least two points, ascending in energy, or none "
                    "for SAMMY's built-in table",
                    "give the total cross section of the detector material (CH_1.104 for NE110), or leave it out")
        e = [float(p[0]) for p in self.cross_section]
        if any(e2 <= e1 for e1, e2 in zip(e, e[1:])):
            _refuse("NE110 detector: the energies of cross_section are not ascending", "ascending energies in eV",
                    "sort the points")
        if not self.thickness > 0.0 or not self.density > 0.0:
            _refuse(f"NE110 detector: thickness {self.thickness!r} mm, density {self.density!r} /(mm b)",
                    "positive values", "leave the detector out for no detector component")

    def _at(self, energy_eV, b):
        e = np.array([p[0] for p in self.cross_section], float)
        sig = np.array([p[1] for p in self.cross_section], float)
        i = int(np.clip(np.searchsorted(e, energy_eV, side="right") - 1, 0, len(e) - 2))
        sigma = sig[i] + (sig[i + 1] - sig[i]) * (energy_eV - e[i]) / (e[i + 1] - e[i])
        if sigma < 0.0:
            _refuse(f"NE110 detector: the cross section continued to {energy_eV:g} eV is {sigma:g} b",
                    "a non-negative cross section", "extend cross_section to cover the energies of the table")
        return _Ne110(self.thickness / b, self.density * sigma * b)


class _Ne110:
    """D exp(-f u) on (0, d): A_n(u) = D u^n phi_n(f u) up to d, the polynomial continuation of a finished
    distribution beyond."""

    def __init__(self, d, f):
        self.d, self.f = d, f
        self.breaks, self.rate, self.tail = [0.0, d], f, d
        self.amp = 1.0 / (d * float(_phi(1, f * d)))
        x = f * d
        self.mean = 0.5 * d if x < 1e-8 else 1.0 / f - d * math.exp(-x) / (-math.expm1(-x))

    def anti(self, n, u):
        v = np.clip(u, 0.0, self.d)
        if n == 0:
            return np.where((u >= 0.0) & (u <= self.d), self.amp * np.exp(-self.f * v), 0.0)
        inside = [self.amp * v ** k * _phi(k, self.f * v) for k in range(1, n + 1)]
        over = np.clip(u - self.d, 0.0, None)
        value = inside[-1]
        for k in range(1, n):       # A_n(u > d) = sum_k A_(n-k)(d) over^k / k!, with A_1(d) = 1 exactly
            value = value + inside[n - k - 1] * over ** k / math.factorial(k)
        return value


@dataclass(frozen=True)
class LithiumGlassDetector:
    """The lithium-glass detector (component 4b): ``d`` in ns, ``f`` in 1/ns and the dimensionless ``g``.  ``d`` or
    ``f`` may be three coefficients (c0, c1, c2) of ``c0 + c1 ln E + c2 ln^2 E`` (E in eV), SAMMY's option of an
    energy-dependent d or f (a value of -1 on its ``LITHI`` line)."""
    d: Union[float, Tuple[float, float, float]]
    f: Union[float, Tuple[float, float, float]]
    g: float

    def _at(self, energy_eV, b):
        d = _log_polynomial(self.d, energy_eV) if isinstance(self.d, (tuple, list)) else float(self.d)
        f = _log_polynomial(self.f, energy_eV) if isinstance(self.f, (tuple, list)) else float(self.f)
        if not f > 0.0 or d < 0.0 or self.g < 0.0:
            _refuse(f"lithium-glass detector: d = {d:g} ns, f = {f:g} /ns, g = {self.g:g} at {energy_eV:g} eV",
                    "f > 0, d >= 0, g >= 0", "check the LITHI lines (SAMMY refuses f = 0 as well)")
        return _Lithium(d * 1.0e-3, f * 1.0e3, float(self.g))


class _Lithium:
    """D g on (0, d), D exp(-f (u - d)) beyond, D = f / (1 + g f d)."""

    def __init__(self, d, f, g):
        self.d, self.f, self.g = d, f, g
        self.amp = f / (1.0 + g * f * d)
        self.breaks, self.rate, self.tail = [0.0, d], f, d + _TAIL / f
        self.mean = (0.5 * g * f * d * f * d + 1.0 + f * d) / (f * (1.0 + g * f * d))

    def anti(self, n, u):
        d, f, g, amp = self.d, self.f, self.g, self.amp
        v = np.clip(u, 0.0, d)
        over = np.clip(u - d, 0.0, None)
        if n == 0:
            return np.where(u > d, amp * np.exp(-f * over), np.where(u >= 0.0, amp * g, 0.0))
        value = amp * g * v ** n / math.factorial(n)   # the flat part, continued as a polynomial beyond d
        for k in range(1, n):
            value = value + amp * g * d ** (n - k) / math.factorial(n - k) * over ** k / math.factorial(k)
        return value + amp * over ** n * _phi(n, f * over)


class _NoDetector:
    """A delta function at zero delay: its antiderivatives are the step, the ramp and half the squared ramp."""
    breaks, rate, tail, mean = [0.0], 0.0, 0.0, 0.0

    @staticmethod
    def anti(n, u):
        r = np.clip(u, 0.0, None)
        return (np.asarray(u) >= 0.0).astype(float) if n == 1 else r ** (n - 1) / math.factorial(n - 1)


def _panels(fun, lo, hi, marks):
    """The integrals of ``fun(x, row)`` over [lo, hi], one per row (arrays of n), by Gauss-Legendre on the panels
    between the ``marks`` (n by k) that fall inside; ``row`` is the index of each x's row."""
    lo = np.asarray(lo, float)
    hi = np.maximum(np.asarray(hi, float), lo)
    edges = np.concatenate([lo[:, None], np.broadcast_to(marks, (len(lo), marks.shape[-1])), hi[:, None]], axis=1)
    edges = np.sort(np.clip(edges, lo[:, None], hi[:, None]), axis=1)
    width = np.diff(edges, axis=1)
    row, col = np.nonzero(width > 0.0)
    if len(row) == 0:
        return np.zeros(len(lo))
    w = width[row, col][:, None]
    x = edges[row, col][:, None] + w * _GL_X
    values = np.sum(fun(x, row[:, None]) * _GL_W * w, axis=1)
    return np.bincount(row, weights=values, minlength=len(lo))


class _Kernel:
    """The resolution function at one energy: burst, channel and detector in closed form (``_response``), the source
    distribution folded in numerically."""

    def __init__(self, widths, source, detector):
        self.widths = [w for w in widths if w > 0.0]
        self.source = source
        self.detector = detector if detector is not None else _NoDetector()
        if not self.widths and detector is None and source is None:
            _refuse("an ORELA resolution with no component", "a burst, a channel width, a source or a detector",
                    "give at least one")
        self._offsets = [(sum(c), (-1.0) ** len(c)) for r in range(len(self.widths) + 1)
                         for c in itertools.combinations(self.widths, r)]
        self._scale = float(np.prod(self.widths)) if self.widths else 1.0
        det = self.detector
        self.response_hi = sum(self.widths) + det.tail
        marks = [o + b for o, _ in self._offsets for b in det.breaks]
        if det.rate > 0.0:
            marks += [m + k / det.rate for m in list(marks) for k in _SCALE_MARKS]
        marks = np.unique(np.array(marks))
        self._marks = marks[(marks >= 0.0) & (marks <= self.response_hi)]
        self.hi = self.response_hi + (source.hi if source is not None else 0.0)
        self.lo = source.lo if source is not None else 0.0
        self.mean = 0.5 * sum(self.widths) + det.mean + (source.mean if source is not None else 0.0)
        self._delta = not self.widths and detector is None   # burst, channel and detector together are a delta

    def _response(self, order, u):
        """Burst * channel * detector (order 0) or its cumulative distribution (order 1) at the delay u."""
        n = len(self.widths) + order
        return sum(sign * self.detector.anti(n, u - offset) for offset, sign in self._offsets) / self._scale

    def _fold(self, order, t):
        t = np.atleast_1d(np.asarray(t, float))
        src = self.source
        if src is None:
            return self._response(order, t)
        if self._delta and order == 0:
            return src.pdf(t)
        marks = np.concatenate([np.broadcast_to(src.marks, (len(t), len(src.marks))), t[:, None] - self._marks], axis=1)
        lo = np.full(len(t), src.lo) if order == 1 else np.maximum(src.lo, t - self.response_hi)
        return _panels(lambda s, row: src.pdf(s) * self._response(order, t[row] - s), lo, np.minimum(src.hi, t), marks)

    def density(self, t):
        return self._fold(0, t)

    def cumulative(self, t):
        return self._fold(1, t)


@dataclass(frozen=True)
class OrelaResolution:
    """SAMMY's ORELA resolution function (module docstring) from its ``ORRES`` parameters.

    ``burst``: the width p of the square electron burst, ns (0: none).  ``channel``: the time-of-flight channel width
    c in ns, one number or ``[(energy_max_eV, width_ns), ...]`` ascending in energy -- a point at E takes the width of
    the first row with E <= energy_max, the last row above them all (SAMMY's ``CHANN`` lines).  ``source``: a
    :class:`WaterModerator`, a :class:`TantalumTarget` or None.  ``detector``: an :class:`Ne110Detector`, a
    :class:`LithiumGlassDetector` or None.  ``relativistic``: use the relativistic velocity to turn lengths into
    times (SAMMY uses sqrt(2E/m), the default; the two differ by 0.75 E/m_n).

    Delays are in microseconds and densities per microsecond, energies in eV (the units of a UDR file).
    """
    burst: float = 0.0
    channel: Union[float, Sequence[Tuple[float, float]]] = 0.0
    source: Union[WaterModerator, TantalumTarget, None] = None
    detector: Union[Ne110Detector, LithiumGlassDetector, None] = None
    relativistic: bool = False

    def __post_init__(self):
        rows = self._channel_rows()
        if self.burst < 0.0 or any(w < 0.0 for _, w in rows):
            _refuse(f"burst {self.burst!r} ns, channel {self.channel!r}", "non-negative widths in ns",
                    "a logarithmic binning (n bins per decade) is the udr field's own negative channel value")
        if any(e2 <= e1 for (e1, _), (e2, _) in zip(rows, rows[1:])):
            _refuse("channel: the energies of the rows are not ascending", "[(energy_max_eV, width_ns), ...] ascending",
                    "sort the rows")
        if self.burst == 0.0 and all(w == 0.0 for _, w in rows) and self.source is None and self.detector is None:
            _refuse("an ORELA resolution with no component", "a burst, a channel width, a source or a detector",
                    "give at least one")

    def _channel_rows(self):
        if isinstance(self.channel, (int, float)):
            return [(math.inf, float(self.channel))]
        return [(float(e), float(w)) for e, w in self.channel]

    def channel_width(self, energy_eV):
        """The channel width in ns at an energy."""
        rows = self._channel_rows()
        return next((w for e, w in rows if energy_eV <= e), rows[-1][1])

    def _kernel(self, energy_eV):
        if not energy_eV > 0.0:
            _refuse(f"energy {energy_eV!r} eV", "a positive laboratory neutron energy in eV", "")
        b = float(neutron_velocity(energy_eV, self.relativistic))
        return _Kernel([self.burst * 1.0e-3, self.channel_width(energy_eV) * 1.0e-3],
                       self.source._at(energy_eV, b) if self.source is not None else None,
                       self.detector._at(energy_eV, b) if self.detector is not None else None)

    def density(self, energy_eV, delay_us):
        """The resolution function I(tau) (per microsecond) at delays tau (microseconds) after the true flight time,
        for a neutron of the given energy: zero below tau = 0, unit integral, not centred."""
        return self._kernel(energy_eV).density(delay_us)

    def cumulative(self, energy_eV, delay_us):
        """The integral of :meth:`density` from zero to each delay."""
        return self._kernel(energy_eV).cumulative(delay_us)

    def mean(self, energy_eV):
        """The mean delay <t> in microseconds, the sum of the components' means (p/2, c/2, (m+1)/a for the water
        moderator, the detector's closed form, the tantalum target's by quadrature): the displacement SAMMY applies
        and ``centred yes`` removes."""
        return self._kernel(energy_eV).mean

    def support(self, energy_eV):
        """The largest delay tabulated at an energy, microseconds (exponential tails are cut at exp(-23))."""
        return self._kernel(energy_eV).hi

    def table(self, energy_eV, points=1001):
        """The function at one energy as a UDR block: ``(delay, density)`` on ``points`` uniform delays from one
        step below zero to one step above the support, each value the average of the function over its cell."""
        if int(points) != points or points < 8:
            _refuse(f"points = {points!r}", "an integer of at least 8", "1001 resolves most functions")
        kernel = self._kernel(energy_eV)
        step = kernel.hi / (points - 3)
        delay = (np.arange(points) - 1.0) * step
        edges = (np.arange(points + 1) - 1.5) * step
        return delay, np.clip(np.diff(kernel.cumulative(edges)) / step, 0.0, None)

    def in_energy(self, energy_eV, flight_path_m, points=1001, centred=True):
        """The function over the TRUE neutron energy for a point at the nominal ``energy_eV``: ``(energy, density per
        eV)``, ascending in energy.  A delay tau maps to the true flight time ``t(E0) - (tau - <t>)`` over
        ``flight_path_m`` (``centred=False``: without <t>, the function as it is tabulated)."""
        delay, r = self.table(energy_eV, points)
        path = flight_path_m * 1.0e3
        true_time = path / float(neutron_velocity(energy_eV, self.relativistic)) - delay
        if centred:
            true_time = true_time + float(np.sum(delay * r) / np.sum(r))
        beta = path / (true_time * SPEED_OF_LIGHT_MM_PER_US)
        if self.relativistic:
            gamma = 1.0 / np.sqrt(1.0 - beta * beta)
            energy = NEUTRON_REST_ENERGY_EV * beta * beta * gamma * gamma / (1.0 + gamma)
            jacobian = true_time / (NEUTRON_REST_ENERGY_EV * gamma ** 3 * beta * beta)
        else:
            energy = 0.5 * NEUTRON_REST_ENERGY_EV * beta * beta
            jacobian = true_time / (2.0 * energy)
        return energy, r * jacobian

    def energies(self, energy_min_eV, energy_max_eV, per_decade=40):
        """Energies for a UDR file: ``per_decade`` per decade, logarithmic, from ``energy_min_eV`` to
        ``energy_max_eV``, with each boundary between two channel widths inside the range added as a pair of energies
        on its two sides (the engine interpolates linearly between neighbouring blocks, which must not span a step)."""
        if not 0.0 < energy_min_eV < energy_max_eV:
            _refuse(f"energies from {energy_min_eV!r} to {energy_max_eV!r} eV", "0 < energy_min_eV < energy_max_eV", "")
        n = max(2, int(math.ceil(per_decade * math.log10(energy_max_eV / energy_min_eV))) + 1)
        grid = list(np.geomspace(energy_min_eV, energy_max_eV, n))
        for boundary, _ in self._channel_rows()[:-1]:
            if energy_min_eV < boundary < energy_max_eV:
                grid += [boundary, boundary * (1.0 + 1.0e-9)]
        return np.unique(np.array(grid))

    def interpolation_error(self, energies_eV, points=1001):
        """What the engine's interpolation between neighbouring blocks costs: for each pair of consecutive energies,
        the integral of |interpolated - computed| at the energy halfway (0 = none, 2 = disjoint functions).  The
        engine averages the two blocks node by node, delays and densities alike."""
        energies = np.asarray(energies_eV, float)
        tables = [self.table(e, points) for e in energies]
        errors = []
        for (e1, (t1, r1)), (e2, (t2, r2)) in zip(zip(energies, tables), zip(energies[1:], tables[1:])):
            if self.channel_width(e1) != self.channel_width(e2):   # blocks on the two sides of a step
                errors.append(0.0)
                continue
            t, r = 0.5 * (t1 + t2), 0.5 * (r1 + r2)
            tm, rm = self.table(0.5 * (e1 + e2), points)
            errors.append(float(np.sum(np.abs(r - np.interp(t, tm, rm, left=0.0, right=0.0))) * (t[1] - t[0])))
        return np.array(errors)

    def write_udr(self, path, energies_eV, points=1001, title=None):
        """Write the function as a SAMMY UDR file for the ``udr`` field of a ``detector`` record: free text, a line of
        hyphens, then one block per energy (an energy line in eV, ``delay density`` lines in microseconds and per
        microsecond, a blank line).  ``energies_eV`` must cover the data: outside them the engine uses the nearest
        block unchanged (:meth:`energies` makes a grid).  Returns the energies written (ascending)."""
        energies = np.unique(np.asarray(energies_eV, float))
        if len(energies) < 1:
            _refuse("no energies", "at least one energy in eV", "OrelaResolution.energies(e_min, e_max) makes a grid")
        with open(path, "w") as out:
            out.write((title or "ORELA resolution function (SAMMY's ORR), delay (us) and density (1/us) per energy "
                                "(eV); pyazr.resolution_orela") + "\n")
            out.write(f"# {self!r}\n".replace("-----", "- - -"))
            out.write("# burst and channel width are in the table: use 'burst 0 ns channel 0 ns centred yes'\n")
            out.write("----------\n")
            for energy in energies:
                delay, r = self.table(float(energy), points)
                out.write(f"{energy:.12e}\n")
                out.write("".join(f"{t:.10e} {v:.8e}\n" for t, v in zip(delay, r)))
                out.write("\n")
        return energies

    @staticmethod
    def udr_field(file, flight_path_m):
        """The value of the ``udr`` field for a table of :meth:`write_udr`: the burst and the channel are in the
        table, and the function is centred on its mean as SAMMY centres it."""
        return f"file {file} flight_path {flight_path_m:.10g} m burst 0 ns channel 0 ns centred yes"


def _card_fields(line):
    """One ``ORRES`` line in SAMMY's format (A5, 1X, 4I1, 4F10.1): the keyword, the four flags, four numbers.  A number
    written without a decimal point is read as Fortran reads F10.1: divided by ten."""
    line = line.rstrip("\n").ljust(50)
    numbers = []
    for k in range(4):
        text = line[10 + 10 * k:20 + 10 * k].strip()
        if not text:
            numbers.append(0.0)
            continue
        value = float(text.lower().replace("d", "e"))
        numbers.append(value if any(c in text.lower() for c in ".ed") else value / 10.0)
    flags = [int(c) if c.isdigit() else 0 for c in line[6:10]]
    return line[:5].upper(), flags, numbers


def from_sammy_cards(text, ne110_cross_section=None, relativistic=False, u_height="manual"):
    """An :class:`OrelaResolution` from the ``ORRES`` lines of a SAMMY parameter or input file (card set 9; the title
    line ``ORRESolution function parameters follow`` may be there or not; a blank line ends them; lines starting
    with ``#`` are skipped).  Uncertainties and fit flags are read and dropped.  ``ne110_cross_section``: the
    (energy_eV, barns) points for an ``NE110`` line that gives none, in place of SAMMY's built-in table (which, as
    in SAMMY, is used with the density 0.0047 whatever the line says).
    ``u_height``: the :class:`TantalumTarget` choice for ``TANTA`` lines."""
    lines = [ln for ln in text.splitlines() if not ln.lstrip().startswith("#")]
    cards, started = [], False
    for ln in lines:
        key = ln[:5].upper()
        if key == "ORRES":
            started, cards = True, []
            continue
        if key in ("BURST", "WATER", "TANTA", "NE110", "LITHI", "CHANN"):
            started = True
            cards.append(_card_fields(ln))
        elif started and not ln.strip():
            break
    if not cards:
        _refuse("no ORRES lines in the text", "BURST, WATER or TANTA, NE110 or LITHI, CHANN lines",
                "give the block of the SAMMY parameter file")
    burst, source, detector, channel = 0.0, None, None, []
    i = 0

    def more(key, what):
        nonlocal i
        i += 1
        if i >= len(cards) or cards[i][0] != key:
            _refuse(f"ORRES lines: {what} line of {key} is missing", f"SAMMY's lines for {key}", "check the block")
        return cards[i]

    while i < len(cards):
        key, flags, v = cards[i]
        if key == "BURST":
            burst = v[0]
        elif key == "WATER":
            if i + 1 >= len(cards) or cards[i + 1][0] != "WATER":
                _refuse("ORRES lines in the old form (one WATER line, then the detector)",
                        "two WATER lines (values, then uncertainties)", "rewrite the block in the current form")
            i += 1
            lam = (v[0], v[1], v[2]) if v[0] != 0.0 else WATER_DEFAULT_LAMBDA
            m = flags[3] if 1 <= flags[3] <= 10 else 4
            source = WaterModerator(*lam, m=m)
        elif key == "TANTA":
            x = more("TANTA", "the x1 x2 x3 x0")[2]
            more("TANTA", "the uncertainty")
            w_alpha = more("TANTA", "the w alpha")[2]
            more("TANTA", "the uncertainty")
            x2 = max(x[1], x[0])
            source = TantalumTarget(a=v[0], w=w_alpha[0], x1=x[0], x2=x2, x3=max(x[2], x2), x0=x[3], alpha=w_alpha[1],
                                    u_height=u_height)
        elif key == "NE110":
            count = flags[1] * 100 + flags[2] * 10 + flags[3]
            points = [tuple(more("NE110", "a cross-section")[2][:2]) for _ in range(count)] or ne110_cross_section
            density = v[2] if v[2] != 0.0 and points else SAMMY_NE110_DENSITY
            detector = Ne110Detector(thickness=v[0], cross_section=points, density=density)
        elif key == "LITHI":
            more("LITHI", "the uncertainty")
            d = tuple(more("LITHI", "the d0 d1 d2")[2][:3]) if v[0] == -1.0 else v[0]
            f = tuple(more("LITHI", "the f0 f1 f2")[2][:3]) if v[1] == -1.0 else v[1]
            detector = LithiumGlassDetector(d=d, f=f, g=v[2])
        elif key == "CHANN":
            channel.append((v[0], v[1]))
        i += 1
    channel.sort()
    return OrelaResolution(burst=burst, channel=channel if channel else 0.0, source=source, detector=detector,
                           relativistic=relativistic)
