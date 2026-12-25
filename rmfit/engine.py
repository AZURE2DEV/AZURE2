"""Evaluators: the objective, residuals and Jacobian of a model at a free vector.

Two implementations share one interface:

- :class:`SingleSession` -- one engine session on the full model.  Slow
  (23 s per evaluation on a large model) but authoritative: every
  number that is recorded as *verified* comes from here.
- :class:`Sharded` -- the data split across N worker processes (see
  :mod:`rmfit.model`), each evaluating its share; residuals are concatenated,
  Jacobian columns of split segments summed, and AZURE2's normalization /
  energy-shift penalties (and optional prior rows) appended once, here, from
  the base model's segment table rather than from pyazr.

Both return residual vectors whose sum of squares *is* the objective, so a
least-squares solver sees the penalties' Jacobian too.
"""
import hashlib
import json
import multiprocessing as mp
import os
import time
from collections import OrderedDict
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import AZURE2_ROOT  # noqa: F401
from .keys import ParamKey, index_map, build_keys, norm_key, record_norm_keys
from .model import ShardSpec, build_shards, base_segments, single_variant, plan_balanced, shard_shift_count
from .covariance import Covariance, NormGroups, RowBlock, has_keyword, load_reference
from .azr3 import open_project as _open_project
from .backend import PYAZR3
if PYAZR3:
    from .azr3 import SegmentTable as SegmentSet, has_field, without_fields
else:
    from .covariance import norm_field, strip_text
    from pyazr.datasets import SegmentSet


class EvalError(RuntimeError):
    """The engine could not evaluate this vector (non-finite, crash, ...)."""


#: order of a segment's shift-like keys in Sharded's key tail (norms first, then by segment)
_TAIL_ORDER = {"shift": 0, "shift_sqrt": 1, "shift_fn": 2}


def _rows_key(rows) -> bytes:
    """A content key of a data-row vector (Evaluator._cov_memo)."""
    return hashlib.blake2b(np.ascontiguousarray(rows, float).tobytes(), digest_size=16).digest()


def _shift_penalty_from_zero() -> bool:
    """True when the AZURE2 in use measures every energy-shift penalty from 0, ``(shift/shift_error)^2`` (dev,
    2026-10-25; pyazr ``azure2.SHIFT_PENALTY_FROM_ZERO``); older builds, the frozen per-campaign ones included,
    measure it from the .azr value.  Follow the engine, so the rows always equal the engine's own penalties."""
    try:
        from pyazr.azure2 import azure2 as _engine
    except Exception:
        return False
    return bool(getattr(_engine, "SHIFT_PENALTY_FROM_ZERO", False))


@dataclass
class Penalties:
    """Nominal values and sigmas of the norm / shift penalty rows.

    AZURE2 adds ``((norm - nominal) / (nominal/100 * norm_error))^2`` per
    segment whose normalization is free with a nonzero error, and
    ``((shift - nominal) / shift_error)^2`` for a free energy shift, with nominal
    0 for every shift term (constant, sqrt(E), shift function) since AZURE2 dev
    2026-10-25 and the .azr value before (_shift_penalty_from_zero).

    pyazr 3: ``((p - centre) / sigma)^2`` for every free nuisance with a prior (a normalization, an energy-shift
    term, ...), centre and sigma the engine's own, read from the session's parameter rows (:meth:`from_nuisances`).
    pyazr 2: from the segment table and the .azr (:meth:`from_segments`).
    """
    cols: np.ndarray            # free-vector positions
    nominal: np.ndarray
    sigma: np.ndarray

    @classmethod
    def from_segments(cls, keys: Sequence[ParamKey], segs: SegmentSet, azr=None):
        """``azr``: the base .azr path, read for the <abundances> block when a key
        of kind 'abundance' is present (its Gaussian prior ``((w - w0)/sigma)^2``
        becomes a row like a norm's).  The engine's sum-to-one term
        ``((sum w - 1)/abundanceSumSigma)^2`` couples several columns and is not
        a row here: keep the abundances fixed in rmfit, or accept that only the
        per-nucleus priors constrain them."""
        cols, nom, sig = [], [], []
        abundances = None
        densities = None
        dopplers = thicknesses = screenings = None
        zero = _shift_penalty_from_zero()
        for j, k in enumerate(keys):
            if k.kind == "screening":
                # an electron-screening potential: its prior ((U_e - U_e0)/sigma)^2 from the <targetInt> line
                if azr is None:
                    raise ValueError("screening keys need the base .azr to read their priors")
                if screenings is None:
                    from pyazr import AzrModel
                    screenings = AzrModel.from_file(azr).screenings    # {effect: (Ue_eV, vary, sigma_eV)}
                d = screenings.get(k.effect)
                if d is None:
                    raise KeyError(f"{k}: no screening block on active <targetInt> line {k.effect}")
                if d[2] > 0:
                    cols.append(j); nom.append(float(d[0])); sig.append(float(d[2]))
                continue
            if k.kind in ("doppler", "thickness"):
                # 2026-11-05: a fitted Doppler temperature ('doppler T vary sigma [Tmax]') or sample thickness
                # ('transmission|yield n vary sigma'): its prior ((v - v0)/sigma)^2, read from the .azr line
                if azr is None:
                    raise ValueError(f"{k.kind} keys need the base .azr to read their priors")
                from pyazr import AzrModel
                if k.kind == "doppler":
                    if dopplers is None:
                        dopplers = AzrModel.from_file(azr).dopplers
                    d = dopplers.get(k.effect)
                    if d is None or not d.get("fit"):
                        raise KeyError(f"{k}: no fitted doppler block on active <targetInt> line {k.effect}")
                    if d["sigma"] > 0:
                        cols.append(j); nom.append(d["temperature"]); sig.append(d["sigma"])
                else:
                    if thicknesses is None:
                        thicknesses = AzrModel.from_file(azr).sample_thicknesses
                    d = thicknesses.get(k.seg)
                    if d is None or not d.get("fit"):
                        raise KeyError(f"{k}: no fitted transmission/yield block on segment {k.seg}")
                    if d["sigma"] > 0:
                        cols.append(j); nom.append(d["n"]); sig.append(d["sigma"])
                continue
            if k.kind == "density":
                # a fitted target density: its densityfit prior ((N - N0)/sigma)^2, read from the <targetInt> line
                if densities is None:
                    from pyazr import AzrModel
                    if azr is None:
                        raise ValueError("density keys need the base .azr to read their priors")
                    densities = AzrModel.from_file(azr).target_densities
                d = densities.get(k.effect)
                if d is None:
                    raise KeyError(f"{k}: no densityfit block on active <targetInt> line {k.effect}")
                if d["sigma"] > 0:
                    cols.append(j); nom.append(d["density"]); sig.append(d["sigma"])
                continue
            if k.kind == "abundance":
                if abundances is None:
                    from pyazr import AzrModel
                    if azr is None:
                        raise ValueError("abundance keys need the base .azr to read their priors")
                    # {Nucleus(Z, A): (value, vary, sigma)}
                    abundances = {(n.Z, n.A): v for n, v in AzrModel.from_file(azr).abundances.items()}
                a = abundances.get(k.nucleus)
                if a is not None and a[2] > 0:
                    cols.append(j); nom.append(a[0]); sig.append(a[2])
                continue
            if k.kind not in ("norm", "shift", "shift_sqrt", "shift_fn"):
                continue
            d = segs.by_key(k.seg)
            if d is None:
                raise KeyError(f"no base segment with key {k.seg}")
            if k.kind == "norm":
                s = d.norm / 100.0 * d.norm_error
                if s > 0:
                    cols.append(j); nom.append(d.norm); sig.append(s)
            elif k.kind == "shift":
                if d.vary_shift and d.energy_shift_error:
                    cols.append(j); nom.append(0.0 if zero else d.energy_shift); sig.append(d.energy_shift_error)
            elif k.kind == "shift_sqrt":
                # 2026-10-22: the sqrt(E) coefficient b and the shift-function parameters a_j carry the
                # engine's penalties ((b - b0)/db)^2 and ((a_j - a_j0)/sigma_j)^2 (pyazr penalties())
                if d.vary_shift_sqrt and d.energy_shift_sqrt_error:
                    cols.append(j); nom.append(0.0 if zero else d.energy_shift_sqrt)
                    sig.append(d.energy_shift_sqrt_error)
            else:
                a0, s, vary = d.shift_fn_params[k.term]
                if vary and s:
                    cols.append(j); nom.append(0.0 if zero else float(a0)); sig.append(float(s))
        return cls(np.array(cols, int), np.array(nom, float), np.array(sig, float))

    @classmethod
    def from_nuisances(cls, keys: Sequence[ParamKey], rows, key_of=None):
        """The engine's Gaussian priors of the free parameters as rows: one ``(x - centre)/sigma`` per free
        parameter whose row of the session's table has ``prior_sigma`` > 0 (``rows``: :func:`rmfit.azr3.nuisance_rows`
        of a session whose fit vector has the order of ``keys``; ``key_of``: for the rows of another session, a
        function row -> ParamKey or None).  Normalizations, energy-shift terms, shift-function parameters, target
        densities, Doppler temperatures, sample thicknesses, screening potentials, abundances and the priors of
        ``<parameterSettings>`` all come this way, with the centre the engine uses.  The engine's terms that couple
        several parameters (the abundances' sum, a prior covariance) are not rows here."""
        where = {k: j for j, k in enumerate(keys)}
        got: Dict[int, Tuple[float, float]] = {}
        for r in rows:
            sigma = r.get("prior_sigma") or 0.0
            if r["fixed"] or r.get("free_index") is None or not sigma > 0:
                continue
            j = int(r["free_index"]) if key_of is None else where.get(key_of(r))
            if j is None:
                continue
            got[int(j)] = (float(r["prior_centre"]), float(sigma))
        cols = sorted(got)
        return cls(np.array(cols, int), np.array([got[j][0] for j in cols], float),
                   np.array([got[j][1] for j in cols], float))

    def with_param_priors(self, keys: Sequence[ParamKey], priors) -> "Penalties":
        """Append Gaussian rows ``((x - mean) / sigma)^2`` on named free parameters.

        ``priors``: ``[{"key": "g[1/2+#2 p2 L1 S0.5]", "mean": 0.537, "sigma": 0.062}, ...]`` with
        ``key`` the parameter's ``str(ParamKey)``.  The row acts on the free vector itself, i.e. on
        the reduced-width amplitude for a width (Brune: the observed amplitude, the space AZURE2's own
        nuisance priors use) and on MeV for an energy; give ``mean`` with the amplitude's sign.  Like
        the norm rows the rows are never weighted, and they count in ``penalty``, not in ``chi2``.
        A prior on a key that is not free is an error, so a frozen parameter cannot hide a prior.
        """
        if not priors:
            return self
        where = {str(k): j for j, k in enumerate(keys)}
        cols, nom, sig = list(self.cols), list(self.nominal), list(self.sigma)
        for pr in priors:
            key = str(pr["key"])
            if key not in where:
                raise KeyError(f"param_priors: {key} is not a free parameter of this model")
            s = float(pr["sigma"])
            if not s > 0:
                raise ValueError(f"param_priors: {key} needs sigma > 0")
            cols.append(where[key]); nom.append(float(pr["mean"])); sig.append(s)
        return Penalties(np.array(cols, int), np.array(nom, float), np.array(sig, float))

    def residuals(self, x):
        if self.cols.size == 0:
            return np.zeros(0)
        return (np.asarray(x, float)[self.cols] - self.nominal) / self.sigma

    def jacobian(self, nfree):
        J = np.zeros((self.cols.size, nfree))
        for r, (c, s) in enumerate(zip(self.cols, self.sigma)):
            J[r, c] = 1.0 / s
        return J

    def value(self, x):
        return float(np.sum(self.residuals(x) ** 2))


@dataclass
class Prior:
    """Optional Gaussian rows on width amplitudes: ``x_w / (scale * gamma_W)``.

    A regularizer for exploration only (it damps the flat directions that let
    an unbounded fit run away); switch it off for every reported number.
    """
    cols: np.ndarray
    sigma: np.ndarray

    def residuals(self, x):
        return np.asarray(x, float)[self.cols] / self.sigma

    def jacobian(self, nfree):
        J = np.zeros((self.cols.size, nfree))
        for r, (c, s) in enumerate(zip(self.cols, self.sigma)):
            J[r, c] = 1.0 / s
        return J

    def value(self, x):
        return float(np.sum(self.residuals(x) ** 2))


@dataclass
class ParkWall:
    """Park's J > 0 wall as residual rows (2026-10-24, the evaluator: "add the J rows").

    In Park's parametrization (flags ``use_park``) every level has the overlap
    ``J = 1 - sum_c gamma_c^2 dS_c/dE`` (pyazr ``park_norms``); a parameter set with J <= 0 has
    no R-matrix meaning.  The engine adds ``sum (J/1e-3)^2`` over levels with J < 0 to its own
    scalar chi-squared, but rmfit builds its objective from residual rows, so the wall is one
    row per level here, ``r_l = min(J_l, 0) / 1e-3`` -- zero while J > 0, the engine's term
    beyond it.  J of a level depends on that level's own energy and amplitudes only; its
    Jacobian rows come from the worker's ``park_jac`` (central differences of park_norms).
    The rows go last (after the penalty and prior rows), are never weighted, and count in
    ``penalty``.
    """
    labels: List[str]                 # level label per J ("5/2+#3"), park_norms order
    cols: List[List[int]]             # free R-matrix columns of each level
    scale: float = 1e-3

    @classmethod
    def build(cls, keys, n_rmatrix, labels):
        if not labels:
            raise RuntimeError("use_park: the worker reported no levels for the J > 0 wall")
        by = {}
        for j, k in enumerate(keys[:n_rmatrix]):
            by.setdefault(k.level, []).append(j)
        return cls(list(labels), [by.get(lab, []) for lab in labels])


def _jpi_text(s: float, parity: int) -> str:
    """J^pi label of an s-wave channel (J = s), as rmfit level labels write it ("3/2+", "1-")."""
    t = f"{int(round(2 * s))}/2" if abs(s - round(s)) > 1e-6 else f"{int(round(s))}"
    return t + ("+" if parity > 0 else "-")


@dataclass
class ScatLenRows:
    """pyazr 2 only (pyazr 3: :class:`ModelRows`).  Measured s-wave scattering lengths (``<scatteringLengths>``) as residual rows (2026-11-07, the evaluator:
    "make those rmfit changes so we can proceed").

    The engine adds ``((Re a - value)/sigma)^2`` (and the same for Im a when ``im_sigma`` > 0) per active line
    to its scalar chi-squared (pyazr ``azure2.scattering_length_chi2``), but rmfit builds its objective from
    residual rows, and pyazr's ``residual_jacobian`` has no scattering-length rows -- so before this, every
    residual-path objective (Park mode, convolution pieces, normgroups, covariances, weights) left the term
    out, and the plain sharded path counted it once per shard (shards kept the block).  Now: shards drop the
    block (``model.write_shard``), the evaluator adds one row per constrained part here, and a model with
    active lines always takes the residual path.  ``a`` is the channel spin's a0, or for ``s < 0`` the coherent
    combination ``sum_s (2s+1) i1i2 a0_s`` of the pair.  a0 depends only on the levels of the J^pi groups of
    the pair's s-wave channels (``cols``); its Jacobian rows come from the worker's ``scatlen_jac`` (central
    differences, steps as ``park_jac``).  The rows go after the prior rows and before the Park wall rows, are
    never weighted, and count in ``penalty``.
    """
    lines: list                       # active pyazr ScatteringLengthLine
    i1i2: Dict[int, float]            # pair key -> 1/((2j1+1)(2j2+1))
    chans: List[Tuple[int, float]]    # (pair, s) of every row of the worker's scatlen array, in order
    parts: List[Tuple[int, int]]      # one per residual row: (line index, 0 = Re / 1 = Im)
    cols: List[int]                   # free R-matrix columns that move a0 of a constrained pair

    @classmethod
    def build(cls, azr, keys, n_rmatrix, i1i2, sample):
        """``sample``: the worker's ``scatlen`` array at any vector (channel layout only); None if the
        model has no active line."""
        from pyazr import AzrModel
        lines = [e for e in AzrModel.from_file(azr).scattering_lengths if e.active]
        if not lines:
            return None
        F = np.asarray(sample, float).reshape(-1, 6)
        chans = [(int(r[0]), float(r[1])) for r in F]
        parts = []
        for i, e in enumerate(lines):
            if e.s < 0:
                if not any(p == e.pair for p, _ in chans):
                    raise RuntimeError(f"<scatteringLengths>: pair {e.pair} has no s-wave channel in the model")
                if e.pair not in i1i2:
                    raise RuntimeError(f"<scatteringLengths>: no i1i2 factor for pair {e.pair} (pyazr too old?)")
            elif not any(p == e.pair and abs(s - e.s) < 1e-6 for p, s in chans):
                raise RuntimeError(f"<scatteringLengths>: pair {e.pair} has no s-wave channel spin {e.s}")
            if e.sigma > 0:
                parts.append((i, 0))
            if e.im_sigma > 0:
                parts.append((i, 1))
        pairs = {e.pair for e in lines}
        jpis = {_jpi_text(float(r[1]), int(r[2])) for r in F if int(r[0]) in pairs}
        cols = [j for j, k in enumerate(keys[:n_rmatrix]) if str(k.level).split("#")[0] in jpis]
        return cls(lines, dict(i1i2), chans, parts, cols)

    def _weights(self, i):
        """Coefficients of the worker's channel rows in line i's length ``a``."""
        e = self.lines[i]
        if e.s < 0:
            w = self.i1i2[e.pair]
            return np.array([(2 * s + 1) * w if p == e.pair else 0.0 for p, s in self.chans])
        return np.array([1.0 if (p == e.pair and abs(s - e.s) < 1e-6) else 0.0 for p, s in self.chans])

    def residuals(self, F):
        F = np.asarray(F, float).reshape(-1, 6)
        if F.shape[0] != len(self.chans):
            raise RuntimeError(f"scatlen gave {F.shape[0]} channels, expected {len(self.chans)}")
        out = np.empty(len(self.parts))
        for r, (i, part) in enumerate(self.parts):
            e = self.lines[i]
            a = float(self._weights(i) @ F[:, 3 + part])
            out[r] = (a - e.value) / e.sigma if part == 0 else (a - e.im_value) / e.im_sigma
        return out

    def jacobian(self, D, ncols_total):
        """``D``: the worker's ``scatlen_jac`` for ``self.cols`` (len(cols), n_channels, 2) -> rows (nrows, nfree)."""
        Jm = np.zeros((len(self.parts), ncols_total))
        D = np.asarray(D, float)
        for r, (i, part) in enumerate(self.parts):
            e = self.lines[i]
            sig = e.sigma if part == 0 else e.im_sigma
            Jm[r, self.cols] = (D[:, :, part] @ self._weights(i)) / sig
        return Jm


@dataclass
class ModelRows:
    """The rows of the engine's objective that belong to the model as a whole, not to a data set and not to one
    nuisance's prior: model data (measured scattering lengths, widths, branching ratios, ... of ``<modelData>``), a
    prior covariance, Park's J > 0 wall, the priors of ``gamma_decay`` records and the abundance sums.

    pyazr 3.0's ``Objective.residuals`` gives them after the data rows and before the nuisance priors; the worker
    cuts that block out (``model_rows``) and the evaluator appends it once, from one worker that holds the whole
    R-matrix block (a shard keeps the model data and the decay records, so any shard has it).  The rows are never
    weighted and count in ``penalty``.  pyazr 2 had no such rows: rmfit rebuilt the scattering lengths by finite
    differences (ScatLenRows) and left the other terms out."""
    n: int

    @property
    def parts(self):
        return range(self.n)


@dataclass
class ObjectiveSpec:
    """How data residuals enter the objective (campaign.json ``objective``).

    ``dataset_weight``: ``"none"`` (plain chi-squared), ``"scaled"`` (2026-09-28:
    every data set's error bars inflated so that its chi2/N is 1 at the
    reference model -- row weight ``1 / max(scales[i], 1)`` with ``scales`` the
    baseline chi2/N per data set that ``Campaign.init`` records; the objective
    then has the magnitude of N and the level threshold tau = s^2 k ln N runs
    with s^2 ~ 1, set by every data set alike instead of the worst-fitted ones)
    or ``"reduced"`` -- the
    reduced-chi-squared method of deBoer et al. (2017, Eq. for the EDA-style
    fit): every data set's chi-squared is divided by its number of points so
    that sets with many points do not dominate.  The row weights are
    ``(N / K) / max(N_i - nu, 1)`` for the ``N_i`` points of data set ``i``
    (``K`` data sets, ``N`` points in all), i.e. the paper's ``1/(N_i - nu)``
    rescaled so the objective keeps the magnitude of a chi-squared (thresholds
    such as ``tau_flip`` stay meaningful).  A data set is a data file
    (``dataset_key="file"``) or a segment (``"segment"``).  Normalization and
    shift penalty rows are never weighted.  ``weight_power`` tempers the
    weighting: ``w_i = ((N/K)/N_i)^p`` renormalized to a total of ``N``; ``p = 1``
    is the paper's method, ``p = 0.5`` a compromise (on a large model the literal method
    spans per-point weights over three decades across many files and trades the three
    10,000-point excitation functions for the small sets: plain chi2 up
    2.7x in one polish).

    ``loss``: ``"chi2"`` or ``"sivia"`` -- the broader probability density of
    Sivia (2006) used in deBoer et al. (2017): instead of chi-squared,
    ``-2 log[(1 - exp(-R^2/2)) / R^2] - 2 log 2`` is summed over the data
    rows (zero at R = 0, ~R^2/2 for small residuals, ~2 log R^2 for outliers:
    an outlier is down-weighted like a point with an inflated error bar).
    Applied to the weighted residuals; penalty rows stay quadratic.

    ``loss_scale`` (sivia only): the residuals of data set ``i`` are
    standardized by its reference reduced chi-squared ``s_i^2`` before the
    loss, ``c rho(z / c)`` with ``c = w_i s_i^2`` per row, so a residual
    counts as an outlier only relative to the *typical* residual of its own
    data set.  Without this (``"none"``), on a model with chi2/N ~ 20-300 every
    point sits in the logarithmic tail, the data lose almost all weight
    against the quadratic norm penalties and the fit drifts (chi2
    up by 70 % in one polish, a data set abandoned).  ``"global"`` uses one scale, the
    overall chi2/N.  ``scales`` holds the reference values (``Campaign.init``
    computes them from the baseline's plain per-dataset chi-squared).
    """
    dataset_weight: str = "none"
    dataset_key: str = "file"
    loss: str = "chi2"
    nu: int = 0
    loss_scale: str = "dataset"     # sivia: "dataset" (each set's reference chi2/N), "global", or "none"
    scales: dict = field(default_factory=dict)   # dataset -> reference chi2/N (filled by Campaign.init)
    weight_power: float = 1.0       # reduced: w_i = ((N/K)/N_i)^p, renormalized to sum N; 1 = the paper, 0.5 = tempered
    point_weights: list = field(default_factory=list)   # [[ex_lo, ex_hi, w], ...] (MeV): data rows whose excitation
                                    # energy lies in a window have their chi2 term multiplied by w (windows multiply
                                    # where they overlap).  the evaluator 2026-09-28: up-weight the resonance peaks while a
                                    # narrow level is fitted so it cannot run off into the smooth regions.  Penalty
                                    # rows are never weighted; per-segment chi2 tables stay plain.
    param_priors: list = field(default_factory=list)    # [{"key": str(ParamKey), "mean": m, "sigma": s}, ...]:
                                    # Gaussian penalty rows on free parameters (Penalties.with_param_priors), e.g. an
                                    # ANC prior on a near-threshold alpha amplitude (the evaluator 2026-10-20).
    cov_reference: str = ""         # .npz of covariance.save_reference: the data covariance's model-scaled (relvector)
                                    # terms are scaled by this FIXED model at every evaluation instead of the model of
                                    # the evaluator's first evaluation (the evaluator 2026-10-25, after the refreeze iteration
                                    # oscillated on a large model).  Campaign.init writes the seed's (cov_reference.npz).
    cov_free_norm_ok: list = field(default_factory=list)   # covariance file basenames whose relvector rows may carry
                                    # a FREE data normalization.  Campaign.init refuses any other (2026-10-26, the evaluator:
                                    # "build the t0 version"): a free norm on relvector rows is biased whichever way
                                    # the reference follows it (a norm ran up fivefold data-unit, down threefold
                                    # norm-following); the t0 method fixes the norm and puts its prior in C as a
                                    # relvector term (NNPDF, JHEP 05 (2010) 075; an archived campaign).

    @property
    def plain(self) -> bool:
        return self.dataset_weight == "none" and self.loss == "chi2" and not self.point_weights

    @property
    def label(self) -> str:
        return ("chi2" if self.dataset_weight == "none" else f"chi2 with errors scaled per {self.dataset_key} (baseline chi2/N = 1)"
                if self.dataset_weight == "scaled" else f"reduced-chi2 per {self.dataset_key}"
                + ("" if self.weight_power == 1.0 else f" (power {self.weight_power:g})")) + \
               ("" if self.loss == "chi2" else f" with {self.loss} loss" +
                ("" if self.loss_scale == "none" else f" ({self.loss_scale}-scaled)")) + \
               ("" if not self.point_weights else " with " + ", ".join(
                   f"x{float(w[2]):g} on Ex {float(w[0]):.4g}-{float(w[1]):.4g}" for w in self.point_weights)) + \
               ("" if not self.param_priors else " + priors " + ", ".join(
                   f"{p['key']}={float(p['mean']):g}({float(p['sigma']):g})" for p in self.param_priors)) + \
               ("" if not self.cov_reference else f" (relvector model fixed: {os.path.basename(self.cov_reference)})")


_LOG2 = float(np.log(2.0))


def rho_sivia(z):
    """Sivia's conservative loss on ``z = R^2``: ``(rho, rho', rho'')`` with
    ``rho = -2 log[(1 - e^{-z/2}) / z] - 2 log 2``."""
    z = np.asarray(z, float)
    rho = np.empty_like(z)
    d1 = np.empty_like(z)
    d2 = np.empty_like(z)
    small = z < 1e-3
    zs = z[small]
    rho[small] = zs / 2 - zs * zs / 48
    d1[small] = 0.5 - zs / 24
    d2[small] = -1.0 / 24
    zb = np.clip(z[~small], 1e-3, 1400.0)
    em = np.expm1(zb / 2)
    rho[~small] = 2 * np.log(zb) - 2 * np.log1p(-np.exp(-zb / 2)) - 2 * _LOG2
    d1[~small] = 2 / zb - 1 / em
    d2[~small] = -2 / zb ** 2 + 0.5 * np.exp(zb / 2) / em ** 2
    big = ~small & (z > 1400.0)
    if np.any(big):                       # beyond the clip: pure 2 log z tail
        rho[big] = 2 * np.log(z[big]) - 2 * _LOG2
        d1[big] = 2 / z[big]
        d2[big] = -2 / z[big] ** 2
    return rho, d1, d2


def rho_sivia_scaled(z, c):
    """``c rho(z / c)`` and its derivatives: the Sivia loss with the residual
    standardized by the scale ``c`` (per row)."""
    z = np.asarray(z, float)
    c = np.asarray(c, float)
    r, d1, d2 = rho_sivia(z / c)
    return c * r, d1, d2 / c


def make_ls_loss(npts: int, scale=None):
    """A ``scipy.optimize.least_squares`` loss callable: (scaled) Sivia on the
    first ``npts`` rows (the data), quadratic on the rest (penalties, priors)."""
    def loss(z):
        z = np.asarray(z, float)
        out = np.empty((3, z.size))
        out[0] = z
        out[1] = 1.0
        out[2] = 0.0
        if npts > 0:
            if scale is None:
                r, d1, d2 = rho_sivia(z[:npts])
            else:
                r, d1, d2 = rho_sivia_scaled(z[:npts], scale)
            out[0, :npts] = r
            out[1, :npts] = d1
            out[2, :npts] = d2
        return out
    return loss


@dataclass
class Score:
    objective: float
    chi2: float
    penalty: float
    prior: float
    npts: int
    segment_chi2: Dict[int, float] = field(default_factory=dict)
    wall: float = 0.0
    roundtrip: Optional[dict] = None    # set by bake(): rwa->physical->rwa noise
    objective_kind: str = "chi2"       # ObjectiveSpec.label of the evaluator that scored it
    chi2_self: Optional[float] = None  # with a fixed covariance reference: the chi2 with the relvector terms frozen at
                                       # this point itself (= a reference-free fresh session's), for comparison only


class _Worker:
    """A restartable worker process holding one engine session."""

    def __init__(self, azr, cwd, flags, seg_map, name="worker", omp_threads=1):
        self.azr, self.cwd, self.flags, self.seg_map, self.name = azr, cwd, flags, seg_map, name
        self.omp_threads = omp_threads
        self.proc = None
        self.conn = None
        self.info = None
        self.restarts = 0
        self.replay_x = None    # the point of the last x-error refresh, re-applied after a restart

    def start(self):
        from ._worker import worker_main
        # the OpenMP runtime reads this when the engine library loads, which a
        # spawned child does while importing its main module -- before
        # worker_main runs -- so it has to be in the environment it inherits
        os.environ["OMP_NUM_THREADS"] = str(self.omp_threads)
        ctx = mp.get_context("spawn")
        parent, child = ctx.Pipe()
        self.proc = ctx.Process(target=worker_main,
                                args=(child, self.azr, self.cwd, self.flags, self.seg_map),
                                name=self.name, daemon=True)
        self.proc.start()
        child.close()
        self.conn = parent
        self.warnings = []
        while True:
            status, payload = self.conn.recv()
            if status == "warn":
                self.warnings.append(payload)
                continue
            break
        if status != "ready":
            raise RuntimeError(f"{self.name} failed to start on {self.azr}:\n{payload}")
        self.info = payload
        return self

    def stop(self):
        try:
            if self.conn is not None:
                self.conn.send(("quit", None))
                self.conn.recv()
        except Exception:
            pass
        if self.proc is not None:
            self.proc.join(timeout=10)
            if self.proc.is_alive():
                self.proc.kill()
        self.proc = self.conn = None

    def send(self, cmd, payload):
        self.conn.send((cmd, payload))

    def recv(self):
        try:
            status, payload = self.conn.recv()
        except (EOFError, ConnectionResetError, BrokenPipeError) as err:
            raise EvalError(f"{self.name} died ({err.__class__.__name__})")
        if status == "ok":
            return payload
        raise EvalError(f"{self.name}: {payload}")

    def call(self, cmd, payload):
        self.send(cmd, payload)
        return self.recv()

    def restart(self):
        self.restarts += 1
        try:
            if self.proc is not None and self.proc.is_alive():
                self.proc.kill()
        except Exception:
            pass
        self.proc = self.conn = None
        self.start()
        if self.replay_x is not None:
            self.call("refresh_x", self.replay_x)
        return self


class Evaluator:
    """Common interface (see the module docstring)."""
    keys: List[ParamKey]
    x0: np.ndarray
    npts: int
    n_rmatrix: int
    penalties: Penalties
    prior: Optional[Prior] = None

    spec: "ObjectiveSpec"
    row_sw: Optional[np.ndarray] = None   # sqrt of the data-row weights (None = all one)
    cov: Optional[Covariance] = None      # data covariance groups (None = no `covariance` segments): the
                                          # data rows are whitened here (rmfit.covariance), weights before

    def objective(self, x) -> float:
        raise NotImplementedError

    # -- x errors (a data set's energy_error) -----------------------------------------------------------------------
    # The engine freezes the effective variances V_x of x errors at a session's FIRST evaluation (the project's start
    # values) and expects an outside fitter to refresh them (pyazr Session.refresh_x_errors; AZURE2 user guide,
    # x_errors.rst, "Frozen during a minimisation").  Until 2026-12-18 rmfit never did: a polish and its verified score
    # used V_x of the start model (a campaign, 12-18: one energy_error set moved a bake check by 114 in chi2).  polish()
    # refreshes at its start and end, verify() and bake() at the point they score (score_at).
    @property
    def x_error_points(self) -> int:
        ws = getattr(self, "workers", None) or ([self.worker] if getattr(self, "worker", None) is not None else [])
        return int(sum(int((w.info or {}).get("x_error_points", 0) or 0) for w in ws))

    @property
    def has_x_errors(self) -> bool:
        return self.x_error_points > 0

    def refresh_x_errors(self, x):
        """Refresh the x-error variances V_x at ``x`` in every session (no-op without x errors).  Returns the
        engine's summary (one dict per session) or None."""
        if not self.has_x_errors:
            return None
        x = np.asarray(x, float)
        if getattr(self, "workers", None):
            out = []
            for w, m_ in zip(self.workers, self.maps):
                w.replay_x = np.array(x[m_], float, copy=True)
            out = self._broadcast("refresh_x", lambda m_: x[m_])
        else:
            self.worker.replay_x = np.array(x, float, copy=True)
            out = [self._call("refresh_x", x)]
        self.x_error_at = np.array(x, float, copy=True)
        return out

    def score_at(self, x) -> "Score":
        """:meth:`score` with the x errors refreshed at ``x`` first: the self-consistent score of ``x``, the one a
        session started at ``x`` gives."""
        if self.has_x_errors:
            self.refresh_x_errors(x)
        return self.score(x)

    def residuals(self, x, jac=False, cols=None) -> Tuple[np.ndarray, Optional[np.ndarray]]:
        """Residual rows at ``x`` and, with ``jac``, their Jacobian over the free vector.

        ``cols`` (indices or a bool mask over the free vector): the Jacobian columns the caller reads.  The workers'
        finite-differenced columns (energy shifts, sqrt(E) shifts, shift functions, target densities: two engine
        evaluations each) outside it are then not computed and come back zero (2026-10-30; needs a pyazr with
        ``residual_jacobian(skip=)``, AZURE2 dev >= the jac-skip commit -- older builds compute every column).
        ``None``: every column."""
        raise NotImplementedError

    # -- the objective definition (ObjectiveSpec) ------------------------------------------

    def dataset_of_key(self) -> Dict[int, object]:
        """Segment key -> data set id (data file basename, or the key itself)."""
        out = {}
        for d in self.segments:
            out[int(d.key)] = (os.path.basename(d.data_file) if self.spec.dataset_key == "file" else int(d.key))
        return out

    def _init_objective(self, spec):
        self.spec = spec if spec is not None else ObjectiveSpec()
        if self.spec.cov_reference and self.cov is not None and self.cov.relative:
            self.cov.set_reference(load_reference(self.spec.cov_reference))
        if self.cov is not None and self.spec.loss != "chi2":
            raise NotImplementedError(f"loss {self.spec.loss!r} on whitened (covariance) rows is not defined; "
                                      f"use loss 'chi2' with a data covariance")
        if self.spec.param_priors:
            if not hasattr(self.penalties, "with_param_priors"):
                raise NotImplementedError("param_priors are not implemented for this evaluator (rmfit.mixture)")
            self.penalties = self.penalties.with_param_priors(self.keys, self.spec.param_priors)
        self.row_sw = None
        self.row_c = None
        if self.spec.dataset_weight not in ("none", "reduced", "scaled"):
            raise ValueError(f"unknown dataset_weight {self.spec.dataset_weight!r}")
        seg_of_key = self.dataset_of_key()
        n_of = {}
        for key, (a, b) in self.row_ranges:
            ds = seg_of_key.get(int(key), int(key))
            n_of[ds] = n_of.get(ds, 0) + (b - a)
        self.dataset_points = n_of
        K = len(n_of)
        w = np.ones(self.npts)
        if self.spec.dataset_weight == "reduced":
            for key, (a, b) in self.row_ranges:
                ds = seg_of_key.get(int(key), int(key))
                w[a:b] = ((self.npts / K) / max(n_of[ds] - self.spec.nu, 1)) ** float(self.spec.weight_power)
            w *= self.npts / float(np.sum(w))
            self.row_sw = np.sqrt(w)
        if self.spec.dataset_weight == "scaled":
            if not self.spec.scales:
                raise ValueError("ObjectiveSpec: dataset_weight 'scaled' needs reference scales (Campaign.init fills them)")
            for key, (a, b) in self.row_ranges:
                ds = seg_of_key.get(int(key), int(key))
                s2 = self.spec.scales.get(str(ds), self.spec.scales.get("*"))
                if s2 is None:
                    raise KeyError(f"no reference scale for data set {ds!r} (dataset_weight 'scaled')")
                w[a:b] = 1.0 / max(float(s2), 1.0)
            self.row_sw = np.sqrt(w)
        if self.spec.point_weights:
            ex = np.asarray(self.row_excitation(), float)
            if ex.size != self.npts:
                raise RuntimeError(f"point_weights: {ex.size} excitation energies for {self.npts} data rows")
            for win in self.spec.point_weights:
                lo, hi, wt = float(win[0]), float(win[1]), float(win[2])
                if wt <= 0:
                    raise ValueError(f"point_weights: weight must be positive, got {wt}")
                w[(ex >= lo) & (ex <= hi)] *= wt
            self.row_sw = np.sqrt(w)
        if self.spec.loss == "sivia" and self.spec.loss_scale != "none":
            if not self.spec.scales:
                raise ValueError("ObjectiveSpec: loss_scale needs reference scales (Campaign.init fills them)")
            c = np.ones(self.npts)
            for key, (a, b) in self.row_ranges:
                ds = seg_of_key.get(int(key), int(key))
                if self.spec.loss_scale == "global":
                    s2 = self.spec.scales.get("*")
                else:
                    s2 = self.spec.scales.get(str(ds), self.spec.scales.get("*"))
                if s2 is None:
                    raise KeyError(f"no reference scale for data set {ds!r} (loss_scale {self.spec.loss_scale})")
                c[a:b] = w[a:b] * float(s2)
            self.row_c = c

    def row_excitation(self) -> np.ndarray:
        """Excitation energy (MeV) of every data row, in row order (NaN where unknown)."""
        d = self.data()
        out = np.full(self.npts, np.nan)
        exc = d.get("excitation", [])
        for i, (key, (a, b)) in enumerate(self.row_ranges):
            if i < len(exc) and len(exc[i]) == b - a:
                out[a:b] = np.asarray(exc[i], float)
        return out

    def _weight_rows(self, r, J=None):
        """Apply the data-row weights to freshly assembled (plain) rows."""
        if self.row_sw is not None:
            r = r.copy()
            r[:self.npts] *= self.row_sw
            if J is not None:
                J = J.copy()
                J[:self.npts] *= self.row_sw[:, None]
        return r, J

    park: Optional[ParkWall] = None

    def _park_handle(self):
        """``(worker, map)``: a worker holding the whole R-matrix block, and the positions of its
        free vector in the global one."""
        raise NotImplementedError

    def park_norms(self, x) -> np.ndarray:
        """Park's J of every level at ``x`` (``ParkWall.labels`` order)."""
        w, m_ = self._park_handle()
        return np.asarray(w.call("park_norms", np.asarray(x, float)[m_]), float)

    def _park_rows(self, x, jac=False):
        """The J > 0 wall rows (and their Jacobian rows) at ``x``."""
        x = np.asarray(x, float)
        pw = self.park
        J = self.park_norms(x)
        if J.size != len(pw.labels):
            raise RuntimeError(f"park_norms gave {J.size} values for {len(pw.labels)} levels")
        r = np.minimum(J, 0.0) / pw.scale
        if not jac:
            return r, None
        Jm = np.zeros((J.size, x.size))
        neg = np.where(J < 0)[0]
        if neg.size:
            w, m_ = self._park_handle()
            inv = {int(g): s for s, g in enumerate(m_)}
            gcols = sorted({int(c) for l in neg for c in pw.cols[l]})
            if gcols:
                D = np.asarray(w.call("park_jac", (x[m_], [inv[c] for c in gcols])), float)
                where = {c: i for i, c in enumerate(gcols)}
                for l in neg:
                    for c in pw.cols[l]:
                        Jm[l, c] = D[where[int(c)], l] / pw.scale
        return r, Jm

    def park_value(self, r) -> float:
        """The wall's share of the objective, from a residual vector as ``residuals`` returns it."""
        if self.park is None:
            return 0.0
        return float(np.sum(np.asarray(r, float)[-len(self.park.labels):] ** 2))

    scat: Optional[object] = None          # ScatLenRows (pyazr 2) or ModelRows (pyazr 3)

    def _init_scat(self, worker, m_, azr):
        """The model's rows outside the data and the nuisance priors: pyazr 3 the engine's own model rows
        (:class:`ModelRows`), pyazr 2 the measured scattering lengths (:class:`ScatLenRows`); None without any."""
        return self._init_scat_p3(worker, m_, azr) if PYAZR3 else self._init_scat_p2(worker, m_, azr)

    def _scat_rows(self, x, jac=False):
        """Those rows (and their Jacobian rows) at ``x``."""
        return self._scat_rows_p3(x, jac) if PYAZR3 else self._scat_rows_p2(x, jac)

    def _init_scat_p2(self, worker, m_, azr):
        """The measured scattering-length rows of the model (None without an active line)."""
        from pyazr import AzrModel
        if not any(e.active for e in AzrModel.from_file(azr).scattering_lengths):
            self.scat = None
            return
        sample = worker.call("scatlen", np.asarray(self.x0, float)[m_])
        self.scat = ScatLenRows.build(azr, self.keys, self.n_rmatrix, worker.info.get("pair_i1i2", {}), sample)
        print(f"rmfit: {len(self.scat.parts)} scattering-length row(s) from <scatteringLengths> "
              f"({len(self.scat.cols)} R-matrix columns move them)", flush=True)

    def _scat_rows_p2(self, x, jac=False):
        """The measured scattering-length rows (and their Jacobian rows) at ``x``."""
        x = np.asarray(x, float)
        w, m_ = self._park_handle()          # a worker holding the whole R-matrix block
        r = self.scat.residuals(w.call("scatlen", x[m_]))
        if not jac:
            return r, None
        if not self.scat.cols:
            return r, np.zeros((r.size, x.size))
        inv = {int(g): s for s, g in enumerate(m_)}
        D = w.call("scatlen_jac", (x[m_], [inv[c] for c in self.scat.cols]))
        return r, self.scat.jacobian(D, x.size)

    def _init_scat_p3(self, worker, m_, azr):
        """The engine's own rows of the model (:class:`ModelRows`), None when it has none (or only Park's wall,
        which :class:`ParkWall` carries)."""
        n = int(worker.call("model_rows", (np.asarray(self.x0, float)[m_], False))[0].size)
        if n == 0:
            self.scat = None
            return
        if self.park is not None:
            if n == len(self.park.labels):
                self.scat = None              # the block is the wall alone: ParkWall's rows
                return
            # the engine's block holds the wall among its other rows: take the whole block from the engine
            print(f"rmfit: Park's J > 0 wall is taken from the engine's rows (with its other model rows)", flush=True)
            self.park = None
        self.scat = ModelRows(n)
        print(f"rmfit: {n} model row(s) from the engine's objective (model data such as measured scattering "
              f"lengths, a prior covariance, decay priors, abundance sums"
              + (", Park's wall" if self.flags.get("use_park") else "") + ")", flush=True)

    def _scat_rows_p3(self, x, jac=False):
        """The engine's model rows (and their Jacobian rows) at ``x``."""
        x = np.asarray(x, float)
        w, m_ = self._park_handle()          # a worker holding the whole R-matrix block
        r, Jl = w.call("model_rows", (x[m_], bool(jac)))
        r = np.asarray(r, float)
        if r.size != self.scat.n:
            raise RuntimeError(f"the engine gave {r.size} model rows, {self.scat.n} at start-up")
        if not jac:
            return r, None
        J = np.zeros((r.size, x.size))
        J[:, np.asarray(m_, int)] = np.asarray(Jl, float)
        return r, J

    def scat_value(self, r) -> float:
        """The share of those rows (:meth:`_init_scat`) in the objective (they sit just before the Park wall rows)."""
        if self.scat is None:
            return 0.0
        r = np.asarray(r, float)
        end = r.size - (len(self.park.labels) if self.park is not None else 0)
        return float(np.sum(r[end - len(self.scat.parts):end] ** 2))

    def extra_penalty_value(self, r) -> float:
        """Rows the engine keeps inside its scalar chi-squared but rmfit counts in ``penalty``: Park's J > 0 wall
        and the measured scattering lengths."""
        return self.park_value(r) + self.scat_value(r)

    def rows_objective(self, r) -> float:
        """The objective from a (weighted) residual vector as ``residuals`` returns it."""
        r = np.asarray(r, float)
        data, rest = r[:self.npts], r[self.npts:]
        if self.spec.loss == "chi2":
            v = float(np.sum(data ** 2))
        elif self.spec.loss == "sivia":
            v = float(np.sum(rho_sivia(data ** 2)[0])) if self.row_c is None else \
                float(np.sum(rho_sivia_scaled(data ** 2, self.row_c)[0]))
        else:
            raise ValueError(f"unknown loss {self.spec.loss!r}")
        return v + float(np.sum(rest ** 2))

    def rows_chi2(self, r) -> float:
        """The plain data chi-squared from a (weighted) residual vector."""
        if self.cov is not None and self.row_sw is not None:
            return float(np.sum(self._cov_memo_get(r)[0] ** 2))
        return float(np.sum(self._plain_data_rows(r) ** 2))

    def point_chi2(self, r) -> np.ndarray:
        """Per data row, its share of the plain chi-squared (they add up to it): ``R_i^2``, or on
        the rows of a data covariance ``r_i (M^-1 r)_i`` (the engine's partition, can be negative)."""
        if self.cov is None:
            return self._plain_data_rows(r) ** 2
        return self._cov_memo_get(r)[1]

    def point_residuals(self, r) -> np.ndarray:
        """Per data row, the plain normalized residual (fit - n d)/(n sigma) -- before any weight and,
        on the rows of a data covariance, before whitening (the correlations ignored)."""
        if self.cov is None:
            return self._plain_data_rows(r)
        return self._cov_memo_get(r)[2]

    # -- data covariance (rmfit.covariance) --------------------------------------------------

    def _cov_norm_rows(self, x):
        """``(norms, cols)``: every data row's data normalization at ``x`` and the free column it is (-1: fixed,
        the .azr value) -- a normgroup member uses its leader's (rmfit.covariance: a fixed reference's relvector
        terms follow the normalization)."""
        if getattr(self, "_norm_rows", None) is None:
            groups = getattr(self, "norm_groups", None)
            if groups is None:
                groups = NormGroups.from_azr(self.azr)
            pos = {k: j for j, k in enumerate(self.keys)}
            col = np.full(self.npts, -1, int)
            nom = np.ones(self.npts)
            for key, (a, b) in self.row_ranges:
                lead = groups.owner(int(key))
                d = self.segments.by_key(lead)
                j = pos.get(norm_key(groups, lead)) if d.vary_norm else None
                col[a:b] = -1 if j is None else j
                nom[a:b] = float(d.norm)
            self._norm_rows = (col, nom)
        col, nom = self._norm_rows
        n = nom.copy()
        m = col >= 0
        n[m] = np.asarray(x, float)[col[m]]
        return n, col

    def free_norms_on_relvector(self) -> Dict[str, List[int]]:
        """``{covariance file basename: [segment keys]}``: the segments with relvector-covariance rows whose data
        normalization is a FREE parameter (their own or their normgroup leader's) -- the configuration the t0 method
        excludes (ObjectiveSpec.cov_free_norm_ok)."""
        if self.cov is None or not self.cov.relative:
            return {}
        _, cols = self._cov_norm_rows(np.zeros(len(self.keys)))
        out = {}
        for g in self.cov.groups:
            if not g.relative:
                continue
            mine = np.zeros(self.npts, bool)
            mine[g.pos] = True
            segs = sorted({int(k) for k, (a, b) in self.row_ranges if np.any(mine[a:b] & (cols[a:b] >= 0))})
            if segs:
                out[os.path.basename(g.path)] = segs
        return out

    def _cov_rows(self, r, J, x):
        """Plain data rows -> the rows the objective sees: row weights, then whitening."""
        norms, cols = self._cov_norm_rows(x)
        w, Jw, w0, contrib = self.cov.apply(r, J, self.row_sw, norms=norms, norm_cols=cols)
        memo = self.__dict__.setdefault("_cov_memo", OrderedDict())
        memo[_rows_key(w)] = (w0, contrib, np.array(r, float, copy=True))
        while len(memo) > 16:
            memo.popitem(last=False)
        return w, Jw

    def _cov_memo_get(self, r):
        memo = self.__dict__.get("_cov_memo") or {}
        got = memo.get(_rows_key(np.asarray(r, float)[:self.npts]))
        if got is None:
            raise RuntimeError("covariance: these residual rows did not come from this evaluator's residuals()")
        return got

    def refreeze_covariance(self) -> int:
        """Forget the model frozen for the ``relvector`` terms; the next evaluation freezes it again
        (the engine's ``refreeze_covariance``).  Returns the number of groups with relvector terms."""
        if self.cov is None:
            return 0
        self.cov.refreeze()
        return sum(1 for g in self.cov.groups if g.relative)

    def _plain_data_rows(self, r):
        data = np.asarray(r, float)[:self.npts]
        return data / self.row_sw if self.row_sw is not None else data

    @property
    def ls_loss(self):
        """``loss`` argument for ``scipy.optimize.least_squares`` (None = linear)."""
        return make_ls_loss(self.npts, self.row_c) if self.spec.loss == "sivia" else None

    def score(self, x) -> Score:
        t0 = time.time()
        r, _ = self.residuals(x, jac=False)
        if self.cov is not None:
            chi2 = self.rows_chi2(r)
            seg = self._segment_chi2_from_contrib(self.point_chi2(r))
        else:
            data = self._plain_data_rows(r)
            chi2 = float(np.sum(data ** 2))
            seg = self._segment_chi2_from_rows(data)
        pen = self.penalties.value(x) + self.extra_penalty_value(r)
        pri = self.prior.value(x) if self.prior is not None else 0.0
        obj = self.rows_objective(r) if not self.spec.plain else chi2 + pen + pri
        c2s = (self.cov.chi2_self(self._cov_memo_get(r)[2]) if self.cov is not None and self.cov.has_reference
               else None)
        return Score(obj, chi2, pen, pri, self.npts, seg, time.time() - t0, objective_kind=self.spec.label,
                     chi2_self=c2s)

    def _segment_chi2_from_rows(self, data_rows) -> Dict[int, float]:
        out: Dict[int, float] = {}
        for key, (a, b) in self.row_ranges:
            out[key] = out.get(key, 0.0) + float(np.sum(data_rows[a:b] ** 2))
        return out

    def _segment_chi2_from_contrib(self, contrib) -> Dict[int, float]:
        out: Dict[int, float] = {}
        for key, (a, b) in self.row_ranges:
            out[key] = out.get(key, 0.0) + float(np.sum(contrib[a:b]))
        return out

    def wigner_amplitudes(self) -> Dict[int, float]:
        """``{free position: gamma_W}`` in MeV^1/2 (the bound on |rwa|)."""
        return {c: float(np.sqrt(w)) for c, w in self.wigner_limits.items()}

    def wigner_widths(self, x) -> Dict[int, float]:
        """``{free position: Gamma_W}`` in eV -- the physical width of each free
        channel at the Wigner limit, from the engine (R-matrix block only)."""
        raise NotImplementedError

    def close(self):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()



def _skip_columns(cols, local_to_global, nlocal):
    """Local free-column indices a worker need not finite-difference: those whose global column is not in ``cols``
    (indices or a bool mask over the global free vector).  ``None`` when every column is wanted."""
    if cols is None:
        return None
    c = np.asarray(cols)
    want = set(np.where(c)[0].tolist()) if c.dtype == bool else set(int(v) for v in c.ravel())
    g = range(nlocal) if local_to_global is None else local_to_global
    return [j for j, gj in enumerate(g) if int(gj) not in want]

class SingleSession(Evaluator):
    """The full model in one worker process (authoritative)."""

    def __init__(self, azr, cwd=None, flags=None, name="single", objective=None):
        self.azr = os.path.abspath(azr)
        self.cwd = cwd or os.path.dirname(self.azr)
        self.flags = dict(flags or {})
        self.name = name
        # a model with data covariances runs WITHOUT the keyword (plain rows, whitened here: see
        # rmfit.covariance); normalization groups stay with the engine
        run_azr = self.azr
        if PYAZR3:
            if has_field(self.azr, "covariance"):
                run_azr = without_fields(self.azr, os.path.splitext(self.azr)[0] + ".nocov.azr", ("covariance",))
        elif has_keyword(self.azr, "covariance"):
            run_azr = os.path.splitext(self.azr)[0] + ".nocov.azr"
            with open(run_azr, "w") as fh:
                fh.write(strip_text(open(self.azr).read(), ("covariance",)))
        self.run_azr = run_azr
        self.worker = _Worker(run_azr, self.cwd, self.flags, None, name=name).start()
        info = self.worker.info
        self.keys = info["keys"]
        self.x0 = np.asarray(info["x0"], float)
        self.n_rmatrix = info["n_rmatrix"]
        counts = info["npts"]
        edges = np.cumsum([0] + counts)
        self.row_ranges = [(k, (int(edges[i]), int(edges[i + 1])))
                           for i, k in enumerate(info["seg_keys"])]
        self.npts = int(edges[-1])
        if PYAZR3:
            self.nuisances = list(info.get("nuisances", []))
            self.segments = base_segments(self.azr).with_nuisances(self.nuisances)
            self.penalties = Penalties.from_nuisances(self.keys, self.nuisances)
            # the engine's rows of the fitted nuisances by free column (prior, limits), for the bounds
            # (local.default_bounds)
            self.nuisance_of_col = {int(r["free_index"]): r for r in self.nuisances
                                    if not r["fixed"] and r.get("free_index") is not None}
        else:
            self.segments = base_segments(self.azr)
            self.penalties = Penalties.from_segments(self.keys, self.segments, self.azr)
            # fitted target densities: {effect: densityfit info} for the bounds (local.default_bounds)
            self.density_info = ({} if not any(k.kind == "density" for k in self.keys)
                                 else __import__("pyazr").AzrModel.from_file(self.azr).target_densities)
            # fitted Doppler temperatures / sample thicknesses (2026-11-05): their lines, for the bounds
            self.doppler_info = ({} if not any(k.kind == "doppler" for k in self.keys)
                                 else __import__("pyazr").AzrModel.from_file(self.azr).dopplers)
            self.thickness_info = ({} if not any(k.kind == "thickness" for k in self.keys)
                                   else __import__("pyazr").AzrModel.from_file(self.azr).sample_thicknesses)
        self.wigner_limits = dict(info["wigner"])
        self.level_energy = info["level_energy"]
        self.fixed_amplitudes = list(info.get("fixed_amplitudes", []))
        #: every particle width with its amplitude and Wigner limit, fixed ones included (rmfit.bgpoles.width_table)
        self.width_table = list(info.get("width_table", []))
        self.prior = None
        self.park = (ParkWall.build(self.keys, self.n_rmatrix, info.get("park_levels"))
                     if self.flags.get("use_park") else None)
        self._init_scat(self.worker, np.arange(len(self.keys)), self.azr)
        self.cov = None
        self._cov_check = False
        if run_azr != self.azr:
            blocks = [RowBlock(a, b, int(key), -np.inf, np.inf) for key, (a, b) in self.row_ranges]
            self.cov = Covariance.build(self.azr, self.cwd, self.segments, blocks, self.npts)
            if self.cov is not None:
                d = self.data()
                with np.errstate(divide="ignore", invalid="ignore"):
                    q = np.concatenate([np.asarray(c, float) / np.asarray(e, float)
                                        for c, e in zip(d["cross"], d["cross_err"])])
                self.cov.check_ratios(q)
                # at the first evaluation, compare with an engine session on the model as written
                self._cov_check = os.environ.get("RMFIT_COV_CHECK", "1") != "0"
        self._init_objective(objective)

    def _check_covariance(self, x, r):
        """The engine's chi-squared of the model as written (covariance included, the relvector
        model frozen at this same first evaluation) must equal the whitened rows' (rtol 1e-8)."""
        from .keys import take
        # the engine freezes the relvector model at this evaluation; with a fixed reference, rmfit's objective uses
        # the reference instead, so compare the engine with the rows frozen at this point (chi2_self)
        chi2 = (self.cov.chi2_self(self._cov_memo_get(r)[2]) if self.cov.has_reference
                else self.rows_chi2(r)) + self.extra_penalty_value(r)   # the engine's chi2 holds the J > 0 wall
                                                                        # and the scattering lengths
        chk = _Worker(self.azr, self.cwd, self.flags, None, name=f"{self.name}_covcheck").start()
        try:
            ck = chk.info["keys"]
            xe = take(np.asarray(x, float), self.keys, ck, np.asarray(chk.info["x0"], float))
            eng = float(chk.call("eval", xe))
        finally:
            chk.stop()
        if not np.isclose(eng, chi2, rtol=1e-8, atol=1e-10):
            raise RuntimeError(f"covariance: the engine's chi2 of {os.path.basename(self.azr)} is {eng:.10g}, rmfit's "
                               f"whitened rows give {chi2:.10g} (rel {abs(eng - chi2) / max(abs(eng), 1e-300):.2e}). "
                               f"A pyazr build without data covariances (before AZURE2 4b71177) ignores the keyword; "
                               f"otherwise rmfit's row mapping or whitening differs from the engine's.")
        print(f"rmfit covariance: {self.cov.summary()}; chi2 {chi2:.6f} = engine {eng:.6f} at the first evaluation"
              + (f" (frozen there; the objective uses the fixed reference {os.path.basename(self.spec.cov_reference)})"
                 if self.cov.has_reference else ""), flush=True)

    def _call(self, cmd, payload):
        try:
            return self.worker.call(cmd, payload)
        except EvalError:
            self.worker.restart()
            raise

    def objective(self, x):
        x = np.asarray(x, float)
        if not self.spec.plain or self.cov is not None or self.park is not None or self.scat is not None:
            r, _ = self.residuals(x, jac=False)
            return self.rows_objective(r)
        chi2 = self._call("eval", x)
        if not np.isfinite(chi2):
            raise EvalError("non-finite chi-squared")
        v = chi2 + self.penalties.value(x)
        if self.prior is not None:
            v += self.prior.value(x)
        return float(v)

    def residuals(self, x, jac=False, cols=None):
        x = np.asarray(x, float)
        skip = _skip_columns(cols, None, x.size) if jac else None
        r, J = self._call("resid", (x, True, skip) if skip else (x, bool(jac)))
        if self.cov is not None:
            if not np.all(np.isfinite(r)):
                raise EvalError("non-finite residuals")
            r, J = self._cov_rows(r, J, x)
        parts = [r, self.penalties.residuals(x)]
        Jparts = [J, self.penalties.jacobian(x.size)] if jac else None
        if self.prior is not None:
            parts.append(self.prior.residuals(x))
            if jac:
                Jparts.append(self.prior.jacobian(x.size))
        if self.scat is not None:
            rs, Js = self._scat_rows(x, jac)
            parts.append(rs)
            if jac:
                Jparts.append(Js)
        if self.park is not None:
            rp, Jp = self._park_rows(x, jac)
            parts.append(rp)
            if jac:
                Jparts.append(Jp)
        r = np.concatenate(parts)
        if not np.all(np.isfinite(r)):
            raise EvalError("non-finite residuals")
        if self.cov is not None:
            if self._cov_check:
                self._cov_check = False
                self._check_covariance(x, r)
            return r, (np.vstack(Jparts) if jac else None)
        return self._weight_rows(r, np.vstack(Jparts) if jac else None)

    def _park_handle(self):
        return self.worker, np.arange(len(self.keys))

    def transform(self, x):
        return self._call("transform", np.asarray(x, float))

    def channel_rows(self, x) -> list:
        """bgpoles.engine_channel_rows at ``x``: every width parameter's fitted level energy, observed width and
        Gamma_W, fixed rows included.  pyazr 3 only."""
        return [tuple(r) for r in self._call("channel_rows", np.asarray(x, float))]

    def observed_widths(self, x) -> Dict[int, float]:
        """``{free index: observed partial width (eV)}`` of the free width parameters at ``x`` (the engine's
        observed-level record; an amplitude row converted).  pyazr 3 only."""
        return {int(k): float(v) for k, v in self._call("observed_widths", np.asarray(x, float)).items()}

    def wigner_widths(self, x):
        out = self._call("wigner_widths", np.asarray(x, float))
        return {int(k): float(v) for k, v in out.items() if int(k) < self.n_rmatrix}

    def write_output_files(self, x):
        return self._call("write_output", np.asarray(x, float))

    def data(self):
        return self._call("data", None)

    def cross(self, x):
        return self._call("cross", np.asarray(x, float))

    def point_errors(self, x):
        """Per data set the engine's effective error of each point at ``x`` (a data set with an energy_error: dy
        combined with V_x as the session holds it; refresh first for V_x at ``x``), None for the other sets."""
        return self._call("point_errors", np.asarray(x, float))

    def close(self):
        self.worker.stop()


class Sharded(Evaluator):
    """The data split across ``nshards`` worker processes."""

    def __init__(self, base_azr, workdir, nshards=24, flags=None, weights=None,
                 no_split=(), reuse=True, objective=None, balance=None):
        self.base_azr = os.path.abspath(base_azr)
        self.workdir = os.path.abspath(workdir)
        self.flags = dict(flags or {})
        if PYAZR3:
            import pyazr
            if _open_project(self.base_azr).config().get("priorCovariance"):
                # a prior covariance couples parameters of several data sets; a shard holds a subset of them and its
                # file drops the key, so the term would be missing here and present in a single session
                raise NotImplementedError(f"{os.path.basename(self.base_azr)}: a prior covariance (priorCovariance of "
                                          f"<config>) is supported in SingleSession only")
        self.segments = base_segments(self.base_azr)
        # shard files carry neither `covariance` nor `normgroup` (rmfit.model.write_shard): a follower's
        # pieces run at its own fixed norm and are rescaled here, covariance rows are whitened here
        self.norm_groups = NormGroups.from_azr(self.base_azr)
        # 2026-10-26 Jacobian-cost balancing (the evaluator: "go ahead with the Jacobian-cost shard balancing"): measure
        # each shard's residual and resid+Jacobian time once, fit R (alpha + beta k) (k = finite-differenced shift
        # columns), repack, cache the model in <workdir>/jac_balance.json for later evaluators of the same segments.
        # RMFIT_JAC_BALANCE=0 (or balance=False) keeps the objective-cost packing.
        if balance is None:
            balance = os.environ.get("RMFIT_JAC_BALANCE", "1") != "0"
        self._plan_args = (nshards, weights, tuple(no_split))
        self.balance_info = None
        cached = self._balance_cache_load() if balance else None
        # a cached result that kept the objective-cost packing ("repacked": false) builds that packing: its model
        # was measured not to pay (2026-12-13), so it is not used to pack
        self.shards: List[ShardSpec] = build_shards(self.base_azr, nshards, self.workdir,
                                                    weights=weights, no_split=no_split,
                                                    balance=(cached["model"] if cached and cached.get("repacked")
                                                             else None))
        self._start_workers()
        if balance and cached is None and len(self.shards) > 1:
            self._rebalance()
        elif cached is not None:
            self.balance_info = dict(cached, source="cache")
        self.prior = None
        self.park = (ParkWall.build(self.keys, self.n_rmatrix, self.workers[0].info.get("park_levels"))
                     if self.flags.get("use_park") else None)
        # the shards carry no <scatteringLengths> (model.write_shard); the rows come from the base model's lines
        self._init_scat(self.workers[0], self.maps[0], self.base_azr)
        self.timings: List[float] = []
        self._init_covariance()
        self._init_objective(objective)

    def _start_workers(self):
        self.workers: List[_Worker] = []
        for s in self.shards:
            self.workers.append(_Worker(s.azr, self.workdir, self.flags, s.seg_map, name=s.name))
        for w in self.workers:
            w.start()
        self._assemble()

    # -- Jacobian-cost balancing -------------------------------------------------

    def _balance_signature(self) -> str:
        nshards, weights, no_split = self._plan_args
        env = {k: os.environ.get(k, "") for k in ("RMFIT_SPLIT_SUM", "RMFIT_CONV_PPS", "RMFIT_BALANCE_PIECE")}
        if PYAZR3:
            # every record of the project that is not a level: the data sets and what they name (targets, beams, ...)
            import pyazr
            records = [r.text for r in _open_project(self.base_azr).records().values()]
            blob = json.dumps(dict(records=records,
                                   nshards=nshards, weights=weights, no_split=list(no_split), env=env), sort_keys=True)
        else:
            from .model import block_lines
            text = open(self.base_azr).read()
            blob = json.dumps(dict(seg=block_lines(text, "segmentsData"), tint=block_lines(text, "targetInt"),
                                   nshards=nshards, weights=weights, no_split=list(no_split), env=env), sort_keys=True)
        return hashlib.md5(blob.encode()).hexdigest()

    def _balance_cache_path(self):
        return os.path.join(self.workdir, "jac_balance.json")

    def _balance_cache_load(self):
        try:
            d = json.load(open(self._balance_cache_path()))
        except (OSError, ValueError):
            return None
        if d.get("signature") != self._balance_signature():
            return None
        return d if (d.get("model") or d.get("repacked") is False) else None

    def _measure_shards(self, x):
        segs = self.segments
        rows = []
        for w, m_, s in zip(self.workers, self.maps, self.shards):
            t0 = time.time(); w.call("resid", (x[m_], False)); tr = time.time() - t0
            t0 = time.time(); w.call("resid", (x[m_], True)); tj = time.time() - t0
            rows.append(dict(name=s.name, plain=tr, jac=tj, cost=float(sum(p.cost for p in s.pieces)),
                             k=shard_shift_count(self.base_azr, s.pieces, segs),
                             pieces=[(int(p.base_key), float(p.cost)) for p in s.pieces]))
        return rows

    def _plan_of(self, shards=None):
        """The current packing as a comparable value: per shard, the set of (segment, energy range) pieces."""
        return sorted(tuple(sorted((int(p.base_key), p.e_lo, p.e_hi) for p in s.pieces))
                      for s in (shards if shards is not None else self.shards))

    def _repack(self, model):
        """Rebuild the shards and workers for ``model`` (None: the objective-cost packing); returns seconds."""
        nshards, weights, no_split = self._plan_args
        t0 = time.time()
        self.close()
        self.shards = build_shards(self.base_azr, nshards, self.workdir, weights=weights, no_split=no_split,
                                   balance=model)
        self._start_workers()
        return time.time() - t0

    def _rebalance(self):
        """Measure, fit the cost model, repack if it predicts a >= 15 % shorter Jacobian; up to
        RMFIT_BALANCE_ROUNDS (2) rounds; cache the result.

        2026-12-13 (a campaign of ~4000 free parameters, 6 shards: two rounds took 17,086 and 41,380 s and
        the Jacobian stayed at 240 and 300 s): the per-segment correction is taken from the measured resid+Jacobian
        time, not the residual time, so a shard whose Jacobian is far dearer than alpha times its residual (there
        80x, alpha 14) is costed as measured; a plan that packs the shards as they are is not rebuilt; a repack is
        measured in the next round and, if it did not deliver the gain it was made for, the best measured packing is
        restored and the rounds stop; a result that keeps the objective-cost packing is cached as such."""
        x = np.asarray(self.x0, float)
        t_start = time.time()
        nshards, weights, no_split = self._plan_args
        gain = float(os.environ.get("RMFIT_BALANCE_MIN_GAIN", "0.15"))   # repack only for a predicted gain >= 15 %
        nround = max(1, int(os.environ.get("RMFIT_BALANCE_ROUNDS", "2")))
        from scipy.optimize import nnls
        allrows, rounds = [], []
        factors: Dict[str, float] = {}
        model = None
        msgs = []
        best = None          # (fastest measured slowest shard, model of that packing or None for objective-cost)
        current_model = None
        rebuild_s = 0.0
        for rnd in range(nround + 1):
            try:
                rows = self._measure_shards(x)
            except EvalError as err:
                msgs.append(f"round {rnd + 1}: measurement failed at x0 ({err})")
                break
            Jmax = max(r["jac"] for r in rows)
            if rounds:
                # this measures the previous round's repack: keep it only if it delivered the gain it was made for
                # (a negative RMFIT_BALANCE_MIN_GAIN forces repacks, as the tests do)
                rounds[-1]["measured_max"] = Jmax
                prev = best[0]
                if Jmax < prev:
                    best = (Jmax, current_model)
                if Jmax >= max(1.0, 1.0 - gain) * prev:
                    msgs.append(f"the repack measured {Jmax:.3g} s against {prev:.3g} s before -- restored the "
                                f"{'objective-cost' if best[1] is None else 'earlier'} packing")
                    rebuild_s += self._repack(best[1])
                    current_model = best[1]
                    break
                if not Jmax < (1.0 - gain) * prev:
                    msgs.append(f"the repack measured {Jmax:.3g} s against {prev:.3g} s before, less than "
                                f"{100 * gain:.0f} % -- kept, no further round")
                    break
            else:
                best = (Jmax, None)
            if rnd == nround:
                break
            allrows += rows
            R = np.array([r["plain"] for r in allrows])
            Jt = np.array([r["jac"] for r in allrows])
            k = np.array([r["k"] for r in allrows], float)
            if np.any(k > 0):
                (alpha, beta), _ = nnls(np.column_stack([R, k * R]), Jt)
            else:
                alpha, beta = float(np.sum(Jt * R) / max(np.sum(R * R), 1e-300)), 0.0
            alpha = max(float(alpha), 1.0)
            # per-segment correction: the cost-weighted mean, over the shards holding it, of the measured
            # resid+Jacobian time over the modelled one (cost (alpha + beta k)); costs are in seconds from round 2 on
            num, den = {}, {}
            for r in rows:
                q = r["jac"] / max(r["cost"] * (alpha + beta * r["k"]), 1e-300)
                for key, c in r["pieces"]:
                    num[key] = num.get(key, 0.0) + c * q
                    den[key] = den.get(key, 0.0) + c
            for key in num:
                if den[key] > 0:
                    factors[str(key)] = factors.get(str(key), 1.0) * num[key] / den[key]
            model = dict(alpha=float(alpha), beta=float(beta), factors=dict(factors),
                         default_factor=float(np.median(list(factors.values()))) if factors else 1.0)
            bins, loads = plan_balanced(self.base_azr, nshards, weights, no_split, True, model)
            pred = float(np.max(loads))
            rec = dict(round=rnd + 1, measured=rows, measured_max_before=Jmax, alpha=float(alpha), beta=float(beta),
                       predicted=[float(t) for t in loads], predicted_max=pred)
            rounds.append(rec)
            same = self._plan_of([type("S", (), {"pieces": b})() for b in bins if b]) == self._plan_of()
            # a negative minimum gain forces the repack (tests): the same packing is then rebuilt too, else the
            # outcome of a forced repack hangs on timing noise of 0.01 s shards (gate 2003042, 2026-12-18)
            if (same and gain >= 0) or not pred < (1.0 - gain) * Jmax:
                rec["repacked"] = False
                msgs.append(f"round {rnd + 1}: slowest shard {Jmax:.3g} s, plan predicts {pred:.3g} s"
                            + (" with the same packing" if same else "") + " -- kept")
                break
            rebuild_s += self._repack(model)
            current_model = model
            rec["repacked"] = True
            msgs.append(f"round {rnd + 1}: slowest shard {Jmax:.3g} s (alpha {alpha:.2f}, beta {beta:.2f}), "
                        f"repacked for {pred:.3g} s")
        repacked = current_model is not None
        info = dict(signature=self._balance_signature(), model=current_model if repacked else model, rounds=rounds,
                    repacked=repacked, created=time.strftime("%Y-%m-%d %H:%M"), rebuild_s=rebuild_s)
        if best is not None:
            info["measured_max"] = best[0]
        if repacked:
            t0 = time.time()
            self._broadcast("resid", lambda m_: (x[m_], True))
            info["after_parallel_jac"] = time.time() - t0
            msgs.append(f"a parallel resid+Jacobian now takes {info['after_parallel_jac']:.3g} s")
        if rebuild_s:
            msgs.append(f"rebuilding the shards took {rebuild_s:.0f} s")
        info["overhead_s"] = time.time() - t_start
        self.balance_info = info
        if rounds:
            try:
                tmp = self._balance_cache_path() + ".tmp"
                json.dump(info, open(tmp, "w"), indent=1)
                os.replace(tmp, self._balance_cache_path())
            except OSError:
                pass
        print("rmfit shards (Jacobian balancing): " + "; ".join(msgs) + f" ({info['overhead_s']:.0f} s)", flush=True)

    def _norm_owner(self, base_key):
        """``(column of the norm segment base_key uses or None, its nominal value)``: the
        group leader's for a normgroup follower."""
        lead = self.norm_groups.owner(int(base_key))
        d = self.segments.by_key(lead)
        pos = {k: j for j, k in enumerate(self.keys)}
        return (pos.get(norm_key(self.norm_groups, lead)) if d.vary_norm else None), float(d.norm)

    def _init_covariance(self):
        """Follower rescaling data (``self.follow``) and the covariance groups (``self.cov``)."""
        self.follow = {}
        need_data = bool(self.norm_groups) or has_keyword(self.base_azr, "covariance")
        parts = self._broadcast("data", lambda m_: None) if need_data else None
        q_all = np.full(self.npts, np.nan)
        for si, entries in enumerate(self.layout):
            for ei, (p, (sa, sb), (ga, gb), ncol, nominal) in enumerate(entries):
                if p.kind == "conv":
                    with np.errstate(divide="ignore", invalid="ignore"):
                        q_all[ga:gb] = p.conv.value / p.conv.error
                    continue
                if parts is None:
                    continue
                d = parts[si]
                with np.errstate(divide="ignore", invalid="ignore"):
                    q = np.asarray(d["cross"][ei], float) / np.asarray(d["cross_err"][ei], float)
                q_all[ga:gb] = q
                if p.base_key in self.norm_groups.leader:
                    col, nom = self._norm_owner(p.base_key)
                    n0 = (float(p.norm0 if p.norm0 is not None else 1.0) if PYAZR3
                          else float(p.tokens[norm_field(p.tokens)]))
                    self.follow[(si, ei)] = (col, nom, n0, np.where(np.isfinite(q), q, 0.0),
                                             np.asarray(d["cross_err"][ei], float) != 0)
        self.cov = None
        if has_keyword(self.base_azr, "covariance"):
            blocks = []
            for entries in self.layout:
                for p, _, (ga, gb), _, _ in entries:
                    if p.kind == "conv":
                        blocks.append(RowBlock(ga, gb, int(p.base_key), -np.inf, np.inf, "energy"))
                    else:
                        blocks.append(RowBlock(ga, gb, int(p.base_key), float(p.e_lo), float(p.e_hi), "file"))
            self.cov = Covariance.build(self.base_azr, os.path.dirname(self.base_azr), self.segments,
                                        blocks, self.npts)
            if self.cov is not None:
                self.cov.check_ratios(q_all)

    # -- layout -----------------------------------------------------------------

    def _assemble(self):
        """Global keys = the (identical) R-matrix block of every shard, then the
        union of norm/shift keys ordered by base segment key (plus the norms of
        convolved segments, which no shard carries)."""
        infos = [w.info for w in self.workers]
        for i in infos:     # a shard states a shared normalization record as its leader's own norm
            i["keys"] = record_norm_keys(i["keys"], self.norm_groups)
        rblocks = [i["keys"][:i["n_rmatrix"]] for i in infos]
        for rb in rblocks[1:]:
            if rb != rblocks[0]:
                raise RuntimeError("shards disagree on the R-matrix parameter block")
        self.n_rmatrix = len(rblocks[0])
        tailset = {k for i in infos for k in i["keys"][i["n_rmatrix"]:]}
        conv_norm_nominal = {}
        for s in self.shards:
            for p in s.pieces:
                if p.kind == "conv":
                    d = self.segments.by_key(self.norm_groups.owner(p.base_key))
                    if d.vary_norm:
                        k = norm_key(self.norm_groups, d.key)
                        tailset.add(k)
                        conv_norm_nominal[k] = d.norm
        tail = sorted(tailset, key=lambda k: (k.kind != "norm", k.seg, _TAIL_ORDER.get(k.kind, 0), k.term or 0))
        self.keys = list(rblocks[0]) + tail
        nfree = len(self.keys)
        self.maps = [index_map(i["keys"], self.keys) for i in infos]
        for m_, i in zip(self.maps, infos):
            if np.any(m_ < 0):
                raise RuntimeError("a shard key is missing from the global keys")
        # x0: R-block from shard 0, norms/shifts from whichever shard has them
        x0 = np.zeros(nfree)
        for m_, i in zip(self.maps, infos):
            x0[m_] = i["x0"]
        for j, k in enumerate(self.keys):
            if k in conv_norm_nominal:
                x0[j] = conv_norm_nominal[k]
        self.x0 = x0
        # rows: shard order, piece order inside a shard.  self.layout[s] is a
        # list of (piece, shard_slice, global_slice, norm_col or None, nominal)
        pos = {k: j for j, k in enumerate(self.keys)}
        self.row_ranges = []
        self.shard_rows = []
        self.layout = []
        self.has_conv = False
        off = 0
        for s, i in zip(self.shards, infos):
            a = off
            soff = 0
            entries = []
            if len(i["npts"]) != len(s.pieces):
                raise RuntimeError(f"{s.name}: engine reports {len(i['npts'])} segments for {len(s.pieces)} pieces")
            for p, n in zip(s.pieces, i["npts"]):
                if p.kind == "conv":
                    if n != p.conv.n_grid:
                        raise RuntimeError(f"{s.name}: conv piece {p.base_key} grid has {n} points, expected {p.conv.n_grid}")
                    d = self.segments.by_key(self.norm_groups.owner(p.base_key))
                    ncol = pos.get(norm_key(self.norm_groups, d.key)) if d.vary_norm else None
                    entries.append((p, (soff, soff + n), (off, off + p.conv.n_data), ncol, d.norm))
                    self.row_ranges.append((int(p.base_key), (off, off + p.conv.n_data)))
                    off += p.conv.n_data
                    self.has_conv = True
                else:
                    if n != p.npts:
                        raise RuntimeError(f"{s.name}: piece {p.base_key} [{p.e_lo},{p.e_hi}] loaded {n} points, planned {p.npts}")
                    entries.append((p, (soff, soff + n), (off, off + n), None, None))
                    self.row_ranges.append((int(p.base_key), (off, off + n)))
                    off += n
                soff += n
            self.layout.append(entries)
            self.shard_rows.append((a, off))
        self.npts = off
        if PYAZR3:
            # the nuisances of every shard on the global columns and the base model's data-set keys: the priors
            # (Penalties) and the values of the base table's nuisance fields come from the shards' parameter rows
            self.nuisances = []
            for s, m_, i in zip(self.shards, self.maps, infos):
                smap = s.seg_map
                for r in i.get("nuisances", []):
                    r = dict(r)
                    if r.get("free_index") is not None:
                        r["free_index"] = int(m_[int(r["free_index"])])
                    if r.get("segment_key") is not None:
                        r["segment_key"] = int(smap[int(r["segment_key"])])
                    self.nuisances.append(r)
            # a normalization-group follower is written into its shard with the fixed norm 1 (model.write_shard): its
            # row says nothing about the base model, where it follows the group's first member
            followers = set(self.norm_groups.leader)
            self.segments.with_nuisances([r for r in self.nuisances
                                          if not (r["kind"] == "norm" and r.get("segment_key") in followers)])
            self.penalties = Penalties.from_nuisances(self.keys, self.nuisances)
            self.nuisance_of_col = {int(r["free_index"]): r for r in self.nuisances
                                    if not r["fixed"] and r.get("free_index") is not None}
        else:
            self.penalties = Penalties.from_segments(self.keys, self.segments, self.base_azr)
        self.wigner_limits = dict(infos[0]["wigner"])
        self.level_energy = infos[0]["level_energy"]
        self.fixed_amplitudes = list(infos[0].get("fixed_amplitudes", []))

    # -- evaluation -------------------------------------------------------------

    def _broadcast(self, cmd, payload_for):
        """Send to every worker, collect in order, restarting a dead worker
        once and retrying its task."""
        for w, m_ in zip(self.workers, self.maps):
            w.send(cmd, payload_for(m_))
        out = []
        for w, m_ in zip(self.workers, self.maps):
            try:
                out.append(w.recv())
            except EvalError as err:
                w.restart()
                try:
                    out.append(w.call(cmd, payload_for(m_)))
                except EvalError as err2:
                    raise EvalError(f"{err}; retry after restart also failed: {err2}")
        return out

    def objective(self, x):
        x = np.asarray(x, float)
        t0 = time.time()
        if (self.has_conv or not self.spec.plain or self.follow or self.cov is not None or self.park is not None
                or self.scat is not None):
            r, _ = self.residuals(x, jac=False)
            self.timings.append(time.time() - t0)
            return self.rows_objective(r)
        parts = self._broadcast("eval", lambda m_: x[m_])
        self.timings.append(time.time() - t0)
        chi2 = float(np.sum(parts))
        if not np.isfinite(chi2):
            raise EvalError("non-finite chi-squared")
        v = chi2 + self.penalties.value(x)
        if self.prior is not None:
            v += self.prior.value(x)
        return v

    def shard_times(self, x, repeat=1):
        """Per-shard wall time of one evaluation (for weight calibration)."""
        x = np.asarray(x, float)
        times = np.zeros(len(self.workers))
        for _ in range(repeat):
            for i, (w, m_) in enumerate(zip(self.workers, self.maps)):
                t0 = time.time()
                w.call("eval", x[m_])
                times[i] += time.time() - t0
        return times / repeat

    def residuals(self, x, jac=False, cols=None):
        x = np.asarray(x, float)
        nfree = x.size

        def payload(m_):
            skip = _skip_columns(cols, m_, len(m_)) if jac else None
            return (x[m_], True, skip) if skip else (x[m_], bool(jac))
        parts = self._broadcast("resid", payload)
        r = np.empty(self.npts)
        J = np.zeros((self.npts, nfree)) if jac else None
        for si, (entries, m_, (rs, Js)) in enumerate(zip(self.layout, self.maps, parts)):
            for ei, (p, (sa, sb), (ga, gb), ncol, nominal) in enumerate(entries):
                if p.kind == "data":
                    fw = self.follow.get((si, ei)) if self.follow else None
                    if fw is not None:
                        # a normgroup follower, evaluated at its own fixed norm n0: rescale to the
                        # leader's norm n, r = (n0/n)(r0 + q) - q with q = d/sigma per row
                        col, nom, n0, q, ok = fw
                        n = float(x[col]) if col is not None else nom
                        a = rs[sa:sb] + q
                        r[ga:gb] = np.where(ok, (n0 / n) * a - q, 0.0)
                        if jac:
                            for j, gj in enumerate(m_):
                                J[ga:gb, gj] += (n0 / n) * Js[sa:sb, j]
                            if col is not None:
                                J[ga:gb, col] += np.where(ok, -(n0 / (n * n)) * a, 0.0)
                        continue
                    r[ga:gb] = rs[sa:sb]
                    if jac:
                        for j, gj in enumerate(m_):
                            J[ga:gb, gj] += Js[sa:sb, j]
                    continue
                c = p.conv
                f = c.W @ rs[sa:sb]                   # convolved fit at the data energies
                n = float(x[ncol]) if ncol is not None else float(nominal)
                e = c.error * n
                ok = e != 0
                rr = np.zeros(c.n_data)
                rr[ok] = (f[ok] - c.value[ok] * n) / e[ok]
                r[ga:gb] = rr
                if jac:
                    Jc = c.W @ Js[sa:sb, :]             # (n_data, n_shard_free)
                    scale = np.zeros(c.n_data)
                    scale[ok] = 1.0 / e[ok]
                    for j, gj in enumerate(m_):
                        J[ga:gb, gj] += Jc[:, j] * scale
                    if ncol is not None:
                        dn = np.zeros(c.n_data)
                        dn[ok] = -f[ok] / (c.error[ok] * n * n)
                        J[ga:gb, ncol] += dn
        if self.cov is not None:
            if not np.all(np.isfinite(r)):
                raise EvalError("non-finite residuals")
            r, J = self._cov_rows(r, J, x)
        rows = [r, self.penalties.residuals(x)]
        Jrows = [J, self.penalties.jacobian(nfree)] if jac else None
        if self.prior is not None:
            rows.append(self.prior.residuals(x))
            if jac:
                Jrows.append(self.prior.jacobian(nfree))
        if self.scat is not None:
            rs, Js = self._scat_rows(x, jac)
            rows.append(rs)
            if jac:
                Jrows.append(Js)
        if self.park is not None:
            rp, Jp = self._park_rows(x, jac)
            rows.append(rp)
            if jac:
                Jrows.append(Jp)
        r = np.concatenate(rows)
        if not np.all(np.isfinite(r)):
            raise EvalError("non-finite residuals")
        if self.cov is not None:
            return r, (np.vstack(Jrows) if jac else None)
        return self._weight_rows(r, np.vstack(Jrows) if jac else None)

    def transform(self, x):
        x = np.asarray(x, float)
        # the R-matrix block is what transform reports; any shard can do it
        w, m_ = self.workers[0], self.maps[0]
        return w.call("transform", x[m_])

    def row_excitation(self) -> np.ndarray:
        out = np.full(self.npts, np.nan)
        parts = self._broadcast("data", lambda m_: None)
        for entries, d in zip(self.layout, parts):
            exc = d.get("excitation", [])
            for q, (p, (sa, sb), (ga, gb), ncol, nom) in enumerate(entries):
                if p.kind != "conv" and q < len(exc) and len(exc[q]) == gb - ga:
                    out[ga:gb] = np.asarray(exc[q], float)
        return out

    def _park_handle(self):
        return self.workers[0], self.maps[0]

    def channel_rows(self, x) -> list:
        x = np.asarray(x, float)
        w, m_ = self.workers[0], self.maps[0]
        return [tuple(r) for r in w.call("channel_rows", x[m_])]

    def observed_widths(self, x) -> Dict[int, float]:
        x = np.asarray(x, float)
        w, m_ = self.workers[0], self.maps[0]
        out = w.call("observed_widths", x[m_])
        return {int(k): float(v) for k, v in out.items() if int(k) < self.n_rmatrix}

    def wigner_widths(self, x):
        x = np.asarray(x, float)
        w, m_ = self.workers[0], self.maps[0]
        out = w.call("wigner_widths", x[m_])
        return {int(k): float(v) for k, v in out.items() if int(k) < self.n_rmatrix}

    def close(self):
        for w in self.workers:
            w.stop()


def nudge_zero_widths(x, keys, eps=1e-6):
    """A copy of ``x`` with every free width amplitude that is EXACTLY 0 set to ``eps`` (2026-09-30: AZURE2
    writes no parameter for a zero width, so a baked model re-read by the engine has one key fewer per zero
    and the bake check refuses it; 1e-6 MeV^1/2 is negligible).  Returns ``(x, [nudged key names])``."""
    x = np.array(x, float, copy=True)
    nudged = []
    for j, k in enumerate(keys):
        if k.kind == "width" and j < x.size and x[j] == 0.0:
            x[j] = eps
            nudged.append(str(k))
    return x, nudged


def bake(base_azr, x, keys, path, flags, workdir=None, output_dir=None,
         verify_rtol=1e-4, name="bake", objective=None, separate=True, separate_max_cost=10.0):
    """Write ``x`` (given in ``keys`` order) into a copy of ``base_azr`` at
    ``path`` plus a companion ``<path stem>.sav`` carrying every parameter
    (norms and shifts included), and verify the pair by re-evaluating it in a
    fresh session: the objective must agree to ``verify_rtol``.

    pyazr 3: the files are written by ``pyazr.Session.save_fit`` in a worker process (:func:`_bake_write_p3`); the
    check below is rmfit's own.  pyazr 2 (:func:`_bake_write_p2`): this replaces ``pyazr.azure2.save_fit``.  ``save_fit``
    opens its verification session inside the same process as the fit
    session, and on a large model that second session has come back
    with a parameter table that does not match the first (the engine keeps
    per-process state); here every session is its own process.

    Returns ``(azr_path, sav_path, Score)``.
    """
    from .keys import take
    workdir = workdir or os.path.join(os.path.dirname(os.path.abspath(base_azr)), "variants")
    x, nudged = nudge_zero_widths(x, keys)
    if nudged:
        print(f"bake: {len(nudged)} free width(s) at exactly 0 nudged to 1e-6 so the written model keeps them as parameters: "
              + ", ".join(nudged[:6]) + (" ..." if len(nudged) > 6 else ""))
    src = single_variant(base_azr, f"{name}_src", workdir)
    with SingleSession(src, cwd=workdir, flags=flags, name=f"{name}_src", objective=objective) as ev:
        xs = take(np.asarray(x, float), keys, ev.keys, ev.x0)
        # coverage by the same mapping take() uses, so a segment-keyed norm/shift of a ledger written before 2026-12-17
        # (norm[seg4]) counts for its record-keyed column (norm[Kashy1961]); a plain set comparison refused every such
        # export (a campaign, 2026-12-18: "36 free parameters of the base model are not in keys")
        from .keys import index_map
        covered = {int(j) for j in index_map(list(keys), list(ev.keys)) if j >= 0}
        if len(covered) != len(ev.keys):
            missing = [k for j, k in enumerate(ev.keys) if j not in covered]
            raise ValueError(f"bake: {len(missing)} free parameters of the base model are not in keys: "
                             + ", ".join(str(k) for k in list(missing)[:6]))
        want = ev.score_at(xs)
        from .enginepin import keeps_close_levels
        if separate and not keeps_close_levels():
            # 2026-10-10: on a build before dev e239a12 same-J^pi levels < 1 keV apart merge when the written file is read
            # back; move the broader member of any pair < 1.5 keV away to 2.5 keV first (local.separate_close_levels), if
            # that costs less than ``separate_max_cost`` in the objective.  Narrow pairs are refused there and fail below as
            # before.  2026-11-08 (the evaluator): a newer engine reads such a pair back as two levels, so the fit is written as it is.
            from .local import separate_close_levels
            xn, moved, refused = separate_close_levels(ev, xs)
            for r in refused:
                print(f"bake: same-J^pi pair NOT separated: {r}")
            if moved:
                trial = ev.score_at(xn); cost = trial.objective - want.objective
                desc = "; ".join(f"{m['level']} {m['e_from']:.6f} -> {m['e_to']:.6f} MeV ({m['shift_kev']:+.2f} keV, Gamma "
                                 f"{m['gamma_kev']:.4g} keV, was {m['gap_kev']:.3f} keV from {m['other']})" for m in moved)
                if cost > separate_max_cost:
                    raise ValueError(f"bake: separating near-degenerate levels would cost {cost:+.3f} > {separate_max_cost:g} "
                                     f"in the objective: {desc}")
                print(f"bake: separated near-degenerate same-J^pi level(s) before writing, objective {want.objective:.3f} -> "
                      f"{trial.objective:.3f} ({cost:+.3f}): {desc}")
                xs, want = xn, trial
        rmask = np.array([k.kind in ("energy", "width") for k in ev.keys])
        want_levels = ev.score_at(np.where(rmask, xs, ev.x0))   # norms/shifts at nominal
        src_keys = list(ev.keys)
        if not PYAZR3:
            snap = ev.worker.call("snapshot", None)
            # 2026-10-24: every parameter's physical value, fixed ones included.  A fixed parameter is fixed in rwa
            # space and its observed value moves with the other amplitudes of its level (Brune's 1 + sum gamma^2 dS/dE,
            # closed channels included), so keeping the seed file's observed value for it is another model on re-read:
            # one archived candidate failed this check (14 fixed widths of frozen levels with
            # free ANCs, up to +13 %).  A pyazr without transform_all_rwa_full (before 2026-10-12) writes the free
            # parameters only, as before.
            try:
                phys_all = np.asarray(ev.worker.call("transform_all", xs), float)
            except Exception as err:
                phys_all = None
                print(f"bake: fixed parameters NOT rewritten (this pyazr cannot transform them: "
                      f"{str(err).strip().splitlines()[-1]}); a level whose free amplitudes moved may fail the check")
            phys = None if phys_all is not None else np.asarray(ev.transform(xs), float)
            if phys_all is not None and not np.all(np.isfinite(phys_all)):
                # 2026-11-24 (a level whose energy coincides with a channel threshold to within 1 keV): the engine's
                # transform gives NaN for a channel whose threshold coincides with the level energy (penetrability at zero
                # energy), and the NaN written into <levels> makes the file un-loadable ("AZURE2 could not initialize").  An
                # amplitude that is exactly 0 has physical width 0 whatever its penetrability, so write 0; any other
                # non-finite value is a real failure and stops the bake.
                rwa_full = np.asarray(snap["all_rwa"], float).copy()
                free = [i for i, p in enumerate(snap["parameters"]) if not p.fixed]
                if len(free) == xs.size:
                    rwa_full[free] = xs
                bad = np.where(~np.isfinite(phys_all))[0]
                zero = [int(i) for i in bad if rwa_full[i] == 0.0]
                if len(zero) < bad.size:
                    other = [snap["names"][i] for i in bad if int(i) not in zero]
                    raise RuntimeError(f"bake: non-finite physical value for {len(other)} parameter(s) with a nonzero "
                                       f"amplitude: {other[:6]}")
                phys_all = phys_all.copy()
                phys_all[zero] = 0.0
                print(f"bake: {len(zero)} zero-amplitude parameter(s) with a non-finite physical value (channel threshold at "
                      f"the level energy) written as 0: " + ", ".join(snap["names"][i] for i in zero[:6]))
    if PYAZR3:
        path, sav = _bake_write_p3(base_azr, xs, src_keys, path, flags, workdir, output_dir, name)
    else:
        path, sav = _bake_write_p2(base_azr, xs, snap, phys_all, phys, path, flags, output_dir)
    chk = single_variant(path, f"{name}_chk", workdir)
    with SingleSession(chk, cwd=workdir, flags=flags, name=f"{name}_chk", objective=objective) as ev2:
        x2 = take(xs, ev.keys, ev2.keys, ev2.x0)
        if set(ev2.keys) != set(ev.keys):
            # 2026-09-16: this fires when the written model is not the same model.  The
            # case seen: the polish had drifted two same-J^pi levels to within 0.66 keV
            # (under a keV apart), and the engine reading the written file treats them as
            # ONE level, so the group's labels shift (9/2+#6 -> #5) and 8 keys disappear.
            # Delete the files as the rtol branch does -- leaving them on disk left a
            # directory holding a `<name>.azr` that looks like an export and is not.
            missing = sorted(map(str, set(ev.keys) - set(ev2.keys)))
            extra = sorted(map(str, set(ev2.keys) - set(ev.keys)))
            for f in (path, sav):
                if os.path.exists(f):
                    os.remove(f)
            raise RuntimeError(
                "the baked model has a different free-parameter set than its source (files removed): "
                f"{len(missing)} key(s) lost, e.g. {missing[:4]}; {len(extra)} gained, e.g. {extra[:4]}. "
                "Two levels of one J^pi read as one are the usual cause: at the identical energy, with one level ID, "
                "or (builds before dev e239a12) within 1 keV.")
        got = ev2.score_at(x2)
        # the baked file on its own (no .sav) must reproduce the source evaluated the same way: that is what the GUI or
        # a CLI run with a blank external parameter file sees.  pyazr 3 writes the fitted norms and shifts into the .azr
        # (save_fit norms="fitted"), so its own values are the whole fit; pyazr 2 keeps them nominal (<levels> only).
        levels_only = ev2.score_at(ev2.x0)
    d_obj = abs(got.objective - want.objective) / abs(want.objective)
    if PYAZR3:
        want_levels = want
    d_lev = abs(levels_only.chi2 - want_levels.chi2) / abs(want_levels.chi2)
    if d_obj > verify_rtol or d_lev > verify_rtol:
        for f in (path, sav):
            if os.path.exists(f):
                os.remove(f)
        raise RuntimeError(
            f"bake verification failed (rtol {verify_rtol:g}): source objective {want.objective:.6f}, "
            f"baked {got.objective:.6f} (rel {d_obj:.2e}); {'the .azr alone' if PYAZR3 else '<levels>-only'} chi2 {levels_only.chi2:.6f} vs "
            f"{want_levels.chi2:.6f} (rel {d_lev:.2e}); files removed")
    got.roundtrip = dict(objective_rel=d_obj, levels_rel=d_lev, levels_only_chi2=levels_only.chi2)
    return path, sav, got


def _bake_write_p2(base_azr, xs, snap, phys_all, phys, path, flags, output_dir):
    """bake's files on pyazr 2: the session's physical values written into a copy of the .azr by ``AzrModel``, and the
    companion .sav (every parameter, basis tag first).  Returns ``(path, sav)``."""
    from pyazr import AzrModel
    mdl = AzrModel.from_file(base_azr)
    if phys_all is not None:
        mdl.apply_fit(snap["parameters"], phys_all, physical=True, include_fixed=True, pairs=snap["pairs"])
    else:
        mdl.apply_fit(snap["parameters"], phys, physical=True, pairs=snap["pairs"])
    if output_dir is not None:
        mdl.set_output_dir(output_dir)
    path = os.path.abspath(path)
    mdl.write(path)
    sav = os.path.splitext(path)[0] + ".sav"
    # 2026-10-22: the keyword blocks rmfit handles itself must survive the write (an older pyazr
    # drops what it does not know, and the written model would silently be another objective)
    from .covariance import line_keyword, segment_lines
    # 2026-10-24: and `total` (a pyazr that does not know it may drop it, and the segment becomes elastic only)
    kw = lambda f: [(line_keyword(t, "covariance"), line_keyword(t, "normgroup"), line_keyword(t, "total"))
                    for t in segment_lines(f)]
    if kw(path) != kw(base_azr):
        os.remove(path)
        raise RuntimeError("bake: the written model lost or changed `covariance`/`normgroup`/`total` keywords "
                           "(pyazr AzrModel of this build); file removed")
    free_index = {p.index: p.free_index for p in snap["parameters"]}
    # AZURE2 tags every parameter file with the amplitudes it holds (0 standard,
    # 1 Brune, 2 Park) and converts on read when a run in the other alternative
    # basis loads it; an untagged file is taken as Brune's, which would be wrong
    # for a Park-mode campaign.  The '#' keeps positional (numpy.loadtxt) readers
    # unaffected.
    basis = 2 if flags.get("use_park") else (1 if flags.get("use_brune", True) else 0)
    with open(sav, "w") as fh:
        fh.write(f"{'#parametrization':>28s} {float(basis): .7e} {0.0: .7e}\n")
        for i, (nm, fx, v) in enumerate(zip(snap["names"], snap["fixed"], snap["all_rwa"])):
            fi = free_index.get(i)
            val = xs[fi] if (not fx and fi is not None and fi < xs.size) else v
            fh.write(f"{nm:>28s} {float(val): .7e} {0.0: .7e}\n")
    return path, sav


def _bake_write_p3(base_azr, xs, src_keys, path, flags, workdir, output_dir, name):
    """bake's files on pyazr 3: ``Session.save_fit`` in a worker of its own.  Returns ``(path, sav)``."""
    from .keys import take
    # The snapshot is Session.save_fit, in a process of its own on the base model as written (its covariance
    # fields included; the evaluator above ran a .nocov copy): every level's physical values into the rows they
    # come from, fixed parameters included (a fixed parameter is fixed in the fit's basis, so its observed value
    # moves with the other amplitudes of its level), the fitted nuisances (norms, shifts, shift functions) into the
    # records they come from with their priors' stated centres kept (norms="fitted"), and the companion parameter
    # file with every parameter and its basis tag.  Until 2026-12-20 the nuisances stayed at the base file's values
    # (norms="nominal", a format-2 habit: there a norm's value was also its prior centre), so the .azr alone -- the GUI,
    # a plain `AZURE2 calculate` -- was the fitted <levels> with pre-fit norms and shifts (a campaign's export: 54 of
    # 1,010 parameters, a norm at 1.20 for a fitted 0.99, a 41 keV energy offset at 0).
    # pyazr's own re-read check is off: the check below does it in fresh processes with rmfit's objective.
    path = os.path.abspath(path)
    # save_fit rewrites a snapshot's relative paths for its directory but cannot rewrite those inside a data
    # covariance file, and refuses such a project in another directory: so the session that writes the snapshot
    # opens a copy of the base model in the snapshot's own directory (its output in the work directory)
    from .azr3 import write_variant
    from .model import link_data_dirs
    dest = os.path.dirname(path)
    os.makedirs(dest, exist_ok=True)
    link_data_dirs(base_azr, dest)
    save_out = os.path.join(workdir, f"output_{name}_save")
    os.makedirs(save_out, exist_ok=True)
    save_src, _ = write_variant(base_azr, os.path.join(dest, f".{name}_save_src.azr"), save_out)
    w = _Worker(save_src, dest, flags, None, name=f"{name}_save").start()
    try:
        xw = take(xs, src_keys, w.info["keys"], np.asarray(w.info["x0"], float))
        azr_written, sav_written = w.call("save_fit", (path, xw, dict(param_sav=True, verify=False, norms="fitted")))
    finally:
        w.stop()
        if os.path.exists(save_src):
            os.remove(save_src)
    sav = os.path.splitext(path)[0] + ".sav"
    if sav_written and os.path.abspath(sav_written) != sav:
        os.replace(sav_written, sav)
    # the snapshot carries the source variant's output directory: give it the caller's, else the base model's
    import pyazr
    out = _open_project(path)
    out.set_config(output_dir=(output_dir if output_dir is not None
                               else _open_project(base_azr).config().get("output_dir", "output/")))
    out.save()
    return path, sav


def verify(base_azr, x, flags, workdir=None, name="verify", objective=None, keys=None) -> Tuple[Score, List[ParamKey]]:
    """Authoritative ``(score, keys)`` of ``x`` from a fresh single session on
    the full model, in its own output directory.  ``keys``: the keys of ``x``,
    in whatever order its evaluator uses; ``x`` is mapped onto the session's own
    order by key, and every session key must be among them.  A Sharded
    evaluator orders the free vector differently from a single session when the
    model has energy-shift / shift-function parameters, and a sharded-order
    vector scored positionally is a different fit (2026-11-21: every level add
    on a model with a shift group was "verified" 1.7-10 % above its polish and
    rejected, and every polish / sign candidate after an adopted structure,
    whose ledger keys come from the sharded evaluator).  Without ``keys``,
    ``x`` must already be in the single session's order."""
    workdir = workdir or os.path.join(os.path.dirname(os.path.abspath(base_azr)), "variants")
    azr = single_variant(base_azr, name, workdir)
    with SingleSession(azr, cwd=workdir, flags=flags, name=name, objective=objective) as ev:
        if keys is not None:
            from .keys import take, index_map
            # coverage by index_map, as in bake: segment-keyed norms/shifts of pre-12-17 ledgers (norm[seg4]) count
            # for the session's record keys (norm[Kashy1961]) (2026-12-20: `verify` of such a campaign raised here)
            covered = {int(j) for j in index_map(list(keys), list(ev.keys)) if j >= 0}
            lack = [str(k) for j, k in enumerate(ev.keys) if j not in covered]
            if lack or len(keys) != len(x):
                raise ValueError(f"verify: the vector ({len(x)} values, {len(keys)} keys) lacks {len(lack)} of the "
                                 f"session's parameters: " + ", ".join(lack[:5]))
            x = take(x, keys, ev.keys, ev.x0)
        return ev.score_at(x), ev.keys
