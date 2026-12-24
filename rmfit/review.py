"""``rmfit review`` -- the post-fit "GUI eye" as checks (DESIGN.md Phase 1.3, 2026-11-07).

What the evaluator catches by looking at the AZURE2 GUI, as detectors on the per-point table of a finished fit:

- per-point summary in the archive's wording (fraction within 1 and 2 sigma, median |r|, how many points carry
  half of the chi-squared and where they sit) and the top chi-squared carriers;
- normalizations that moved AWAY from the data/fit mismatch of their own segment (e.g. a norm of 1.32 at
  median fit/data 0.64), fixed norms the data would move, and an optimal scale that trends with angle or energy
  inside one experiment (a shape problem dressed as a scale);
- residual runs: consecutive points on one side of the fit (bumpiness, a missing level, a wrong width);
- average-versus-structure: residuals that vanish when blurred over 50 keV while the raw ones are large (the fit
  follows the mean of structure the data resolve), and MeV-wide levels spanning several visible unfitted peaks;
- levels narrower than the data spacing that covers them (eV-wide levels living on the
  target-integration grid), levels supported by one data set or by none;
- angular distributions that the fit times sin(theta) describes far better than the fit (a Jacobian left in digitized
  data: counts per theta bin read as d(sigma)/d(Omega));
- optionally, on a campaign, the objective at a converged target-integration grid (``--grid-check``).

Two sources for the table: ``table_from_output(azr)`` reads ``output/AZUREOut_*.out`` + ``chiSquared.out`` +
``parameters.out`` (engine-free, any archived fit; the data columns there are n*d and n*e, the fit column bare --
azure2-eval skill, "Output files"); ``table_from_evaluator(ev, x)`` uses a single session (a campaign's incumbent).
Findings are candidates for the evaluator, never decisions (CLAUDE.md "Judging fit quality").
"""
import math
import shutil
import os
import re
import time
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .spec import Finding
from .azr3 import open_project as _open_project
from .backend import PYAZR3

# observables measured at an angle (pyazr.datasets._OBSERVABLE names).  "differential-cm" (isDiff 4) was missing until
# 2026-11-15: every c.m. differential set lost its angles, so the angle checks (norm-angle-trend, detector curves) skipped
# them.
ANGLE_OBS = ("differential", "differential-cm", "analyzing-power", "phase-shift")
# fit/data ratios mean nothing there (the observable names of pyazr 3 / pyazr 2)
RATIO_OBS_SKIP = ("analyzing_power", "phase_shift") if PYAZR3 else ("analyzing-power", "phase-shift")


def _at_angle(seg) -> bool:
    """True for a data set measured at an angle: pyazr 3's ``differential`` flag of the data-set table, pyazr 2's
    observable name in :data:`ANGLE_OBS`."""
    return bool(seg.differential) if PYAZR3 else seg.observable in ANGLE_OBS
BLUR_SCALES = (0.02, 0.05, 0.1, 0.2)                       # MeV in Ex
UNIT_MEV = {"meV": 1e-9, "eV": 1e-6, "keV": 1e-3, "MeV": 1.0}


# -- data structures ------------------------------------------------------------------------------------------

@dataclass
class Level:
    jpi: str
    energy: float                      # Ex, MeV
    gamma_mev: Optional[float] = None  # total width (sum of |partial| over particle + gamma channels), MeV
    channels: list = field(default_factory=list)   # (pair, L, S, width_mev or None)
    nucleus: Optional[str] = None      # compound nucleus ("21Ne") in a model of several, else None

    @property
    def group(self):
        """The same-J^pi group: ``"1/2+"``, or ``"1/2+@21Ne"`` in a multi-nucleus model (levels of two nuclei never
        share a J-group, whatever their J^pi)."""
        return self.jpi + (f"@{self.nucleus}" if self.nucleus else "")

    @property
    def label(self):
        g = "" if self.gamma_mev is None else f" G={_fmt_width(self.gamma_mev)}"
        return f"{self.group} {self.energy:.4f}{g}"


_LEVEL_SUBJECT = re.compile(r"^(?P<jpi>\S+)\s+(?P<ex>-?\d+(?:\.\d+)?)(?:\s+G=(?P<g>[0-9.eE+-]+)\s*(?P<u>meV|eV|keV|MeV))?$")


def _level_subject(subject):
    """(J^pi, Ex MeV, Gamma MeV or None) of a flag subject written by :attr:`Level.label`; None for any other subject."""
    m = _LEVEL_SUBJECT.match((subject or "").strip())
    if not m:
        return None
    g = float(m.group("g")) * UNIT_MEV[m.group("u")] if m.group("g") else None
    return m.group("jpi"), float(m.group("ex")), g


def same_flag_subject(a: str, b: str, e_tol: float = 0.05) -> bool:
    """True when two review flags' subjects (the message up to the first colon) name the same thing: equal text, or
    the same J^pi level that moved by no more than max(e_tol, half the larger width).  A refit moves every free level a
    little, and the exact text made an inherited flag look new: a base model's 2 MeV wide level flagged again after the
    polish had moved it by 0.2 MeV, and the drive stopped to ask about a flag it already carried."""
    if a == b:
        return True
    la, lb = _level_subject(a), _level_subject(b)
    if not la or not lb or la[0] != lb[0]:
        return False
    return abs(la[1] - lb[1]) <= max(e_tol, 0.5 * max(la[2] or 0.0, lb[2] or 0.0))


def _fmt_width(g_mev):
    if g_mev is None or not np.isfinite(g_mev):
        return "?"
    if g_mev >= 1.0:
        return f"{g_mev:.3g} MeV"
    if g_mev >= 1e-3:
        return f"{1e3 * g_mev:.3g} keV"
    if g_mev >= 1e-6:
        return f"{1e6 * g_mev:.3g} eV"
    return f"{1e9 * g_mev:.3g} meV"


@dataclass
class PointTable:
    key: np.ndarray        # segment key per point
    name: np.ndarray       # data set name (file stem) per point
    ecm: np.ndarray
    ex: np.ndarray
    ang: np.ndarray        # c.m. angle (NaN if unknown)
    fit: np.ndarray        # bare calculation c
    data: np.ndarray       # RAW data d (normalization removed)
    err: np.ndarray        # RAW error e
    norm: np.ndarray       # fitted normalization n per point
    notes: list = field(default_factory=list)
    # 2026-12-20: where ``err`` is the engine's EFFECTIVE error (a data set with an energy_error: dy with V_x), the
    # measured error dy of those points; None when every ``err`` is the measured one
    err_meas: Optional[np.ndarray] = None

    @property
    def n(self):
        return int(self.key.size)

    @property
    def resid(self):
        """AZURE2's residual (c - n d) / (n e); chi2 = resid**2 (plain, correlations ignored)."""
        with np.errstate(divide="ignore", invalid="ignore"):
            r = (self.fit - self.norm * self.data) / (self.norm * self.err)
        return np.where(np.isfinite(r), r, 0.0)

    @property
    def chi2(self):
        return self.resid ** 2

    def keys(self):
        return [int(k) for k in np.unique(self.key)]

    def curves(self, min_points: int = 1) -> List[Tuple[int, float, np.ndarray]]:
        """(cached per table) ``(key, angle_label, indices sorted by Ex)`` per detector of each segment (one fixed lab detector drifts
        several degrees in c.m. over a long run -- cluster consecutive angles closer than 2 deg, as
        an archived campaign does)."""
        if getattr(self, "_curves", None) is None:
            out = []
            for k in self.keys():
                idx = np.flatnonzero(self.key == k)
                labs = detector_labels(self.ang[idx])
                for lab in np.unique(labs):
                    s = idx[labs == lab]
                    s = s[np.argsort(self.ex[s], kind="stable")]
                    out.append((k, float(lab), s))
            self._curves = out
        return [c for c in self._curves if c[2].size >= min_points]


def detector_labels(ang, gap: float = 2.0) -> np.ndarray:
    a = np.nan_to_num(np.asarray(ang, float), nan=-1.0)
    if a.size == 0:
        return a
    order = np.argsort(a)
    s = a[order]
    cid = np.concatenate([[0], np.cumsum(np.diff(s) > gap)])
    lab = np.empty_like(a)
    for c in np.unique(cid):
        lab[order[cid == c]] = round(float(s[cid == c].mean()), 1)
    return lab


def dataset_name(path: str) -> str:
    return os.path.splitext(os.path.basename(str(path)))[0]


def family_name(stem: str) -> str:
    """``meyer_84`` / ``meyer_114`` -> ``meyer``; ``SETB25_a1_30deg`` -> ``SETB25_a1`` (trailing numeric tokens
    with an optional unit are dropped)."""
    return re.sub(r"([_-]\d+(\.\d+)?(deg|MeV|keV|mev|kev)?)+$", "", stem) or stem


# -- loaders --------------------------------------------------------------------------------------------------

def read_chisq_out(path: str) -> Dict[int, dict]:
    """``{segment key: dict(chi2, n, norm, norm_chi2)}`` from ``chiSquared.out``."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        t = [s.strip() for s in line.split(",")]
        if len(t) >= 4 and t[0].isdigit():
            try:
                out[int(t[0])] = dict(chi2=float(t[1]), n=int(float(t[2])), norm=float(t[3]),
                                      norm_chi2=float(t[4]) if len(t) > 4 else 0.0)
            except ValueError:
                pass
    return out


def _blocks(path: str) -> List[np.ndarray]:
    blocks, cur = [], []
    for line in open(path):
        s = line.strip()
        if not s:
            if cur:
                blocks.append(np.array(cur, float)); cur = []
            continue
        try:
            cur.append([float(v) for v in s.split()])
        except ValueError:
            continue
    if cur:
        blocks.append(np.array(cur, float))
    return blocks


def output_dir_of(azr_path: str) -> str:
    """The output directory the model names (pyazr 2: ``<fileDir>`` of the .azr; pyazr 3: ``output_dir`` of
    ``<config>``; possibly relative to the model) when it holds a run's files, else ``output/`` next to it."""
    base = os.path.dirname(os.path.abspath(azr_path))
    if PYAZR3:
        try:
            import pyazr
            p3 = str(_open_project(azr_path).config().get("output_dir", "") or "")
        except Exception:
            p3 = ""
        m = None
    else:
        text = open(azr_path).read()
        m = re.search(r"<fileDir>\s*\n?(.*?)\n?\s*</fileDir>", text, re.S)
    if m or (PYAZR3 and p3):
        p = p3 if PYAZR3 else (m.group(1).strip().splitlines()[0].strip() if m.group(1).strip() else "")
        if p:
            p = os.path.expanduser(p)
            p = p if os.path.isabs(p) else os.path.join(base, p)
            if os.path.isdir(p) and any(f.startswith("AZUREOut_") for f in os.listdir(p)):
                return p
    return os.path.join(base, "output")


def table_from_output(azr_path: str, output_dir: Optional[str] = None) -> PointTable:
    """The point table of a finished CLI run (mode 1 or 2): ``AZUREOut_aa=<in>_R=<out>.out`` blocks in
    ``<segmentsData>`` order among the active segments of each pair; norms from ``chiSquared.out`` (the file's
    data columns are n*d and n*e; they are divided out here).  Raises if no output file is found."""
    from .model import base_segments, rows_in_segment
    azr_path = os.path.abspath(azr_path)
    base = os.path.dirname(azr_path)
    odir = output_dir or output_dir_of(azr_path)
    segs = base_segments(azr_path)
    chisq = read_chisq_out(os.path.join(odir, "chiSquared.out"))
    cols = defaultdict(list)
    notes = []
    groups: Dict[Tuple[int, int], list] = defaultdict(list)
    for s in segs:
        if s.active:
            groups[(int(s.entrance_key), int(s.exit_key))].append(s)
    nfiles = 0
    for (ain, rout), group in groups.items():
        tail = "TOTAL_CAPTURE" if rout < 0 else f"R={rout}"
        path = os.path.join(odir, f"AZUREOut_aa={ain}_{tail}.out")
        if not os.path.exists(path):
            notes.append(f"missing {os.path.basename(path)} for segments {[s.key for s in group]}")
            continue
        nfiles += 1
        blocks = _blocks(path)
        expected = []
        for s in group:
            n = chisq.get(s.key, {}).get("n")
            if n is None:
                rows = rows_in_segment(s, base)
                n = int(s.rows_kept if rows is None else rows.shape[0])      # None: pyazr 3, rows not placed
            expected.append(n)
        if len(blocks) != len(group) or any(b.shape[0] != n for b, n in zip(blocks, expected)):
            allrows = np.concatenate(blocks) if blocks else np.zeros((0, 9))
            if allrows.shape[0] == sum(expected):
                notes.append(f"{os.path.basename(path)}: {len(blocks)} blocks for {len(group)} segments; split by the "
                             f"chiSquared.out / data-file point counts instead")
                blocks, at = [], 0
                for n in expected:
                    blocks.append(allrows[at:at + n]); at += n
            else:
                notes.append(f"{os.path.basename(path)}: {allrows.shape[0]} rows vs {sum(expected)} expected for "
                             f"segments {[s.key for s in group]}; blocks assigned in order, counts may be off")
                blocks = (blocks + [np.zeros((0, 9))] * len(group))[:len(group)]
        for s, b in zip(group, blocks):
            if b.size == 0:
                continue
            n = float(chisq.get(s.key, {}).get("norm", s.norm) or 1.0)
            m = b.shape[0]
            cols["key"].append(np.full(m, s.key, int))
            cols["name"].append(np.array([dataset_name(s.data_file)] * m, dtype=object))
            cols["ecm"].append(b[:, 0]); cols["ex"].append(b[:, 1])
            cols["ang"].append(b[:, 2] if _at_angle(s) else np.full(m, np.nan))
            cols["fit"].append(b[:, 3])
            cols["data"].append(b[:, 5] / n); cols["err"].append(np.abs(b[:, 6]) / n)
            cols["norm"].append(np.full(m, n))
    if nfiles == 0:
        raise FileNotFoundError(f"no AZUREOut_*.out for the active segments of {azr_path} in {odir} "
                                f"(rmfit.review --compute [--param FILE] evaluates the model instead)")
    if not cols:
        raise FileNotFoundError(f"AZUREOut_*.out files in {odir} hold no rows for the active segments")
    tab = PointTable(**{k: np.concatenate(v) for k, v in cols.items()}, notes=notes)
    tab.notes.insert(0, f"source: {odir} ({nfiles} AZUREOut files, {tab.n} points, "
                        f"{'norms from chiSquared.out' if chisq else 'norms from the .azr (no chiSquared.out)'})")
    return tab


POINTS_FILE = "review_points.npz"


def save_table(tab: PointTable, path: str, **meta) -> Optional[str]:
    """The point table as an npz (fields of PointTable + resid, chi2, and ``meta`` as strings) for later readers
    (rmfit.levels' data scan compares data peaks with the fitted curve, 2026-12-16).  Never raises."""
    try:
        d = {k: np.asarray(getattr(tab, k)) for k in ("key", "name", "ecm", "ex", "ang", "fit", "data", "err", "norm")}
        with np.errstate(divide="ignore", invalid="ignore"):
            d["resid"] = (d["fit"] - d["norm"] * d["data"]) / (d["norm"] * d["err"])
        d["chi2"] = d["resid"] ** 2
        for k, v in meta.items():
            d["meta_" + k] = np.asarray(str(v))
        np.savez(path, **d)
        return path
    except Exception:  # noqa: BLE001
        return None


def table_from_evaluator(ev, x) -> PointTable:
    """The point table of a single session at ``x`` (``ev.data()`` raw data, ``ev.cross(x)`` the bare calculation,
    norms from the vector or the segment)."""
    d = ev.data()
    c = ev.cross(np.asarray(x, float))
    x = np.asarray(x, float)
    norm_of = {k.seg: float(x[j]) for j, k in enumerate(ev.keys) if k.kind == "norm"}
    # 2026-11-27: a format-3 shared normalization record has ONE key, on its first member; the other members
    # carry the same value (the engine applies it to all; checked with the CLI's normalizations.out on
    # an archived campaign).  Before, followers fell back to the segment's own norm (1.0) and the plain chi2 was wrong.
    group_norm = {}
    for (key, _r) in ev.row_ranges:
        seg = ev.segments.by_key(key)
        g = getattr(seg, "norm_group", "") if seg is not None else ""
        if g and key in norm_of and g not in group_norm:
            group_norm[g] = norm_of[key]
    for (key, _r) in ev.row_ranges:
        seg = ev.segments.by_key(key)
        g = getattr(seg, "norm_group", "") if seg is not None else ""
        if g and key not in norm_of and g in group_norm:
            norm_of[key] = group_norm[g]
    cols = defaultdict(list)
    angles = d.get("angles") or []
    for i, (key, (a, b)) in enumerate(ev.row_ranges):
        if i >= len(d["cross"]):
            break
        seg = ev.segments.by_key(key)
        ex = np.asarray(d["excitation"][i], float); dat = np.asarray(d["cross"][i], float)
        err = np.abs(np.asarray(d["cross_err"][i], float)); fit = np.asarray(c[i], float)
        m = ex.size
        n = norm_of.get(key, float(getattr(seg, "norm", 1.0) or 1.0))
        cols["key"].append(np.full(m, key, int))
        cols["name"].append(np.array([dataset_name(seg.data_file) if seg is not None else str(key)] * m, dtype=object))
        cols["ecm"].append(np.asarray(d["energies"][i], float) if i < len(d.get("energies", [])) else np.full(m, np.nan))
        cols["ex"].append(ex)
        ang = np.asarray(angles[i], float) if i < len(angles) and len(angles[i]) == m else np.full(m, np.nan)
        if seg is not None and not _at_angle(seg):
            ang = np.full(m, np.nan)
        cols["ang"].append(ang)
        cols["fit"].append(fit); cols["data"].append(dat); cols["err"].append(err); cols["norm"].append(np.full(m, n))
    tab = PointTable(**{k: np.concatenate(v) for k, v in cols.items()})
    tab.notes.append(f"source: single session on {getattr(ev, 'azr', '?')} ({tab.n} points)")
    # 2026-12-20: data sets with an energy_error are weighted by the engine with sqrt(dy^2 + V_x), V_x at the session's
    # refresh point.  Refresh at x and take those effective errors, so the table's chi2 is the session's (a campaign:
    # one such set read 1,247 in the table against 427 in the fit).  The measured errors stay in ``err_meas``.
    if getattr(ev, "has_x_errors", False) and hasattr(ev, "point_errors"):
        ev.refresh_x_errors(x)
        pe = ev.point_errors(x)
        meas = tab.err.copy(); changed = []
        for i, (key, _r) in enumerate(ev.row_ranges):
            if i < len(pe) and pe[i] is not None:
                sel = np.flatnonzero(tab.key == key)
                if sel.size == len(pe[i]):
                    tab.err[sel] = np.abs(np.asarray(pe[i], float)); changed.append(key)
        if changed:
            tab.err_meas = meas
            tab.notes.append("effective errors sqrt(dy^2 + V_x) (energy_error, V_x refreshed at the fit) used for "
                             f"segment(s) {', '.join(str(k) for k in changed)}; measured errors in err_meas")
    return tab


_LEVEL_RE = re.compile(r"J\s*=\s*([\d.]+)([+-])\s+E_level\s*=\s*([-\d.]+)\s*MeV")
_CHAN_RE = re.compile(r"R\s*=\s*(\d+)\s+[lL]\s*=\s*(\S+)\s+s\s*=\s*([\d.]+)\s+(G|C)\s*=\s*([-\d.eE+]+)\s*(\S+)")


def levels_from_parameters_out(path: str) -> List[Level]:
    """Levels with physical widths from ``output/parameters.out`` (one ``J = .. E_level = ..`` block per level;
    ``G = <value> <meV|eV|keV|MeV>`` per channel, ``C = <ANC>`` for a bound channel)."""
    levels: List[Level] = []
    for line in open(path):
        m = _LEVEL_RE.search(line)
        if m:
            j = float(m.group(1)); jpi = (f"{int(2*j)}/2" if abs(2 * j - round(2 * j)) < 1e-6 and int(round(2 * j)) % 2 else f"{int(round(j))}") + m.group(2)
            levels.append(Level(jpi=jpi, energy=float(m.group(3)), gamma_mev=0.0))
            continue
        m = _CHAN_RE.search(line)
        if m and levels:
            L = m.group(2); kind = m.group(4); val = float(m.group(5)); unit = m.group(6)
            w = abs(val) * UNIT_MEV[unit] if kind == "G" and unit in UNIT_MEV else None
            try:
                Lval = int(L)
            except ValueError:
                Lval = L
            levels[-1].channels.append((int(m.group(1)), Lval, float(m.group(3)), w))
            if w is not None:
                levels[-1].gamma_mev += w
    return levels


def pair_nuclei(model) -> dict:
    """``{pair key: compound-nucleus label}`` when the model's pairs form more than one compound nucleus, else ``{}``
    (one nucleus, or a backend without ``nucleus_of_pair``).  A natural-target model (one beam on several isotopes of
    a target) holds levels of two or more compound nuclei whose J^pi and energies can coincide."""
    from .spec import pair_lines
    try:
        out = {int(k): str(model.nucleus_of_pair(k)) for k in pair_lines(model)}
    except Exception:
        return {}
    return out if len(set(out.values())) > 1 else {}


def tag_nuclei(levels: List[Level], nuclei: dict) -> List[Level]:
    """Set each level's ``nucleus`` from the pair of its first channel (a J-group is nucleus-pure in the engine)."""
    if nuclei:
        for lv in levels:
            for c in lv.channels:
                if int(c[0]) in nuclei:
                    lv.nucleus = nuclei[int(c[0])]
                    break
    return levels


def _session_elsewhere(azr_path: str, parameter_file: Optional[str] = None, dest: Optional[str] = None):
    """A pyazr 3 session on ``azr_path`` whose output and checks directories are ``dest`` (default: a new temporary
    directory), so that the review never writes into a project's own output (opening a session writes the
    external-capture cache intEC.dat there).  A copy of the .azr with those two directories changed is opened with the
    project's directory as cwd, so its relative data paths still resolve.  Returns ``(session, dest)``."""
    import tempfile
    import pyazr
    dest = os.path.abspath(dest or tempfile.mkdtemp(prefix="rmfit_review_"))
    os.makedirs(dest, exist_ok=True)
    proj = pyazr.Project.open(azr_path)
    proj.set_config(output_dir=dest + "/", checks_dir=os.path.join(dest, "checks") + "/")
    cp = proj.save(os.path.join(dest, "review_session.azr"))
    s = pyazr.Session(cp, cwd=os.path.dirname(os.path.abspath(azr_path)),
                      parameter_file=os.path.abspath(parameter_file) if parameter_file else None)
    return s, dest


def _engine_observed_widths(azr_path: str):
    """``{(2J, parity, Ex rounded to 1e-6, pair, L, S): observed partial width (eV, signed)}`` of every width row of the
    project at its own values, from a pyazr 3 session's observed-level record (exact in the project's basis, amplitude
    rows converted), or None (pyazr 2, or the session cannot be opened).  Opened by levels_from_azr only when the model
    has amplitude rows (a campaign, 2026-12-18: 2 P gamma^2 of the row's amplitude was 70 and 646 keV where the engine's
    observed widths are 41 and 496 keV)."""
    if not PYAZR3:
        return None
    try:
        import pyazr
        s, _tmp = _session_elsewhere(azr_path)
    except Exception:
        return None
    try:
        x = s.parameters.x0
        rec = s._observed_levels(x)
        out = {}
        for p in s.parameters.of_kind("width"):
            r = rec.get((p.jgroup, p.level, p.channel))
            if r is None or p.level_energy is None:
                continue
            out[(int(round(2 * float(p.J))), int(p.parity), round(float(r[3]), 6), int(p.pair_key), int(p.L),
                 round(float(p.S if p.S is not None else 0.0), 3))] = float(r[5]) * 1e6
        return out
    except Exception:
        return None
    finally:
        try:
            s.close()
        except Exception:
            pass
        shutil.rmtree(_tmp, ignore_errors=True)


def levels_from_azr(azr_path: str, parameter_file: Optional[str] = None) -> List[Level]:
    """Levels of the .azr with total widths from its ``gamma`` fields, which hold PHYSICAL values (eV for an open
    particle channel or a photon channel, an ANC for a closed one -- ``AzrModel.apply_fit`` docstring).  Open means
    the level lies above the pair's threshold Ex (``entrance_sep_energy - sep_energy + excitation``).  These are
    the values the file was last saved with, not necessarily the fit's: prefer ``parameters.out`` when it exists."""
    from .backend import AzrModel
    from .spec import pair_lines
    from .structure import channel_width_ev
    m = AzrModel.from_file(azr_path)
    if parameter_file:
        rows = _session_rows(azr_path, parameter_file)
        if rows is not None:
            return levels_from_rows(rows, m)
    thr = {}
    for key, c in pair_lines(m).items():
        try:
            if getattr(c, "is_photon", False) or (not PYAZR3 and c.ptype == 10):
                thr[key] = None            # photon: always "open"
            elif PYAZR3:
                thr[key] = float(c.threshold)              # Project.pairs(): separation energy + excitation
            else:
                thr[key] = float(c.entrance_sep_energy - c.sep_energy + c.excitation)
        except Exception:
            thr[key] = float("nan")
    if PYAZR3:
        levels = m.active_levels
    else:
        try:
            levels = m.active_levels()
        except Exception:
            levels = m.levels
    # amplitude rows (MeV^1/2): their observed widths from the engine, which needs a session (a few seconds)
    eng = (_engine_observed_widths(azr_path)
           if any(bool(getattr(c, "amplitude", False)) and float(c.gamma) != 0.0 for lv in levels for c in lv.channels)
           else None)
    out = []
    for lv in levels:
        j = float(lv.J); pi = "+" if int(lv.parity) > 0 else "-"
        jpi = (f"{int(2*j)}/2" if int(round(2 * j)) % 2 else f"{int(round(j))}") + pi
        e = float(lv.energy); g = 0.0; chans = []
        for c in lv.channels:
            t = thr.get(c.pair, float("nan"))
            is_open = (t is None) or (np.isfinite(t) and e > t)
            w = None
            if is_open:
                w_ev = None
                if bool(getattr(c, "amplitude", False)) and eng is not None:
                    v = eng.get((int(round(2 * j)), int(lv.parity), round(e, 6), int(c.pair), int(c.L), round(float(c.S), 3)))
                    w_ev = None if v is None else abs(v)
                if w_ev is None:
                    w_ev = channel_width_ev(c, e)      # eV; an amplitude row offline as 2 P gamma^2 (an upper estimate)
                w = None if w_ev is None else w_ev * 1e-6
            chans.append((int(c.pair), int(c.L), float(c.S), w))
            if w is not None:
                g += w
        out.append(Level(jpi=jpi, energy=e, gamma_mev=g, channels=chans))
    return tag_nuclei(out, pair_nuclei(m))


def levels_from_evaluator(ev, x) -> List[Level]:
    """Levels of a single session at ``x``: energies from the vector / the level table, total widths from the
    free width keys (``local.level_total_widths``, eV)."""
    from .local import level_total_widths
    from .keys import level_group
    x = np.asarray(x, float)
    en = {lab: float(e) for lab, e in getattr(ev, "level_energy", {}).items()}
    for j, k in enumerate(ev.keys):
        if k.kind == "energy" and k.level in en:
            en[k.level] = float(x[j])
    gam = {}
    try:
        ow = ev.observed_widths(x)          # exact, amplitude rows included (pyazr 3)
    except Exception:
        ow = None                           # pyazr 2: transform's values are widths
    try:
        phys = np.asarray(ev.transform(x), float)
        try:
            gw = ev.wigner_widths(x)           # Gamma_W > 0 only for an open particle channel
        except Exception:
            gw = None
        for j, k in enumerate(ev.keys):
            if k.kind != "width" or not k.level or j >= phys.size or not np.isfinite(phys[j]):
                continue
            if gw is not None and gw.get(j, 0.0) <= 0:
                continue                       # closed channel: the value is an ANC (fm^-1/2), not a width
            if abs(phys[j]) > 1e8:             # 100 MeV: not a width whatever the engine says (seen for a level 3 keV below a threshold)
                continue
            v = phys[j] if ow is None else ow.get(j)
            if v is None or not np.isfinite(v):
                continue
            gam[k.level] = gam.get(k.level, 0.0) + abs(float(v))
    except Exception:
        try:
            gam = level_total_widths(ev, x)
        except Exception:
            gam = {}
    out = []
    for lab, e in en.items():
        g = gam.get(lab)
        grp, _, nuc = level_group(lab).partition("@")     # "1/2+@21Ne" in a multi-nucleus model
        out.append(Level(jpi=grp, energy=e, gamma_mev=None if g is None else float(g) * 1e-6, nucleus=nuc or None))
    out.sort(key=lambda l: l.energy)
    return out


# -- helpers ----------------------------------------------------------------------------------------------------

def blur(e, y, s):
    """Gaussian kernel regression of ``y(e)`` at the points ``e`` (sorted), window +-4 sigma."""
    lo = np.searchsorted(e, e - 4 * s); hi = np.searchsorted(e, e + 4 * s, side="right")
    out = np.empty_like(y, dtype=float)
    for i in range(len(e)):
        w = np.exp(-0.5 * ((e[lo[i]:hi[i]] - e[i]) / s) ** 2)
        out[i] = w @ y[lo[i]:hi[i]] / w.sum()
    return out


def spearman(a, b) -> float:
    a = np.asarray(a, float); b = np.asarray(b, float)
    if a.size < 3 or np.ptp(a) == 0 or np.ptp(b) == 0:
        return 0.0
    ra = np.argsort(np.argsort(a)).astype(float); rb = np.argsort(np.argsort(b)).astype(float)
    ra -= ra.mean(); rb -= rb.mean()
    den = math.sqrt(float(ra @ ra) * float(rb @ rb))
    return float(ra @ rb / den) if den > 0 else 0.0


def optimal_norm(c, d, e) -> Optional[float]:
    """The chi2-optimal normalization of one segment at fixed R-matrix parameters, AZURE2 convention
    (skill: u* = sum(c d / e^2) / sum(c^2 / e^2), n* = 1 / u*)."""
    ok = np.isfinite(c) & np.isfinite(d) & (e > 0)
    if ok.sum() < 2:
        return None
    den = float(np.sum(c[ok] ** 2 / e[ok] ** 2))
    if den <= 0:
        return None
    u = float(np.sum(c[ok] * d[ok] / e[ok] ** 2)) / den
    return 1.0 / u if u > 0 else None


def peaks(y, err, w: int = 3, nsig: float = 3.0) -> np.ndarray:
    """Indices of local maxima of ``y`` standing more than ``nsig`` errors above the lower of the two
    neighbourhood minima within ``w`` points (a plain prominence test; resonance-search/peakfind.py idea)."""
    y = np.asarray(y, float); err = np.asarray(err, float)
    out = []
    for i in range(1, y.size - 1):
        if not (y[i] > y[i - 1] and y[i] >= y[i + 1]):
            continue
        left = y[max(0, i - w):i].min(); right = y[i + 1:i + 1 + w].min()
        prom = y[i] - max(left, right)
        if prom > nsig * max(err[i], 1e-300):
            out.append(i)
    return np.array(out, int)


def _profiled_chi2(m, d, e) -> Optional[float]:
    """chi2 of data ``d`` (errors ``e``) against ``u m`` at the best scale u >= 0; None when ``m`` vanishes."""
    den = float(np.sum(m ** 2 / e ** 2))
    if not den > 0:
        return None
    u = max(0.0, float(np.sum(m * d / e ** 2)) / den)
    return float(np.sum(((d - u * m) / e) ** 2))


#: sin-jacobian (2026-12-05): points of one data set within this E_cm distance (MeV) form one angular distribution; the
#: distribution needs SINJ_MIN_ANGLES angles over SINJ_MIN_SPAN_DEG; a set is flagged when chi2 drops by
#: max(SINJ_MIN_GAIN, SINJ_MIN_FRAC x chi2) with the fit times sin(theta)
SINJ_E_GROUP_MEV, SINJ_MIN_ANGLES, SINJ_MIN_SPAN_DEG, SINJ_MIN_GAIN, SINJ_MIN_FRAC = 1e-3, 5, 60.0, 25.0, 0.3


def _share_count(chi2_sorted_desc, share):
    tot = chi2_sorted_desc.sum()
    if tot <= 0:
        return 0
    cs = np.cumsum(chi2_sorted_desc)
    return int(np.searchsorted(cs, share * tot) + 1)


# -- the review ------------------------------------------------------------------------------------------------

# Width-tied closeness of two same-J^pi levels: a gap below this fraction of the NARROWER total width makes the pair a
# merge candidate for the evaluator (report only; nothing in rmfit enforces a spacing).  Origin (2026-11-08):
# a same-J^pi pair 1 keV apart with widths ~220 keV; the 10 % is the scale proposed then and is the evaluator's to
# change (rmfit review --close-fraction, spec budget "close_fraction"; 0 switches the check off).  Known-level check of
# the criterion: it flags that pair, and the evaluator's merge tests on the main line found the pair NOT redundant (the
# (a,n2g) data need both, an archived campaign) -- so the flag is a question, never a verdict.
CLOSE_GAP_FRACTION = 0.10


EXCESS_WINDOW_MEV = 0.2     # Ex window of the excess map (the hand-made maps of two campaigns used 0.2 MeV)
EXCESS_TOP = 5              # windows that get a finding
EXCESS_MIN_SHARE = 0.05     # ... when they hold at least this share of the positive excess (and more than 3 sigma of chi2 noise)


def zero_open_from_rows(rows) -> list:
    """zero_open_channels rows from bgpoles.engine_channel_rows (fitted energies and values)."""
    from .audit import ZERO_OPEN_EV
    on = {(r[0], round(r[1], 9)) for r in rows if r[5] != 0.0}       # a level with every width exactly 0 is switched off
    return [(jpi, e, pair, L, float(gw), S) for (jpi, e, pair, L, S, w, gw, photon, fixed) in rows
            if not photon and w == 0.0 and gw and gw >= ZERO_OPEN_EV and (jpi, round(e, 9)) in on]


def zero_open_from_levels(azr_path: str, levels) -> Optional[list]:
    """zero_open_channels rows from levels read off a run's ``parameters.out`` (fitted energies and widths): a channel
    printed with G exactly 0, Gamma_W computed offline at the fitted energy from the project's pair.  None when the
    model cannot be read."""
    try:
        from .backend import AzrModel
        from .audit import ZERO_OPEN_EV
        from .structure import channel_wigner_ev
        pairs = AzrModel.from_file(azr_path).pair_lines()
    except Exception:
        return None
    out = []
    for lv in levels:
        if not any(w for (_, _, _, w) in lv.channels):
            continue                                   # every width exactly 0: the level is switched off
        for (pair, L, S, w) in lv.channels:
            q = pairs.get(int(pair))
            if w != 0.0 or not isinstance(L, int) or q is None or bool(getattr(q, "is_photon", False)):
                continue
            try:
                gw = channel_wigner_ev(q, float(lv.energy), L=L)
            except Exception:
                gw = None
            if gw and gw >= ZERO_OPEN_EV:
                out.append((str(lv.jpi), float(lv.energy), int(pair), L, float(gw), float(S)))
    return out


_ROWS_CACHE = {}


def _session_rows(azr_path: str, parameter_file: str):
    """bgpoles.engine_channel_rows of the project with ``parameter_file`` applied (pyazr.Session(parameter_file=)),
    cached per (files, mtimes); None when no pyazr 3 session can be opened."""
    if not PYAZR3:
        return None
    key = tuple((os.path.abspath(f), os.path.getmtime(f)) for f in (azr_path, parameter_file))
    if key in _ROWS_CACHE:
        return _ROWS_CACHE[key]
    try:
        import pyazr
        from .bgpoles import engine_channel_rows
        s, _tmp = _session_elsewhere(azr_path, parameter_file)
    except Exception as e:
        print(f"rmfit.review: cannot open {azr_path} with {parameter_file}: {e}")
        return None
    try:
        rows = engine_channel_rows(s)
    finally:
        try:
            s.close()
        except Exception:
            pass
        shutil.rmtree(_tmp, ignore_errors=True)
    _ROWS_CACHE[key] = rows
    return rows


def levels_from_rows(rows, model=None) -> List[Level]:
    """Levels from bgpoles.engine_channel_rows: fitted energies, observed widths of the open channels."""
    by = {}
    for (jpi, e, pair, L, S, w, gw, photon, fixed) in rows:
        lv = by.get((jpi, round(e, 9)))
        if lv is None:
            lv = by[(jpi, round(e, 9))] = Level(jpi=jpi, energy=e, gamma_mev=0.0, channels=[])
        wm = abs(w) * 1e-6 if (photon or gw is not None) else None      # a closed channel's entry is not a width
        lv.channels.append((pair, L, S, wm))
        if wm is not None:
            lv.gamma_mev += wm
    out = sorted(by.values(), key=lambda l: l.energy)
    return tag_nuclei(out, pair_nuclei(model)) if model is not None else out


def zero_open_channels(azr_path: str, parameter_file: Optional[str] = None) -> list:
    """(J^pi, Ex, pair, L, Gamma_W eV) of every active OPEN particle channel at width exactly 0 with Gamma_W >= the audit's
    ZERO_OPEN_EV (rmfit.audit zero-open, CLAUDE.md method item 1), for the excess map's column.  Asked for 2026-12-17 by a
    campaign where seven levels inside the inelastic data had both inelastic channels fixed at 0 and the audit had not
    been rerun after levels were added.  None when the model cannot be read (the map then says n/a; [] = checked, none).
    Without ``parameter_file`` these are the .azr's own values and energies (its seeds); with one (a fit's
    ``param.fit`` / ``.sav``) the fit's values at its fitted energies, from the engine (2026-12-18)."""
    if parameter_file:
        rows = _session_rows(azr_path, parameter_file)
        return None if rows is None else zero_open_from_rows(rows)
    try:
        from .backend import AzrModel
        from .audit import ZERO_OPEN_EV
        from .structure import channel_wigner_ev
        m = AzrModel.from_file(azr_path)
    except Exception:
        return None
    out = []
    for lv in m.levels:
        if not lv.active:
            continue
        for c in lv.channels:
            if not c.active or float(c.gamma) != 0.0 or bool(getattr(c, "is_photon", False)):
                continue
            try:
                gw = channel_wigner_ev(c, float(lv.energy))
            except Exception:
                gw = None
            if gw and gw >= ZERO_OPEN_EV:
                out.append((str(lv.jpi), float(lv.energy), int(c.pair), c.L, float(gw), float(c.S)))
    return out


def _fmt_zero(zero) -> str:
    if not zero:
        return "none"
    return "; ".join(f"{z[0]} {z[1]:.3f} p{z[2]} L{z[3]}" + (f" S{z[5]:g}" if len(z) > 5 else "") for z in zero[:5]) + (f"; +{len(zero) - 5} more" if len(zero) > 5 else "")


def _fmt_zero_by_level(zero, n_lev: int = 12) -> str:
    """zero_open_channels rows grouped by level: ``0+ 22.000: p2 L0, p3 L2; 1- 22.000: ...``."""
    by = {}
    for z in zero:
        by.setdefault((z[0], round(z[1], 6)), []).append(f"p{z[2]} L{z[3]}" + (f" S{z[5]:g}" if len(z) > 5 else ""))
    items = sorted(by.items(), key=lambda kv: kv[0][1])
    return "; ".join(f"{j} {e:.3f}: {', '.join(c)}" for (j, e), c in items[:n_lev]) + (f"; +{len(items) - n_lev} more levels" if len(items) > n_lev else "")


def read_tested(path: str):
    """Structure tests recorded since a fit, for the excess map: one per line, ``ex_lo ex_hi [note ...]`` (MeV, the
    range of Ex the test's candidates covered); ``#`` starts a comment.  Kept by the campaign (any reaction, rmfit or
    not), e.g. ``13.4 13.6 2026-12-18 add 1-,2+,3-,4+ broad seeds vs control``."""
    out = []
    for ln in open(path):
        ln = ln.split("#", 1)[0].strip()
        if not ln or ln.split()[0] == "zero-ok":
            continue
        f = ln.split()
        out.append((float(f[0]), float(f[1]), " ".join(f[2:]) or "tested"))
    return out


_ZERO_OK_TOK = re.compile(r"^(\d+)((?::[SL]\d+(?:\.\d+)?)*)$")


def read_zero_ok(path: str) -> dict:
    """{selector: reason} from the test record's ``zero-ok <sel> [<sel> ...] <reason>`` lines: channels whose open
    channels at width 0 stay at 0 for a written reason (method item 1, "or record why not").  A selector is a pair
    (``6``), optionally narrowed by channel spin and/or orbital l (``6:S1``, ``6:S1:L2``), e.g.
    ``zero-ok 6:S1 7 8 no proton data in this stage; first-spin p0 freed (2026-12-17)``.  A bare pair covers all of
    its channels -- a first-spin channel at 0 hid under one on 2026-12-17, hence the qualifiers.  The excess map
    shows accepted channels by reason and leaves them out of its findings.  Keys: (pair, S or None, L or None)."""
    out = {}
    for ln in open(path):
        ln = ln.split("#", 1)[0].strip()
        f = ln.split()
        if not f or f[0] != "zero-ok":
            continue
        sels = []
        for tok in f[1:]:
            m = _ZERO_OK_TOK.match(tok)
            if not m:
                break
            S = L = None
            for q in filter(None, m.group(2).split(":")):
                if q[0] == "S":
                    S = float(q[1:])
                else:
                    L = int(float(q[1:]))
            sels.append((int(m.group(1)), S, L))
        reason = " ".join(f[1 + len(sels):]) or "accepted"
        for k in sels:
            out[k] = reason
    return out


def zero_ok_match(zero_ok: dict, z) -> bool:
    """Is the zero-width open channel ``z`` (zero_open_channels row) accepted by a ``zero-ok`` selector?"""
    for (p_, S, L) in zero_ok:
        if p_ != z[2]:
            continue
        if S is not None and (len(z) < 6 or abs(float(z[5]) - S) > 1e-6):
            continue
        if L is not None and int(z[3]) != L:
            continue
        return True
    return False


class Review:
    """Run the detectors on a point table; ``findings`` (``spec.Finding``) and markdown ``sections``."""

    def __init__(self, tab: PointTable, levels: Sequence[Level], segments=None, azr_text: str = "",
                 top: int = 20, close_fraction: Optional[float] = None, aaa: bool = True, tested=None, zero_open=None,
                 zero_ok=None, nuclei=None):
        self.tested = list(tested or [])
        self.zero_open = list(zero_open or [])
        self.zero_outside = []
        self.zero_checked = zero_open is not None      # [] = checked, none open at 0 ("none"); None = not checked ("n/a")
        self.zero_ok = dict(zero_ok or {})       # {pair: reason} accepted at 0 (read_zero_ok)   # (J^pi, Ex, pair, L, Gamma_W eV) of OPEN channels at width 0 (zero_open_channels)   # (ex_lo, ex_hi, note) of structure tests since this fit (read_tested)
        self.close_fraction = CLOSE_GAP_FRACTION if close_fraction is None else float(close_fraction)
        self.aaa = bool(aaa)            # model-free AAA poles vs the model's levels (rmfit.aaa; seconds per MeV of data)
        self.aaa_result = None
        self.tab = tab
        self.levels = sorted(levels, key=lambda l: l.energy)
        self.segments = segments
        self.azr_text = azr_text
        self.top = top
        self.findings: List[Finding] = []
        self.sections: List[Tuple[str, List[str]]] = []
        ex = tab.ex[np.isfinite(tab.ex)]
        self.ex_lo = float(ex.min()) if ex.size else float("nan")
        self.ex_hi = float(ex.max()) if ex.size else float("nan")
        self.chi2_total = float(tab.chi2.sum())
        # compound nucleus of each point (from its segment's entrance pair) in a model of several nuclei, else '':
        # a mirror or natural-target fit puts the points of two nuclei on one Ex axis (2026-12-18, a 13N/13C fit:
        # bound 13C levels judged against the spacing of 13N data, windows mixing both)
        self.nuclei = dict(nuclei or {})
        self.pt_nuc = np.array([""] * tab.n, dtype=object)
        if self.nuclei and segments is not None:
            for k in np.unique(tab.key):
                seg = self._seg(k)
                nuc = self.nuclei.get(int(getattr(seg, "entrance_key", -1))) if seg is not None else None
                if nuc:
                    self.pt_nuc[tab.key == k] = nuc

    # ---- helpers
    def _seg(self, key):
        if self.segments is None:
            return None
        try:
            return self.segments.by_key(int(key))
        except Exception:
            for s in self.segments:
                if int(s.key) == int(key):
                    return s
        return None

    def _in_data(self, level: Level, margin: float = 0.5) -> bool:
        return (self.ex_lo - margin) <= level.energy <= (self.ex_hi + margin)

    def nuc_mask(self, nucleus):
        """Points of compound nucleus ``nucleus`` (all points when the model has one nucleus or it is unknown)."""
        if not nucleus or not (self.pt_nuc != "").any():
            return np.ones(self.tab.n, bool)
        return self.pt_nuc == nucleus

    def nearest_level(self, ex: float):
        if not self.levels:
            return None
        return min(self.levels, key=lambda l: abs(l.energy - ex))

    def add(self, severity, code, message, evidence=""):
        self.findings.append(Finding(severity, code, message, evidence))

    def run(self, figures_dir: Optional[str] = None, nfig: int = 6):
        self.per_point()
        self.excess_windows()
        self.top_points()
        self.norms()
        self.norm_trends()
        self.residual_runs()
        self.structure_scale()
        self.fit_zigzag()
        self.level_support()
        self.close_pairs()
        self.sin_jacobian()
        if self.aaa:
            self.aaa_poles()
        if figures_dir:
            try:
                self.figures(figures_dir, nfig)
            except Exception as err:          # a figure never stops the review
                self.sections.append(("Figures", [f"(figures failed: {err})"]))
        return self

    # ---- 1. per point ---------------------------------------------------------------------------------------
    def per_point(self):
        t = self.tab
        r = np.abs(t.resid); c2 = t.chi2
        rows = []
        for name in sorted(set(t.name), key=lambda nm: -float(c2[t.name == nm].sum()) / max(int((t.name == nm).sum()), 1)):
            sel = t.name == name
            rr = r[sel]; cc = c2[sel]
            order = np.argsort(-cc)
            k50 = _share_count(cc[order], 0.5); k80 = _share_count(cc[order], 0.8)
            idx = np.flatnonzero(sel)[order[:k50]]
            exs = t.ex[idx]; angs = t.ang[idx]
            where = f"Ex {exs.min():.3f}-{exs.max():.3f}" if exs.size else ""
            if np.isfinite(angs).any():
                a = angs[np.isfinite(angs)]
                where += f", {a.min():.0f}-{a.max():.0f} deg" if a.max() - a.min() > 1 else f", {a.mean():.0f} deg"
            rows.append(dict(name=name, n=int(sel.sum()), chi2=float(cc.sum()), per_pt=float(cc.sum()) / max(int(sel.sum()), 1),
                             f1=float((rr < 1).mean()), f2=float((rr < 2).mean()), med=float(np.median(rr)),
                             k50=k50, k80=k80, where=where, keys=sorted(set(int(k) for k in t.key[sel]))))
        self.per_point_rows = rows
        n = t.n
        L = [f"{n} points, chi2 {self.chi2_total:.1f} (plain, correlations ignored), chi2/N {self.chi2_total / max(n, 1):.2f}; "
             f"{100 * float((r < 1).mean()):.0f} % within 1 sigma, {100 * float((r < 2).mean()):.0f} % within 2 sigma, "
             f"median |r| {float(np.median(r)):.2f}; {_share_count(np.sort(c2)[::-1], 0.5)} points carry half of the chi2.", "",
             "| data set | N | chi2/N | chi2 | <1s | <2s | med |r| | pts for 50 % | pts for 80 % | where the 50 % sit | segments |",
             "|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|"]
        for d in rows:
            segs = ",".join(str(k) for k in d["keys"][:6]) + ("..." if len(d["keys"]) > 6 else "")
            L.append(f"| {d['name']} | {d['n']} | {d['per_pt']:.2f} | {d['chi2']:.1f} | {100*d['f1']:.0f} % | {100*d['f2']:.0f} % | "
                     f"{d['med']:.2f} | {d['k50']} | {d['k80']} | {d['where']} | {segs} |")
        self.sections.append(("Per-point summary", L))
        for d in rows:
            if d["per_pt"] < 3 or d["n"] < 5:
                continue
            if d["k50"] <= max(3, 0.1 * d["n"]) and d["f2"] >= 0.5:
                self.add("LOW", "point-carried",
                         f"{d['name']}: most points described ({100*d['f2']:.0f} % within 2 sigma); {d['k50']} of {d['n']} points "
                         f"carry half of its chi2 ({d['where']})", f"chi2/N {d['per_pt']:.1f}; possible outliers or a sharp edge -- the evaluator's call")
            elif d["f2"] < 0.5:
                self.add("MEDIUM", "systematic-misfit",
                         f"{d['name']}: only {100*d['f2']:.0f} % of {d['n']} points within 2 sigma, median |r| {d['med']:.1f} -- a shape or "
                         f"scale problem across the set, not isolated points", f"chi2/N {d['per_pt']:.1f}; half of the chi2 in {d['k50']} points ({d['where']})")

    # ---- 1b. excess chi2 by Ex window -------------------------------------------------------------------------
    def excess_windows(self, width: float = EXCESS_WINDOW_MEV, n_top: int = EXCESS_TOP):
        """Excess chi2 (chi2 - N) by Ex window: where the fit is poorest, which data sets carry it, which model levels sit
        there, and whether a structure test is recorded for the window since this fit (``tested``).  CLAUDE.md "put the
        effort where the chi2 is"; added 2026-12-17 after a fit went nine days of single-hypothesis tests while windows
        of 3-5 k excess had no level-add test.  MEDIUM findings (the drive asks only on HIGH)."""
        t = self.tab
        nucs = sorted(set(self.pt_nuc[self.pt_nuc != ""])) or [""]
        rows = []
        for nuc in nucs:
            ok = np.isfinite(t.ex) & (self.nuc_mask(nuc) if nuc else True)
            if ok.sum() < 2:
                continue
            lo0 = math.floor(float(t.ex[ok].min()) / width) * width
            idx = np.floor((t.ex[ok] - lo0) / width + 1e-9).astype(int)
            c2 = t.chi2[ok]; names = t.name[ok]
            pz = {p_ for p_, n_ in self.nuclei.items() if n_ == nuc} if nuc else None
            for b in np.unique(idx):
                m = idx == b
                n = int(m.sum()); x = float(c2[m].sum()) - n
                lo = lo0 + b * width; hi = lo + width
                by = sorted(((float(c2[m & (names == nm)].sum()) - int((m & (names == nm)).sum()), nm, int((m & (names == nm)).sum()))
                             for nm in set(names[m])), reverse=True)
                k50 = _share_count(np.sort(c2[m])[::-1], 0.5)
                lev = [l for l in self.levels if lo - 0.5 * (l.gamma_mev or 0.0) <= l.energy <= hi + 0.5 * (l.gamma_mev or 0.0)
                       and (l.gamma_mev is None or l.gamma_mev < 1.0 or lo <= l.energy <= hi)
                       and (not nuc or not l.nucleus or l.nucleus == nuc)]
                tst = [nt for (a, z, nt) in self.tested if a < hi and z > lo]
                zer = [z for z in self.zero_open if lo - 0.1 <= z[1] <= hi + 0.1 and not zero_ok_match(self.zero_ok, z)
                       and (pz is None or z[2] in pz)]
                rows.append(dict(lo=lo, hi=hi, n=n, excess=x, by=by, k50=k50, levels=lev, tested=tst, zero=zer, nuc=nuc,
                                 sel=np.flatnonzero(ok)[m]))
        tot = sum(max(r["excess"], 0.0) for r in rows)
        rows.sort(key=lambda r: -r["excess"])
        self.excess_rows = rows
        L = [f"Excess chi2 (chi2 - N) in {width * 1e3:.0f} keV Ex windows; positive excess {tot:.0f} in all.  The worst windows "
             f"are where structure tests (level adds with broad seeds, every J^pi; CLAUDE.md method items 3 and 6) pay first.  "
             f"'tested' lists the structure tests recorded for the window since this fit "
             f"({'from ' + str(len(self.tested)) + ' records' if self.tested else 'none given: rmfit review --tested FILE'})." +
             ("  Open channels of pairs accepted at width 0 (zero-ok lines) are left out: " +
              "; ".join(f"pair {k[0]}" + (f" S{k[1]:g}" if k[1] is not None else "") + (f" L{k[2]}" if k[2] is not None else "") +
                        f": {why}" for k, why in sorted(self.zero_ok.items(), key=lambda kv: (kv[0][0], kv[0][1] or -1, kv[0][2] or -1)))
              + "." if self.zero_ok else ""), "",
             "| Ex window (MeV) | excess chi2 | share | N | pts for 50 % | carried by (excess, points) | model levels in window | "
             "open channels at width 0 (within 0.1 MeV) | tested |",
             "|---|---:|---:|---:|---:|---|---|---|---|"]
        for r in rows[:max(n_top, 10)]:
            if r["excess"] <= 0:
                break
            car = "; ".join(f"{nm} {x:.0f} ({k})" for x, nm, k in r["by"][:3] if x > 0)
            lv = ", ".join(l.label for l in r["levels"][:4]) + (" ..." if len(r["levels"]) > 4 else "") or "none"
            L.append(f"| {(r['nuc'] + ' ') if r['nuc'] else ''}{r['lo']:.2f}-{r['hi']:.2f} | {r['excess']:.0f} | {100 * r['excess'] / max(tot, 1e-9):.0f} % | {r['n']} | "
                     f"{r['k50']} | {car} | {lv} | {_fmt_zero(r['zero']) if self.zero_checked else 'n/a'} | {'; '.join(r['tested'][:2]) or '**none**'} |")
        # open channels at width 0 outside every window: background poles and levels beyond the data shape every window, but
        # the table above can never name them (2026-12-19: a campaign had 66 such channels on nine background poles far above the
        # data, fixed at 0 for weeks, while broad candidates "won" with half their gain outside their own data window)
        far = [z for z in self.zero_open if not zero_ok_match(self.zero_ok, z)
               and not any(r["lo"] - 0.1 <= z[1] <= r["hi"] + 0.1 for r in rows)]
        self.zero_outside = far
        if self.zero_checked:
            L += ["", f"Open channels at width 0 OUTSIDE every data window (background poles, levels beyond the data): "
                      f"{len(far) if far else 'none'}" + (f" -- {_fmt_zero_by_level(far)}" if far else "") + "."]
        if far:
            nlev = len({(z[0], round(z[1], 6)) for z in far})
            self.add("MEDIUM", "zero-open-outside",
                     f"{len(far)} open channels at width 0 on {nlev} level(s) outside every data window (background poles, levels "
                     f"beyond the data): they shape the whole energy range, yet no window of the excess map lists them; free them "
                     f"(CLAUDE.md method item 1) or record 'zero-ok' lines",
                     _fmt_zero_by_level(far) + "; seed them small: as amplitudes (e.g. 0.1 MeV^1/2) or a few eV -- an observed-width "
                     "seed of 1e5 eV on a pole far above the data failed in the Brune transform ('Denominator less than zero', 2026-12-19)")
        self.sections.append(("Excess chi2 by Ex window", L))
        n_struct = 0
        for r in rows[:3 * n_top]:
            if n_struct >= n_top:
                break
            if r["excess"] <= max(EXCESS_MIN_SHARE * tot, 3.0 * math.sqrt(2.0 * max(r["n"], 1))):
                continue
            car = "; ".join(f"{nm} {x:.0f} on {k} pts" for x, nm, k in r["by"][:2] if x > 0)
            if r["k50"] <= max(2, int(0.02 * r["n"])):
                # a window carried by one or two points is an outlier or a sharp edge, not missing structure (the first
                # campaign it ran on: 2,652 excess in a 200 keV window, half of it in 1 of 90 points): look at the points before any level test
                sel_ = r["sel"]
                worst = sel_[np.argsort(-t.chi2[sel_])[:r["k50"]]]
                pts = "; ".join(f"{t.name[i]} Ex {t.ex[i]:.4f}" + (f" {t.ang[i]:.0f} deg" if np.isfinite(t.ang[i]) else "") +
                                f" r={t.resid[i]:+.1f}" for i in worst)
                self.add("LOW", "excess-window-points",
                         f"{(r['nuc'] + ' ') if r['nuc'] else ''}Ex {r['lo']:.2f}-{r['hi']:.2f}: excess chi2 {r['excess']:.0f} ({100 * r['excess'] / tot:.0f} % of all), half of it in "
                         f"{r['k50']} of {r['n']} points -- an outlier or a sharp edge: check these points before a level test",
                         pts + "; exclusion is the evaluator's call")
                continue
            n_struct += 1
            if r["tested"]:
                self.add("INFO", "excess-window",
                         f"{(r['nuc'] + ' ') if r['nuc'] else ''}Ex {r['lo']:.2f}-{r['hi']:.2f}: excess chi2 {r['excess']:.0f} ({100 * r['excess'] / tot:.0f} % of all); tested",
                         f"{car}; {'; '.join(r['tested'][:2])}")
            else:
                self.add("MEDIUM", "excess-window",
                         f"{(r['nuc'] + ' ') if r['nuc'] else ''}Ex {r['lo']:.2f}-{r['hi']:.2f}: excess chi2 {r['excess']:.0f} ({100 * r['excess'] / tot:.0f} % of all) and no structure "
                         f"test recorded since this fit -- queue a level-add round here (broad seeds, every J^pi, equal-budget control) "
                         f"before other single-hypothesis tests",
                         f"{car}; half of the window's chi2 in {r['k50']} of {r['n']} points; model levels: "
                         f"{', '.join(l.label for l in r['levels'][:3]) or 'none'}" +
                         (f"; OPEN CHANNELS AT WIDTH 0 here: {_fmt_zero(r['zero'])} -- method item 1: free them with a small seed "
                          f"or record why not" if r["zero"] else ""))

    # ---- 2. top points
    def top_points(self):
        t = self.tab
        order = np.argsort(-t.chi2)[:self.top]
        share = float(t.chi2[order].sum()) / max(self.chi2_total, 1e-300)
        L = [f"the {len(order)} largest carry {100 * share:.1f} % of the chi2", "",
             "| chi2 | r | data set | seg | Ex | angle | data | fit | norm |", "|---:|---:|---|---:|---:|---:|---:|---:|---:|"]
        for i in order:
            ang = "" if not np.isfinite(t.ang[i]) else f"{t.ang[i]:.1f}"
            L.append(f"| {t.chi2[i]:.1f} | {t.resid[i]:+.1f} | {t.name[i]} | {t.key[i]} | {t.ex[i]:.4f} | {ang} | "
                     f"{t.data[i]:.3e} +- {t.err[i]:.1e} | {t.fit[i]:.3e} | {t.norm[i]:.3f} |")
        self.sections.append((f"Top {len(order)} chi2 carriers", L))

    # ---- 3. normalizations --------------------------------------------------------------------------------------
    def norms(self):
        t = self.tab
        rows = []
        for k in t.keys():
            seg = self._seg(k)
            sel = t.key == k
            if seg is not None and seg.observable in RATIO_OBS_SKIP:
                continue
            c, d, e = t.fit[sel], t.data[sel], t.err[sel]
            n = float(np.median(t.norm[sel]))
            nstar = optimal_norm(c, d, e)
            pos = (d > 0) & np.isfinite(c)
            med = float(np.median(c[pos] / d[pos])) if pos.sum() >= 2 else float("nan")
            chi_n = float(t.chi2[sel].sum())
            chi_star = float(np.sum(((c - nstar * d) / (nstar * e)) ** 2)) if nstar else float("nan")
            vary = bool(getattr(seg, "vary_norm", False)) if seg is not None else None
            nerr = float(getattr(seg, "norm_error", 0.0) or 0.0) if seg is not None else 0.0
            if nerr > 1.0:
                nerr = nerr / 100.0        # AZURE2 reads percent; a legacy fraction > 1 would be absurd anyway
            rows.append(dict(key=k, name=str(t.name[sel][0]), n=int(sel.sum()), norm=n, nstar=nstar, med=med, chi_n=chi_n,
                             chi_star=chi_star, vary=vary, nerr=nerr, group=getattr(seg, "norm_group", None) if seg is not None else None,
                             cov=getattr(seg, "covariance", None) if seg is not None else None))
        self.norm_rows = rows
        L = ["n = fitted normalization (multiplies the data); n* = the value this segment alone would take at the fitted "
             "R-matrix parameters; median c/d = fit over raw data.  A free n on the other side of 1 from n* was pulled by "
             "something else: a norm group, a covariance file, the norm prior or another segment.", "",
             "| seg | data set | N | free | n | n* | median c/d | chi2 at n | chi2 at n* | sys % | group / cov |",
             "|---:|---|---:|---|---:|---:|---:|---:|---:|---:|---|"]
        for d in rows:
            ns = "" if d["nstar"] is None else f"{d['nstar']:.3f}"
            cs = "" if not np.isfinite(d["chi_star"]) else f"{d['chi_star']:.1f}"
            gc = " ".join(s for s in (d["group"] or "", os.path.basename(d["cov"]) if d["cov"] else "") if s)
            L.append(f"| {d['key']} | {d['name']} | {d['n']} | {'' if d['vary'] is None else ('yes' if d['vary'] else 'fixed')} | "
                     f"{d['norm']:.3f} | {ns} | {d['med']:.3f} | {d['chi_n']:.1f} | {cs} | {100*d['nerr']:.1f} | {gc} |")
        self.sections.append(("Normalizations", L))
        fixed_wants: Dict[str, list] = {}
        for d in rows:
            ns = d["nstar"]
            if ns is None or not np.isfinite(ns):
                continue
            n = d["norm"]
            if d["vary"] and (n - 1) * (ns - 1) < 0 and abs(n - 1) > 0.05 and abs(ns - 1) > 0.05:
                why = ("norm group " + d["group"]) if d["group"] else ("covariance " + os.path.basename(d["cov"])) if d["cov"] else \
                    ("the norm prior" if d["nerr"] > 0 else "another segment sharing the parameter")
                self.add("MEDIUM", "norm-opposite",
                         f"{d['name']} (seg {d['key']}): fitted norm {n:.3f} but this segment alone wants n* = {ns:.3f} "
                         f"(median fit/data {d['med']:.2f}) -- the norm moved AWAY from the mismatch; likely pulled by {why}",
                         f"chi2 {d['chi_n']:.1f} at n vs {d['chi_star']:.1f} at n*")
            elif d["vary"] and abs(n / ns - 1) > 0.2 and d["chi_n"] - d["chi_star"] > 0.1 * max(d["chi_star"], 1.0):
                self.add("LOW", "norm-off-optimum",
                         f"{d['name']} (seg {d['key']}): free norm {n:.3f} vs its own optimum {ns:.3f}",
                         f"chi2 {d['chi_n']:.1f} -> {d['chi_star']:.1f} at n*; held by " + (("norm group " + d["group"]) if d["group"] else "its prior / shared rows"))
            elif d["vary"] is False and abs(ns - 1) > max(2 * d["nerr"], 0.10) and d["chi_n"] - d["chi_star"] > 0.3 * d["chi_n"]:
                fixed_wants.setdefault(d["name"], []).append(d)
        for name, ds in fixed_wants.items():
            ns = np.array([d["nstar"] for d in ds]); gain = sum(d["chi_n"] - d["chi_star"] for d in ds); tot = sum(d["chi_n"] for d in ds)
            nerr = max(d["nerr"] for d in ds)
            if ns.max() < 0.05:
                self.add("INFO", "fit-near-zero", f"{name}: the calculation is essentially zero where these data are not "
                         f"(fixed norm {ds[0]['norm']:.3f}; n* < 0.05 on {len(ds)} segment(s))",
                         f"chi2 {tot:.1f}; a channel the model does not feed (closed, or no level with that partial width) -- segments "
                         f"{','.join(str(d['key']) for d in ds[:8])}")
                continue
            self.add("INFO", "fixed-norm-wants",
                     f"{name}: fixed norm {ds[0]['norm']:.3f} on {len(ds)} segment(s); the data alone would take n* "
                     f"{ns.min():.3f}-{ns.max():.3f} (median {np.median(ns):.3f}" +
                     (f", beyond 2x the {100*nerr:.0f} % systematic)" if nerr > 0 else ", no systematic recorded)"),
                     f"chi2 {tot:.1f} -> {tot - gain:.1f} at n*; a scale offset the model absorbs elsewhere, or a shape problem if n* does not help "
                     f"(segments {','.join(str(d['key']) for d in ds[:8])}{'...' if len(ds) > 8 else ''})")

    # ---- 4. norm trends inside a family --------------------------------------------------------------------------
    def norm_trends(self):
        t = self.tab
        rows = getattr(self, "norm_rows", None) or []
        L = []
        by = {d["key"]: d for d in rows}
        fam: Dict[Tuple, list] = defaultdict(list)
        for k in t.keys():
            seg = self._seg(k)
            if k not in by or by[k]["nstar"] is None:
                continue
            sel = t.key == k
            ang = t.ang[sel]; ex = t.ex[sel]
            fam_key = (family_name(by[k]["name"]), int(seg.entrance_key) if seg is not None else 0, int(seg.exit_key) if seg is not None else 0)
            fam[fam_key].append(dict(key=k, nstar=by[k]["nstar"], ang=float(np.nanmean(ang)) if np.isfinite(ang).any() else float("nan"),
                                     ex=float(np.mean(ex)), name=by[k]["name"]))
        for (fname, ain, rout), members in fam.items():
            if len(members) < 3:
                continue
            ns = np.array([m["nstar"] for m in members]); rng = float(ns.max() / ns.min()) if ns.min() > 0 else float("inf")
            for axis, label in (("ang", "angle"), ("ex", "energy")):
                v = np.array([m[axis] for m in members])
                ok = np.isfinite(v)
                if ok.sum() < 3 or np.unique(np.round(v[ok], 1)).size < 3:
                    continue
                rho = spearman(v[ok], ns[ok])
                L.append(f"- {fname} (pair {ain}->{rout}, {ok.sum()} segments): n* {ns[ok].min():.3f}-{ns[ok].max():.3f} vs {label}, Spearman {rho:+.2f}")
                if abs(rho) >= 0.8 and rng > 1.10:
                    lo = members[int(np.argmin(np.where(ok, v, np.inf)))]; hi = members[int(np.argmax(np.where(ok, v, -np.inf)))]
                    self.add("MEDIUM", f"norm-{label}-trend",
                             f"{fname}: the optimal scale of its {ok.sum()} segments runs with {label} (Spearman {rho:+.2f}, "
                             f"n* {ns[ok].min():.3f}-{ns[ok].max():.3f}; {label} {min(lo[axis], hi[axis]):.1f}-{max(lo[axis], hi[axis]):.1f}) -- "
                             f"an {'angular-distribution' if label == 'angle' else 'energy-dependent'} shape problem dressed as normalization",
                             "one experiment has one scale; segments " + ",".join(str(m["key"]) for m in members))
        # inside one segment: optimal scale per detector
        for k in t.keys():
            seg = self._seg(k)
            if seg is not None and seg.observable in RATIO_OBS_SKIP:
                continue
            cur = [(lab, s) for kk, lab, s in t.curves(min_points=4) if kk == k and np.isfinite(t.ang[s]).all()]
            if len(cur) < 3:
                continue
            labs, ns = [], []
            for lab, s in cur:
                n_ = optimal_norm(t.fit[s], t.data[s], t.err[s])
                if n_ is not None and np.isfinite(n_) and n_ > 0:
                    labs.append(lab); ns.append(n_)
            if len(ns) < 3:
                continue
            labs = np.array(labs); ns = np.array(ns)
            rho = spearman(labs, ns); rng = float(ns.max() / ns.min())
            name = str(t.name[t.key == k][0])
            L.append(f"- {name} (seg {k}, {len(ns)} detectors): per-angle n* {ns.min():.3f}-{ns.max():.3f}, Spearman vs angle {rho:+.2f}")
            if abs(rho) >= 0.8 and rng > 1.15:
                self.add("MEDIUM", "norm-angle-trend",
                         f"{name} (seg {k}): the scale its detectors want runs from {ns.min():.3f} at {labs[np.argmin(ns)]:.0f} deg to "
                         f"{ns.max():.3f} at {labs[np.argmax(ns)]:.0f} deg (Spearman {rho:+.2f}) -- the angular distribution's shape is "
                         f"off, a single normalization cannot fix it", f"{len(ns)} detectors; one experiment has one scale")
        self.sections.append(("Normalization trends inside one experiment", L or ["- no family with three or more segments / detectors"]))

    # ---- 5. residual runs ---------------------------------------------------------------------------------------
    def residual_runs(self, z: float = 2.0, min_run: int = 4):
        t = self.tab
        r = t.resid; c2 = t.chi2
        runs = []
        for k, lab, s in t.curves(min_points=min_run):
            rr = r[s]; ex = t.ex[s]
            i = 0
            while i < s.size:
                if abs(rr[i]) > z:
                    sgn = 1 if rr[i] > 0 else -1; j = i
                    while j + 1 < s.size and abs(rr[j + 1]) > z and (rr[j + 1] > 0) == (sgn > 0):
                        j += 1
                    if j - i + 1 >= min_run:
                        idx = s[i:j + 1]
                        runs.append(dict(key=k, ang=lab, name=str(t.name[s[0]]), lo=float(ex[i]), hi=float(ex[j]), n=j - i + 1,
                                         sign=sgn, maxz=float(np.max(np.abs(rr[i:j + 1]))), chi2=float(c2[idx].sum())))
                    i = j + 1
                else:
                    i += 1
        runs.sort(key=lambda d: -d["chi2"])
        self.runs = runs
        L = [f"runs of >= {min_run} consecutive points (in Ex, per detector) more than {z:g} sigma on one side of the fit: "
             f"{len(runs)} found" + (f", together {100 * sum(d['chi2'] for d in runs) / max(self.chi2_total, 1e-300):.0f} % of the chi2" if runs else ""), "",
             "| chi2 | data set | seg | angle | Ex from | Ex to | pts | side | max |r| | nearest level |", "|---:|---|---:|---:|---:|---:|---:|---|---:|---|"]
        for d in runs[:self.top]:
            mid = 0.5 * (d["lo"] + d["hi"]); lv = self.nearest_level(mid)
            inside = lv is not None and d["lo"] - 0.5 * (d["hi"] - d["lo"]) <= lv.energy <= d["hi"] + 0.5 * (d["hi"] - d["lo"])
            d["level"] = lv.label if lv else ""; d["level_inside"] = inside
            ang = "" if d["ang"] < 0 else f"{d['ang']:.0f}"
            L.append(f"| {d['chi2']:.1f} | {d['name']} | {d['key']} | {ang} | {d['lo']:.4f} | {d['hi']:.4f} | {d['n']} | "
                     f"{'fit above' if d['sign'] > 0 else 'fit below'} | {d['maxz']:.1f} | {d['level'] + (' (inside)' if inside else ' (nearest)') if lv else ''} |")
        self.sections.append(("Residual runs", L))
        nflag = 0
        seen = set()
        for d in runs:
            if nflag >= 5:
                break
            if d["chi2"] >= 0.03 * self.chi2_total or d["n"] >= 8:
                lv = self.nearest_level(0.5 * (d["lo"] + d["hi"]))
                tag = (d["name"], lv.label if (lv is not None and d.get("level_inside")) else None)
                if tag in seen:
                    continue
                seen.add(tag)
                nflag += 1
                if d.get("level_inside"):
                    hint = f"level {lv.label} sits inside: its width, shape or interference is off"
                else:
                    hint = ("no level inside the run" + (f" (nearest {lv.label})" if lv else "") +
                            " -- a missing-level candidate or a background / data problem")
                ang = "" if d["ang"] < 0 else f", {d['ang']:.0f} deg"   # not nested: Python < 3.12
                self.add("MEDIUM", "residual-run",
                         f"{d['name']} (seg {d['key']}{ang}): {d['n']} consecutive points "
                         f"{'above' if d['sign'] < 0 else 'below'} the fit by more than {z:g} sigma at Ex {d['lo']:.3f}-{d['hi']:.3f} MeV; {hint}",
                         f"chi2 {d['chi2']:.1f} ({100 * d['chi2'] / max(self.chi2_total, 1e-300):.1f} % of the total), max |r| {d['maxz']:.1f}")

    # ---- 6. average versus structure -----------------------------------------------------------------------------
    def structure_scale(self):
        t = self.tab
        r = t.resid
        acc: Dict[str, Dict[float, list]] = defaultdict(lambda: defaultdict(lambda: [0.0, 0.0, 0]))   # name -> D -> [sum r0^2, sum rD^2, n]
        data_only_peaks = []      # (ex, name, key, ang)
        for k, lab, s in t.curves(min_points=12):
            ex = t.ex[s]
            if np.unique(np.round(ex, 6)).size < 12:
                continue
            span = float(ex[-1] - ex[0])
            name = str(t.name[s[0]])
            rr = r[s]
            for D in BLUR_SCALES:
                if span < 6 * D:
                    continue
                m = (ex >= ex[0] + 1.5 * D) & (ex <= ex[-1] - 1.5 * D)
                if m.sum() < 3:
                    continue
                rD = blur(ex, rr, D)
                a = acc[name][D]
                a[0] += float(np.sum(rr[m] ** 2)); a[1] += float(np.sum(rD[m] ** 2)); a[2] += int(m.sum())
            # peaks the data show and the fit does not
            nd = t.norm[s] * t.data[s]; ne = t.norm[s] * t.err[s]
            pd = peaks(nd, ne); pf = peaks(t.fit[s], ne)
            if pd.size:
                spacing = float(np.median(np.diff(ex))) if ex.size > 1 else 0.0
                for i in pd:
                    tol = max(3 * spacing, 0.01)
                    if not pf.size or np.min(np.abs(ex[pf] - ex[i])) > tol:
                        # the fit must also miss the peak height: data above fit by > 2 sigma at the peak
                        if (nd[i] - t.fit[s][i]) > 2 * ne[i]:
                            data_only_peaks.append((float(ex[i]), name, k, lab))
        L = ["rms residual per data set, raw (r0) and after a Gaussian blur of the residuals over D in Ex (rD); rD/r0 well below 1 "
             "with a large r0 means the fit passes through the AVERAGE of structure the data resolve at scales below D", "",
             "| data set | " + " | ".join(f"D={int(1000*D)} keV: r0 / rD" for D in BLUR_SCALES) + " |", "|---|" + "---|" * len(BLUR_SCALES)]
        flagged = []
        for name in sorted(acc, key=lambda nm: -sum(v[2] for v in acc[nm].values())):
            cells = []
            for D in BLUR_SCALES:
                a = acc[name].get(D)
                if not a or a[2] == 0:
                    cells.append("-"); continue
                r0 = math.sqrt(a[0] / a[2]); rD = math.sqrt(a[1] / a[2])
                cells.append(f"{r0:.2f} / {rD:.2f}")
                if D == 0.05 and r0 > 2.0 and rD / max(r0, 1e-9) < 0.4:
                    flagged.append((name, r0, rD, a[2]))
            L.append(f"| {name} | " + " | ".join(cells) + " |")
        # cluster the data-only peaks across detectors (10 keV)
        clusters = []
        for ex, name, k, lab in sorted(data_only_peaks):
            if clusters and ex - clusters[-1]["ex_hi"] <= 0.010:
                c = clusters[-1]; c["ex_hi"] = ex; c["members"].append((name, k, lab)); c["ex"] = 0.5 * (c["ex_lo"] + ex)
            else:
                clusters.append(dict(ex=ex, ex_lo=ex, ex_hi=ex, members=[(name, k, lab)]))
        strong = [c for c in clusters if len(c["members"]) >= 2 or len(set(m[0] for m in c["members"])) >= 1 and len(c["members"]) >= 2]
        self.unfit_peaks = clusters
        if clusters:
            L += ["", f"peaks in the data (prominence > 3 sigma) with no peak in the fit nearby and the fit > 2 sigma low at the top: "
                      f"{len(clusters)} distinct energies" + (f"; seen in >= 2 detectors: {len(strong)}" if strong else ""),
                  "", "| Ex | detectors | data sets | nearest level |", "|---:|---:|---|---|"]
            for c in sorted(clusters, key=lambda c: -len(c["members"]))[:self.top]:
                lv = self.nearest_level(c["ex"])
                away = "" if lv is None else f" ({1e3 * abs(lv.energy - c['ex']):.0f} keV away)"   # not nested: Python < 3.12
                L.append(f"| {c['ex']:.4f} | {len(c['members'])} | {', '.join(sorted(set(m[0] for m in c['members'])))[:60]} | "
                         f"{lv.label if lv else ''}{away} |")
        self.sections.append(("Average versus structure", L))
        for name, r0, rD, n in flagged:
            self.add("MEDIUM", "average-not-structure",
                     f"{name}: residuals of rms {r0:.1f} sigma shrink to {rD:.1f} when blurred over 50 keV -- the fit follows the average, "
                     f"the data resolve structure the model does not have", f"{n} points; look at the excitation functions, not chi2/N")
        # MeV-wide levels spanning several unfitted peaks
        for lv in self.levels:
            if lv.gamma_mev is None or lv.gamma_mev < 0.3 or not self._in_data(lv, margin=0.0):
                continue
            inside = [c for c in strong if abs(c["ex"] - lv.energy) <= lv.gamma_mev]
            if len(inside) >= 3:
                self.add("HIGH" if lv.gamma_mev >= 1.0 else "MEDIUM", "broad-level-averages-peaks",
                         f"{lv.label}: a level {_fmt_width(lv.gamma_mev)} wide spans {len(inside)} visible unfitted peaks "
                         f"(Ex {', '.join(format(c['ex'], '.3f') for c in inside[:8])}{'...' if len(inside) > 8 else ''}) -- a broad pole fitting "
                         f"the average of narrow resonances", "each peak seen in >= 2 detectors with the fit > 2 sigma low at its top")

    # ---- 6b. zigzag in the calculated curve ("bumpiness": a saw-tooth over a narrow resonance) ------
    def fit_zigzag(self, min_steps: int = 4, min_rel: float = 0.005):
        t = self.tab
        found = []
        for k, lab, s in t.curves(min_points=min_steps + 2):
            ex = t.ex[s]; c = t.fit[s]
            if np.ptp(ex) < 1e-6 or not np.all(np.isfinite(c)) or np.any(c == 0):
                continue
            d = np.diff(c); rel = np.abs(d) / np.abs(c[:-1])
            sg = np.sign(d)
            i = 0
            while i < d.size - 1:
                if sg[i] != 0 and sg[i + 1] == -sg[i] and rel[i] > min_rel and rel[i + 1] > min_rel:
                    j = i + 1
                    while j + 1 < d.size and sg[j + 1] == -sg[j] and rel[j + 1] > min_rel:
                        j += 1
                    # bumpiness is a sub-resolution artefact: only runs over finely spaced points (<= 10 keV) count,
                    # coarse points alternating across real resonances are the data's sampling, not the curve's fault
                    if j - i + 1 >= min_steps and float(np.median(np.diff(ex[i:j + 2]))) <= 0.010:
                        amp = float(np.max(rel[i:j + 1]))
                        lo, hi = float(ex[i]), float(ex[j + 1])
                        narrow = [lv for lv in self.levels if lo <= lv.energy <= hi and lv.gamma_mev is not None
                                  and lv.gamma_mev < float(np.median(np.diff(ex)))]
                        found.append(dict(key=k, ang=lab, name=str(t.name[s[0]]), lo=lo, hi=hi, steps=j - i + 1, amp=amp, narrow=narrow))
                    i = j + 1
                else:
                    i += 1
        found.sort(key=lambda d: -d["amp"] * d["steps"])
        self.zigzags = found
        L = [f"alternating up/down steps of the CALCULATED curve between consecutive data energies spaced <= 10 keV (>= {min_steps} steps, "
             f"each > {100*min_rel:g} %): {len(found)} found" + ("" if not found else " -- a smooth model does not do this unless a level "
             "narrower than the point spacing sits there; otherwise it is the integration or convolution grid"), ""]
        if found:
            L += ["| data set | seg | angle | Ex from | Ex to | steps | max step | narrow levels inside |", "|---|---:|---:|---:|---:|---:|---:|---|"]
            for d in found[:self.top]:
                ang = "" if d["ang"] < 0 else f"{d['ang']:.0f}"
                L.append(f"| {d['name']} | {d['key']} | {ang} | {d['lo']:.4f} | {d['hi']:.4f} | {d['steps']} | {100*d['amp']:.1f} % | "
                         f"{'; '.join(lv.label for lv in d['narrow'][:3])} |")
        self.sections.append(("Zigzag in the calculated curve", L))
        seen = set()
        for d in found:
            if len(seen) >= 5:
                break
            if d["name"] in seen:
                continue
            seen.add(d["name"])
            hint = (f"levels narrower than the point spacing inside ({'; '.join(lv.label for lv in d['narrow'][:3])}): the curve may be real "
                    f"but is under-sampled by the data -- check the target-integration / convolution grid" if d["narrow"] else
                    "no narrow level inside: a numerical artefact of the integration or convolution grid, not physics")
            ang = "" if d["ang"] < 0 else f", {d['ang']:.0f} deg"   # not nested: Python < 3.12
            self.add("MEDIUM", "fit-zigzag",
                     f"{d['name']} (seg {d['key']}{ang}): the calculated curve alternates up and down "
                     f"over {d['steps']} consecutive steps at Ex {d['lo']:.4f}-{d['hi']:.4f} MeV (steps up to {100*d['amp']:.1f} %); {hint}",
                     "the GUI shows it as bumpiness on the fit curve")

    # ---- AAA poles (model-free level finder, rmfit.aaa) -----------------------------------------------------------
    def aaa_poles(self):
        """Consensus AAA poles of the excitation curves against the model's levels.  A pole with no model level within
        max(30 keV, half the broader width) is a LOW finding: a candidate for the level list and the level scan, not a
        verdict (the finder is blind to levels wider than about 0.5 MeV, so a missing broad level never shows here)."""
        from . import aaa as _aaa
        try:
            res = _aaa.scan(self.tab)
        except Exception as err:          # the finder never stops the review
            self.sections.append(("AAA poles (model-free level finder)", [f"(not run: {err})"]))
            return
        _aaa.match_levels(res["poles"], self.levels)
        self.aaa_result = res
        self.sections.append(("AAA poles (model-free level finder)", _aaa.format_md(res)[2:]))
        for q in sorted(_aaa.unmatched(res["poles"]), key=lambda q: q.energy):
            self.add("LOW", "aaa-pole-not-in-model",
                     f"a pole at Ex {q.energy:.4f} MeV (Gamma {_fmt_width(q.gamma)}) seen in {q.ncurves} curves has no model level "
                     f"within max(30 keV, half the broader width)",
                     "; ".join(q.curves[:4]) + (" ..." if len(q.curves) > 4 else "") +
                     " -- a candidate for the level list and `levelscan --aaa`, not a verdict")

    # ---- 7. level support ---------------------------------------------------------------------------------------
    def level_support(self):
        t = self.tab
        ti_keys = set()
        if PYAZR3:
            # the data sets the engine folds (their record names a target, a beam or a detector)
            ti_keys = {int(s.key) for s in (self.segments or []) if getattr(s, "active", True) and getattr(s, "folded", False)}
        elif self.azr_text:
            from .model import target_int_entries
            try:
                for active, keys, _ in target_int_entries(self.azr_text):
                    if active:
                        ti_keys.update(int(k) for k in keys)
            except Exception:
                pass
        L = ["| level | Ex | Gamma | data sets within +-max(3 Gamma, 5 keV) | points | local Ex spacing | target-int segments |",
             "|---|---:|---:|---|---:|---:|---|"]
        nflag = 0
        for lv in self.levels:
            if not self._in_data(lv, margin=0.0):
                continue
            g = lv.gamma_mev
            half = max(3 * g, 0.005) if g is not None else 0.005
            sel = (np.abs(t.ex - lv.energy) <= half) & self.nuc_mask(lv.nucleus)
            names = sorted(set(str(n) for n in t.name[sel]))
            keys = sorted(set(int(k) for k in t.key[sel]))
            spac = []
            for k in keys:
                for kk, lab, s in t.curves(min_points=3):
                    if kk != k:
                        continue
                    ex = t.ex[s]
                    near = np.abs(ex - lv.energy) <= max(10 * half, 0.05)
                    if near.sum() >= 2:
                        spac.append(float(np.median(np.diff(ex[near]))))
            sp = float(np.median(spac)) if spac else float("nan")
            ti = sorted(k for k in keys if k in ti_keys)
            L.append(f"| {lv.jpi} | {lv.energy:.4f} | {_fmt_width(g)} | {', '.join(names)[:70]} | {int(sel.sum())} | "
                     f"{'' if not np.isfinite(sp) else f'{1e3*sp:.1f} keV'} | {','.join(map(str, ti))} |")
            if g is None:
                continue
            if g > 0 and np.isfinite(sp) and g < 0.5 * sp and sel.sum() > 0:
                nflag += 1
                # a level under 2 % of the point spacing is a delta function on the data grid: it acts on the objective
                # only through the integration (levels of 13 eV and 0.8 eV against 1.5-2 keV spacing)
                sev = "MEDIUM" if g < 0.02 * sp else "LOW"
                self.add(sev, "level-below-resolution",
                         f"{lv.label}: {'under 2 % of' if sev == 'MEDIUM' else 'narrower than half'} the local data spacing ({1e3*sp:.1f} keV)" +
                         (f"; segments {','.join(map(str, ti))} are target-integrated, so the objective can live on the integration "
                          f"grid rather than on the data -- confirm with a converged grid (rmfit review --grid-check)" if ti else
                          "; the data cannot constrain its width -- check what the level is doing for the fit"),
                         f"{int(sel.sum())} points within +-{1e3*half:.1f} keV from {len(names)} data set(s)")
            elif sel.sum() == 0 and g < 1.0:
                self.add("LOW", "level-without-data", f"{lv.label}: no data point within +-{1e3*half:.1f} keV",
                         "a level the data do not see directly (or a background pole placed inside the data range)")
            elif len(names) == 1 and g < 0.3:
                self.add("LOW", "one-dataset-level", f"{lv.label}: supported by one data set only ({names[0]})",
                         f"{int(sel.sum())} points within +-{1e3*half:.1f} keV; provisional until a second set or the literature confirms it")
        self.sections.append(("Levels inside the data range", L))

    # ---- close same-J^pi pairs (gap tied to the width) ------------------------------------------------------
    def close_pairs(self):
        """Neighbouring levels of one J^pi (and one compound nucleus) inside the data range whose gap is below
        ``close_fraction`` x the narrower total width.  Report only: such a pair is a merge candidate for the evaluator (two levels that close are told
        apart only by a different pattern of partial widths), it is not moved, tied or merged here."""
        f = self.close_fraction
        if not f or f <= 0:
            return
        by = {}
        for lv in self.levels:
            if lv.gamma_mev is not None and lv.gamma_mev > 0 and np.isfinite(lv.gamma_mev) and self._in_data(lv, margin=0.0):
                by.setdefault(lv.group, []).append(lv)   # never across two compound nuclei (a natural-target model)
        L = [f"| J^pi | Ex (1) | Gamma (1) | Ex (2) | Gamma (2) | gap | gap / narrower Gamma |", "|---|---:|---:|---:|---:|---:|---:|"]
        for jpi, ls in by.items():
            ls = sorted(ls, key=lambda l: l.energy)
            for a, b in zip(ls, ls[1:]):
                gap = b.energy - a.energy; g = min(a.gamma_mev, b.gamma_mev)
                if gap >= f * g:
                    continue
                gtxt = f"{1e3 * gap:.3g} keV"
                L.append(f"| {jpi} | {a.energy:.5f} | {_fmt_width(a.gamma_mev)} | {b.energy:.5f} | {_fmt_width(b.gamma_mev)} | {gtxt} | {gap / g:.3g} |")

                def chans(l):
                    return ", ".join(f"p{c[0]} L{c[1]} S{c[2]:g} {_fmt_width(c[3])}" for c in l.channels if c[3]) or "no open-channel widths listed"
                self.add("MEDIUM", "level-close-width",
                         f"two {jpi} levels at {a.energy:.5f} and {b.energy:.5f} MeV: gap {gtxt} is "
                         f"{100 * gap / g:.2g} % of the narrower width ({_fmt_width(g)}), below the {100 * f:g} % scale -- "
                         f"a merge candidate for the evaluator (compare the partial-width patterns; test with a merged refit AND "
                         f"a refit of the pair from the merged solution before deciding)",
                         f"({a.energy:.5f}: {chans(a)}) vs ({b.energy:.5f}: {chans(b)})")
        if len(L) > 2:
            self.sections.append((f"Close same-J^pi pairs (gap below {100 * f:g} % of the narrower width)", L))

    # ---- figures ------------------------------------------------------------------------------------------------
    # ---- 10. a sin(theta) factor left in angular distributions (2026-12-05) ----------------------------------------
    def sin_jacobian(self, min_angles: int = SINJ_MIN_ANGLES, min_span: float = SINJ_MIN_SPAN_DEG):
        """sin-jacobian: an angular distribution whose values still carry a sin(theta) factor (counts per theta bin, or
        d(sigma)/d(theta) = 2 pi sin(theta) d(sigma)/d(Omega), digitized as d(sigma)/d(Omega)).  Each distribution (one data
        set at one energy, at least ``min_angles`` angles over ``min_span`` degrees, reaching sin(theta) < 0.8) is scored
        against the fit with its own free scale twice: as given (chi2_A) and with the fit times sin(theta) (chi2_B).
        MEDIUM when, summed over a data set's distributions, chi2_B is below chi2_A by max(25, 30 %) and B is the better
        description in at least two thirds of them.

        Why here and not in ``rmfit audit``: from the data alone a sin(theta) factor cannot be told from physics -- a
        capture angular distribution (E1 ~ sin^2 theta) vanishes at 0 and 180 deg as a Jacobian does -- while against a
        fitted model the factor shows directly.  A fit made on such data has absorbed part of the factor, so the test
        under-states it; a model that is wrong in a way sin(theta) happens to fix can also trigger it: a question for the
        evaluator, never a verdict."""
        t = self.tab
        sets: Dict[str, dict] = {}
        for name in sorted(set(t.name)):
            sel = np.flatnonzero((t.name == name) & np.isfinite(t.ang))
            if sel.size < min_angles:
                continue
            if any((self._seg(k) is not None and self._seg(k).observable in RATIO_OBS_SKIP) for k in np.unique(t.key[sel])):
                continue
            sel = sel[np.argsort(t.ecm[sel], kind="stable")]
            cut = np.flatnonzero(np.diff(t.ecm[sel]) > SINJ_E_GROUP_MEV) + 1
            for g in np.split(sel, cut):
                ang = t.ang[g]
                if np.unique(np.round(ang, 1)).size < min_angles or float(np.ptp(ang)) < min_span:
                    continue
                sn = np.sin(np.radians(ang))
                if float(sn.min()) > 0.8:
                    continue
                c, d, e = t.fit[g], t.data[g], t.err[g]
                ok = np.isfinite(c) & np.isfinite(d) & (e > 0) & (sn > 0)
                if ok.sum() < min_angles:
                    continue
                ca, cb = _profiled_chi2(c[ok], d[ok], e[ok]), _profiled_chi2(c[ok] * sn[ok], d[ok], e[ok])
                if ca is None or cb is None:
                    continue
                r = sets.setdefault(name, dict(a=0.0, b=0.0, nd=0, nb=0, npts=0, keys=set()))
                r["a"] += ca; r["b"] += cb; r["nd"] += 1; r["nb"] += int(cb < ca); r["npts"] += int(ok.sum())
                r["keys"].update(int(k) for k in t.key[g])
        if not sets:
            return
        L = ["Each angular distribution (one data set at one energy) scored against the fit with its own free scale, as given "
             "(A) and with the fit times sin(theta) (B).  B much better means the values still carry a sin(theta) factor "
             "(counts per theta bin, d(sigma)/d(theta)).", "",
             "| data set | distributions | points | chi2 A | chi2 B (x sin) | B better in |", "|---|---:|---:|---:|---:|---:|"]
        for name, r in sorted(sets.items(), key=lambda kv: kv[1]["b"] - kv[1]["a"]):
            L.append(f"| {name} | {r['nd']} | {r['npts']} | {r['a']:.1f} | {r['b']:.1f} | {r['nb']} of {r['nd']} |")
            gain = r["a"] - r["b"]
            if gain >= max(SINJ_MIN_GAIN, SINJ_MIN_FRAC * r["a"]) and r["nb"] >= (2.0 / 3.0) * r["nd"]:
                self.add("MEDIUM", "sin-jacobian",
                         f"{name}: the fit times sin(theta) describes its angular distributions far better than the fit itself "
                         f"(chi2 {r['a']:.1f} -> {r['b']:.1f} over {r['nd']} distribution(s), {r['npts']} points; better in {r['nb']} of "
                         f"{r['nd']}) -- values that still carry a sin(theta) factor (counts per theta bin, d(sigma)/d(theta))?",
                         "check the figure's axis and the digitization against the publication; data treatment stays with the evaluator "
                         f"(segments {','.join(str(k) for k in sorted(r['keys'])[:8])}{'...' if len(r['keys']) > 8 else ''})")
        self.sections.append(("sin(theta) factor in angular distributions", L))

    def figures(self, out_dir: str, nfig: int = 6):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        os.makedirs(out_dir, exist_ok=True)
        t = self.tab
        paths = []
        # residual map
        fig, ax = plt.subplots(figsize=(10, 3.2))
        r = t.resid
        ax.scatter(t.ex, r, s=4, c="0.6", label="|r| <= 3")
        big = np.abs(r) > 3
        ax.scatter(t.ex[big], r[big], s=8, c="C3", label="|r| > 3")
        for lv in self.levels:
            if self._in_data(lv, margin=0.0):
                ax.axvline(lv.energy, color="C0", lw=0.4, alpha=0.5)
        ax.axhline(0, color="k", lw=0.5); ax.set_xlabel("Ex (MeV)"); ax.set_ylabel("(fit - n d) / (n e)")
        ax.set_ylim(-max(8, np.percentile(np.abs(r), 99.5)), max(8, np.percentile(np.abs(r), 99.5))); ax.legend(loc="upper right", fontsize=7)
        ax.set_title("residuals of every point; vertical lines = levels", fontsize=9)
        p = os.path.join(out_dir, "review_residuals.png"); fig.tight_layout(); fig.savefig(p, dpi=110); plt.close(fig); paths.append(p)
        # the worst data sets, one figure each: excitation functions per detector (up to 8), data +- err and fit
        rows = getattr(self, "per_point_rows", [])[:nfig]
        for d in rows:
            # excitation functions per detector; a segment at one energy (an angular distribution) is one panel vs angle
            curves = []
            for k in d["keys"]:
                sel = np.flatnonzero(t.key == k)
                if np.ptp(t.ex[sel]) < 2e-3 and np.isfinite(t.ang[sel]).all():
                    curves.append((k, -1.0, sel[np.argsort(t.ang[sel])]))
                else:
                    curves += [(kk, lab, s) for kk, lab, s in t.curves(min_points=2) if kk == k]
            curves.sort(key=lambda c: -float(t.chi2[c[2]].sum()))
            curves = curves[:8]
            if not curves:
                continue
            ncol = 2 if len(curves) > 1 else 1; nrow = int(math.ceil(len(curves) / ncol))
            fig, axes = plt.subplots(nrow, ncol, figsize=(5.2 * ncol, 2.6 * nrow), squeeze=False)
            for ax, (k, lab, s) in zip(axes.flat, curves):
                ex = t.ex[s]; nd = t.norm[s] * t.data[s]; ne = t.norm[s] * t.err[s]; c = t.fit[s]
                single_e = np.ptp(ex) < 2e-3 and np.isfinite(t.ang[s]).all()
                xx = t.ang[s] if single_e else ex
                o = np.argsort(xx); xx, nd, ne, c = xx[o], nd[o], ne[o], c[o]
                if single_e:
                    ax.text(0.02, 0.92, f"Ex {ex.mean():.4f} MeV", transform=ax.transAxes, fontsize=7)
                ax.errorbar(xx, nd, yerr=ne, fmt="o", ms=2.5, color="k", lw=0.6, label="data x n")
                ax.plot(xx, c, "-", color="C3", lw=1.0, label="fit")
                pos = nd[nd > 0]
                if pos.size and pos.max() / max(pos.min(), 1e-300) > 30 and (c > 0).all():
                    ax.set_yscale("log")
                if not single_e:
                    for lv in self.levels:
                        if ex.min() <= lv.energy <= ex.max():
                            ax.axvline(lv.energy, color="C0", lw=0.4, alpha=0.5)
                ax.set_xlabel("angle (deg)" if single_e else "Ex (MeV)", fontsize=8)
                ax.set_title(f"seg {k}" + ("" if lab < 0 else f"  {lab:.0f} deg") + f"  chi2 {float(t.chi2[s].sum()):.0f} / {s.size}", fontsize=8)
                ax.tick_params(labelsize=7)
            for ax in list(axes.flat)[len(curves):]:
                ax.axis("off")
            axes.flat[0].legend(fontsize=7)
            fig.suptitle(f"{d['name']}: chi2/N {d['per_pt']:.1f}, {100*d['f2']:.0f} % within 2 sigma", fontsize=9)
            safe = re.sub(r"[^A-Za-z0-9_.-]", "_", d["name"])
            p = os.path.join(out_dir, f"review_{safe}.png"); fig.tight_layout(); fig.savefig(p, dpi=110); plt.close(fig); paths.append(p)
        self.figure_paths = paths
        self.sections.append(("Figures", [f"- `{os.path.relpath(p, os.path.dirname(out_dir))}`" for p in paths]))

    # ---- report -------------------------------------------------------------------------------------------------
    def write(self, path: str, title: str = "Fit review (rmfit review)", header_lines: Sequence[str] = ()) -> dict:
        sev_order = {"HIGH": 0, "MEDIUM": 1, "LOW": 2, "INFO": 3}
        fs = sorted(self.findings, key=lambda f: sev_order.get(f.severity, 9))
        counts = {s: sum(1 for f in fs if f.severity == s) for s in sev_order}
        L = [f"# {title}", "", f"{time.strftime('%Y-%m-%d %H:%M')}  " + ", ".join(f"{k} {v}" for k, v in counts.items()), ""]
        L += list(header_lines)
        L += [f"- {n}" for n in self.tab.notes]
        L += ["", "Findings are candidates for the evaluator (CLAUDE.md: judge per point, leave exclusions and data treatment to the "
              "evaluator).  Plain chi2 throughout: data covariances and the robust loss are ignored here.", ""]
        L += [f.line() for f in fs] or ["- no findings"]
        for title_, lines in self.sections:
            L += ["", f"## {title_}", ""] + list(lines)
        with open(path, "w") as fh:
            fh.write("\n".join(L) + "\n")
        return counts


# -- entry points ---------------------------------------------------------------------------------------------

def compute_output(azr_path: str, param: Optional[str], dest: str) -> str:
    """Write the run's ``AZUREOut_*.out`` and ``chiSquared.out`` into ``dest`` from a pyazr 3 session (default options:
    Brune basis, externals ignored, long wavelength) with ``param`` applied, for a campaign that keeps its residuals
    elsewhere (asked for 2026-12-19 by a campaign whose residuals live in npz files).  The project directory is not
    written to: a copy of the .azr with its output and checks directories pointed at ``dest`` is opened with the
    project's directory as cwd, so its relative data paths still resolve.  Returns ``dest``."""
    if not PYAZR3:
        raise RuntimeError("rmfit.review --compute needs pyazr 3 (the format-3 engine)")
    import pyazr
    dest = os.path.abspath(dest)
    os.makedirs(dest, exist_ok=True)
    for f in os.listdir(dest):                       # no stale output of an earlier compute
        if f.startswith("AZUREOut_") or f == "chiSquared.out":
            os.remove(os.path.join(dest, f))
    s, _ = _session_elsewhere(azr_path, param, dest)
    try:
        s.write_outputs()
    finally:
        s.close()
    return dest


def x_error_ratios(azr_path: str, param: Optional[str] = None):
    """``{segment key: effective / measured error per point}`` of the data sets with an energy_error, from a pyazr 3
    session at the project's values (``param`` applied when given): the engine weights such a set by sqrt(dy^2 + V_x),
    while AZUREOut_*.out holds the measured errors (2026-12-20: on 13N with a 3 keV energy_error, meyer_84's effective
    errors are ~11x the file's).  {} when the project has no energy_error; None when no session can be opened."""
    try:
        if "energy_error" not in open(azr_path).read():
            return {}
    except OSError:
        return None
    if not PYAZR3:
        return None
    try:
        s, tmp = _session_elsewhere(azr_path, param)
    except Exception as e:
        print(f"rmfit.review: x errors not applied (cannot open a session on {azr_path}: {e})")
        return None
    try:
        out = {}
        for d in s.evaluate(s.parameters.x0).data:
            xe = d.extra.get("x_error"); ee = d.extra.get("effective_error")
            if xe is None or ee is None or not np.any(np.asarray(xe, float)):
                continue
            dy = np.abs(np.asarray(d.errors, float)); ee = np.abs(np.asarray(ee, float))
            out[int(d.segment_key)] = np.where(dy > 0, ee / np.where(dy > 0, dy, 1.0), 1.0)
        return out
    finally:
        try:
            s.close()
        except Exception:
            pass
        shutil.rmtree(tmp, ignore_errors=True)


def apply_x_errors(tab, ratios, where: str) -> list:
    """Scale ``tab.err`` of the segments in ``ratios`` (x_error_ratios) to the engine's effective errors, keeping the
    measured ones in ``tab.err_meas``; returns the segment keys changed (a key whose point count differs is left)."""
    changed = []
    if not ratios:
        return changed
    meas = tab.err.copy()
    for key, r in ratios.items():
        sel = np.flatnonzero(tab.key == key)
        if sel.size == len(r):
            tab.err[sel] = tab.err[sel] * r
            changed.append(key)
        else:
            tab.notes.append(f"segment {key}: energy_error set with {len(r)} engine points vs {sel.size} in the table; "
                             f"its measured errors kept")
    if changed:
        tab.err_meas = meas
        tab.notes.append(f"effective errors sqrt(dy^2 + V_x) (energy_error, V_x at {where}) used for segment(s) "
                         f"{', '.join(str(k) for k in changed)}; AZUREOut holds the measured errors (kept in err_meas)")
    return changed


def _has_output(azr_path: str, odir: str) -> bool:
    return os.path.isdir(odir) and any(f.startswith("AZUREOut_") and f.endswith(".out") for f in os.listdir(odir))


def review_output(azr_path: str, output_dir: Optional[str] = None, out_dir: Optional[str] = None,
                  figures: int = 6, top: int = 20, close_fraction: Optional[float] = None, aaa: bool = True,
                  tested: Optional[str] = None, param: Optional[str] = None, compute: bool = False) -> dict:
    """Engine-free review of a finished CLI run: ``AZUREOut_*.out`` + ``chiSquared.out`` + ``parameters.out``.
    ``param``: the fit's parameter file (``param.fit`` / ``.sav``); levels and the open channels at width 0 are then
    read through a pyazr session with it applied (fitted energies and values), else from ``parameters.out``, else from
    the .azr itself (its seeds).
    ``compute``: evaluate the model first (``compute_output``: ``param`` applied, files in ``<out_dir>/computed_output``)
    instead of reading a run's output; done without asking when ``param`` is given and the output directory holds no
    ``AZUREOut_*.out`` (a campaign that keeps its residuals elsewhere).
    Writes ``<out_dir>/REVIEW.md`` and ``<out_dir>/figures/review_*.png`` (default ``<azr dir>/review/``)."""
    from .model import base_segments
    azr_path = os.path.abspath(azr_path)
    out_dir = out_dir or os.path.join(os.path.dirname(azr_path), "review")
    odir = output_dir or output_dir_of(azr_path)
    computed = None
    if compute or (param and not output_dir and not _has_output(azr_path, odir)):
        odir = computed = compute_output(azr_path, param, os.path.join(out_dir, "computed_output"))
    tab = table_from_output(azr_path, odir)
    ratios = x_error_ratios(azr_path, param)
    if ratios is None:
        tab.notes.append("WARNING: the project has energy_error data sets but no pyazr 3 session could give their "
                         "effective errors: their chi2 here uses the measured errors (too large)")
    else:
        apply_x_errors(tab, ratios, param or "the .azr's own values")
    if computed:
        tab.notes.insert(0, f"computed by rmfit.review (pyazr 3 session, default options; parameter file "
                            f"{param or 'none: the .azr values'}), not read from a run's output")
    pout = os.path.join(odir, "parameters.out")
    try:
        from .backend import AzrModel
        nuclei = pair_nuclei(AzrModel.from_file(azr_path))
    except Exception:
        nuclei = {}                                # no model: one nucleus assumed, as before
    zero = None
    if param:
        levels = levels_from_azr(azr_path, param); lsrc = param + " (applied to the .azr by the engine)"
        zero = zero_open_channels(azr_path, param)
    elif os.path.exists(pout):
        levels = levels_from_parameters_out(pout); lsrc = pout
        tag_nuclei(levels, nuclei)
        zero = zero_open_from_levels(azr_path, levels)
    else:
        levels = levels_from_azr(azr_path); lsrc = azr_path + " (its own values: no parameters.out, no --param)"
        zero = zero_open_channels(azr_path)
    segs = base_segments(azr_path)
    os.makedirs(out_dir, exist_ok=True)
    rv = Review(tab, levels, segs, open(azr_path).read(), top=top, close_fraction=close_fraction, aaa=aaa,
                tested=read_tested(tested) if tested else None, zero_open=zero,
                zero_ok=read_zero_ok(tested) if tested else None, nuclei=nuclei).run(os.path.join(out_dir, "figures") if figures else None, figures)
    path = os.path.join(out_dir, "REVIEW.md")
    counts = rv.write(path, header_lines=[f"model `{azr_path}`", f"levels from `{lsrc}` ({len(levels)})", ""])
    save_table(tab, os.path.join(out_dir, POINTS_FILE), model=azr_path, source=odir, written=time.strftime("%Y-%m-%d %H:%M"))
    from . import claims as _claims      # claims.jsonl beside REVIEW.md, derived from the AZURE2 output (2026-12-05)
    cpath = _claims.safe_emit(_claims.emit_review, os.path.join(out_dir, _claims.FILENAME), path, tab, rv.per_point_rows, counts,
                              azr=azr_path, output_dir=odir)
    return dict(path=path, counts=counts, findings=rv.findings, review=rv, claims=cpath)


def review_campaign(campaign, grid_check: bool = False, figures: int = 6, top: int = 20, cid=None, path=None,
                    close_fraction: Optional[float] = None, aaa: bool = True, tested: Optional[str] = None) -> dict:
    """Review of a campaign's incumbent through a fresh single session; writes ``<campaign>/REVIEW.md`` and
    ``figures/review_*.png``.  ``tested``: the fit's structure-test record (``read_tested`` / ``read_zero_ok``), as
    ``rmfit.review --tested`` takes it for a CLI run (2026-12-18: the excess map of a campaign incumbent, CLAUDE.md
    "After every adopted fit, re-map before anything else").  ``grid_check`` re-scores the incumbent on a converged target-integration grid
    (20/50, ``Campaign.set_grid_setting``) and flags a shift of the objective.
    ``cid`` reviews that ledger candidate instead (on its own structure's model), ``path`` writes the report elsewhere
    (2026-11-10: the drive reviews the init baseline once, to tell a HIGH flag the base model already carried from a new one)."""
    from .engine import SingleSession
    from .model import single_variant, base_segments
    from .keys import take
    from .diagnose import theta2_table
    c = campaign
    saved = None                       # the candidate's verified ledger objective, for the claims (reopen)
    if cid is None:
        cid, x, obj, keys = c.incumbent()
        base_azr = c.base_azr
        saved = float(obj)
    else:
        x, keys = c.ledger.load(cid)
        base_azr = c.ledger.structure(c.ledger.candidate(cid)["structure_id"])["azr"]
        obj = float("nan")
    src = single_variant(base_azr, "review" if path is None else "review_" + os.path.splitext(os.path.basename(path))[0], c.vdir)
    with SingleSession(src, cwd=c.vdir, flags=c.flags, name="review", objective=c.objective) as ev:
        xb = take(x, keys, ev.keys, ev.x0)
        tab = table_from_evaluator(ev, xb)
        levels = levels_from_evaluator(ev, xb)
        try:                           # the incumbent's values at its fitted energies, not the base model's seeds
            zero_inc = zero_open_from_rows(ev.channel_rows(xb))
        except Exception:
            zero_inc = zero_open_channels(base_azr)
        sc = ev.score(xb)
        if obj != obj:
            obj = sc.objective
        header = [f"campaign `{c.dir}`, {'incumbent ' if path is None else ''}candidate {cid}, objective {obj:.3f}",
                  f"single-session score: objective {sc.objective:.3f} = chi2 {sc.chi2:.3f} + penalty {sc.penalty:.3f}", f"model `{base_azr}`", ""]
        th = theta2_table(ev, xb)[:10]
        # background poles and subthreshold amplitudes (rmfit.bgpoles): fixed widths included, which the table above lacks
        try:
            from . import bgpoles
            from .backend import AzrModel
            pole_flags = bgpoles.from_evaluator(ev, xb, float(np.max(tab.ex)) if len(tab.ex) else None,
                                                bgpoles.pair_thresholds(AzrModel.from_file(base_azr)), policy=c.policy)
        except Exception as err:
            pole_flags = [("INFO", "bg-pole-check", f"background-pole and subthreshold checks not run ({err})", "")]
    try:
        from .backend import AzrModel
        nuclei = pair_nuclei(AzrModel.from_file(base_azr))
    except Exception:
        nuclei = {}
    rv = Review(tab, levels, base_segments(base_azr), open(base_azr).read(), top=top, close_fraction=close_fraction, aaa=aaa,
                tested=read_tested(tested) if tested else None, zero_open=zero_inc,
                zero_ok=read_zero_ok(tested) if tested else None, nuclei=nuclei)
    rv.run(os.path.join(c.dir, "figures") if figures else None, figures)
    for f in pole_flags:
        rv.add(*f)
    if th:
        rv.sections.append(("Largest theta^2 (free widths vs the Wigner limit)",
                            ["| key | theta2 | rwa |", "|---|---:|---:|"] + [f"| {d['key']} | {d['theta2']:.3f} | {d['rwa']:.4g} |" for d in th]))
    if grid_check:
        try:
            gsrc = single_variant(c.base_azr, "review_grid", c.vdir)
            nchg = c.set_grid_setting(gsrc, 20.0, 50.0)
            if nchg:
                with SingleSession(gsrc, cwd=c.vdir, flags=c.flags, name="review_grid", objective=c.objective) as ev2:
                    sc2 = ev2.score(take(x, keys, ev2.keys, ev2.x0))
                rel = (sc2.objective - sc.objective) / max(abs(sc.objective), 1e-300)
                rv.sections.append(("Target-integration grid check",
                                    [f"objective {sc.objective:.3f} at the campaign grid, {sc2.objective:.3f} at the converged grid 20/50 "
                                     f"({100*rel:+.2f} %, {nchg} targetInt lines changed)"]))
                if abs(rel) > 0.01:
                    rv.add("HIGH", "grid-exploited", f"the objective moves by {100*rel:+.1f} % on a converged target-integration grid "
                           f"({sc.objective:.1f} -> {sc2.objective:.1f}) -- narrow levels are living on the integration grid, not on the data "
                           f"(seen once: the objective doubled)", "re-fit at the converged grid before reporting any number")
                elif abs(rel) > 0.002:
                    rv.add("MEDIUM", "grid-sensitive", f"the objective moves by {100*rel:+.2f} % on a converged target-integration grid",
                           f"{sc.objective:.1f} -> {sc2.objective:.1f}; acceptable for screening, not for a reported fit")
            else:
                rv.sections.append(("Target-integration grid check", ["no active <targetInt> line: nothing to check"]))
        except Exception as err:
            rv.sections.append(("Target-integration grid check", [f"(failed: {err})"]))
    path = path or os.path.join(c.dir, "REVIEW.md")
    counts = rv.write(path, header_lines=header)
    save_table(tab, os.path.join(os.path.dirname(os.path.abspath(path)), POINTS_FILE), model=base_azr, candidate=cid,
               objective=obj, written=time.strftime("%Y-%m-%d %H:%M"))
    c.log(f"review: {path} " + ", ".join(f"{k} {v}" for k, v in counts.items()))
    # claims.jsonl beside REVIEW.md (2026-12-05): per-point numbers read back from the report, the ledger objective, and the
    # re-score as a reopen claim (the fresh session must reproduce the verified objective)
    from . import claims as _claims
    if saved is None:
        try:
            saved = next((s["objective"] for s in c.ledger.scores(cid) if s["stage"] == "verified"), None)
        except Exception:  # noqa: BLE001
            saved = None
    cpath = _claims.safe_emit(_claims.emit_review, os.path.join(os.path.dirname(os.path.abspath(path)), _claims.FILENAME), path, tab,
                              rv.per_point_rows, counts, campaign_dir=c.dir, cid=cid, saved_objective=saved,
                              single_objective=float(sc.objective))
    return dict(path=path, counts=counts, findings=rv.findings, review=rv, claims=cpath)


def main(argv=None):
    import argparse
    p = argparse.ArgumentParser(description="engine-free review of a finished AZURE2 run (AZUREOut_*.out): per-point summary, "
                                            "norm direction and trends, residual runs, average-vs-structure, level support")
    p.add_argument("azr")
    p.add_argument("--output", help="output directory (default: the .azr's <fileDir> or output/ next to it)")
    p.add_argument("--out", help="where REVIEW.md and figures/ go (default <azr dir>/review/)")
    p.add_argument("--figures", type=int, default=6, help="figures for the N worst data sets (0 = none)")
    p.add_argument("--top", type=int, default=20)
    p.add_argument("--close-fraction", type=float, default=None,
                   help=f"flag same-J^pi pairs with a gap below this fraction of the narrower width (default {CLOSE_GAP_FRACTION}; 0 = off)")
    p.add_argument("--no-aaa", action="store_true", help="skip the model-free AAA pole section (rmfit.aaa)")
    p.add_argument("--tested", help="file of structure tests since this fit, one per line 'ex_lo ex_hi [note]' (MeV): "
                                    "the excess map marks those windows tested; 'zero-ok <pair> ... <reason>' lines accept "
                                    "those pairs' open channels at width 0")
    p.add_argument("--param", help="the fit's parameter file (param.fit / .sav): levels and the open channels at width 0 "
                                   "from the fit's values at its fitted energies (a pyazr session), not from the .azr's seeds")
    p.add_argument("--compute", action="store_true", help="evaluate the model (with --param when given) into "
                   "<out>/computed_output and review that, instead of a run's AZUREOut files; automatic when --param is given "
                   "and the output directory has none")
    a = p.parse_args(argv)
    r = review_output(a.azr, a.output, a.out, figures=a.figures, top=a.top, close_fraction=a.close_fraction, aaa=not a.no_aaa,
                      tested=a.tested, param=a.param, compute=a.compute)
    for f in r["findings"]:
        print(f.line())
    print("wrote", r["path"], r["counts"])


if __name__ == "__main__":
    main()
