"""The project file as rmfit reads it: pyazr 3.0, project format 3.

rmfit's other modules name data sets by their key (the 1-based place among the ``dataset`` records of ``<data>``,
the number of the engine's outputs) and read a handful of facts about each.  This module is the one place those
facts are taken from pyazr: the engine's description of the project (``pyazr.describe(path)``: reaction, windows,
quantity, data file, rows) and the record's own fields (``pyazr.Project``: the texts of ``norm``, ``shift``,
``covariance``).  Nothing here parses a line of the file.

The values, priors and limits of normalizations, energy shifts and the other nuisances are not read from the file
at all: they are fields of the session's parameter rows (``prior_centre``, ``prior_sigma``, ``fixed``,
``segment_key``), which the worker hands to the parent (:func:`nuisance_rows`).
"""
import contextlib
import os
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from . import AZURE2_ROOT  # noqa: F401


@dataclass
class Segment:
    """One ``dataset`` record.  ``key``: its number among the data sets of the file (inactive ones counted);
    ``name``: the record's name; ``observable``: the engine's quantity (``sigma``, ``dsigma_domega``, ...);
    ``entrance_key``/``exit_key``: the pair keys of the reaction's first term (-1: every capture pair);
    ``composite``: the reaction is a sum or a ratio (more than one term); ``covariance``: the record's covariance
    file or ""; ``norm_text``/``shift_text``: the fields as written (a nuisance, or the name of a shared
    ``normalization`` / ``energy_scale`` record, which is then ``norm_group`` / ``shift_group``)."""
    key: int
    name: str
    active: bool
    entrance_key: int
    exit_key: int
    energy_min: float
    energy_max: float
    angle_min: Optional[float]
    angle_max: Optional[float]
    observable: str
    unit: str
    tree: str
    terms: tuple
    data_file: str
    data_file_resolved: str
    rows_read: int
    rows_kept: int
    covariance: str = ""
    norm_text: str = ""
    shift_text: str = ""
    norm_group: str = ""
    shift_group: str = ""
    fields: Tuple[Tuple[str, str], ...] = ()
    # the nuisances, from the session's parameter rows (SegmentTable.with_nuisances); the defaults of a table read
    # without a session say "not known": norm 1 fixed, no shift
    norm: float = 1.0                     # the start value (the prior's centre when it has a prior)
    vary_norm: bool = False
    norm_error: float = 0.0               # the prior's sigma in per cent of its centre (0: no prior)
    energy_shift: float = 0.0             # MeV
    vary_shift: bool = False
    energy_shift_error: float = 0.0
    energy_shift_sqrt: float = 0.0        # MeV^1/2
    vary_shift_sqrt: bool = False
    energy_shift_sqrt_error: float = 0.0
    shift_fn_params: tuple = ()           # (a_j start, sigma, vary) per shift-function parameter

    @property
    def differential(self) -> bool:
        """The quantity is measured at an angle (the engine gives such a data set an angle window)."""
        return self.angle_min is not None

    @property
    def composite(self) -> bool:
        return len(self.terms) > 1

    @property
    def operation(self) -> Optional[str]:
        """None for one reaction; ``"ratio"`` or ``"sum"`` for a reaction of several terms (the engine's tree)."""
        if len(self.terms) <= 1:
            return None
        return "ratio" if "/" in self.tree else "sum"

    @property
    def components(self) -> tuple:
        return self.terms if len(self.terms) > 1 else ()

    @property
    def folded(self) -> bool:
        """The record names a target, a beam or a detector: its points are folded by the engine."""
        return any(self.get(f) for f in ("target", "beam", "detector"))

    def get(self, name, default=""):
        """The text of a field of the record (the first, of a repeatable one), or ``default``."""
        for k, v in self.fields:
            if k == name:
                return v
        return default


def _first_float(text) -> Optional[float]:
    """The first token of a field's text as a number (``"1.9537733 fixed"`` -> 1.9537733), or None (a record name,
    an empty field)."""
    t = str(text or "").split()
    try:
        return float(t[0]) if t else None
    except ValueError:
        return None


class SegmentTable(list):
    """The data sets of a project in file order."""

    def by_key(self, key) -> Optional[Segment]:
        for s in self:
            if s.key == int(key):
                return s
        return None

    def by_name(self, name) -> Optional[Segment]:
        for s in self:
            if s.name == name:
                return s
        return None

    @property
    def active(self) -> "SegmentTable":
        return SegmentTable(s for s in self if s.active)

    def with_nuisances(self, rows) -> "SegmentTable":
        """Fill the nuisance fields of every data set from the session's parameter rows (:func:`nuisance_rows`).
        A member of a shared normalization or energy scale other than the first has a fixed row of its own (the
        group's parameter carries the first member's key): its ``vary_*`` is False, as the engine fits it."""
        fn: Dict[int, dict] = {}
        for r in rows:
            d = self.by_key(r["segment_key"]) if r.get("segment_key") is not None else None
            if d is None:
                continue
            centre, sigma = r.get("prior_centre"), r.get("prior_sigma") or 0.0
            free = not r["fixed"]
            if r["kind"] == "norm":
                d.norm = float(centre if (sigma > 0 and centre is not None) else r["start"])
                d.vary_norm = free
                d.norm_error = 100.0 * sigma / abs(d.norm) if (sigma > 0 and d.norm) else 0.0
            elif r["kind"] == "shift":
                d.energy_shift, d.vary_shift, d.energy_shift_error = float(r["start"]), free, float(sigma)
            elif r["kind"] == "shift_sqrt":
                d.energy_shift_sqrt, d.vary_shift_sqrt, d.energy_shift_sqrt_error = float(r["start"]), free, float(sigma)
            elif r["kind"] == "shift_fn":
                fn.setdefault(d.key, {})[int(r["fn_term"] or 0)] = (float(r["start"]), float(sigma), free)
        for key, terms in fn.items():
            self.by_key(key).shift_fn_params = tuple(terms[j] for j in sorted(terms))
        return self

    @classmethod
    def from_file(cls, path, cwd=None) -> "SegmentTable":
        import pyazr
        path = os.path.abspath(path)
        project = open_project(path)
        described = pyazr.DescribedDatasets.from_description(pyazr.describe(path, as_json=True))
        kinds = {name: rec.record_kind for name, rec in project.records().items()}
        out = cls()
        for d in described:
            rec = project[d.name]
            flds = tuple((str(k), str(x)) for k, v in rec.items()
                         for x in (v if isinstance(v, (list, tuple)) else [v]))
            get = dict(reversed(flds)).get
            # ``shift`` may be given more than once: a data set's own offset beside a shared energy scale
            shifts = [v for k, v in flds if k == "shift"]
            norm, shift = get("norm", ""), " ; ".join(shifts)
            scale = next((v for v in shifts if kinds.get(v) == "energy_scale"), "")
            out.append(Segment(
                key=d.key, name=d.name, active=d.active, entrance_key=d.entrance_key, exit_key=d.exit_key,
                energy_min=d.energy_min, energy_max=d.energy_max, angle_min=d.angle_min, angle_max=d.angle_max,
                observable=d.quantity, unit=d.unit, tree=d.tree, terms=d.terms, data_file=d.data_file,
                data_file_resolved=d.data_file_resolved, rows_read=d.rows_read, rows_kept=d.rows_kept,
                covariance=get("covariance", ""), norm_text=norm, shift_text=shift,
                norm_group=norm if kinds.get(norm) == "normalization" else "",
                shift_group=scale, fields=flds))
            # the norm's value as written (2026-11-26, an engine migration): a FIXED norm has no parameter
            # row in the session, so with_nuisances never sets it -- a fixed shared record (``normalization SI``,
            # ``value 1.9537733 fixed``) or a data set's own fixed ``norm 0.8`` read as 1.0, and a fixed relvector
            # reference (model x norm) was then divided by the wrong norm (about 2x off).  with_nuisances still
            # overrides the value of every norm the session has a row for.
            v = _first_float(norm)
            if v is None and kinds.get(norm) == "normalization":
                v = _first_float(dict(reversed(tuple((str(k), str(x)) for k, val in project[norm].items()
                                                     for x in (val if isinstance(val, (list, tuple)) else [val])))).get("value", ""))
            if v is not None:
                out[-1].norm = v
            # which nuisances are fitted, as the engine describes the record (no session needed): a member of a
            # shared record other than the first reads "fixed (the group's is its first member's)"
            s, fn = out[-1], []
            for q in d.parameters:
                fit = str(q.get("status", "")) == "fit"
                if q.get("kind") == "norm":
                    s.vary_norm = fit
                elif q.get("kind") == "energy shift":
                    s.vary_shift = fit
                elif q.get("kind") == "energy shift sqrt":
                    s.vary_shift_sqrt = fit
                elif q.get("kind") == "energy shift function":
                    fn.append((0.0, 0.0, fit))
            s.shift_fn_params = tuple(fn)
        return out



def open_project(path):
    """``pyazr.Project.open`` with the record table of the document cached (Claude 2026-12-01).

    Why: ``Project._sections`` re-runs the engine's ``record_sections`` on the whole document at every call, and every
    record lookup and every field read (``project[name]``, ``rec.items()``, ``rec.record_kind``) goes through it, so
    reading R records costs R parses of the file: quadratic.  On a project of 8,500 lines and 590 data sets one
    ``SegmentTable.from_file`` took 21 s, and rmfit reads the table about a dozen times per shard build: 5 minutes of
    startup for every test model of a drive.  The cache is keyed on the document's text (``Document.write()``), so
    an edit, in place or not, invalidates it.  A pyazr whose Project has no ``_sections`` / ``_doc`` is returned as
    it is."""
    import pyazr
    return cached_sections(pyazr.Project.open(os.path.abspath(path)))


def cached_sections(project):
    """``project`` with ``_sections`` (and through it every record lookup) cached by the document's text."""
    if not (hasattr(type(project), "_sections") and hasattr(project, "_doc")) or "_sections" in project.__dict__:
        return project
    plain = type(project)._sections
    state = {}

    def _sections(doc=None):
        text = (doc if doc is not None else project._doc).write()
        if state.get("text") != text:
            state["sections"] = plain(project, doc)
            state["text"] = text
        return state["sections"]

    project._sections = _sections
    return project


@contextlib.contextmanager
def unvalidated(project):
    """``project`` (a ``pyazr.Project``) with its edits applied WITHOUT the engine's validation of the whole project
    before and after each one; the document's structure is still checked after every edit (``Document.problems``),
    and the engine checks the result when a session opens it (Claude 2026-11-25).

    Why: ``Project._apply`` runs the validator (``validate_format3_text``) twice per edit, and the validator
    (experiment::Build, ``CheckCovarianceFile``) re-reads each data set's covariance file uncached and opens every
    data file that file lists.  A project of S data sets sharing one covariance file of F files costs S*F file opens
    per validation, and a loop of per-record edits 2 S of them: O(S^2 F).  On a large project (about 180 data sets, 160
    files) ``without_fields`` in a SingleSession open had not finished after 2 h on a compute node (NFS opens; on the
    login node one validation took ~10 min).  rmfit's loops here make mechanical edits (fields and records removed,
    records renamed or copied, windows, fix flags, the output directory), so the per-edit validation buys nothing
    the session open does not check.  A pyazr without ``Project._apply`` gets its own per-edit behaviour."""
    apply = _unvalidated_apply(project)
    if apply is None:
        yield project
        return
    project._apply = apply
    try:
        yield project
    finally:
        project.__dict__.pop("_apply", None)


def _unvalidated_apply(project):
    """The replacement of ``project._apply`` used by :func:`unvalidated` (None for a pyazr without it): the edit on a
    copy of the document, kept when its structure has no problem."""
    if not (hasattr(type(project), "_apply") and hasattr(project, "_doc")):
        return None
    from pyazr.errors import FormatError

    def apply(what, edit):
        doc = type(project._doc).parse(project._doc.write())
        edit(doc)
        problems = doc.problems()
        if problems:
            raise FormatError(f"{what}: the document's structure: " + "; ".join(problems))
        project._doc = doc
        return []

    return apply


def segments(path, cwd=None) -> SegmentTable:
    return SegmentTable.from_file(path, cwd)


def pairs(path) -> list:
    """The particle pairs of the project (``pyazr.Project.pairs()``: key, kind_name, masses, threshold, ...)."""
    import pyazr
    return list(open_project(path).pairs())


def levels(path) -> list:
    """The levels of the project (``pyazr.Project.levels()``: label, jpi, energy, active, channels, ...)."""
    import pyazr
    return list(open_project(path).levels())


def record_kinds(path) -> set:
    """The kinds of the records of the project (``dataset``, ``target``, ``datum``, ...)."""
    import pyazr
    return {rec.record_kind for rec in open_project(path).records().values()}


def has_field(path, name) -> bool:
    """True when a ``dataset`` record of the project has the field ``name`` (``covariance``, ...)."""
    import pyazr
    project = open_project(path)
    return any(rec.record_kind == "dataset" and name in rec.keys() for rec in project.records().values())


def without_fields(path, out_path, names) -> str:
    """The project written to ``out_path`` with the fields ``names`` removed from every ``dataset`` record."""
    import pyazr
    project = open_project(path)
    with unvalidated(project):
        for rname, rec in project.records().items():
            if rec.record_kind != "dataset":
                continue
            drop = {n: None for n in names if n in rec.keys()}
            if drop:
                project.set(rname, **drop)
    return project.save(out_path)


def nuisance_rows(parameters) -> List[dict]:
    """The session's parameters that are not level parameters, as plain data for the pipe: ``name``, ``kind``,
    ``fixed``, ``free_index``, ``start``, ``segment_key``, ``fn_term``, ``prior_centre``, ``prior_sigma``,
    ``bounds``.  Level parameters with a prior of ``<parameterSettings>`` are included too."""
    out = []
    for p in parameters:
        sigma = getattr(p, "prior_sigma", None)
        if p.kind in ("energy", "width") and not (sigma and sigma > 0):
            continue
        out.append(dict(name=p.name, kind=p.kind, fixed=bool(p.fixed), free_index=p.free_index,
                        start=float(p.start), segment_key=p.segment_key, fn_term=getattr(p, "fn_term", None),
                        prior_centre=getattr(p, "prior_centre", None), prior_sigma=sigma,
                        bounds=tuple(p.bounds) if p.bounds is not None else None))
    return out


#: the factor to MeV of the energy units a data file's energy column may be written in
_ENERGY_UNITS = {"MeV": 1.0, "keV": 1e-3, "eV": 1e-6}


def read_points(seg: Segment, base_dir: str):
    """``(E_lab in MeV, angle in deg or NaN)`` of every data row of the file of ``seg``, in file order, or None
    when rmfit cannot place the rows itself: the record's ``columns`` must name a lab-energy column
    (``E_lab[MeV|keV|eV]``) and, for a quantity at an angle, an angle column (``theta_lab[deg]`` or
    ``theta_cm[deg]``); a file that names its own columns (``columns from_file``) or another frame gives None, and
    such a data set is then never split.  The windows of the record are not applied here."""
    import numpy as np
    roles = seg.get("columns").split()
    ie = next((i for i, r in enumerate(roles) if r.startswith("E_lab[")), None)
    if ie is None or roles[ie][6:-1] not in _ENERGY_UNITS or not seg.get("energy_window", "x MeV").endswith("MeV"):
        return None
    ia = next((i for i, r in enumerate(roles) if r.startswith("theta_") and r.endswith("[deg]")), None)
    if seg.differential and ia is None:
        return None
    scale = _ENERGY_UNITS[roles[ie][6:-1]]
    rows = []
    path = seg.data_file_resolved or os.path.join(base_dir, seg.data_file)
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s[0] in "#!":
                continue
            t = s.split()
            try:
                rows.append((float(t[ie]) * scale, float(t[ia]) if ia is not None else float("nan")))
            except (ValueError, IndexError):
                continue
    return np.array(rows, float).reshape(-1, 2)


def data_paths(path) -> List[str]:
    """Every file a record of the project names relative to the project (data files, covariance files, grid
    files) and the files of ``<config>`` (the prior covariance), as written."""
    import pyazr
    project = open_project(path)
    out = []
    for rec in project.records().values():
        for k, v in rec.items():
            if k in ("file", "covariance", "grid_file"):
                out.append(str(v).split()[0].strip('"'))
    v = project.config().get("priorCovariance")
    if v:
        out.append(str(v))
    return [p for p in dict.fromkeys(out) if p and not os.path.isabs(p)]


def _drop_orphan_settings(path: str, project) -> int:
    """Remove from the ``<parameterSettings>`` block of the saved variant ``path`` the rows of nuisance parameters
    (``<record>.norm``, ``<record>.shift.offset``, ``<record>.value[...]``) whose record is not in the variant, or
    is a shared record no data set of the variant uses any more.  The base project's block is carried into every
    variant; the engine ignores such a row with one warning each time the file is loaded (a shard set of a large
    project: hundreds of warnings per load).  Level rows and comments are kept.  Returns the number removed."""
    records = project.records()
    data = [r for r in records.values() if r.record_kind == "dataset"]
    used = {str(v) for r in data for v in dict(r.items()).values() if isinstance(v, str)}
    live = {n for n, r in records.items() if r.record_kind == "dataset" or n in used}
    with open(path) as f:
        lines = f.readlines()
    out, inside, dropped = [], False, 0
    for ln in lines:
        s = ln.strip()
        if s == "<parameterSettings>":
            inside = True
        elif s == "</parameterSettings>":
            inside = False
        elif inside and s and not s.startswith("#") and not s.startswith("Level "):
            name = s.split()[0]
            rec = name.split(".", 1)[0] if "." in name else None
            if rec is not None and rec not in live and not any(name.startswith(n + ".") for n in live):
                dropped += 1
                continue
        out.append(ln)
    if dropped:
        with open(path, "w") as f:
            f.writelines(out)
    return dropped


def write_variant(base_azr: str, out_path: str, output_dir: str, datasets=None, drop_fields=()) -> Tuple[str, Dict[str, int]]:
    """Write a variant of project ``base_azr`` to ``out_path`` with the output directory ``output_dir``.

    ``datasets``: None keeps the data sets as they are; else a list of ``(base record name, new name, {field:
    value})``: the data sets of the variant, each the base record with the given fields replaced (None removes a
    field); a base record listed more than once is copied under the new names (pieces of a split data set).  Data
    sets not listed are removed, and with them (``datasets`` given) the extrapolations and the prior covariance of
    ``<config>`` (it may name parameters of removed data sets); the model data stay, so that any such variant has
    the engine's model rows (rmfit.engine.ModelRows).  ``drop_fields``: fields removed from every
    data set kept.  Returns ``(path, {record name: its key in the variant})``."""
    import pyazr
    project = open_project(base_azr)
    with unvalidated(project):
        if datasets is not None:
            used = {b for b, _, _ in datasets}
            for name, rec in list(project.records().items()):
                kind = rec.record_kind
                if kind == "extrapolation" or (kind == "dataset" and name not in used):
                    project.remove(name)
            if project.config().get("priorCovariance"):
                project.set_config(priorCovariance=None)
            first = {}
            for base, new, fields in datasets:
                fields = dict(fields)
                for f in drop_fields:
                    fields.setdefault(f, None)
                if base not in first:
                    first[base] = new
                    original = dict(project[base].items())
                    project.set(base, **{k: v for k, v in fields.items() if not (v is None and k not in original)})
                    if new != base:
                        project.rename(base, new)
                    first[base] = (new, original)
                else:
                    full = dict(first[base][1])
                    full.update(fields)
                    project.add_dataset(new, **{k: v for k, v in full.items() if v is not None})
        elif drop_fields:
            for name, rec in list(project.records().items()):
                if rec.record_kind == "dataset":
                    drop = {f: None for f in drop_fields if f in rec.keys()}
                    if drop:
                        project.set(name, **drop)
        project.set_config(output_dir=output_dir.rstrip("/") + "/")
    path = project.save(out_path)
    if datasets is not None:
        _drop_orphan_settings(path, project)
    keys, n = {}, 0
    for name, rec in project.records().items():
        if rec.record_kind == "dataset":
            n += 1
            keys[name] = n
    return path, keys


# -- the level scheme as rmfit edits it -------------------------------------------------
#
# rmfit's structure moves (add a level, switch one off, fix the levels outside a window, switch a data set off)
# were written on pyazr 2's AzrModel.  Model below gives them the same small vocabulary on pyazr.Project: every
# change is a Project edit (validated by the engine), every fact a field of Project.levels() / Project.pairs().

class ModelChannel:
    """One channel row of a level.  ``gamma``: the row's width column in its own convention (eV for an open
    particle channel or a photon, the ANC for a closed one, MeV^1/2 for an amplitude row); assigning ``gamma``
    or ``channel_fixed`` edits the project."""

    def __init__(self, level, ch):
        self._level, self._ch = level, ch

    pair = property(lambda self: int(self._ch.pair))
    L = property(lambda self: int(self._ch.l))
    S = property(lambda self: float(self._ch.s))
    active = property(lambda self: self._level.active)

    @property
    def gamma(self):
        return float(self._ch.width)

    @gamma.setter
    def gamma(self, value):
        self._level._edit_channel(self, width=float(value))

    @property
    def amplitude(self):
        """True when the row's width column is a reduced-width amplitude (MeV^1/2, the project's
        ``width_is_amplitude``), not a width in eV: ``structure.channel_width_ev`` converts it."""
        return bool(getattr(self._ch, "amplitude", False))

    @property
    def channel_fixed(self):
        return bool(self._ch.fixed)

    @channel_fixed.setter
    def channel_fixed(self, value):
        self._level._edit_channel(self, fixed=bool(value))

    # the pair's facts (Project.pairs())
    _pair = property(lambda self: self._level._model.pair(self.pair))
    is_photon = property(lambda self: self._pair.kind_name == "photon")
    ptype = property(lambda self: int(self._pair.kind))
    J1 = property(lambda self: self._pair.two_j_light / 2.0)
    J2 = property(lambda self: self._pair.two_j_heavy / 2.0)
    parity1 = property(lambda self: int(self._pair.light_parity))
    parity2 = property(lambda self: int(self._pair.heavy_parity))
    M1 = property(lambda self: float(self._pair.light_mass))
    M2 = property(lambda self: float(self._pair.heavy_mass))
    Z1 = property(lambda self: int(self._pair.light[0]))
    Z2 = property(lambda self: int(self._pair.heavy[0]))
    sep_energy = property(lambda self: float(self._pair.separation_energy))
    excitation = property(lambda self: float(self._pair.light_excitation) + float(self._pair.heavy_excitation))
    channel_radius = property(lambda self: float(self._pair.radius))


class ModelPair:
    """One pair of the project with the names rmfit's reports use (``Project.pairs()`` underneath)."""

    def __init__(self, q):
        self._pair = q

    pair = property(lambda self: int(self._pair.key))
    is_photon = ModelChannel.is_photon
    ptype = ModelChannel.ptype
    J1, J2, parity1, parity2 = ModelChannel.J1, ModelChannel.J2, ModelChannel.parity1, ModelChannel.parity2
    M1, M2, Z1, Z2 = ModelChannel.M1, ModelChannel.M2, ModelChannel.Z1, ModelChannel.Z2
    sep_energy, excitation, channel_radius = ModelChannel.sep_energy, ModelChannel.excitation, ModelChannel.channel_radius
    heavy_excitation = property(lambda self: float(self._pair.heavy_excitation))
    light_excitation = property(lambda self: float(self._pair.light_excitation))
    label = property(lambda self: self._pair.label)
    threshold = property(lambda self: float(self._pair.threshold))


class ModelLevel:
    def __init__(self, model, lv):
        self._model, self._lv = model, lv

    jpi = property(lambda self: self._lv.jpi)
    J = property(lambda self: float(self._lv.J))
    parity = property(lambda self: int(self._lv.parity))
    energy = property(lambda self: float(self._lv.energy))
    active = property(lambda self: bool(self._lv.active))
    fixed = property(lambda self: bool(self._lv.fixed))
    label = property(lambda self: self._lv.label)
    nucleus = property(lambda self: self._lv.nucleus)
    level_id = property(lambda self: (self._lv.ids[0] if self._lv.ids else None))
    ids = property(lambda self: tuple(self._lv.ids))
    channels = property(lambda self: [ModelChannel(self, c) for c in self._lv.channels])

    def _refresh(self):
        ids = self._lv.ids
        self._lv = next(lv for lv in self._model.project.levels() if lv.ids == ids)

    def _edit_channel(self, ch, **kw):
        self._model.project.set_channel(self._lv, ch.pair, ch.L, ch.S, **kw)
        self._refresh()

    def set_fixed(self, fixed=True):
        """Fix (or free) the level's energy."""
        self._model.project.set_level(self._lv, fixed=bool(fixed))
        self._refresh()

    def set_active(self, active=True):
        self._model.project.set_level(self._lv, active=bool(active))
        self._refresh()

    def set_energy(self, energy):
        """Move the level to E_x ``energy`` (MeV)."""
        self._model.project.set_level(self._lv, energy=float(energy))
        self._refresh()

    def __str__(self):
        return f"{self.jpi} {self.energy:g}"


class Model:
    """A project open for structure edits (see above).  ``project`` is the ``pyazr.Project``."""

    def __init__(self, project):
        self.project = project
        # rmfit's structure edits, unvalidated (see unvalidated(); the session open checks the saved project)
        apply = _unvalidated_apply(project)
        if apply is not None:
            project._apply = apply

    @classmethod
    def from_file(cls, path) -> "Model":
        import pyazr
        return cls(open_project(path))

    @property
    def path(self):
        return self.project.path

    @property
    def levels(self) -> List[ModelLevel]:
        return [ModelLevel(self, lv) for lv in self.project.levels()]

    @property
    def active_levels(self) -> List[ModelLevel]:
        return [lv for lv in self.levels if lv.active]

    def pairs(self) -> list:
        return list(self.project.pairs())

    def pair(self, key):
        # cached: Project.pairs() parses the pair records (12 ms on a 9-pair project) and every pair fact of a
        # channel (masses, charges, radius, threshold) asks for it -- 1,258 channels x ~10 facts took 3 minutes in
        # review.levels_from_azr.  rmfit's edits never change a pair (no set_pair/add_pair); level edits leave it valid.
        cache = getattr(self, "_pairs_by_key", None)
        if cache is None:
            cache = self._pairs_by_key = {int(q.key): q for q in self.project.pairs()}
        try:
            return cache[int(key)]
        except KeyError:
            raise KeyError(f"no pair with key {key}") from None

    def pair_lines(self) -> Dict[int, ModelPair]:
        """``{pair key: ModelPair}`` of every pair of the project."""
        return {int(q.key): ModelPair(q) for q in self.project.pairs()}

    def vary_shifts_with_error(self) -> int:
        """Fit the constant energy shift of every active data set that states its own shift nuisance as fixed with
        a prior (the word ``fixed`` of the field becomes ``fit``; a shared energy scale is left alone).  Returns
        the count."""
        n = 0
        for name, rec in list(self.project.records().items()):
            if rec.record_kind != "dataset" or str(rec.get("active", "yes")) == "no":
                continue
            words = str(rec.get("shift", "") or "").split()
            if "prior" not in words or "fixed" not in words:
                continue
            try:
                sigma = float(words[words.index("prior") + 2].rstrip("%"))
            except (IndexError, ValueError):
                continue
            if sigma > 0:
                words[words.index("fixed")] = "fit"
                self.project.set(name, shift=" ".join(words))
                n += 1
        return n

    def find(self, jpi=None, energy=None, tol=1e-3) -> List[ModelLevel]:
        """The active levels of ``jpi`` (all J^pi if None) within ``tol`` MeV of ``energy`` (any energy if None)."""
        return [lv for lv in self.levels if lv.active and (jpi is None or lv.jpi == jpi)
                and (energy is None or abs(lv.energy - float(energy)) <= tol)]

    def pair_template(self, pair):
        """The spins and parities of a pair: an object with ``J1``, ``parity1``, ``J2``, ``parity2``,
        ``is_photon``; ValueError when the project has no such pair."""
        try:
            q = self.pair(pair)
        except KeyError as err:
            raise ValueError(str(err)) from None
        # sep_energy / excitation as on ModelChannel: structure.channel_threshold reads them when a level of a J^pi
        # with no group yet is added (test_p3_add_level_open_channels, 2026-11-26: AttributeError before)
        return type("PairTemplate", (), dict(J1=q.two_j_light / 2.0, parity1=int(q.light_parity),
                                             J2=q.two_j_heavy / 2.0, parity2=int(q.heavy_parity),
                                             is_photon=(q.kind_name == "photon"), pair=int(q.key),
                                             sep_energy=float(q.separation_energy),
                                             excitation=float(q.light_excitation) + float(q.heavy_excitation)))()

    _pair_template = pair_template

    def nucleus_of_pair(self, pair) -> str:
        """The compound nucleus of a pair as a label (``"13N"``)."""
        from pyazr.system import Nucleus
        q = self.pair(pair)
        return Nucleus(int(q.light[0]) + int(q.heavy[0]), int(q.light[1]) + int(q.heavy[1])).label

    def add_level(self, J, parity, energy, channels, level_fixed=True) -> ModelLevel:
        """Append a level; ``channels``: ``[{pair, L, S, gamma, fixed}]`` (``gamma`` in the row's convention).  The
        group's other channels are written with width 0, fixed (``Project.add_level``)."""
        before = {lv.ids for lv in self.project.levels()}
        self.project.add_level(float(J), int(parity), float(energy),
                               [dict(pair=int(c["pair"]), l=int(c["L"]), s=float(c["S"]),
                                     width=float(c.get("gamma", 0.0)), fixed=bool(c.get("fixed", False)))
                                for c in channels], fixed=bool(level_fixed))
        new = [lv for lv in self.project.levels() if lv.ids not in before]
        return ModelLevel(self, new[-1])

    def remove_level(self, level=None, jpi=None, energy=None, tol=1e-3) -> int:
        """Remove a level and its rows: a ModelLevel, a label or ``(J^pi, E_x)``; or every active level of
        ``jpi`` within ``tol`` MeV of ``energy``.  Returns the number removed."""
        if level is not None:
            self.project.remove_level(level._lv if isinstance(level, ModelLevel) else level)
            return 1
        victims = self.find(jpi=jpi, energy=energy, tol=tol)
        if not victims:
            raise KeyError(f"no level {jpi} at {energy} MeV")
        for lv in victims:
            self.project.remove_level(lv._lv)
        return len(victims)

    def datasets(self, file_substr=None) -> List[str]:
        """The names of the dataset records (those whose name or data file contains ``file_substr``)."""
        out = []
        for name, rec in self.project.records().items():
            if rec.record_kind != "dataset":
                continue
            if file_substr is None or file_substr in name or file_substr in str(rec.get("file", "")):
                out.append(name)
        return out

    def set_segment_active(self, file_substr, active) -> int:
        names = self.datasets(file_substr)
        for name in names:
            self.project.set(name, active=("yes" if active else "no"))
        return len(names)

    def set_segment_norm(self, file_substr, vary=None, sys_error=None, value=1.0) -> int:
        """Give the data sets matching ``file_substr`` their own normalization nuisance: fitted or fixed
        (``vary``), with a prior of ``sys_error`` per cent around ``value`` when that is > 0."""
        import pyazr
        names = self.datasets(file_substr)
        for name in names:
            prior = (value, f"{sys_error:g}%") if sys_error else None
            self.project.set(name, norm=pyazr.Nuisance(value, "fit" if vary else "fixed", prior=prior))
        return len(names)

    def set_output_dir(self, path):
        self.project.set_config(output_dir=str(path).rstrip("/") + "/")

    def write(self, path) -> str:
        return self.project.save(path)
