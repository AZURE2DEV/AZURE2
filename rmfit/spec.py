"""Per-campaign fit specification: ``spec.json`` (authoritative, machine-read) + ``SPEC.md`` (rendered for the evaluator).

Why (DESIGN.md, finding 2.1): in every campaign of Aug-Nov 2026 the decisions that define
the objective -- which data sets, which scale anchors, systematics, excluded rows, fit window, frozen block, caps,
parametrization -- were made in chat, late, often after a campaign had run.  Where they were written down with an
owner (an MCMC study's "Standing decisions") it worked.  The spec is that document in a form rmfit can read:

* ``rmfit spec check``  compares the .azr (segment table, pairs, flags) and campaign.json with the spec and lists
  every disagreement (nothing is changed);
* ``rmfit init --spec spec.json`` derives flags / policy / search / objective / nshards from it and records the
  spec's sha256 in campaign.json; ``Campaign`` warns when the spec changed since;
* ``rmfit spec render`` writes SPEC.md (standing decisions and open questions at the end);
* the driver and the level-add adoption read ``pre_authorized`` and ``stop_rules``; anything outside the spec goes to
  DECISIONS.md (``rmfit.decisions``), never to a chat gate.

Schema (every section optional; unknown keys are kept and reported, never refused).  The declared field table with
types, units and ranges is ``FIELDS`` below (``rmfit <dir> spec fields`` prints it); ``validate`` checks a spec
against it::

    reaction, compound_nucleus, campaign, owners[]
    engine: {azure2_root, so_md5, rmfit, flags{...}}         flags -> campaign flags
    parametrization: brune | park | standard                   -> use_brune / use_park flags
    model: {fit_window{E_lab_MeV|Ex_MeV: [lo, hi]}, frozen_block, pairs_required[{key,label}], radius_fm,
            bg_poles{energy_MeV, cap}, candidates_file, ...}
    data_sets[]: {file (substring of the data file name) | segments [keys], role anchor|free|excluded|screen,
                  norm {nominal, fixed, prior_sigma (fraction), group}, window [lo, hi] (lab MeV), excluded_rows,
                  systematic_source, covariance_file, target_int {active, energy_kind}, note}
    bounds:    BoundsPolicy fields        objective: ObjectiveSpec fields        search: SearchConfig fields
    nshards, budget{...}, pre_authorized{adopt_level: bool | {max_gamma_kev, min_gain_rel (fraction), forbid_near_same_jpi (bool),
    max_top_dataset_share (fraction)}, flip_adopt, dataset_off_adopt, drop_rows, change_norm_prior, extend_window,
    add_pairs_on_window_extension, shifts_free}, stop_rules{...}
    standing_decisions[]: {date, who, text}      open_decisions[]: strings
    uq: {enabled, chains, warmup, draws, target_accept, j_saturated, sample_norms, priors{name: [mean, sigma]}, bands[], gates...}
        (rmfit.uq: the drive runs it after its last cycle when enabled)
"""
import dataclasses
import hashlib
import json
import os
import re
import time
from typing import List, Optional



@dataclasses.dataclass
class Finding:
    severity: str      # HIGH | MEDIUM | LOW | INFO
    code: str
    message: str
    evidence: str = ""

    def line(self):
        return f"- **{self.severity}** `{self.code}`: {self.message}" + (f"  ({self.evidence})" if self.evidence else "")


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


# -- the declared field table (2026-12-09) ---------------------------------------------------------------------------
# Every field rmfit reads from spec.json, with its JSON type, unit and allowed values or range.  ``FitSpec.validate``
# walks the spec against it: a wrong type or a value outside its choices or range is a finding, a key the table does
# not declare is reported (kept, never refused).  The units are where the recurring input errors sit (a norm prior
# written in percent where a fraction is read, a c.m. or E_x window, keV for MeV), so each such field says what an
# out-of-range value usually means.  Standard library only (no schema package): rmfit and its public copy need only
# numpy/scipy/matplotlib/pyazr.  ``rmfit <dir> spec fields`` prints the table.
#   path   dotted; ``[]`` = every item of a list, ``*`` = every value of a dict with free keys
#   types  JSON types allowed: str int num bool list dict null pair (= [lo, hi] of numbers, lo < hi)
#   open   a dict whose keys are not declared here (checked elsewhere, or free-form)

@dataclasses.dataclass(frozen=True)
class Field:
    path: str
    types: tuple
    unit: str = ""
    choices: tuple = ()
    lo: Optional[float] = None
    hi: Optional[float] = None
    hint: str = ""             # what a value outside [lo, hi] usually means
    range_sev: str = "MEDIUM"
    sev: str = "MEDIUM"        # severity of a wrong type or choice
    code: str = "spec-field"
    open: bool = False
    note: str = ""


_KEV_FOR_MEV = "a window above 200 MeV is keV written where MeV is read"
FIELDS = (
    Field("", ("dict",)),
    Field("_status", ("str",), sev="LOW"),
    Field("reaction", ("str",), sev="LOW"),
    Field("compound_nucleus", ("str",), sev="LOW"),
    Field("campaign", ("str",), sev="LOW"),
    Field("owners", ("list",), sev="LOW"),
    Field("owners[]", ("str",), sev="LOW"),
    Field("notes", ("str", "list", "dict"), open=True, sev="LOW"),
    Field("engine", ("dict",)),
    Field("engine.azure2_root", ("str",)),
    Field("engine.so_md5", ("str",), note="32 hex digits, or empty"),
    Field("engine.rmfit", ("str",), sev="LOW"),
    Field("engine.flags", ("dict",)),
    Field("engine.flags.*", ("bool",), code="spec-flags", note="campaign flags (use_brune, ignore_externals, ...)"),
    Field("parametrization", ("str",), choices=("brune", "park", "standard"), code="spec-parametrization"),
    Field("model", ("dict",)),
    Field("model.fit_window", ("dict",), note="keys E_lab_MeV (projectile lab energy) or Ex_MeV; no c.m. window"),
    Field("model.fit_window.E_lab_MeV", ("pair",), unit="MeV, lab", lo=0, hi=200, hint=_KEV_FOR_MEV),
    Field("model.fit_window.Ex_MeV", ("pair",), unit="MeV, excitation", lo=0, hi=200, hint=_KEV_FOR_MEV),
    Field("model.frozen_block", ("str",), sev="LOW"),
    Field("model.pairs_required", ("list",)),
    Field("model.pairs_required[]", ("dict", "int")),
    Field("model.pairs_required[].key", ("int",), lo=1),
    Field("model.pairs_required[].label", ("str",), sev="LOW"),
    Field("model.radius_fm", ("dict",)),
    Field("model.radius_fm.*", ("num",), unit="fm", lo=1.0, hi=15.0,
          hint="a channel radius outside 1-15 fm is a unit error (m, or a radius parameter r0 written as the radius)"),
    Field("model.bg_poles", ("dict",)),
    Field("model.bg_poles.energy_MeV", ("num",), unit="MeV, excitation", lo=0, hi=200, hint=_KEV_FOR_MEV),
    Field("model.bg_poles.cap", ("num",), unit="theta^2 (Wigner units)", lo=0),
    Field("model.candidates_file", ("str",), sev="LOW"),
    Field("model.seed_frac", ("num",), unit="fraction of the Wigner width", lo=0, hi=1,
          hint="a fraction: 1 = the Wigner limit; a value above 1 is a percent"),
    Field("model.photon_seed_ev", ("num",), unit="eV", lo=0),
    Field("model.ladder_Ex", ("list",)),
    Field("model.ladder_Ex[]", ("num",), unit="MeV, excitation", lo=0, hi=200, hint=_KEV_FOR_MEV),
    Field("data_sets", ("list",)),
    Field("data_sets[]", ("dict",)),
    Field("data_sets[].file", ("str",), note="a substring of the data file name"),
    Field("data_sets[].segments", ("list",)),
    Field("data_sets[].segments[]", ("int",), lo=1),
    Field("data_sets[].role", ("str",), choices=tuple(sorted({"anchor", "anchor_geometry", "free", "excluded",
                                                              "excluded_in_window", "screen"})), code="spec-role"),
    Field("data_sets[].norm", ("dict",)),
    Field("data_sets[].norm.nominal", ("num",), unit="multiplier", lo=0.01, hi=100,
          hint="the nominal norm multiplies the model; 1 is no rescaling"),
    Field("data_sets[].norm.fixed", ("bool",)),
    Field("data_sets[].norm.prior_sigma", ("num",), unit="FRACTION (0.1 = 10 %; the .azr's normError is in percent)",
          lo=0, hi=1, range_sev="HIGH",
          hint="prior_sigma is a fraction: a value above 1 is a percent (10 here means a 1000 % prior); write 0.10 for 10 %"),
    Field("data_sets[].norm.group", ("str", "int"), sev="LOW"),
    Field("data_sets[].window", ("pair",), unit="MeV, lab", lo=0, hi=200, hint=_KEV_FOR_MEV, sev="LOW",
          code="spec-window"),
    Field("data_sets[].excluded_rows", ("list", "str"), note="row numbers, or a description"),
    Field("data_sets[].excluded_rows[]", ("int", "str")),
    Field("data_sets[].systematic_source", ("str",), sev="LOW"),
    Field("data_sets[].covariance_file", ("str",)),
    Field("data_sets[].target_int", ("dict",)),
    Field("data_sets[].target_int.active", ("bool",)),
    Field("data_sets[].target_int.energy_kind", ("str",), choices=("beam", "effective"),
          note="beam = the surface energy (target integration on); effective = E_beam - dE/2"),
    Field("data_sets[].note", ("str",), sev="LOW"),
    Field("bounds", ("dict",), open=True, note="rmfit.local.BoundsPolicy fields (checked against the dataclass)"),
    Field("objective", ("dict",), open=True, note="rmfit.engine.ObjectiveSpec fields"),
    Field("search", ("dict",), open=True, note="rmfit.search.SearchConfig fields"),
    Field("nshards", ("int",), lo=1),
    Field("budget", ("dict",), open=True),
    Field("stop_rules", ("dict",), open=True),
    Field("structure", ("dict",), open=True),
    Field("pre_authorized", ("dict",)),
    Field("pre_authorized.adopt_level", ("bool", "dict")),
    Field("pre_authorized.adopt_level.max_gamma_kev", ("num",), unit="keV", lo=0),
    Field("pre_authorized.adopt_level.min_gain_rel", ("num",), unit="fraction of the objective", lo=0, hi=1,
          hint="a fraction: a value above 1 is a percent"),
    Field("pre_authorized.adopt_level.forbid_near_same_jpi", ("bool",)),
    Field("pre_authorized.adopt_level.max_top_dataset_share", ("num",), unit="fraction", lo=0, hi=1,
          hint="a fraction: a value above 1 is a percent"),
    *(Field(f"pre_authorized.{k}", ("bool",)) for k in (
        "flip_adopt", "dataset_off_adopt", "drop_rows", "change_norm_prior", "extend_window",
        "add_pairs_on_window_extension", "shifts_free", "skip_subagent_audits")),
    Field("pre_authorized.zero_open_ok", ("str", "bool"), note="the reason zero-width open channels are accepted"),
    Field("standing_decisions", ("list",)),
    Field("standing_decisions[]", ("dict",)),
    Field("standing_decisions[].date", ("str",), note="YYYY-MM-DD"),
    Field("standing_decisions[].who", ("str",)),
    Field("standing_decisions[].text", ("str",)),
    Field("open_decisions", ("list",)),
    Field("open_decisions[]", ("str", "dict")),
    Field("open_decisions[].date", ("str",), note="YYYY-MM-DD"),
    Field("open_decisions[].for", ("str",)),
    Field("open_decisions[].text", ("str",)),
    Field("uq", ("dict",)),
    Field("uq.enabled", ("bool",)),
    Field("uq.chains", ("int",), lo=1),
    Field("uq.warmup", ("int",), lo=0),
    Field("uq.draws", ("int",), lo=1),
    Field("uq.target_accept", ("num",), lo=0, hi=1),
    Field("uq.max_tree_depth", ("int",), lo=1),
    Field("uq.j_saturated", ("num",), lo=0),
    Field("uq.sample_norms", ("bool",)),
    Field("uq.priors", ("dict",)),
    Field("uq.priors.*", ("pair", "list"), note="[mean, sigma]"),
    Field("uq.bands", ("list",)),
    Field("uq.bands[]", ("dict",), open=True, note="{entrance, exit, e_min, e_max, e_step (lab MeV), observable, quantity, label}"),
    Field("uq.rhat_max", ("num",), lo=1),
    Field("uq.ess_min", ("num",), lo=0),
    Field("uq.divergent_max_frac", ("num",), lo=0, hi=1),
    Field("uq.bfmi_min", ("num",), lo=0),
    Field("uq.max_attempts", ("int",), lo=1),
)
FIELD_BY_PATH = {f.path: f for f in FIELDS}
KNOWN_TOP = {f.path for f in FIELDS if f.path and "." not in f.path and "[" not in f.path}
ROLES = set(FIELD_BY_PATH["data_sets[].role"].choices)
_DATE_RE = r"^\d{4}-\d{2}-\d{2}$"
# names a spec may plausibly use that rmfit does not read: say which field is meant
_DID_YOU_MEAN = {
    "pre_authorized.adopt_level.forbid_near_same_jpi_kev": "forbid_near_same_jpi (a bool)",
    "pre_authorized.adopt_level.require_jpi_in_literature": "nothing: rmfit does not read it",
    "model.fit_window.E_cm_MeV": "E_lab_MeV (projectile lab energy) or Ex_MeV: there is no c.m. window",
    "model.fit_window.Ecm_MeV": "E_lab_MeV (projectile lab energy) or Ex_MeV: there is no c.m. window",
    "model.fit_window.E_lab_keV": "E_lab_MeV (in MeV)",
    "model.fit_window.Ex_keV": "Ex_MeV (in MeV)",
    "data_sets[].norm.prior_sigma_pct": "prior_sigma, as a FRACTION",
    "data_sets[].norm.error": "prior_sigma, as a FRACTION",
    "data_sets[].norm.sigma": "prior_sigma, as a FRACTION",
}


def _jtype(v) -> str:
    if v is None:
        return "null"
    if isinstance(v, bool):
        return "bool"
    if isinstance(v, int):
        return "int"
    if isinstance(v, float):
        return "num"
    if isinstance(v, str):
        return "str"
    if isinstance(v, list):
        return "list"
    if isinstance(v, dict):
        return "dict"
    return type(v).__name__


def _type_ok(v, types) -> bool:
    t = _jtype(v)
    if t in types or (t == "int" and "num" in types):
        return True
    if "pair" in types and isinstance(v, list) and len(v) == 2 and all(_isnum(x) for x in v):
        return True
    return False


def field_findings(data, fields=None) -> List[Finding]:
    """Walk ``data`` against the field table: types, choices, ranges, unknown keys.  Nothing is changed."""
    by = FIELD_BY_PATH if fields is None else {f.path: f for f in fields}
    out: List[Finding] = []

    def show(path, idx):
        return path if not idx else path.replace("[]", "[{}]").format(*idx)

    def walk(v, path, idx):
        f = by.get(path)
        where = show(path, idx) or "spec"
        if f is None:
            return
        if not _type_ok(v, f.types):
            want = " or ".join("[lo, hi] with lo < hi" if t == "pair" else t for t in f.types)
            out.append(Finding(f.sev, f.code, f"{where}: {_jtype(v)} {json.dumps(v)[:60]}, expected {want}"
                                              + (f" ({f.unit})" if f.unit else "")))
            return
        if f.choices and isinstance(v, str) and v.lower() not in f.choices:
            out.append(Finding(f.sev, f.code, f"{where}: {v!r} not in {list(f.choices)}"))
        if f.path.endswith(".date") and isinstance(v, str) and v and not re.match(_DATE_RE, v):
            out.append(Finding("LOW", f.code, f"{where}: date {v!r} is not YYYY-MM-DD"))
        if f.path == "engine.so_md5" and v and not re.match(r"^[0-9a-f]{32}$", v):
            out.append(Finding("MEDIUM", f.code, f"{where}: {v!r} is not an md5 (32 hex digits)"))
        nums = [v] if _isnum(v) else (list(v) if "pair" in f.types and isinstance(v, list) and all(_isnum(x) for x in v) else [])
        if "pair" in f.types and len(nums) == 2 and not nums[0] < nums[1]:
            out.append(Finding(f.sev, f.code, f"{where}: [{nums[0]}, {nums[1]}] is not [lo, hi] with lo < hi"))
        bad = [x for x in nums if (f.lo is not None and x < f.lo) or (f.hi is not None and x > f.hi)]
        if bad:
            rng = f"[{'' if f.lo is None else f.lo}, {'' if f.hi is None else f.hi}]"
            out.append(Finding(f.range_sev, f.code, f"{where}: {bad[0]} outside {rng}" + (f" {f.unit}" if f.unit else "")
                               + (f" -- {f.hint}" if f.hint else "")))
        if isinstance(v, dict) and not f.open:
            for k, x in v.items():
                if str(k).startswith("_") and path:
                    continue
                sub = f"{path}.{k}" if path else str(k)
                if sub in by:
                    walk(x, sub, idx)
                elif f"{path}.*" in by:
                    walk(x, f"{path}.*", idx)
                else:
                    dm = _DID_YOU_MEAN.get(sub)
                    out.append(Finding("MEDIUM" if dm else "LOW", "spec-unknown-key",
                                       f"unknown key {show(sub, idx)!r} (kept, not read by rmfit)"
                                       + (f"; did you mean {dm}?" if dm else "")))
        elif isinstance(v, list) and f"{path}[]" in by:
            for i, x in enumerate(v):
                walk(x, f"{path}[]", idx + [i])
    walk(data, "", [])
    return out


def fields_md() -> str:
    """The field table as markdown (``rmfit <dir> spec fields``)."""
    L = ["| field | type | unit | allowed | note |", "|---|---|---|---|---|"]
    for f in FIELDS:
        if not f.path:
            continue
        rng = ""
        if f.choices:
            rng = ", ".join(f.choices)
        elif f.lo is not None or f.hi is not None:
            rng = f"[{'' if f.lo is None else f.lo}, {'' if f.hi is None else f.hi}]"
        note = "; ".join(x for x in (f.note, ("keys free" if f.open else ""), f.hint) if x)
        L.append(f"| `{f.path}` | {' / '.join(f.types)} | {f.unit} | {rng} | {note} |")
    return "\n".join(L) + "\n"


class FitSpec:
    """A loaded spec.json.  ``spec[key]`` / ``spec.get(key, default)`` read the raw dict."""

    def __init__(self, data: dict, path: Optional[str] = None):
        self.data = data
        self.path = path
        self.sha = sha256_of(path) if path and os.path.exists(path) else None

    @classmethod
    def load(cls, path):
        with open(path) as fh:
            return cls(json.load(fh), os.path.abspath(path))

    def __getitem__(self, k):
        return self.data[k]

    def get(self, k, default=None):
        return self.data.get(k, default)

    # -- sections --------------------------------------------------------------------------------
    @property
    def data_sets(self) -> List[dict]:
        return list(self.data.get("data_sets") or [])

    @property
    def pre_authorized(self) -> dict:
        return dict(self.data.get("pre_authorized") or {})

    @property
    def stop_rules(self) -> dict:
        return dict(self.data.get("stop_rules") or {})

    def flags(self) -> Optional[dict]:
        """Engine flags from ``engine.flags``, with ``parametrization`` applied on top."""
        eng = self.data.get("engine") or {}
        flags = dict(eng.get("flags") or {}) if eng.get("flags") else None
        par = (self.data.get("parametrization") or "").lower()
        if par:
            flags = dict(flags or {})
            flags.update({"brune": dict(use_brune=True, use_park=False),
                          "park": dict(use_brune=False, use_park=True),
                          "standard": dict(use_brune=False, use_park=False)}.get(par, {}))
        return flags

    def validate(self) -> List[Finding]:
        """Structural problems of the spec itself: the field table (types, units, choices, ranges, unknown keys; see
        ``FIELDS``) and the bounds / objective / search keys against their dataclasses."""
        out = field_findings(self.data)
        for i, ds in enumerate(self.data_sets):
            if isinstance(ds, dict) and not (ds.get("file") or ds.get("segments")):
                out.append(Finding("MEDIUM", "spec-dataset-id", f"data_sets[{i}] names neither file nor segments"))
        for sec, cls in (("bounds", "rmfit.local.BoundsPolicy"), ("objective", "rmfit.engine.ObjectiveSpec"),
                         ("search", "rmfit.search.SearchConfig")):
            d = self.data.get(sec)
            if d:
                names = _field_names(cls)
                bad = [k for k in d if k not in names]
                if bad:
                    out.append(Finding("LOW", f"spec-{sec}-keys", f"{sec} keys not in {cls.split('.')[-1]}: {bad}"))
        return out

    # -- derived campaign configuration ---------------------------------------------------------------
    def derive_campaign_cfg(self) -> dict:
        """What ``rmfit init`` takes from the spec: flags, policy, search, objective, nshards (only the sections given)."""
        out = {}
        fl = self.flags()
        if fl:
            out["flags"] = fl
        for sec, cls in (("bounds", "rmfit.local.BoundsPolicy"), ("search", "rmfit.search.SearchConfig"),
                         ("objective", "rmfit.engine.ObjectiveSpec")):
            d = self.data.get(sec)
            if d:
                names = _field_names(cls)
                out[{"bounds": "policy"}.get(sec, sec)] = {k: v for k, v in d.items() if k in names}
        if self.data.get("nshards"):
            out["nshards"] = int(self.data["nshards"])
        return out

    # -- rendering -------------------------------------------------------------------------------------
    def render_md(self) -> str:
        d = self.data
        L = [f"# Fit specification: {d.get('reaction', '?')} -- {d.get('campaign', '')}", ""]
        if d.get("_status"):
            L += [f"_{d['_status']}_", ""]
        L += [f"Owners: {', '.join(d.get('owners') or ['?'])}.  Compound nucleus {d.get('compound_nucleus', '?')}.  "
              f"Parametrization {d.get('parametrization', '?')}."]
        if self.path:
            L.append(f"Source `{os.path.basename(self.path)}` sha256 {self.sha[:12] if self.sha else '?'} (rendered {time.strftime('%Y-%m-%d %H:%M')}).")
        eng = d.get("engine") or {}
        if eng:
            L += ["", "## Engine", "", f"- AZURE2_ROOT `{eng.get('azure2_root', '?')}`, .so md5 `{eng.get('so_md5', '?')}`, rmfit {eng.get('rmfit', '?')}",
                  f"- flags `{json.dumps(eng.get('flags') or {})}`"]
        m = d.get("model") or {}
        if m:
            L += ["", "## Model", ""]
            for k, v in m.items():
                L.append(f"- **{k}**: {_md(v)}")
        if self.data_sets:
            L += ["", "## Data sets", "", "| file / segments | role | norm | window | notes |", "|---|---|---|---|---|"]
            for ds in self.data_sets:
                ident = ds.get("file") or f"segments {ds.get('segments')}"
                L.append(f"| {ident} | {ds.get('role', 'free')} | {_md(ds.get('norm', ''))} | {_md(ds.get('window', ''))} | "
                         f"{_md({k: v for k, v in ds.items() if k not in ('file', 'segments', 'role', 'norm', 'window')})} |")
        for sec in ("bounds", "objective", "search", "budget", "pre_authorized", "stop_rules", "structure"):
            if d.get(sec):
                L += ["", f"## {sec}", "", "```json", json.dumps(d[sec], indent=1), "```"]
        if d.get("standing_decisions"):
            L += ["", "## Standing decisions (do not reopen without the owners agreeing)", ""]
            for sd in d["standing_decisions"]:
                L.append(f"- {sd.get('date', '?')} ({sd.get('who', '?')}): {sd.get('text', '')}")
        if d.get("open_decisions"):
            L += ["", "## Open decisions (for the evaluator; see DECISIONS.md)", ""]
            for od in d["open_decisions"]:
                L.append(f"- {od}")
        return "\n".join(L) + "\n"

    # -- checks against a model / campaign ---------------------------------------------------------------
    def check(self, azr_path: str, campaign_cfg: Optional[dict] = None) -> List[Finding]:
        """Disagreements between the spec and the .azr (segments, pairs, flags) / campaign.json.  Nothing is changed."""
        from .backend import SegmentSet
        out = self.validate()
        segs = SegmentSet.from_file(azr_path)
        # data sets
        for i, ds in enumerate(self.data_sets):
            matched = _match_segments(segs, ds)
            ident = ds.get("file") or f"segments {ds.get('segments')}"
            if not matched:
                if ds.get("role") in ("screen",):
                    continue
                out.append(Finding("MEDIUM", "spec-dataset-missing", f"data_sets[{i}] {ident!r}: no segment of the .azr matches"))
                continue
            role = ds.get("role", "free")
            act = [s for s in matched if s.active]
            if role in ("excluded",) and act:
                out.append(Finding("HIGH", "spec-excluded-active", f"{ident!r} is EXCLUDED in the spec but segments "
                                   f"{[s.key for s in act]} are active"))
            if role in ("anchor", "free", "anchor_geometry") and not act:
                out.append(Finding("MEDIUM", "spec-role-inactive", f"{ident!r} has role {role} but every matching segment is inactive"))
            norm = ds.get("norm") or {}
            hits = {}            # (severity, code, message) -> [segment keys]: one finding per data set, not per segment

            def hit(sev, code, msg, s):
                hits.setdefault((sev, code, msg), []).append(s.key)
            for s in act:
                if norm.get("fixed") is True and s.vary_norm:
                    hit("HIGH", "spec-norm-fixed", "spec says the norm is FIXED, the .azr varies it", s)
                if norm.get("fixed") is False and not s.vary_norm:
                    hit("MEDIUM", "spec-norm-free", "spec says the norm is free, the .azr fixes it (t0 method with a covariance file?)", s)
                if _isnum(norm.get("nominal")) and abs(s.norm - float(norm["nominal"])) > 1e-6:
                    hit("MEDIUM", "spec-norm-nominal", f"nominal norm in the .azr != spec {norm['nominal']}", s)
                if _isnum(norm.get("prior_sigma")) and s.vary_norm:
                    want = 100.0 * float(norm["prior_sigma"])
                    if abs(s.norm_error - want) > 0.05 * max(want, 1e-9) + 1e-6:
                        hit("MEDIUM", "spec-norm-prior", f"normError in the .azr != spec prior_sigma {norm['prior_sigma']} = {want:.3g} %", s)
                w = ds.get("window")
                if isinstance(w, (list, tuple)) and len(w) == 2 and all(_isnum(v) for v in w):
                    lo, hi = float(w[0]), float(w[1])
                    if s.energy_min < lo - 1e-6 or s.energy_max > hi + 1e-6:
                        hit("MEDIUM", "spec-window", f".azr window outside the spec window [{lo}, {hi}]", s)
                if ds.get("covariance_file") and (s.covariance or "") and os.path.basename(s.covariance) != os.path.basename(ds["covariance_file"]):
                    hit("LOW", "spec-covariance", f"covariance file differs from the spec's {ds['covariance_file']!r}", s)
                if ds.get("covariance_file") and not s.covariance:
                    hit("MEDIUM", "spec-covariance", "spec names a covariance file, the segment has none", s)
            for (sev, code, msg), ks in hits.items():
                out.append(Finding(sev, code, f"{ident!r}: {msg}", f"segments {_ranges(ks)} ({len(ks)} of {len(act)})"))
        # pairs
        pr = (self.data.get("model") or {}).get("pairs_required")
        if pr:
            try:
                from .backend import AzrModel
                keys = set(pair_lines(AzrModel.from_file(azr_path)))
                for p in pr:
                    k = p.get("key") if isinstance(p, dict) else (p if isinstance(p, int) else None)
                    if k is not None and int(k) not in keys:
                        out.append(Finding("HIGH", "spec-pair-missing", f"pair {k} ({p.get('label', '') if isinstance(p, dict) else ''}) required by the spec is not in the .azr"))
            except Exception as err:   # pyazr unavailable: say so, do not fail
                out.append(Finding("INFO", "spec-pairs-unchecked", f"pairs_required not checked ({err})"))
        # engine / flags / config vs campaign.json
        # 2026-11-09 (from-scratch demo): model.radius_fm {pair: fm} vs the channel radius the .azr carries -- the spec said 6.0 fm
        # (copied from a readme), the file 3.5 fm; nothing compared them
        rad = (self.data.get("model") or {}).get("radius_fm") or {}
        if rad:
            try:
                from .backend import AzrModel
                pl = pair_lines(AzrModel.from_file(azr_path))
                for key, want in rad.items():
                    c = pl.get(int(key))
                    if c is None:
                        out.append(Finding("MEDIUM", "spec-radius", f"model.radius_fm names pair {key}, which the .azr does not have"))
                    elif not getattr(c, "is_photon", False) and abs(float(c.channel_radius) - float(want)) > 1e-6:
                        out.append(Finding("HIGH", "spec-radius", f"pair {key}: spec radius_fm {float(want):g} fm, the .azr has {float(c.channel_radius):g} fm"))
            except Exception as err:  # noqa: BLE001
                out.append(Finding("LOW", "spec-radius", f"radius check skipped ({err})"))
        if campaign_cfg:
            eng = self.data.get("engine") or {}
            ce = campaign_cfg.get("engine") or {}
            if eng.get("so_md5") and ce.get("so_md5") and eng["so_md5"] != ce["so_md5"]:
                out.append(Finding("HIGH", "spec-engine", f"spec engine .so md5 {eng['so_md5'][:8]} != campaign pin {ce['so_md5'][:8]}"))
            fl = self.flags()
            if fl:
                cf = campaign_cfg.get("flags") or {}
                for k, v in fl.items():
                    if k in cf and cf[k] != v:
                        out.append(Finding("HIGH", "spec-flags", f"flag {k}: spec {v}, campaign {cf[k]}"))
            for sec, ckey in (("bounds", "policy"), ("search", "search"), ("objective", "objective")):
                d = self.data.get(sec) or {}
                c = campaign_cfg.get(ckey) or {}
                for k, v in d.items():
                    if k in c and c[k] != v and not (isinstance(v, (list, tuple)) and list(v) == list(c[k])):
                        out.append(Finding("MEDIUM", f"spec-{sec}", f"{sec}.{k}: spec {v!r}, campaign.json {c[k]!r}"))
            if campaign_cfg.get("spec_sha") and self.sha and campaign_cfg["spec_sha"] != self.sha:
                out.append(Finding("LOW", "spec-changed", "spec.json changed since init (sha differs from campaign.json spec_sha)"))
        return out


def _field_names(dotted):
    mod, _, cls = dotted.rpartition(".")
    import importlib
    c = getattr(importlib.import_module(mod), cls)
    return {f.name for f in dataclasses.fields(c)}


def _isnum(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _ranges(keys):
    """[23, 24, 25, 30] -> '23-25, 30'."""
    ks = sorted(set(int(k) for k in keys))
    out, start, prev = [], None, None
    for k in ks + [None]:
        if start is None:
            start = prev = k
        elif k is not None and k == prev + 1:
            prev = k
        else:
            out.append(f"{start}-{prev}" if prev != start else f"{start}")
            start = prev = k
    return ", ".join(out)


def pair_lines(model) -> dict:
    """``{pair key: first channel line naming it}`` -- ``AzrModel.pair_lines`` where it exists (pyazr >= 2026-10-29),
    else built from the channels (older frozen snapshots predate it)."""
    if hasattr(model, "pair_lines"):
        return model.pair_lines()
    out = {}
    for lv in model.levels:
        for c in lv.channels:
            out.setdefault(c.pair, c)
    return dict(sorted(out.items()))


def _md(v):
    if isinstance(v, (dict, list)):
        return "`" + json.dumps(v) + "`"
    return str(v)


def _match_segments(segs, ds):
    if ds.get("segments"):
        want = {int(k) for k in ds["segments"]}
        return [s for s in segs if s.key in want]
    sub = ds.get("file")
    if not sub:
        return []
    return [s for s in segs if sub in os.path.basename(s.data_file) or sub in s.data_file]


def write_findings_md(path, title, findings: List[Finding], header_lines=()):
    sev_order = {"HIGH": 0, "MEDIUM": 1, "LOW": 2, "INFO": 3}
    fs = sorted(findings, key=lambda f: sev_order.get(f.severity, 9))
    counts = {s: sum(1 for f in fs if f.severity == s) for s in sev_order}
    L = [f"# {title}", "", f"{time.strftime('%Y-%m-%d %H:%M')}  " + ", ".join(f"{k} {v}" for k, v in counts.items()), ""]
    L += list(header_lines)
    L += [f.line() for f in fs] or ["- no findings"]
    with open(path, "w") as fh:
        fh.write("\n".join(L) + "\n")
    return counts
