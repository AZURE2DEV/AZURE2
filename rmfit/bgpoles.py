"""Checks on background poles and on subthreshold amplitudes (2026-12-02), engine-free.

Why.  A study of what the channel radius stands for (a level on a potential background, synthetic and measured
elastic phases and angular distributions) gave four results that a fit cannot see from its chi^2:

* a background pole with a very large theta^2 is mostly cancelling the hard-sphere phase of the chosen channel radius:
  in two partial waves the pole could be exchanged for the R-function of the empty sphere with another boundary
  constant.  Such a pole says "check the radius", not "distant strength";
* a pole above the data whose energy is free can come down beside the levels and then acts as one of them; the
  observed width of a narrow level next to it moved by a factor of four with the radius while its S-matrix pole stayed
  where it was;
* a free background pole together with the radius absorbs a subthreshold ANC: the phases alone then put no lower
  limit on it;
* a fixed ANC is not reachable at every radius: the reduced width that carries it grows without limit as the radius
  shrinks (theta^2 of order one and above), and below some radius no reduced width gives that ANC.

The checks report; they change nothing.  ``width_table`` is filled in the worker process of either backend,
``pole_findings`` is used by ``rmfit audit`` (the file's values) and by ``rmfit review`` (the incumbent's)."""
from typing import Dict, Iterable, List, Optional, Tuple

#: a pole above the data counts as a background pole from this theta^2 on, whatever its energy
POLE_THETA2 = 1.0
#: "this pole compensates the radius" from this theta^2 on
RADIUS_THETA2 = 10.0
#: a background pole closer than this to the top of the data (MeV) is reported
NEAR_MEV = 2.0
#: a subthreshold amplitude at or above this theta^2 is reported
ANC_THETA2 = 1.0


def width_table(params: Iterable, label, pair, rwa) -> List[dict]:
    """``[dict(level, pair, L, S, fixed, free_index, rwa, wigner)]`` for every width parameter with a positive Wigner
    limit (particle channels), FIXED ones included: the free vector does not hold them.  ``label(p)``, ``pair(p)`` and
    ``rwa(i, p)`` are the backend's readings of the level label, the pair key and the reduced-width amplitude in the
    fit's basis.  A parameter that cannot be read is left out; this never raises."""
    out = []
    for i, p in enumerate(params):
        try:
            if p.kind != "width":
                continue
            wl = getattr(p, "wigner_limit", None)
            if wl is None or not float(wl) > 0:
                continue
            fixed = bool(p.fixed)
            fi = None if (fixed or p.free_index is None) else int(p.free_index)
            out.append(dict(level=label(p), pair=int(pair(p)), L=int(p.L), S=float(p.S if p.S is not None else 0.0),
                            fixed=fixed, free_index=fi, rwa=float(rwa(i, p)), wigner=float(wl)))
        except Exception:
            continue
    return out


def with_theta2(table: Iterable[dict], x=None) -> List[dict]:
    """The rows with ``theta2`` = rwa^2 / gamma_W^2; a free row takes its amplitude from the vector ``x`` when given."""
    out = []
    for r in table:
        a = r["rwa"]
        if x is not None and r.get("free_index") is not None and r["free_index"] < len(x):
            a = float(x[r["free_index"]])
        out.append(dict(r, rwa=a, theta2=a * a / r["wigner"]))
    return out


def _jpi(label: str) -> str:
    return label.split("#")[0].split("@")[0]


def pole_findings(level_energy: Dict[str, float], rows: List[dict], ex_top: Optional[float],
                  thresholds: Optional[Dict[int, float]] = None, energy_free: Iterable[str] = (),
                  pole_theta2: float = POLE_THETA2, radius_theta2: float = RADIUS_THETA2, near_mev: float = NEAR_MEV,
                  anc_theta2: float = ANC_THETA2, bg_energy: Optional[float] = None) -> List[Tuple[str, str, str, str]]:
    """``[(severity, code, message, evidence)]``.

    ``level_energy`` {label: Ex MeV}; ``rows`` from :func:`with_theta2`; ``ex_top`` the highest Ex of any data point
    (None: the pole checks are skipped); ``thresholds`` {pair key: Ex at which the pair opens}; ``energy_free`` the labels
    whose energy the fit may move; ``bg_energy`` the campaign policy's background energy, when there is one (a level at or
    above it is a background pole whatever its theta^2).

    Above the data, a level is treated as a background pole when its largest theta^2 reaches ``pole_theta2`` or it lies
    at or above ``bg_energy``:
      bg-pole-energy-free  MEDIUM  its energy is free
      bg-pole-near-data    MEDIUM  it lies within ``near_mev`` of the top of the data
      bg-pole-radius       LOW     theta^2 >= ``radius_theta2``: the pole mostly compensates the channel radius
    Anywhere:
      anc-theta2           MEDIUM (fixed amplitude) / LOW (free)  a channel that is closed at the level's energy with
                           theta^2 >= ``anc_theta2``: the ANC is at or beyond what a level can carry at this radius.
    One finding per code, listing the poles (the first twelve)."""
    thresholds = thresholds or {}
    free = set(energy_free)
    by: Dict[str, List[dict]] = {}
    for r in rows:
        by.setdefault(r["level"], []).append(r)
    efree, near, strong, anc_fixed, anc_free = [], [], [], [], []
    for lab in sorted(level_energy, key=lambda l: level_energy[l]):
        e = float(level_energy[lab])
        rs = by.get(lab, [])
        top = max(rs, key=lambda r: r["theta2"]) if rs else None
        tmax = top["theta2"] if top else 0.0
        where = f"{_jpi(lab)} {e:.3f}"
        if ex_top is not None and e > ex_top and (tmax >= pole_theta2 or (bg_energy is not None and e >= bg_energy)):
            th = f"theta^2 {tmax:.3g} pair {top['pair']} L{top['L']}" if top else "no particle width"
            if lab in free:
                efree.append(f"{where} ({th})")
            if e - ex_top < near_mev:
                near.append(f"{where} (+{e - ex_top:.2f} MeV, {th})")
            if tmax >= radius_theta2:
                strong.append(f"{where} ({th})")
        for r in rs:
            thr = thresholds.get(r["pair"])
            if thr is None or not e < thr or r["theta2"] < anc_theta2:
                continue
            (anc_fixed if r["fixed"] else anc_free).append(
                f"{where} ({1e3 * (thr - e):.0f} keV below pair {r['pair']}, L{r['L']}, theta^2 {r['theta2']:.3g})")

    def lst(items, n=12):
        return "; ".join(items[:n]) + (f"; ... {len(items) - n} more" if len(items) > n else "")

    out: List[Tuple[str, str, str, str]] = []
    if efree:
        out.append(("MEDIUM", "bg-pole-energy-free",
                    f"{len(efree)} background pole(s) above the data (top Ex {ex_top:.3f} MeV) with a FREE energy: {lst(efree)}",
                    "a pole with a free energy can come down beside the levels and act as one of them, and the observed "
                    "widths of the levels near it then depend on the channel radius; fix its energy well above the data, or "
                    "call it a level and test it as one"))
    if near:
        out.append(("MEDIUM", "bg-pole-near-data",
                    f"{len(near)} background pole(s) within {near_mev:g} MeV of the top of the data (Ex {ex_top:.3f} MeV): {lst(near)}",
                    "this close a pole shapes the upper end of the fit like a level; compare the observed parameters of the "
                    "levels below it with the pole moved up (their S-matrix poles should not move)"))
    if strong:
        out.append(("LOW", "bg-pole-radius",
                    f"{len(strong)} background pole(s) with theta^2 >= {radius_theta2:g}: {lst(strong)}",
                    "a pole this strong mostly compensates the channel radius (it cancels the hard-sphere phase), not distant "
                    "levels: check the radius of that pair with a scan in which the LEVELS are refitted too (levels held at "
                    "their observed values overstate the radius sensitivity)"))
    for items, sev, word in ((anc_fixed, "MEDIUM", "FIXED "), (anc_free, "LOW", "free ")):
        if items:
            out.append((sev, "anc-theta2",
                        f"{len(items)} {word}subthreshold amplitude(s) with theta^2 >= {anc_theta2:g}: {lst(items)}",
                        "at this channel radius the subthreshold strength (ANC) is at or beyond what one level can carry "
                        "(theta^2 of order one); a fixed ANC may not be reachable here: try a larger radius for that pair "
                        "and check the ANC's value and units"))
    return out

def pair_thresholds(model) -> Dict[int, float]:
    """``{pair key: Ex (MeV) at which the particle pair opens}`` of a model read by ``rmfit.backend.AzrModel``."""
    from .spec import pair_lines
    out = {}
    for key, c in pair_lines(model).items():
        try:
            if int(c.ptype) != 0:
                continue
            out[int(key)] = float(c.sep_energy) + float(c.excitation)
        except Exception:
            continue
    return out


def from_evaluator(ev, x, ex_top, thresholds=None, policy=None) -> List[Tuple[str, str, str, str]]:
    """:func:`pole_findings` for a single session at ``x``.  With a campaign ``policy`` a background pole's energy
    counts as free only where the policy lets it move (below ``bg_energy``, or everywhere with ``bg_energy_free``)."""
    en = {lab: float(e) for lab, e in getattr(ev, "level_energy", {}).items()}
    efree = set()
    for j, k in enumerate(ev.keys):
        if k.kind == "energy" and k.level in en:
            en[k.level] = float(x[j])
            efree.add(k.level)
    bg = None
    if policy is not None:
        bg = float(policy.bg_energy)
        if not getattr(policy, "bg_energy_free", False):
            efree = {l for l in efree if en[l] < bg}
    return pole_findings(en, with_theta2(getattr(ev, "width_table", []), x), ex_top, thresholds, efree, bg_energy=bg)


def perturb_poles(x, keys, level_energy: Dict[str, float], bg_energy: float, rng, scale: float = 3.0, p_flip: float = 0.5):
    """A restart in the background configuration: ``(x', flipped keys, number of pole amplitudes)``.

    Every nonzero free width of a background pole (a level whose energy, the vector's when it is free, is at or above
    ``bg_energy``) is multiplied by a factor drawn log-uniformly from [1/scale, scale], and its sign is flipped with
    probability ``p_flip``; at least one sign is flipped.  The level parameters are not touched.  Why: fits of one model
    started from different background configurations ended in minima far apart (a factor 150 in chi^2 in one study),
    and the basin differences found in the archive's campaigns were background configuration more often than level
    signs, which is all the sign-perturbed restarts move."""
    import math
    import numpy as np
    xp = np.asarray(x, float).copy()
    en = dict(level_energy)
    for j, k in enumerate(keys):
        if k.kind == "energy" and k.level in en:
            en[k.level] = float(xp[j])
    cols = [j for j, k in enumerate(keys)
            if k.kind == "width" and k.level in en and en[k.level] >= bg_energy and xp[j] != 0.0]
    if not cols:
        return xp, [], 0
    flip = [bool(rng.random() < p_flip) for _ in cols]
    if not any(flip):
        flip[int(rng.integers(len(cols)))] = True
    ls = math.log(max(float(scale), 1.0))
    flipped = []
    for j, f in zip(cols, flip):
        xp[j] *= math.exp(rng.uniform(-ls, ls)) * (-1.0 if f else 1.0)
        if f:
            flipped.append(keys[j])
    return xp, flipped, len(cols)


def engine_channel_rows(session, x=None) -> list:
    """``[(jpi, Ex, pair, L, S, width eV (signed), Gamma_W eV or None, is_photon, fixed)]`` of every width parameter of a
    pyazr 3 session at the fit vector ``x`` (default ``parameters.x0``: the project with its parameter file applied when
    the session was opened with one), from the engine's observed-level record: Ex is the level's physical (fitted)
    energy, the width the observed one (an amplitude row converted, a fixed row as the run holds it), Gamma_W the
    engine's ``2 P gamma_W^2`` at that energy (None: a photon, or a channel closed there).  For the excess map's
    open-channels-at-width-0 column (2026-12-18: read from the .azr's seeds, a campaign's map named 15 channels that were
    nonzero in the fit, at unfitted energies)."""
    import numpy as np
    x = session.parameters.x0 if x is None else np.asarray(x, float)
    rec = session._observed_levels(x)
    out = []
    for p in session.parameters.of_kind("width"):
        r = rec.get((p.jgroup, p.level, p.channel))
        if r is None or p.radiation_type == "G":
            continue          # 'G': an entrance-photon pair (THM-like), whose W column holds the amplitude, not a width
        photon = p.radiation_type in ("E", "M")
        gw = None if photon else session._wigner_width(p, rec)
        out.append((str(p.jpi), float(r[3]), int(p.pair_key), p.L if photon else int(p.L),
                    float(p.S if p.S is not None else 0.0), float(r[5]) * 1e6, gw, bool(photon), bool(p.fixed)))
    return out
