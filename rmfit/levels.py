"""``rmfit levels``: the compound nucleus's KNOWN levels against the model's, before the first polish.

Why (trial method 2, the evaluator 2026-11-29; standing rule of 2026-11-25): "not all of the levels will be in the calculation
... from simple nuclear structure considerations".  One high-energy fit had 3 broad levels against about 17 known
after ten days; in another the level search that followed gave several thousand in chi2 per level.  The drive builds its candidate bank from the same comparison (drive.py,
CANDIDATES); this module gives every fit, driven or by hand, the table as a file and makes it a gate of ``polish``.

    python3 -m rmfit.levels <model.azr> [--cn 16O] [--ex LO HI] [--out LEVELS.md]
    rmfit <campaign> levels [--cn 16O] [--ex LO HI]
    rmfit <campaign> levels --set 14.582 "outside the data" [--who the evaluator]

Writes ``LEVELS.md`` (the table) and ``levels.json`` (the rows and the dispositions; dispositions survive a re-run).
Each ENSDF adopted level in the Ex range is "in the model" (a model level of a compatible J^pi within the match
distance) or MISSING; every MISSING level needs a disposition before the table is complete:

    added                       a level was added for it (the re-run then finds it in the model)
    outside the data            no fitted data set is sensitive to it (say why)
    not expected in the data    unnatural parity for the entrance channel, isospin, too narrow for the data's resolution, ...
    evaluator: leave out        the evaluator's decision, with date
    to test                     queued as a level-add test (candidates.json); counts as open

Model levels in the range without an ENSDF partner are listed too (not an error: background poles, new levels).

The mirror nucleus's ENSDF levels are compared as well (2026-12-09, ``match_mirror``; ``--no-mirror`` to skip): a mirror
level with no known partner and no model level of its J^pi near its expected energy is a MIRROR ONLY row, which needs a
disposition like a MISSING one.
The newest TUNL evaluation of the compound nucleus and of its mirror (A = 3-20; ``rmfit.tunl``; ``--no-tunl`` to skip)
is listed too (2026-12-14; the evaluator: "Make sure our R-matrix fits are also checking the TUNL evaluation when available,
because it is often more up to date and complete than ENSDF"): it is downloaded, its adopted-levels pages are named, and
the comparison with the ENSDF table stays open until it is recorded with ``--tunl-checked "<what differs, what was
done>"`` (a newer TUNL document re-opens it).  TUNL publishes PDFs and HTML only, so the session reads the pages; where
TUNL and ENSDF differ (energy, J^pi, width, a level ENSDF lacks), the newer evaluation is the one to follow, and a
difference is recorded in the readme.
The data themselves are scanned too (2026-12-16, ``rmfit.datapeaks``; ``--no-data`` to skip; the evaluator: "It is obvious
that there is a resonance ... missing from the fit.  Why isn't it being included?" -> "Add a direct missing-resonance
check to the level list"): every data set of the project, inactive ones and rows outside the fit windows included, is
searched for peaks and dips; a structure with no model level of comparable width near it is a DATA ONLY row (or BROAD
ONLY, when only a much broader level covers it: a level that is "present" but not doing the job), seen in >= 2 curves
or at >= 5 sigma, and needs a disposition like a MISSING one.  The row gives the data's Ex and width: seed the level
test there, with every J^pi.  Its own dispositions: ``not a resonance`` (a threshold cusp, a contaminant, a
fluctuation: say which) and ``beyond the fitted range`` (say why that range is not fitted).
The gate (``gate_reason``): a campaign may not be polished while LEVELS.md is missing or has open rows.  Until the gate
is announced to the sessions whose queue jobs import rmfit it is on only with RMFIT_LEVELS_GATE=1.
"""
import json
import os
import re
import sys
import time
from typing import List, Optional, Sequence, Tuple

CLOSED = ("added", "outside the data", "not expected in the data", "evaluator: leave out", "not a resonance",
          "beyond the fitted range")
OPEN = ("to test",)
MATCH_KEV = 30.0            # as the drive's CANDIDATES state
HBAR_LN2_KEV_S = 4.5624e-19


def _isnum(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


_FLIP = {"LT": "GT", "LE": "GE", "GT": "LT", "GE": "LE"}
_LIMIT_TEXT = {"LT": "<", "LE": "<=", "GT": ">", "GE": ">=", "AP": "~"}


def ensdf_width(lv) -> Tuple[Optional[float], str]:
    """(total width in keV, its limit) of a pyazr.fetch_levels level: ``width_kev`` (with ``width_limit``), else
    hbar ln 2 / ``half_life_sec``.  The limit is "" (a value), "AP", or "LT"/"LE"/"GT"/"GE" ON THE WIDTH: ENSDF's
    limit (``half_life_limit``, pyazr since 2026-12-16) stays as it is when ENSDF quoted a width (``half_life_unit`` eV,
    keV, MeV) and turns round when it quoted a half-life ("LT 10 fs" is a width above 46 eV); "?" when pyazr gives a
    limit without the unit.  Older pyazr drops the limit, so every bound reads as a value there (19F 8.199 MeV
    "LT 0.8 keV" was a 0.8 keV width)."""
    w = getattr(lv, "width_kev", None)
    if _isnum(w) and float(w) > 0:
        return float(w), (getattr(lv, "width_limit", "") or "").upper()
    t = getattr(lv, "half_life_sec", None)
    if not _isnum(t) or not (0.0 < float(t) < float("inf")):
        return None, ""
    limit = (getattr(lv, "half_life_limit", "") or "").upper()
    if limit in _FLIP:
        unit = (getattr(lv, "half_life_unit", "") or "").upper()
        limit = limit if unit in ("EV", "KEV", "MEV") else _FLIP[limit] if unit else "?"
    return float(f"{HBAR_LN2_KEV_S / float(t):.4g}"), limit


def ensdf_width_kev(lv) -> Optional[float]:
    """The width (keV) the level list and the drive use to match and to order broad-first: ``ensdf_width``'s value,
    or None (width unknown) when it is only an upper limit or a limit of unknown direction -- a bound is never taken
    as the width."""
    w, limit = ensdf_width(lv)
    return None if limit in ("LT", "LE", "?") else w


def ensdf_width_text(lv) -> str:
    """The width as LEVELS.md prints it: "12", "<0.8", ">0.0024", "~300"; "" without one."""
    w, limit = ensdf_width(lv)
    return "" if w is None else f"{_LIMIT_TEXT.get(limit, '?' if limit else '')}{w:g}"


def clean_jpi(jp: str) -> Optional[str]:
    """ENSDF J^pi text as a firm assignment when it names ONE value ("(0+)", "4(-)", "(3)-" -> "0+", "4-", "3-");
    None for lists, ranges and unknowns (spaces are kept: "(1 2)+" must not read as 12+)."""
    m = re.fullmatch(r"(\d+(/2)?)([+-])", (jp or "").replace("(", "").replace(")", "").strip())
    return f"{m.group(1)}{m.group(3)}" if m else None


def match_levels(known: Sequence[dict], model: Sequence[Tuple[str, float]], match_kev: float = MATCH_KEV) -> Tuple[List[dict], List[dict]]:
    """Pair the known levels with the model's.  ``known``: dicts with ``energy`` (MeV), ``jp`` (ENSDF text), ``width_kev``;
    ``model``: (jpi, energy).  A known level is matched to the nearest unused model level within
    max(match_kev, width / 2) whose J^pi equals its firm J^pi (any J^pi when ENSDF's is not firm); a model level of
    another J^pi within the distance is reported as ``near`` (a J^pi question), not as a match.

    Returns (rows, extra): rows = the known levels with ``status`` ("in model" | "MISSING"), ``model_jpi``,
    ``model_energy``, ``d_kev``, ``near``; extra = model levels (dict jpi, energy) that matched nothing."""
    used = set()
    rows = []
    for k in sorted(known, key=lambda q: -(q.get("width_kev") or 0.0)):          # broad levels choose first
        tol = max(float(match_kev), 0.5 * float(k.get("width_kev") or 0.0)) * 1e-3
        jpi = clean_jpi(k.get("jp", ""))
        best, near = None, None
        for i, (mj, me) in enumerate(model):
            d = abs(float(me) - float(k["energy"]))
            if d > tol:
                continue
            if i not in used and (jpi is None or mj == jpi):
                if best is None or d < best[1]:
                    best = (i, d)
            elif jpi is not None and mj != jpi:
                if near is None or d < near[1]:
                    near = (i, d)
        row = dict(energy=float(k["energy"]), jp=k.get("jp") or "", jpi=jpi, width_kev=k.get("width_kev"),
                   width_text=k.get("width_text") or "", status="MISSING", model_jpi=None, model_energy=None, d_kev=None, near="")
        if best is not None:
            used.add(best[0])
            mj, me = model[best[0]]
            row.update(status="in model", model_jpi=mj, model_energy=float(me), d_kev=1e3 * (float(me) - float(k["energy"])))
        elif near is not None:
            mj, me = model[near[0]]
            row["near"] = f"model has {mj} at {float(me):.4f} ({1e3 * (float(me) - float(k['energy'])):+.0f} keV): J^pi differs"
        rows.append(row)
    rows.sort(key=lambda r: r["energy"])
    extra = [dict(jpi=mj, energy=float(me)) for i, (mj, me) in enumerate(model) if i not in used]
    return rows, extra


# ---- mirror levels (2026-12-09) ----------------------------------------------------------------------------------------
# the evaluator 2026-12-09: "another piece of physics information we should consider are mirror levels in other systems ...
# when looking on ENSDF for levels to consider."  The mirror nucleus (Z and N exchanged) has the same level scheme up to
# Coulomb and Thomas-Ehrman shifts, and the two are often known unevenly (neutron data fix many 17O levels whose 17F
# partners are not in ENSDF).  So the table also lists the mirror's ENSDF levels in the range: a mirror level paired with
# a known level of the compound nucleus confirms it; one paired with nothing, and with no model level of its J^pi near
# its expected energy, is a MIRROR ONLY row that needs a disposition like a MISSING one; a mirror level next to a
# compound-nucleus level of unknown or tentative J^pi is shown as a J^pi hint.  Pairs are made on firm J^pi within
# MIRROR_KEV; Thomas-Ehrman shifts of s-wave states near threshold can exceed it (17O/17F 1/2+: 376 keV, 13C/13N 1/2+:
# 724 keV), so a mirror row is a candidate for a test with its energy free, not a level placement.  A self-conjugate
# compound nucleus (N = Z: 14N, 20Ne, 10B) has no mirror; its analog states are in the neighbouring T = 1 nuclei and are
# not listed here.

MIRROR_KEV = 500.0
_SYMBOLS = ("n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y "
            "Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()


def mirror_of(cn: str) -> Optional[str]:
    """``"17F" -> "17O"``, ``"13N" -> "13C"``; None for a self-conjugate nucleus (N = Z) or a name it cannot read."""
    m = re.fullmatch(r"\s*(\d+)\s*([A-Za-z]{1,2})\s*", cn or "")
    if not m:
        return None
    a, sym = int(m.group(1)), m.group(2).capitalize()
    if sym not in _SYMBOLS:
        return None
    z = _SYMBOLS.index(sym)
    n = a - z
    if n == z or not (0 < n < len(_SYMBOLS)):
        return None
    return f"{a}{_SYMBOLS[n]}"


THRESHOLD_KEV = 2.0
_LIGHT = (("n", 0, 1), ("p", 1, 1), ("a", 2, 4))


def separation_energies(cn: str) -> List[Tuple[str, float]]:
    """[("S_n", MeV), ("S_p", ...), ("S_a", ...)] of a nucleus from AME2020 (pyazr.sources.masses, pyazr 3); [] when
    the table is not available (pyazr 2) or the nucleus is not read."""
    m = re.fullmatch(r"\s*(\d+)\s*([A-Za-z]{1,2})\s*", cn or "")
    if not m or m.group(2).capitalize() not in _SYMBOLS:
        return []
    a, z = int(m.group(1)), _SYMBOLS.index(m.group(2).capitalize())
    try:
        from pyazr.sources import masses
    except Exception:  # noqa: BLE001
        return []
    out = []
    for name, zl, al in _LIGHT:
        if z - zl < 1 or a - al < 1 or (a - al) < (z - zl):
            continue
        try:
            out.append((f"S_{name}", float(masses.separation_energy(name, (z - zl, a - al)))))
        except Exception:  # noqa: BLE001
            continue
    return out


def at_threshold(level: dict, seps: Sequence[Tuple[str, float]], tol_kev: float = THRESHOLD_KEV) -> Optional[str]:
    """``"S_n 4.1431"`` when an ENSDF entry without a width sits within ``tol_kev`` of a separation energy: usually the
    thermal-capture state of a (n,g) or (p,g) data set (17O "1/2+ 4143.27" = S_n), not a level of the R-matrix.  A width
    that is only a limit ("<0.8") is a width."""
    if level.get("width_kev") or level.get("width_text"):
        return None
    for name, e in seps:
        if abs(float(level["energy"]) - e) <= tol_kev * 1e-3:
            return f"{name} {e:.4f}"
    return None


def match_mirror(known: Sequence[dict], mirror: Sequence[dict], model: Sequence[Tuple[str, float]], ex: Tuple[float, float],
                 window_kev: float = MIRROR_KEV, mirror_seps: Sequence[Tuple[str, float]] = ()) -> Tuple[List[dict], float]:
    """Pair the mirror's levels with the compound nucleus's known levels (same firm J^pi, nearest within ``window_kev``,
    each used once, closest pairs first).  Returns (rows, shift): one row per mirror level whose expected energy
    (mirror Ex + shift, shift = the median Ex(cn) - Ex(mirror) of the pairs, 0 without pairs) lies in ``ex``, with
    ``status`` "partner" (paired with a known level), "in model" (no known partner, but a model level of its J^pi within
    the window) or "MIRROR ONLY"; ``hint`` names a known level of non-firm J^pi within the window."""
    w = float(window_kev) * 1e-3
    kn = [dict(k, jpi=clean_jpi(k.get("jp", ""))) for k in known]
    mi = [dict(m, jpi=clean_jpi(m.get("jp", "")), thr=at_threshold(m, mirror_seps)) for m in mirror]
    cand = sorted(((abs(float(k["energy"]) - float(m["energy"])), i, j) for i, m in enumerate(mi) if m["jpi"] and not m["thr"]
                   for j, k in enumerate(kn) if k["jpi"] == m["jpi"] and abs(float(k["energy"]) - float(m["energy"])) <= w))
    pair, used = {}, set()
    for _, i, j in cand:
        if i not in pair and j not in used:
            pair[i] = j
            used.add(j)
    shifts = sorted(float(kn[j]["energy"]) - float(mi[i]["energy"]) for i, j in pair.items())
    # second pass, by order: the levels of one J^pi left unpaired on both sides, taken in energy order, within twice the
    # window -- a Thomas-Ehrman shift larger than the window (13C 1/2+ 3.089 -> 13N 2.365, -724 keV) pairs here when the
    # lists start low enough (``run`` fetches both from Ex 0)
    by_order = set()
    for jp in sorted({m["jpi"] for m in mi if m["jpi"] and not m["thr"]}):
        a = sorted((i for i, m in enumerate(mi) if m["jpi"] == jp and not m["thr"] and i not in pair), key=lambda i: float(mi[i]["energy"]))
        b = sorted((j for j, k in enumerate(kn) if k["jpi"] == jp and j not in used), key=lambda j: float(kn[j]["energy"]))
        for i, j in zip(a, b):
            if abs(float(kn[j]["energy"]) - float(mi[i]["energy"])) <= 2 * w:
                pair[i] = j
                used.add(j)
                by_order.add(i)
    shift = shifts[len(shifts) // 2] if shifts else 0.0
    rows = []
    for i, m in enumerate(mi):
        e_exp = float(m["energy"]) + shift
        if not (ex[0] <= e_exp <= ex[1]):
            continue
        row = dict(mirror_energy=float(m["energy"]), jp=m.get("jp") or "", jpi=m["jpi"], width_kev=m.get("width_kev"),
                   width_text=m.get("width_text") or "", expected=e_exp, status="MIRROR ONLY", partner="", hint="", model="")
        if i in pair:
            k = kn[pair[i]]
            row.update(status="partner", partner=f"{float(k['energy']):.4f} {k.get('jp') or '?'} "
                                                 f"({1e3 * (float(k['energy']) - float(m['energy'])):+.0f} keV"
                                                 + (", by order" if i in by_order else "") + ")")
        elif m["thr"]:
            row.update(status="at threshold", model=f"at {m['thr']}: likely the capture state, not a level")
        elif not m["jpi"]:
            row["status"] = "J unknown"
        else:
            near = [(abs(float(me) - e_exp), mj, float(me)) for mj, me in model if mj == m["jpi"] and abs(float(me) - e_exp) <= w]
            if near:
                d, mj, me = min(near)
                row.update(status="in model", model=f"{mj} {me:.4f} ({1e3 * (me - e_exp):+.0f} keV)")
            hints = [k for k in kn if not k["jpi"] and abs(float(k["energy"]) - e_exp) <= w]
            if hints:
                k = min(hints, key=lambda q: abs(float(q["energy"]) - e_exp))
                row["hint"] = f"{float(k['energy']):.4f} {k.get('jp') or '?'} (J^pi not firm in ENSDF)"
        rows.append(row)
    return rows, shift


def apply_dispositions(rows: List[dict], old: Optional[dict]) -> List[dict]:
    """Carry the dispositions of an earlier levels.json over by energy (within 1 keV); a row now in the model needs none."""
    prev = {round(float(r["energy"]), 3): r for r in (old or {}).get("rows", []) if r.get("disposition")}
    for r in rows:
        p = prev.get(round(r["energy"], 3))
        if r["status"] == "MISSING" and p:
            r["disposition"], r["why"], r["who"], r["date"] = p["disposition"], p.get("why", ""), p.get("who", ""), p.get("date", "")
        else:
            r.setdefault("disposition", "")
    return rows


def apply_mirror_dispositions(rows: List[dict], old: Optional[dict]) -> List[dict]:
    """As apply_dispositions for the mirror rows (keyed by the mirror level's energy)."""
    prev = {round(float(r["mirror_energy"]), 3): r for r in (old or {}).get("mirror_rows", []) if r.get("disposition")}
    for r in rows:
        p = prev.get(round(r["mirror_energy"], 3))
        if r["status"] == "MIRROR ONLY" and p:
            r["disposition"], r["why"], r["who"], r["date"] = p["disposition"], p.get("why", ""), p.get("who", ""), p.get("date", "")
        else:
            r.setdefault("disposition", "")
    return rows


def open_rows(rows: Sequence[dict]) -> List[dict]:
    """MISSING known levels and MIRROR ONLY mirror levels without a closing disposition."""
    return [r for r in rows if r["status"] in ("MISSING", "MIRROR ONLY") and r.get("disposition", "") not in CLOSED]


def _row_label(r: dict) -> str:
    if "mirror_energy" in r:
        return f"mirror {r['mirror_energy']:.4f} {r['jp'] or '?'}"
    return f"{r['energy']:.4f} {r['jp'] or '?'}"


def tunl_open(entries: Optional[Sequence[dict]]) -> List[dict]:
    """TUNL entries with a document whose comparison with ENSDF is not recorded."""
    return [t for t in (entries or []) if t.get("newest") and not t.get("checked")]


def open_data(drows: Sequence[dict]) -> List[dict]:
    """DATA ONLY / BROAD ONLY rows strong enough to count (>= 2 curves or >= 5 sigma) without a closing disposition."""
    from .datapeaks import open_data_rows
    return open_data_rows(drows, CLOSED)


def _data_section(data: dict) -> List[str]:
    drows = data.get("rows") or []
    bad = [r for r in drows if r["status"] != "explained"]
    L = ["## Structure in the data without a model level (direct check)", "",
         "Every data set of the project (inactive ones and the rows outside the fit windows too) searched for local peaks "
         f"and dips whose prominence exceeds {data.get('nsig', 3):g} combined errors "
         "(`rmfit.datapeaks`), converted to Ex with the entrance pair (no fitted energy shift) and clustered across curves.  "
         "DATA ONLY: no model level within max(30 keV, the feature's width).  BROAD ONLY: the only model levels there are "
         "much broader than the feature (more than 5x and 100 keV) or farther than that distance: present, but not making "
         "it.  A row seen in >= 2 curves (distinct angle and energy) or at >= 5 sigma with >= 2 points counts as open; "
         "weaker rows are listed (w) and do not.  Ex and width are the DATA's: seed a level test there with every J^pi, "
         "not at an ENSDF energy nearby.  fitted = seen on rows the fit uses (no: only in inactive sets or outside the "
         "windows).  FIT MISSES: a model level is near, but the FITTED curve (the review's point table) has no peak or dip "
         "of the feature's kind within max(15 keV, Gamma/2) in one fitted curve at >= 5 sigma or in two, and in at least a third of them -- the level "
         "is present and not doing the job (open like DATA ONLY).  Not seen here: shoulders, interference without a local "
         "extremum, angular-distribution structure, and a missing member of a pair closer than its width.", ""]
    ft = data.get("fit_table")
    if ft:
        meta = ", ".join(f"{k} {v}" for k, v in (ft.get("meta") or {}).items() if k in ("candidate", "objective", "written"))
        L += [f"Fitted curve compared: `{ft['path']}`" + (f" ({meta})" if meta else "") + f"; {ft['nmissed']} of "
              f"{ft['nfeatures']} features of the fitted points are not made by the fit.  A table older than the incumbent "
              "is stale: re-run `rmfit <campaign> review`, then `levels`.", ""]
    elif data.get("fit_note"):
        L += [data["fit_note"] + ".", ""]
    if data.get("note"):
        L += [data["note"], ""]
    L.append(f"{data.get('ndetections', 0)} features in {data.get('nsets', 0)} data sets, {len(drows)} clusters: "
             f"{len(drows) - len(bad)} explained by a model level, {len(bad)} not ({len(open_data(drows))} open).")
    if data.get("skipped"):
        L.append(f"Not read ({len(data['skipped'])}): " + "; ".join(data["skipped"][:8]) + (" ..." if len(data["skipped"]) > 8 else ""))
    L.append("")
    if bad:
        L += ["| Ex (MeV) | Gamma (keV) | status | curves / files | max sigma | fitted | nearest model level | known levels | sets (strongest first) | disposition | why / who / date |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
        for r in bad:
            disp = r.get("disposition") or ("**OPEN**" if r.get("strong") else "(w)")
            why = "; ".join(x for x in (r.get("why", ""), r.get("who", ""), r.get("date", "")) if x)
            extra = "; ".join(x for x in (r.get("known", ""), r.get("threshold", "")) if x)
            gtxt = (f"{r['gamma_kev']:.3g} ({r['gamma_lo']:.2g}-{r['gamma_hi']:.3g}, {r['merged']} merged)" if r.get("merged")
                    else f"{r['gamma_kev']:.3g}")
            L.append(f"| {r['data_energy']:.4f} | {gtxt} | {r['status']} ({'/'.join(r['kinds'])}) | "
                     f"{r['ncurves']} / {r['nfiles']} | {r['nsig']:.1f} | {'yes' if r['fitted'] else 'no'} | "
                     f"{'; '.join(x for x in (r.get('model', ''), r.get('fit', '')) if x)} | "
                     f"{extra} | {', '.join(r['sets'][:3])} | {disp} | {why} |")
        L += ["", "Set a disposition with `rmfit <campaign> levels --set <Ex> \"<disposition>\" --data --why \"...\" --who <name>`.", ""]
    return L


def apply_data_dispositions(drows: List[dict], old: Optional[dict], tol_kev: float = 3.0) -> List[dict]:
    """Carry dispositions of an earlier scan over by the data Ex (within ``tol_kev``)."""
    prev = [r for r in ((old or {}).get("data") or {}).get("rows") or [] if r.get("disposition")]
    for r in drows:
        p = min(prev, key=lambda q: abs(q["data_energy"] - r["data_energy"]), default=None)
        if p is not None and abs(p["data_energy"] - r["data_energy"]) <= tol_kev * 1e-3 and r["status"] != "explained":
            r.update(disposition=p["disposition"], why=p.get("why", ""), who=p.get("who", ""), date=p.get("date", ""))
        else:
            r.setdefault("disposition", "")
    return drows


def write_table(path: str, cn: str, ex: Tuple[float, float], rows: Sequence[dict], extra: Sequence[dict], model: str,
                note: str = "", mirror: Optional[dict] = None, tunl: Optional[Sequence[dict]] = None,
                data: Optional[dict] = None) -> None:
    mrows = (mirror or {}).get("rows") or []
    drows = (data or {}).get("rows") or []
    ndopen = len(open_data(drows))
    nopen = len(open_rows(list(rows) + list(mrows))) + ndopen
    nmiss = sum(r["status"] == "MISSING" for r in rows)
    L = [f"# Known levels of {cn} against the model", "",
         f"Model `{model}`; ENSDF adopted levels of {cn} in Ex {ex[0]:.3f}-{ex[1]:.3f} MeV; written by `rmfit levels` {time.strftime('%Y-%m-%d %H:%M')}.",
         f"{len(rows)} known levels: {len(rows) - nmiss} in the model, {nmiss} MISSING"
         + (f"; mirror {mirror['cn']}: {sum(r['status'] == 'MIRROR ONLY' for r in mrows)} MIRROR ONLY" if mirror and mirror.get("cn") else "")
         + (f"; data: {ndopen} structure(s) without a model level" if data is not None else "")
         + f"; **{nopen} open** (no disposition)"
         + (f"; TUNL comparison **open** ({', '.join(t['nuclide'] for t in tunl_open(tunl))})" if tunl_open(tunl) else "") + ".",
         ""]
    if note:
        L += [note, ""]
    L += ["| Ex (MeV) | J^pi (ENSDF) | Gamma (keV) | status | model level | disposition | why / who / date |",
          "|---|---|---|---|---|---|---|"]
    for r in rows:
        w = r.get("width_text") or (f"{r['width_kev']:g}" if r.get("width_kev") else "")
        ml = f"{r['model_jpi']} {r['model_energy']:.4f} ({r['d_kev']:+.0f} keV)" if r["status"] == "in model" else r.get("near", "")
        disp = r.get("disposition", "") if r["status"] == "MISSING" else ""
        if r["status"] == "MISSING" and not disp:
            disp = "**OPEN**"
        why = "; ".join(x for x in (r.get("why", ""), r.get("who", ""), r.get("date", "")) if x) if r["status"] == "MISSING" else ""
        L.append(f"| {r['energy']:.4f} | {r['jp'] or '?'} | {w} | {r['status']} | {ml} | {disp} | {why} |")
    L += ["", f"Dispositions: {', '.join(CLOSED)} close a row; `to test` keeps it open.  Set one with",
          "`rmfit <campaign> levels --set <Ex> \"<disposition>\" --why \"...\" --who <name>` (or `python3 -m rmfit.levels <model> --set ...`).", ""]
    if data is not None:
        L += _data_section(data)
    if mirror and mirror.get("cn"):
        L += [f"## Mirror levels: ENSDF {mirror['cn']}", "",
              f"Mirror levels whose expected {cn} energy (mirror Ex {mirror['shift'] * 1e3:+.0f} keV, the median shift of the "
              f"{mirror.get('npairs', 0)} pairs) is in the range.  Pairs: same firm J^pi within {mirror['window_kev']:g} keV.  "
              "partner = the mirror of a known level (\"by order\": the n-th unpaired level of that J^pi on both sides, within twice the window); in model = no known partner, but a model level of its J^pi within the "
              "window; MIRROR ONLY = a level the mirror has and neither ENSDF nor the model has here: it needs a disposition "
              "(a test with the energy free; Thomas-Ehrman shifts of s-wave levels near threshold can exceed the window); "
              "at threshold = an entry without a width at a separation energy of the mirror (a capture state).", ""]
        if mirror.get("note"):
            L += [mirror["note"], ""]
        L += ["| mirror Ex (MeV) | J^pi | Gamma (keV) | expected Ex | status | partner / model level | J^pi hint | disposition | why / who / date |",
              "|---|---|---|---|---|---|---|---|---|"]
        for r in mrows:
            w = r.get("width_text") or (f"{r['width_kev']:g}" if r.get("width_kev") else "")
            mo = r["status"] == "MIRROR ONLY"
            disp = (r.get("disposition") or "**OPEN**") if mo else ""
            why = "; ".join(x for x in (r.get("why", ""), r.get("who", ""), r.get("date", "")) if x) if mo else ""
            L.append(f"| {r['mirror_energy']:.4f} | {r['jp'] or '?'} | {w} | {r['expected']:.3f} | {r['status']} | "
                     f"{r.get('partner') or r.get('model') or ''} | {r.get('hint', '')} | {disp} | {why} |")
        L.append("")
    elif mirror and mirror.get("note"):
        L += ["## Mirror levels", "", mirror["note"], ""]
    if tunl is not None:
        from . import tunl as _tu
        L += ["## TUNL evaluations", "",
              "TUNL (nucldata.tunl.duke.edu, A = 3-20) is often newer and more complete than ENSDF (17O: ENSDF's 2021 file "
              "converted resonance energies with mass numbers; TUNL 2026 uses real masses).  Read the adopted levels of the "
              "newest document AS IMAGES (the PNG pages named below: text extraction drops the rows with a footnote mark) and compare them with the ENSDF table above: energies, J^pi and widths that differ, levels "
              "ENSDF lacks (a missing level becomes a row to add or a test).  Follow the newer evaluation; note that a "
              "preliminary one can change, and that TUNL's Ex above a threshold may be relativistic (AZURE2 is not: "
              "recompute from the lab resonance energy).  Record it with `rmfit <campaign> levels --tunl-checked "
              "\"<what differs, what was done>\" --who <name>`.", ""]
        for t in tunl:
            L += _tu.describe(t)
            if t.get("newest"):
                ck = t.get("checked")
                L.append(f"  - comparison: checked {ck['date']}" + (f" ({ck['who']})" if ck.get("who") else "") + f": {ck['note']}"
                         if ck else "  - comparison: **OPEN**")
        L.append("")
    if extra:
        L += [f"Model levels in the range without an ENSDF partner ({len(extra)}; background poles and new levels are expected here):", ""]
        L += [f"- {e['jpi']} at {e['energy']:.4f} MeV" for e in sorted(extra, key=lambda q: q["energy"])]
        L.append("")
    with open(path, "w") as f:
        f.write("\n".join(L))


# ---- the parts that need pyazr ---------------------------------------------------------------------------------------

def model_levels(model_path: str) -> List[Tuple[str, float]]:
    from .backend import AzrModel
    mdl = AzrModel.from_file(model_path)
    out = []
    for lv in mdl.active_levels:
        ch = list(lv.channels)
        if ch and all(bool(c.channel_fixed) and float(c.gamma) == 0.0 for c in ch):
            continue                       # a switched-off level
        out.append((lv.jpi, float(lv.energy)))
    return out


def data_ex_range(model_path: str) -> Optional[Tuple[float, float]]:
    """Ex range (MeV) covered by the active data sets (as drive._ex_top, with the bottom as well)."""
    from .backend import SegmentSet, PYAZR3
    from .model import rows_in_segment
    if PYAZR3:
        from .windows import pair_separation, cm_conversion
        text = model_path
    else:
        from .model import cm_conversion
        from .windows import pair_separation
        text = open(model_path).read()
    lo = hi = None
    base = os.path.dirname(os.path.abspath(model_path))
    for s in SegmentSet.from_file(model_path):
        if not s.active:
            continue
        r = rows_in_segment(s, base)
        if r is None or r.shape[0] == 0:
            continue
        e0, e1 = float(r[:, 0].min()), float(r[:, 0].max())
        if s.energy_max > 0:
            e1 = min(e1, s.energy_max)
        e0 = max(e0, s.energy_min)
        sep, cm = pair_separation(text, s.entrance_key), cm_conversion(text, s.entrance_key)
        a, b = sep + cm * e0, sep + cm * e1
        lo = a if lo is None else min(lo, a)
        hi = b if hi is None else max(hi, b)
    return None if lo is None else (lo, hi)


def known_levels(cn: str, ex: Tuple[float, float]) -> List[dict]:
    from pyazr import fetch_levels
    out = []
    for lv in fetch_levels(cn.lower()):
        e = float(lv.energy_mev)
        if ex[0] <= e <= ex[1]:
            out.append(dict(energy=e, jp=(lv.jp or "").strip(), width_kev=ensdf_width_kev(lv),
                            width_text=ensdf_width_text(lv)))
    return out


def run(model_path: str, out_dir: str, cn: Optional[str] = None, ex: Optional[Sequence[float]] = None,
        known: Optional[List[dict]] = None, match_kev: float = MATCH_KEV, mirror: bool = True,
        mirror_known: Optional[List[dict]] = None, mirror_kev: float = MIRROR_KEV, tunl: bool = True,
        tunl_info: Optional[dict] = None, data: bool = True, data_nsig: Optional[float] = None,
        fit_table: Optional[str] = None) -> dict:
    """Build LEVELS.md / levels.json in ``out_dir``.  ``known`` replaces the ENSDF fetch (tests, a literature list);
    ``mirror_known`` the mirror's (with ``known`` given and no ``mirror_known`` the mirror part is skipped).
    ``tunl_info`` ({nuclide: rmfit.tunl.check() result}) replaces the TUNL lookup (tests); ``tunl=False`` skips it."""
    os.makedirs(out_dir, exist_ok=True)
    jpath = os.path.join(out_dir, "levels.json")
    old = json.load(open(jpath)) if os.path.exists(jpath) else None
    cn = cn or (old or {}).get("cn")
    if not cn:
        raise SystemExit("rmfit levels: give the compound nucleus (--cn 16O, or spec.json compound_nucleus)")
    if ex is None:
        ex = (old or {}).get("ex") if old and old.get("ex_given") else data_ex_range(model_path)
        if ex is None:
            raise SystemExit("rmfit levels: no active data to take the Ex range from; give --ex LO HI")
        given = bool(old and old.get("ex_given"))
    else:
        given = True
    ex = (float(ex[0]), float(ex[1]))
    note = ""
    if known is None:
        known = known_levels(cn, ex)
        source = "ENSDF adopted levels (pyazr.fetch_levels)"
    else:
        source = "level list given by the caller"
        note = "Known levels: a list given by the caller, not the ENSDF fetch."
    mlev = model_levels(model_path)
    rows, extra = match_levels(known, [m for m in mlev if ex[0] <= m[1] <= ex[1]], match_kev)
    rows = apply_dispositions(rows, old)
    mir = dict(cn=None, rows=[], shift=0.0, npairs=0, window_kev=float(mirror_kev), note="")
    mcn = mirror_of(cn)
    if not mirror:
        mir["note"] = "Mirror levels not compared (--no-mirror)."
    elif mcn is None:
        mir["note"] = (f"{cn} is self-conjugate (N = Z) or not read as a nucleus name: no mirror; its T = 1 analog states are "
                       "in the neighbouring nuclei and are not listed here.")
    elif mirror_known is None and source != "ENSDF adopted levels (pyazr.fetch_levels)":
        mir["note"] = "Mirror levels not compared (a caller-given level list without a mirror list)."
    else:
        w = float(mirror_kev) * 1e-3
        try:
            mk = mirror_known if mirror_known is not None else known_levels(mcn, (0.0, ex[1] + 2 * w))
            allk = known if mirror_known is not None else known_levels(cn, (0.0, ex[1] + 2 * w))
            mrows, shift = match_mirror(allk, mk, mlev, ex, mirror_kev, mirror_seps=separation_energies(mcn))
            mir.update(cn=mcn, rows=apply_mirror_dispositions(mrows, old), shift=shift,
                       npairs=sum(r["status"] == "partner" for r in mrows))
        except Exception as err:  # noqa: BLE001  (ENSDF unreachable: the table is still written)
            mir["note"] = f"Mirror {mcn}: ENSDF fetch failed ({type(err).__name__}: {err}); not compared."
    tl = tunl_entries([cn] + ([mir["cn"]] if mir.get("cn") else []), old, tunl_info) if tunl else None
    dat = None
    if data:
        from . import datapeaks as _dp
        try:
            if fit_table is None:                          # the review's point table of the fit, if one was saved
                from .review import POINTS_FILE
                for cand in (os.path.join(out_dir, POINTS_FILE), os.path.join(out_dir, "review", POINTS_FILE),
                             os.path.join(os.path.dirname(os.path.abspath(model_path)), "review", POINTS_FILE)):
                    if os.path.exists(cand):
                        fit_table = cand
                        break
            dat = _dp.scan(model_path, rows, match_kev, _dp.NSIG if data_nsig is None else float(data_nsig), fit_table)
            dat["rows"] = apply_data_dispositions(dat["rows"], old)
            dat["note"] = ""
        except Exception as err:  # noqa: BLE001  (the table is still written; the failure is shown)
            dat = dict(rows=[], note=f"**Data scan failed** ({type(err).__name__}: {err}): not checked.", nsig=data_nsig)
    res = dict(cn=cn, ex=list(ex), ex_given=given, model=os.path.abspath(model_path), source=source, rows=rows, extra=extra,
               mirror=dict((k, v) for k, v in mir.items() if k != "rows"), mirror_rows=mir["rows"], tunl=tl, data=dat,
               written=time.strftime("%Y-%m-%d %H:%M"))
    json.dump(res, open(jpath, "w"), indent=1)
    write_table(os.path.join(out_dir, "LEVELS.md"), cn, ex, rows, extra, os.path.basename(model_path), note, mirror=mir, tunl=tl,
                data=dat)
    return res


def tunl_entries(nuclides: Sequence[str], old: Optional[dict], info: Optional[dict] = None) -> List[dict]:
    """One rmfit.tunl.check() result per nuclide (downloaded), with the recorded comparison carried over from the old
    levels.json while the newest document is the same one."""
    from . import tunl as _tu
    prev = {t.get("nuclide"): t for t in (old or {}).get("tunl") or []}
    out = []
    for n in nuclides:
        if info is not None:
            t = dict(info.get(n) or dict(nuclide=n, A=None, chain=None, docs=[], newest=None, note="not looked up"))
        else:
            try:
                t = _tu.check(n, get=True, png=True)
            except Exception as err:  # noqa: BLE001  (TUNL unreachable: the table is still written)
                t = dict(nuclide=n, A=None, chain=None, docs=[], newest=None, note=f"TUNL lookup failed ({type(err).__name__}: {err})")
        p = prev.get(t.get("nuclide"))
        if p and p.get("checked") and p.get("newest") and t.get("newest") and p["newest"].get("url") == t["newest"].get("url"):
            t["checked"] = p["checked"]
        out.append(t)
    return out


def set_tunl_checked(out_dir: str, note: str, who: str = "", nuclide: Optional[str] = None) -> List[dict]:
    """Record that the newest TUNL evaluation(s) were compared with the ENSDF table (all, or ``nuclide`` only)."""
    jpath = os.path.join(out_dir, "levels.json")
    if not os.path.exists(jpath):
        raise SystemExit(f"rmfit levels --tunl-checked: no levels.json in {out_dir}; run `levels` first")
    if not note:
        raise SystemExit("rmfit levels --tunl-checked: say what differs and what was done")
    res = json.load(open(jpath))
    hit = [t for t in res.get("tunl") or [] if t.get("newest") and (nuclide is None or t.get("nuclide") == nuclide)]
    if not hit:
        raise SystemExit("rmfit levels --tunl-checked: no TUNL evaluation listed" + (f" for {nuclide}" if nuclide else ""))
    for t in hit:
        t["checked"] = dict(note=note, who=who, date=time.strftime("%Y-%m-%d"))
    json.dump(res, open(jpath, "w"), indent=1)
    write_table(os.path.join(out_dir, "LEVELS.md"), res["cn"], tuple(res["ex"]), res["rows"], res["extra"],
                os.path.basename(res["model"]), mirror=_mirror_of_res(res), tunl=res.get("tunl"), data=res.get("data"))
    return hit


def _mirror_of_res(res: dict) -> dict:
    return dict(res.get("mirror") or {}, rows=res.get("mirror_rows") or [])


def set_disposition(out_dir: str, energy: float, disposition: str, why: str = "", who: str = "", data: bool = False) -> dict:
    """Record a disposition for a MISSING / MIRROR ONLY row, or with ``data`` for a row of the data scan (by its data Ex,
    within 1.5 keV).  The returned row has ``energy`` and ``jp`` for printing."""
    jpath = os.path.join(out_dir, "levels.json")
    if not os.path.exists(jpath):
        raise SystemExit(f"rmfit levels --set: no levels.json in {out_dir}; run `levels` first")
    if disposition not in CLOSED + OPEN:
        raise SystemExit(f"rmfit levels --set: disposition must be one of {CLOSED + OPEN}")
    res = json.load(open(jpath))
    if data:
        drows = ((res.get("data") or {}).get("rows")) or []
        dh = [r for r in drows if abs(r["data_energy"] - float(energy)) <= 1.5e-3 and r["status"] != "explained"]
        if len(dh) != 1:
            raise SystemExit(f"rmfit levels --set --data: {len(dh)} unexplained data rows within 1.5 keV of Ex {energy}")
        if disposition != "to test" and disposition != "added" and not why:
            raise SystemExit("rmfit levels --set: give the reason (--why)")
        dh[0].update(disposition=disposition, why=why, who=who, date=time.strftime("%Y-%m-%d"))
        json.dump(res, open(jpath, "w"), indent=1)
        write_table(os.path.join(out_dir, "LEVELS.md"), res["cn"], tuple(res["ex"]), res["rows"], res["extra"],
                    os.path.basename(res["model"]), mirror=_mirror_of_res(res), tunl=res.get("tunl"), data=res.get("data"))
        return dict(dh[0], energy=dh[0]["data_energy"], jp=f"data {dh[0]['status']}")
    hit = [r for r in res["rows"] if abs(r["energy"] - float(energy)) <= 1.5e-3]
    hit += [r for r in res.get("mirror_rows") or [] if abs(r["mirror_energy"] - float(energy)) <= 1.5e-3]
    if len(hit) != 1:
        raise SystemExit(f"rmfit levels --set: {len(hit)} rows within 1.5 keV of Ex {energy} (energies as in LEVELS.md; "
                         "a mirror row by its mirror Ex)")
    if hit[0]["status"] not in ("MISSING", "MIRROR ONLY"):
        raise SystemExit(f"rmfit levels --set: {_row_label(hit[0])} is {hit[0]['status']}; nothing to record")
    if disposition != "to test" and disposition != "added" and not why:
        raise SystemExit("rmfit levels --set: give the reason (--why)")
    hit[0].update(disposition=disposition, why=why, who=who, date=time.strftime("%Y-%m-%d"))
    json.dump(res, open(jpath, "w"), indent=1)
    write_table(os.path.join(out_dir, "LEVELS.md"), res["cn"], tuple(res["ex"]), res["rows"], res["extra"],
                os.path.basename(res["model"]), mirror=_mirror_of_res(res), tunl=res.get("tunl"), data=res.get("data"))
    return hit[0]


def gate_on() -> bool:
    return os.environ.get("RMFIT_LEVELS_GATE", "0") == "1"


def gate_reason(campaign_dir: str, cfg: Optional[dict] = None) -> Optional[str]:
    """Why this campaign may not be polished yet (None = it may).  campaign.json "levels": {"ok": "<why>"} records that
    the table does not apply (a benchmark whose reference structure is the yardstick, a fixture)."""
    ok = ((cfg or {}).get("levels") or {}).get("ok")
    if ok:
        return None
    jpath = os.path.join(campaign_dir, "levels.json")
    if not os.path.exists(jpath):
        return ("no LEVELS.md: run `rmfit <campaign> levels --cn <nucleus>` (the known levels against the model) before the "
                'first polish, or record why it does not apply as campaign.json "levels": {"ok": "<why, who, date>"}')
    res = json.load(open(jpath))
    opk = open_rows(list(res["rows"]))
    opm = open_rows(list(res.get("mirror_rows") or []))
    op = opk + opm
    if op:
        what = " and ".join(x for x in (f"{len(opk)} known level(s)" if opk else "",
                                        f"{len(opm)} mirror level(s)" if opm else "") if x)
        return (f"LEVELS.md has {what} missing from the model without a disposition ("
                + ", ".join(_row_label(r) for r in op[:6]) + (" ..." if len(op) > 6 else "")
                + "): add them, queue them as tests and run those first, or set a disposition (`rmfit <campaign> levels --set ...`)")
    od = open_data(((res.get("data") or {}).get("rows")) or [])
    if od:
        return (f"LEVELS.md: {len(od)} structure(s) in the data have no model level making them ("
                + ", ".join(f"{r['data_energy']:.4f} {r['status']}" for r in od[:6]) + (" ..." if len(od) > 6 else "")
                + "): test a level at the data's Ex with every J^pi, or set a disposition (`rmfit <campaign> levels --set <Ex> "
                "\"<disposition>\" --data --why ...`)")
    tu = tunl_open(res.get("tunl"))
    if tu:
        return ("LEVELS.md: the newest TUNL evaluation of " + ", ".join(t["nuclide"] for t in tu) + " is not yet compared with "
                "the ENSDF table: read its adopted levels (LEVELS.md names the file and pages), act on what differs, and record "
                "it with `rmfit <campaign> levels --tunl-checked \"<what differs, what was done>\" --who <name>`")
    return None


def main(argv=None):
    import argparse
    p = argparse.ArgumentParser(prog="python3 -m rmfit.levels", description=__doc__.split("\n\n")[0])
    p.add_argument("model")
    p.add_argument("--cn", default=None, help="compound nucleus, e.g. 16O")
    p.add_argument("--ex", nargs=2, type=float, default=None, metavar=("LO", "HI"), help="Ex range (MeV); default: the active data's")
    p.add_argument("--out", default=None, help="directory for LEVELS.md and levels.json (default: the model's)")
    p.add_argument("--match-kev", type=float, default=MATCH_KEV)
    p.add_argument("--no-mirror", action="store_true", help="do not compare the mirror nucleus's levels")
    p.add_argument("--mirror-kev", type=float, default=MIRROR_KEV, help="pairing window for mirror levels (keV)")
    p.add_argument("--set", nargs=2, default=None, metavar=("EX", "DISPOSITION"))
    p.add_argument("--why", default="")
    p.add_argument("--who", default="")
    p.add_argument("--no-tunl", action="store_true", help="do not look up the TUNL evaluations (A = 3-20)")
    p.add_argument("--tunl-checked", default=None, metavar="NOTE",
                   help="record that the newest TUNL evaluation was compared with the ENSDF table (what differs, what was done)")
    p.add_argument("--tunl-nuclide", default=None, help="with --tunl-checked: only this nuclide (default: all listed)")
    p.add_argument("--no-data", action="store_true", help="do not scan the data for structure without a model level")
    p.add_argument("--data-nsig", type=float, default=None, help="prominence (combined errors) of a data feature (default 3)")
    p.add_argument("--data", action="store_true", help="with --set: the row is one of the data scan's (by its data Ex)")
    p.add_argument("--fit-table", default=None, help="point table of the fit (rmfit review's review_points.npz; default: found beside the campaign or model)")
    a = p.parse_args(argv)
    out = a.out or os.path.dirname(os.path.abspath(a.model))
    if a.tunl_checked is not None:
        for t in set_tunl_checked(out, a.tunl_checked, a.who, a.tunl_nuclide):
            print(f"TUNL {t['nuclide']} ({t['newest']['file']}): checked")
        return 0
    if a.set:
        r = set_disposition(out, float(a.set[0]), a.set[1], a.why, a.who, data=a.data)
        print(f"{r['energy']:.4f} {r['jp']}: {r['disposition']}")
        return 0
    res = run(a.model, out, cn=a.cn, ex=a.ex, match_kev=a.match_kev, mirror=not a.no_mirror, mirror_kev=a.mirror_kev,
              tunl=not a.no_tunl, data=not a.no_data, data_nsig=a.data_nsig, fit_table=a.fit_table)
    print(open(os.path.join(out, "LEVELS.md")).read())
    return 0 if not (open_rows(list(res["rows"]) + list(res["mirror_rows"])) or tunl_open(res.get("tunl"))
                     or open_data(((res.get("data") or {}).get("rows")) or [])) else 3


if __name__ == "__main__":
    sys.exit(main())
