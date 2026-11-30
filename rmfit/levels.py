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
The gate (``gate_reason``): a campaign may not be polished while LEVELS.md is missing or has open rows.  Until the gate
is announced to the sessions whose queue jobs import rmfit it is on only with RMFIT_LEVELS_GATE=1.
"""
import json
import os
import re
import sys
import time
from typing import List, Optional, Sequence, Tuple

CLOSED = ("added", "outside the data", "not expected in the data", "evaluator: leave out")
OPEN = ("to test",)
MATCH_KEV = 30.0            # as the drive's CANDIDATES state
HBAR_LN2_KEV_S = 4.5624e-19


def _isnum(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def ensdf_width_kev(lv) -> Optional[float]:
    """Total width (keV) of a pyazr.fetch_levels level: ``width_kev``, else from the half-life (drive._ensdf_width_kev)."""
    w = getattr(lv, "width_kev", None)
    if _isnum(w) and float(w) > 0:
        return float(w)
    t = getattr(lv, "half_life_sec", None)
    if not _isnum(t) or not (0.0 < float(t) < float("inf")):
        return None
    return float(f"{HBAR_LN2_KEV_S / float(t):.4g}")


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
                   status="MISSING", model_jpi=None, model_energy=None, d_kev=None, near="")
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


def open_rows(rows: Sequence[dict]) -> List[dict]:
    return [r for r in rows if r["status"] == "MISSING" and r.get("disposition", "") not in CLOSED]


def write_table(path: str, cn: str, ex: Tuple[float, float], rows: Sequence[dict], extra: Sequence[dict], model: str,
                note: str = "") -> None:
    nopen = len(open_rows(rows))
    nmiss = sum(r["status"] == "MISSING" for r in rows)
    L = [f"# Known levels of {cn} against the model", "",
         f"Model `{model}`; ENSDF adopted levels of {cn} in Ex {ex[0]:.3f}-{ex[1]:.3f} MeV; written by `rmfit levels` {time.strftime('%Y-%m-%d %H:%M')}.",
         f"{len(rows)} known levels: {len(rows) - nmiss} in the model, {nmiss} MISSING, of which **{nopen} open** (no disposition).",
         ""]
    if note:
        L += [note, ""]
    L += ["| Ex (MeV) | J^pi (ENSDF) | Gamma (keV) | status | model level | disposition | why / who / date |",
          "|---|---|---|---|---|---|---|"]
    for r in rows:
        w = f"{r['width_kev']:g}" if r.get("width_kev") else ""
        ml = f"{r['model_jpi']} {r['model_energy']:.4f} ({r['d_kev']:+.0f} keV)" if r["status"] == "in model" else r.get("near", "")
        disp = r.get("disposition", "") if r["status"] == "MISSING" else ""
        if r["status"] == "MISSING" and not disp:
            disp = "**OPEN**"
        why = "; ".join(x for x in (r.get("why", ""), r.get("who", ""), r.get("date", "")) if x) if r["status"] == "MISSING" else ""
        L.append(f"| {r['energy']:.4f} | {r['jp'] or '?'} | {w} | {r['status']} | {ml} | {disp} | {why} |")
    L += ["", f"Dispositions: {', '.join(CLOSED)} close a row; `to test` keeps it open.  Set one with",
          "`rmfit <campaign> levels --set <Ex> \"<disposition>\" --why \"...\" --who <name>` (or `python3 -m rmfit.levels <model> --set ...`).", ""]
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
            out.append(dict(energy=e, jp=(lv.jp or "").strip(), width_kev=ensdf_width_kev(lv)))
    return out


def run(model_path: str, out_dir: str, cn: Optional[str] = None, ex: Optional[Sequence[float]] = None,
        known: Optional[List[dict]] = None, match_kev: float = MATCH_KEV) -> dict:
    """Build LEVELS.md / levels.json in ``out_dir``.  ``known`` replaces the ENSDF fetch (tests, a literature list)."""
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
    rows, extra = match_levels(known, [m for m in model_levels(model_path) if ex[0] <= m[1] <= ex[1]], match_kev)
    rows = apply_dispositions(rows, old)
    res = dict(cn=cn, ex=list(ex), ex_given=given, model=os.path.abspath(model_path), source=source, rows=rows, extra=extra,
               written=time.strftime("%Y-%m-%d %H:%M"))
    json.dump(res, open(jpath, "w"), indent=1)
    write_table(os.path.join(out_dir, "LEVELS.md"), cn, ex, rows, extra, os.path.basename(model_path), note)
    return res


def set_disposition(out_dir: str, energy: float, disposition: str, why: str = "", who: str = "") -> dict:
    jpath = os.path.join(out_dir, "levels.json")
    if not os.path.exists(jpath):
        raise SystemExit(f"rmfit levels --set: no levels.json in {out_dir}; run `levels` first")
    if disposition not in CLOSED + OPEN:
        raise SystemExit(f"rmfit levels --set: disposition must be one of {CLOSED + OPEN}")
    res = json.load(open(jpath))
    hit = [r for r in res["rows"] if abs(r["energy"] - float(energy)) <= 1.5e-3]
    if len(hit) != 1:
        raise SystemExit(f"rmfit levels --set: {len(hit)} rows within 1.5 keV of Ex {energy} (energies as in LEVELS.md)")
    if hit[0]["status"] != "MISSING":
        raise SystemExit(f"rmfit levels --set: the level at {hit[0]['energy']:.4f} is in the model; nothing to record")
    if disposition != "to test" and disposition != "added" and not why:
        raise SystemExit("rmfit levels --set: give the reason (--why)")
    hit[0].update(disposition=disposition, why=why, who=who, date=time.strftime("%Y-%m-%d"))
    json.dump(res, open(jpath, "w"), indent=1)
    write_table(os.path.join(out_dir, "LEVELS.md"), res["cn"], tuple(res["ex"]), res["rows"], res["extra"],
                os.path.basename(res["model"]))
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
    op = open_rows(res["rows"])
    if op:
        return (f"LEVELS.md has {len(op)} known level(s) missing from the model without a disposition ("
                + ", ".join(f"{r['energy']:.4f} {r['jp'] or '?'}" for r in op[:6]) + (" ..." if len(op) > 6 else "")
                + "): add them, queue them as tests and run those first, or set a disposition (`rmfit <campaign> levels --set ...`)")
    return None


def main(argv=None):
    import argparse
    p = argparse.ArgumentParser(prog="python3 -m rmfit.levels", description=__doc__.split("\n\n")[0])
    p.add_argument("model")
    p.add_argument("--cn", default=None, help="compound nucleus, e.g. 16O")
    p.add_argument("--ex", nargs=2, type=float, default=None, metavar=("LO", "HI"), help="Ex range (MeV); default: the active data's")
    p.add_argument("--out", default=None, help="directory for LEVELS.md and levels.json (default: the model's)")
    p.add_argument("--match-kev", type=float, default=MATCH_KEV)
    p.add_argument("--set", nargs=2, default=None, metavar=("EX", "DISPOSITION"))
    p.add_argument("--why", default="")
    p.add_argument("--who", default="")
    a = p.parse_args(argv)
    out = a.out or os.path.dirname(os.path.abspath(a.model))
    if a.set:
        r = set_disposition(out, float(a.set[0]), a.set[1], a.why, a.who)
        print(f"{r['energy']:.4f} {r['jp']}: {r['disposition']}")
        return 0
    res = run(a.model, out, cn=a.cn, ex=a.ex, match_kev=a.match_kev)
    print(open(os.path.join(out, "LEVELS.md")).read())
    return 0 if not open_rows(res["rows"]) else 3


if __name__ == "__main__":
    sys.exit(main())
