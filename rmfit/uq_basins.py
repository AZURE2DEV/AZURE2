"""rmfit uq --basins -- the linear (Laplace) uncertainty of the incumbent and of every near-equal basin, side by side.

The population stage records, per round, the members within ``basin_tol`` of the round's best whose gauge-free sign
pattern differs from the best's (``stats["basins"]`` of the ledger's ``population`` rounds).  Fits of equal quality can
disagree on a derived quantity by more than either fit's own error; a UQ of the incumbent alone cannot show that.  This
stage runs, for the incumbent and each selected basin, the cheap part of :mod:`rmfit.uq` -- EXPORT (the candidate baked to
its own .azr + .sav), SETUP (saturated levels held, Laplace covariance at the candidate) and the LINEAR band on the uq
grids -- and compares them: chi2, objective and its difference to the best, the sign pattern, the parameter errors and
the linear bands, with the spread between basins next to the within-basin error.  No NUTS chains are run per basin; an
exported basin pair (``uq/basins/c<cid>/<name>.azr`` + ``.sav``) can be sampled with ``python3 -m rmfit.uq``.

Selection: every basin recorded on the campaign's current structure (latest record per candidate), kept when its ledger
objective is within ``basin_tol`` of the incumbent's (a basin recorded against an older, worse incumbent is listed as
skipped); ``basin_ids`` picks candidates from the recorded basins explicitly and bypasses the tolerance.

Comparison (per parameter and per grid energy): spread = max - min of the candidates' values, within = the largest
1-sigma of any candidate at that point, ratio = spread / within.  A ratio above 1 says the choice between equal-quality
basins moves the value by more than the quoted error of any one of them.  A parameter whose sign differs between
candidates is compared in magnitude (a whole-level sign flip is a gauge; the sign itself is in the sign pattern).

Products: ``uq/basins.json`` (everything, per candidate and per point), ``uq/basins.md``, and the same section in
``UQ.md`` between the markers below (replaced on a re-run; kept when the plain uq rewrites UQ.md).  Per-candidate state
is resumable (``uq/basins/c<cid>/uq_state.json``).
"""
import json
import os
import re
import time
from typing import Callable, List, Optional

import numpy as np

BEGIN = "<!-- rmfit uq --basins: begin -->"
END = "<!-- rmfit uq --basins: end -->"


def section_block(md: str) -> str:
    return BEGIN + "\n" + md.rstrip() + "\n" + END


def recorded_basins(ledger, structure_id) -> List[dict]:
    """Every basin recorded by a population round on ``structure_id`` (the latest record of each candidate), best first."""
    out = {}
    for r in ledger.rounds(structure_id):
        if r["kind"] != "population":
            continue
        st = r["stats"] if isinstance(r["stats"], dict) else json.loads(r["stats"] or "{}")
        for b in st.get("basins") or []:
            if not b.get("cid"):
                continue
            d = dict(b)
            d["round"] = int(r["id"])
            out[int(b["cid"])] = d
    return sorted(out.values(), key=lambda d: float(d.get("obj", np.inf)))


def _ledger_objective(ledger, cid) -> float:
    v = [r["objective"] for r in ledger.scores(int(cid)) if r["objective"] is not None]
    return float(min(v)) if v else float("nan")


def select(recorded, ledger, inc_cid, inc_obj, basin_ids=None, basin_tol=0.005):
    """``(chosen, skipped, unknown)``: the recorded basins to compute, those left out (with the reason) and the requested
    ids that are not recorded basins."""
    rec = {int(b["cid"]): b for b in recorded}
    chosen, skipped, unknown = [], [], []
    if basin_ids:
        for i in basin_ids:
            i = int(i)
            if i == int(inc_cid):
                continue
            if i not in rec:
                unknown.append(i)
            else:
                chosen.append(dict(rec[i], ledger_obj=_ledger_objective(ledger, i)))
        return chosen, skipped, unknown
    for b in recorded:
        cid = int(b["cid"])
        if cid == int(inc_cid):
            continue
        lo = _ledger_objective(ledger, cid)
        rel = lo / inc_obj - 1.0 if inc_obj else np.inf
        if not np.isfinite(rel) or rel > basin_tol:
            skipped.append(dict(b, ledger_obj=lo, reason=f"ledger objective {lo:.3f} is {rel:+.2%} from the incumbent's {inc_obj:.3f} "
                                                         f"(> basin_tol {basin_tol:.2%})"))
            continue
        chosen.append(dict(b, ledger_obj=lo))
    return chosen, skipped, unknown


# ---------------------------------------------------------------------------------------------------------------------
# one candidate (engine)

def candidate_uq(campaign, cfg, cid, out, log=print, reset=False) -> dict:
    """EXPORT + SETUP + linear bands of ledger candidate ``cid`` in ``out`` (resumable); its row for :func:`compare`."""
    from .uq import UQ, _child, _bands
    sp = os.path.join(out, "uq_state.json")
    if reset and os.path.exists(sp):
        os.replace(sp, sp + "." + time.strftime("%Y%m%d%H%M%S"))
    u = UQ(campaign.dir, cfg, log=log, campaign=campaign, cid=int(cid), out=out)
    u.s_export()
    u.s_setup()
    s = u._load_setup()
    if not u.done("BANDS_LINEAR"):
        n = len(s["names"])
        C_full = np.zeros((n, n))
        C_full[np.ix_(s["idx"], s["idx"])] = s["C"]
        b = _child(_bands, u.azr, u.flags, s["kinds"], s["x_full"], C_full, None, cfg, u.out)
        u.mark("BANDS_LINEAR", grids=b.get("grids", []), note=b.get("note", ""))
    su = u.state["stages"]["SETUP"]
    sd = np.sqrt(np.clip(np.diag(np.asarray(s["C"], float)), 0, None))
    sd_of = {s["names"][i]: float(sd[a]) for a, i in enumerate(s["idx"])}
    params = {nm: [float(v), sd_of.get(nm)] for nm, v in zip(s["names"], np.asarray(s["x_full"], float))}
    return dict(cid=int(cid), dir=out, azr=u.azr, sav=u.sav, objective=float(su["objective"]), chi2=float(su["chi2"]),
                npts=int(su["npts"]), nfree=int(su["nfree"]), n_sampled=int(su["n_sampled"]), held=list(su.get("held", [])),
                eig_min=float(su.get("eig_min", np.nan)), params=params,
                grids=u.state["stages"]["BANDS_LINEAR"].get("grids", []), grid_note=u.state["stages"]["BANDS_LINEAR"].get("note", ""))


# ---------------------------------------------------------------------------------------------------------------------
# comparison (engine-free)

def _ratio(spread, within):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(within > 0, spread / within, np.where(spread > 0, np.inf, 0.0))


def compare(rows: List[dict]) -> dict:
    """Per-candidate table, parameter and band comparison of :func:`candidate_uq` rows (the incumbent first)."""
    best = min(rows, key=lambda r: r["objective"])
    table = []
    for r in rows:
        table.append({k: r.get(k) for k in ("cid", "role", "objective", "chi2", "npts", "nfree", "n_sampled", "signs",
                                            "sign_distance", "differs", "round", "recorded_rel", "eig_min", "azr", "sav")})
        table[-1]["delta_objective"] = r["objective"] - best["objective"]
        table[-1]["delta_chi2"] = r["chi2"] - best["chi2"]
        table[-1]["rel"] = r["objective"] / best["objective"] - 1.0 if best["objective"] else float("nan")
    # parameters: the first row's names, shared by every candidate of one structure
    params = []
    names = [n for n in rows[0]["params"] if all(n in r["params"] for r in rows)]
    for nm in names:
        v = np.array([r["params"][nm][0] for r in rows], float)
        sds = [r["params"][nm][1] for r in rows]
        sdv = np.array([np.nan if s is None else s for s in sds], float)
        flips = bool(np.any(v > 0) and np.any(v < 0))
        w = np.abs(v) if flips else v
        spread = float(w.max() - w.min())
        within = float(np.nanmax(sdv)) if np.any(np.isfinite(sdv)) else float("nan")
        ratio = float(_ratio(np.array(spread), np.array(within))) if np.isfinite(within) else float("nan")
        params.append(dict(name=nm, values=v.tolist(), sd=[None if not np.isfinite(x) else float(x) for x in sdv],
                           sign_differs=flips, spread=spread, within=within, ratio=ratio,
                           std=float(w.std(ddof=1)) if len(w) > 1 else 0.0))
    # bands: grids matched by (key, quantity) with the same energies in every candidate
    grids = []
    for g0 in rows[0].get("grids", []):
        match = []
        for r in rows:
            g = next((h for h in r.get("grids", []) if h["key"] == g0["key"] and h["quantity"] == g0["quantity"]), None)
            if g is None or len(g["e_cm"]) != len(g0["e_cm"]) or not np.allclose(g["e_cm"], g0["e_cm"], rtol=1e-9, atol=0):
                match = None
                break
            match.append(g)
        if not match:
            continue
        E = np.asarray(g0["e_cm"], float)
        B = np.array([g["best"] for g in match], float)
        S = np.array([g["sigma_lin"] for g in match], float)
        spread = B.max(0) - B.min(0)
        within = S.max(0)
        ratio = _ratio(spread, within)
        with np.errstate(divide="ignore", invalid="ignore"):
            rel_spread = np.where(np.abs(B.mean(0)) > 0, spread / np.abs(B.mean(0)), np.nan)
            rel_within = np.where(np.abs(B.mean(0)) > 0, within / np.abs(B.mean(0)), np.nan)
        fin = np.where(np.isfinite(ratio), ratio, -1.0)
        im = int(np.argmax(fin))
        grids.append(dict(key=int(g0["key"]), label=g0.get("label", ""), quantity=g0["quantity"], npts=int(E.size),
                          e_cm=E.tolist(), best=B.tolist(), sigma_lin=S.tolist(), spread=spread.tolist(), within=within.tolist(),
                          ratio=[float(x) for x in ratio], rel_spread=rel_spread.tolist(), rel_within=rel_within.tolist(),
                          n_exceed=int(np.sum(ratio > 1.0)), ratio_max=float(ratio[im]), e_ratio_max=float(E[im]),
                          ratio_median=float(np.median(ratio)), ratio0=float(ratio[0])))
    return dict(best_cid=int(best["cid"]), best_objective=float(best["objective"]), candidates=table, params=params, grids=grids,
                ncand=len(rows))


def _fmt_signs(s, n=40):
    s = s or ""
    return s if len(s) <= n else s[:n] + f"... ({len(s)})"


def markdown(res: dict, skipped=(), basin_tol=0.005, top=15) -> str:
    """The ``## Basins`` section of UQ.md."""
    L = [f"## Basins: linear uncertainty of each near-equal basin ({time.strftime('%Y-%m-%d %H:%M')}; `rmfit uq --basins`)", ""]
    if res.get("ncand", 0) < 2:
        L += [f"- {res.get('message', 'no near-equal basin to compare')}"]
        return "\n".join(L) + "\n"
    L += [f"The incumbent and {res['ncand'] - 1} basin(s) recorded by the population stage (members within the round's basin_tol of "
          f"its best with another gauge-free sign pattern; selection tolerance {basin_tol:.2%} of the incumbent).  Each: its own "
          "export, saturated levels held, Laplace covariance at its own mode, linear band on the uq grids (no NUTS).", "",
          "| candidate | role | objective | Delta obj | chi2 | Delta chi2 | N | free (sampled) | sign distance to the incumbent | sign pattern |",
          "|---:|---|---:|---:|---:|---:|---:|---|---:|---|"]
    for t in res["candidates"]:
        L.append(f"| {t['cid']} | {t['role']} | {t['objective']:.3f} | {t['delta_objective']:+.3f} ({100*t['rel']:+.3f} %) | {t['chi2']:.3f} | "
                 f"{t['delta_chi2']:+.3f} | {t['npts']} | {t['nfree']} ({t['n_sampled']}) | "
                 f"{'-' if t.get('sign_distance') is None else t['sign_distance']}"
                 + (f" ({', '.join(t['differs'][:4])}{' ...' if len(t['differs']) > 4 else ''})" if t.get("differs") else "")
                 + f" | `{_fmt_signs(t.get('signs'))}` |")
    far = [t for t in res["candidates"] if np.isfinite(t["rel"]) and t["rel"] > basin_tol]
    if far:
        L += ["", "**Not of equal quality**: " + ", ".join(f"candidate {t['cid']} ({100*t['rel']:+.2f} %)" for t in far)
              + f" re-scored more than {basin_tol:.2%} above the best; its spread is not an uncertainty between equal-quality fits."]
    if skipped:
        L += ["", "Recorded basins not computed: " + "; ".join(f"candidate {b['cid']} (round {b.get('round')}): {b['reason']}" for b in skipped) + "."]
    L += ["", "### Derived quantities (linear bands)", ""]
    if res["grids"]:
        L += ["spread = max - min of the candidates' best values; within = the largest linear 1 sigma of any candidate; ratio = spread / within.", "",
              "| grid | quantity | E_cm (MeV) | best per candidate (+- linear 1 sigma) | spread | within | ratio | points with ratio > 1 | max ratio (at E_cm) |",
              "|---|---|---:|---|---:|---:|---:|---:|---|"]
        for g in res["grids"]:
            per = "; ".join(f"{c['cid']}: {g['best'][k][0]:.5g} +- {g['sigma_lin'][k][0]:.3g}" for k, c in enumerate(res["candidates"]))
            L.append(f"| {g['label']} | {g['quantity']} | {g['e_cm'][0]:.4g} | {per} | {g['spread'][0]:.3g} ({100*g['rel_spread'][0]:.2f} %) | "
                     f"{g['within'][0]:.3g} ({100*g['rel_within'][0]:.2f} %) | {g['ratio0']:.2f} | {g['n_exceed']} of {g['npts']} | "
                     f"{g['ratio_max']:.2f} ({g['e_ratio_max']:.4g}) |")
        L.append("")
        for g in res["grids"]:
            L.append(f"- **{g['label']}**: " + (f"the basin-to-basin spread EXCEEDS the within-basin linear error at {g['n_exceed']} of "
                                                  f"{g['npts']} energies (max ratio {g['ratio_max']:.2f} at E_cm {g['e_ratio_max']:.4g} MeV); "
                                                  "the error of the incumbent alone understates the uncertainty there."
                                                  if g["n_exceed"] else
                                                  f"the basin-to-basin spread stays within the linear error (max ratio {g['ratio_max']:.2f})."))
    else:
        note = next((r.get("grid_note") for r in res.get("_rows", []) if r.get("grid_note")), "") or "no grid"
        L += [f"- none: {note}"]
    P = sorted(res["params"], key=lambda p: -(p["ratio"] if np.isfinite(p["ratio"]) else -1))
    nex = sum(1 for p in P if np.isfinite(p["ratio"]) and p["ratio"] > 1)
    L += ["", f"### Parameters ({nex} of {len(P)} with spread > within; the {min(top, len(P))} largest ratios)", "",
          "| parameter | values per candidate | Laplace 1 sigma per candidate | spread | within | ratio |", "|---|---|---|---:|---:|---:|"]
    for p in P[:top]:
        sd = ", ".join("held" if s is None else f"{s:.3g}" for s in p["sd"])
        L.append(f"| {p['name']}{' (sign differs: magnitudes compared)' if p['sign_differs'] else ''} | {', '.join(f'{v:.5g}' for v in p['values'])} | "
                 f"{sd} | {p['spread']:.3g} | {p['within']:.3g} | {p['ratio']:.2f} |")
    L += ["", "Reading it: a ratio above 1 on a derived quantity says the choice between basins of equal quality moves it by more than "
          "the linear error of any one of them; quote the spread with the error, or decide between the basins on physics the data do not "
          "fix (the evaluator's call).  The linear errors are Laplace (no Birge factor, no NUTS); `uq/basins.json` has every point; "
          "each basin's exported pair is in `uq/basins/c<cid>/`."]
    return "\n".join(L) + "\n"


def write_report(campaign_dir, out, md, res):
    """``uq/basins.md``, ``uq/basins.json`` and the section in ``UQ.md`` (replaced between the markers, or appended)."""
    with open(os.path.join(out, "basins.md"), "w") as fh:
        fh.write(md)
    with open(os.path.join(out, "basins.json"), "w") as fh:
        json.dump({k: v for k, v in res.items() if not k.startswith("_")}, fh, indent=1, default=float)
    path = os.path.join(campaign_dir, "UQ.md")
    block = section_block(md)
    if os.path.exists(path):
        txt = open(path).read()
        txt = re.sub(re.escape(BEGIN) + r".*?" + re.escape(END) + r"\n?", "", txt, flags=re.S).rstrip() + "\n\n" + block + "\n"
    else:
        txt = (f"# rmfit uq -- {os.path.basename(os.path.abspath(campaign_dir))} ({time.strftime('%Y-%m-%d %H:%M')})\n\n"
               "The incumbent's full uq (NUTS, gates, sampled bands) has not written this file yet; it holds the multi-basin "
               "section only (`rmfit uq` keeps it when it writes its report).\n\n" + block + "\n")
    with open(path, "w") as fh:
        fh.write(txt)
    return path


# ---------------------------------------------------------------------------------------------------------------------
# the stage

def run(campaign, spec_uq=None, log: Callable = print, basin_ids: Optional[list] = None, basin_tol=0.005, reset=False) -> dict:
    """``rmfit <dir> uq --basins``.  Returns ``dict(status=..., ...)``: "no-basins", "unknown-ids" or "done"."""
    from .uq import config
    from .keys import sign_distance, take
    cfg = config(spec_uq)
    out = os.path.join(campaign.dir, "uq")
    os.makedirs(out, exist_ok=True)
    led = campaign.ledger
    sid = campaign.structure_id
    inc_cid, x_inc, inc_obj, k_inc = campaign.incumbent()
    rec = recorded_basins(led, sid)
    if not rec:
        msg = (f"uq --basins: no near-equal basins recorded on structure {sid} (no population round recorded a member within its "
               "basin_tol with another sign pattern); nothing to compare")
        log(msg)
        return dict(status="no-basins", message=msg)
    chosen, skipped, unknown = select(rec, led, inc_cid, inc_obj, basin_ids=basin_ids, basin_tol=basin_tol)
    if unknown:
        msg = (f"uq --basins: candidate(s) {', '.join(map(str, unknown))} are not recorded basins; recorded: "
               + ", ".join(str(b["cid"]) for b in rec))
        log(msg)
        return dict(status="unknown-ids", message=msg, unknown=unknown)
    log(f"uq --basins: incumbent {inc_cid} ({inc_obj:.3f}) and {len(chosen)} basin(s): "
        + (", ".join(f"{b['cid']} (round {b['round']}, ledger {b['ledger_obj']:.3f})" for b in chosen) or "none")
        + (f"; {len(skipped)} recorded basin(s) skipped (outside {basin_tol:.2%} of the incumbent)" if skipped else ""))
    fixed = led.fixed_of(sid)
    rows = []
    for role, b in [("incumbent", dict(cid=inc_cid))] + [("basin", b) for b in chosen]:
        cid = int(b["cid"])
        t0 = time.time()
        r = candidate_uq(campaign, cfg, cid, os.path.join(out, "basins", f"c{cid:06d}"), log=log, reset=reset)
        x, k = led.load(cid)
        r.update(role=role, signs=led.signs_of(cid, sid), round=b.get("round"), recorded_rel=b.get("rel"))
        if role == "incumbent":
            r["sign_distance"], r["differs"] = 0, []
        else:
            xi = take(x_inc, k_inc, k, x)
            d, diff = sign_distance(x, xi, k, fixed)
            r["sign_distance"], r["differs"] = int(d), [str(q) for q in list(diff)[:8]]
        log(f"uq --basins: candidate {cid} ({role}): objective {r['objective']:.3f} (chi2 {r['chi2']:.3f}), {r['n_sampled']} of "
            f"{r['nfree']} free in the Laplace covariance, {len(r['grids'])} grid(s); {time.time() - t0:.0f} s")
        rows.append(r)
    if len(rows) < 2:
        res = dict(ncand=len(rows), message=f"no recorded basin within {basin_tol:.2%} of the incumbent (all skipped); nothing to compare",
                   candidates=[], params=[], grids=[], skipped=skipped)
    else:
        res = compare(rows)
        res["skipped"] = skipped
    res["basin_tol"] = basin_tol
    res["_rows"] = rows
    md = markdown(res, skipped=skipped, basin_tol=basin_tol)
    path = write_report(campaign.dir, out, md, res)
    for g in res.get("grids", []):
        log(f"uq --basins {g['label']}: spread/within at E_cm {g['e_cm'][0]:.4g} MeV {g['ratio0']:.2f}; max {g['ratio_max']:.2f} at "
            f"{g['e_ratio_max']:.4g} MeV; {g['n_exceed']} of {g['npts']} energies with spread > linear error")
    campaign.note(f"uq --basins: incumbent {inc_cid} + {len(rows) - 1} basin(s) "
                  + ", ".join(str(r["cid"]) for r in rows[1:]) + f" -> UQ.md (Basins), uq/basins.json")
    return dict(status="done", path=path, json=os.path.join(out, "basins.json"), ncand=len(rows),
                exceed={g["label"]: g["n_exceed"] for g in res.get("grids", [])})
