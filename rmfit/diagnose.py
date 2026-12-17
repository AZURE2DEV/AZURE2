"""Tables and scans that turn a score into something a modeler acts on.

- per-dataset chi-squared (an experiment usually owns several segments);
- the change between two scores, per dataset, with the redistribution ratio
  ``rho = sum(losses) / sum(gains)`` that flags an "improvement" that merely
  moved chi-squared from one experiment to another;
- residual runs: consecutive points more than ``z`` sigma on the same side of
  the fit -- the archive's way of spotting a missing level;
- theta^2 of every free amplitude against the Wigner limit.
"""
import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .engine import Evaluator, Score


def dataset_name(seg) -> str:
    return os.path.splitext(os.path.basename(seg.data_file))[0]


def dataset_table(ev: Evaluator, score: Score) -> List[dict]:
    """``[{name, chi2, n, per_pt, segments}]`` sorted by chi2 per point, worst first."""
    by: Dict[str, dict] = {}
    for key, (a, b) in ev.row_ranges:
        seg = ev.segments.by_key(key)
        name = dataset_name(seg)
        d = by.setdefault(name, dict(name=name, chi2=0.0, n=0, segments=set()))
        # a Sharded evaluator lists one row range per PIECE of a split segment, while
        # segment_chi2 is per base segment: count the chi2 once per key, the points per piece
        # (until 2026-09-18 a segment split in two was counted twice)
        if key not in d["segments"]:
            d["chi2"] += float(score.segment_chi2.get(key, 0.0))
        d["n"] += b - a
        d["segments"].add(key)
    out = []
    for d in by.values():
        d["segments"] = sorted(d["segments"])
        d["per_pt"] = d["chi2"] / max(d["n"], 1)
        out.append(d)
    out.sort(key=lambda d: -d["per_pt"])
    return out


def compare(ev: Evaluator, before: Score, after: Score) -> dict:
    """Per-dataset change and the redistribution ratio."""
    tb = {d["name"]: d for d in dataset_table(ev, before)}
    ta = {d["name"]: d for d in dataset_table(ev, after)}
    rows = []
    for name in tb:
        rows.append(dict(name=name, before=tb[name]["chi2"], after=ta[name]["chi2"],
                         delta=ta[name]["chi2"] - tb[name]["chi2"], n=tb[name]["n"]))
    rows.sort(key=lambda r: r["delta"])
    gains = -sum(r["delta"] for r in rows if r["delta"] < 0)
    losses = sum(r["delta"] for r in rows if r["delta"] > 0)
    rho = losses / gains if gains > 0 else (np.inf if losses > 0 else 0.0)
    return dict(rows=rows, gains=gains, losses=losses, rho=rho,
                total_delta=after.objective - before.objective)


@dataclass
class Run:
    key: int
    e_lo: float
    e_hi: float
    n: int
    sign: int
    max_z: float


def residual_runs(energies: np.ndarray, resid: np.ndarray, key: int, z: float = 3.0,
                  min_run: int = 3) -> List[Run]:
    """Consecutive points (in energy order) with |residual| > z on one side."""
    order = np.argsort(energies)
    e, r = np.asarray(energies)[order], np.asarray(resid)[order]
    runs, i = [], 0
    while i < e.size:
        if abs(r[i]) > z:
            s = 1 if r[i] > 0 else -1
            j = i
            while j + 1 < e.size and abs(r[j + 1]) > z and (r[j + 1] > 0) == (s > 0):
                j += 1
            if j - i + 1 >= min_run:
                runs.append(Run(key, float(e[i]), float(e[j]), j - i + 1, s, float(np.max(np.abs(r[i:j + 1])))))
            i = j + 1
        else:
            i += 1
    return runs


def theta2_table(ev: Evaluator, x) -> List[dict]:
    gW = ev.wigner_amplitudes()
    out = []
    for j, k in enumerate(ev.keys):
        if k.kind == "width" and j in gW and gW[j] > 0:
            out.append(dict(key=str(k), level=k.level, pair=k.pair, L=k.L, S=k.S,
                            rwa=float(x[j]), theta2=float((x[j] / gW[j]) ** 2)))
    out.sort(key=lambda d: -d["theta2"])
    return out


def format_dataset_table(rows: Sequence[dict], top: Optional[int] = None) -> str:
    lines = ["| dataset | chi2/N | chi2 | N | segments |", "|---|---:|---:|---:|---|"]
    for d in (rows if top is None else rows[:top]):
        segs = ",".join(str(s) for s in d["segments"][:6]) + ("..." if len(d["segments"]) > 6 else "")
        lines.append(f"| {d['name']} | {d['per_pt']:.2f} | {d['chi2']:.1f} | {d['n']} | {segs} |")
    return "\n".join(lines)


def format_compare(cmp: dict, top: int = 12) -> str:
    lines = [f"total delta {cmp['total_delta']:+.1f}; gains {cmp['gains']:.1f}, losses {cmp['losses']:.1f}, "
             f"rho = {cmp['rho']:.2f}", "| dataset | before | after | delta |", "|---|---:|---:|---:|"]
    rows = cmp["rows"]
    shown = rows[:top // 2] + rows[-(top - top // 2):] if len(rows) > top else rows
    for r in shown:
        lines.append(f"| {r['name']} | {r['before']:.1f} | {r['after']:.1f} | {r['delta']:+.1f} |")
    return "\n".join(lines)


WIDE_MIN_HALF_MEV = 0.050   # floor of the data window of window_delta's "wide" entry
WIDE_MAX_SPACING_HALF_MEV = 0.200   # cap of its 3 x spacing term


def window_delta(ev: Evaluator, x_with, x_without, e_r: float, gamma_mev: float,
                 multiples: Sequence[float] = (1, 2, 3), min_half_mev: float = 0.0) -> dict:
    """chi2 with and without a resonance inside E_R +- m Gamma (the evaluator 2026-10-12: "give the difference between
    the chi2 with and without the new resonance based on something like +/- 3 times the width of the resonance
    to either side").  Plain data chi2 (no penalty / prior rows, no robust loss), both vectors on the SAME
    evaluator, so a build change between the two fits cannot enter.  Rows are placed by their excitation energy
    (``ev.row_excitation``); rows without one are counted outside every window.

    Returns ``dict(e_r, gamma_mev, total_without, total_with, total_delta, windows=[...], datasets=[...])`` with,
    per window, ``m, half, lo, hi, n, without, with, delta, outside`` and, for the LARGEST window, the per-data-set
    ``name, n, without, with, delta`` sorted by delta (largest gain first)."""
    ex = np.asarray(ev.row_excitation(), float)
    rw, _ = ev.residuals(np.asarray(x_with, float), jac=False)
    ro, _ = ev.residuals(np.asarray(x_without, float), jac=False)
    # point_chi2 (2026-10-22) is absent from an Evaluator loaded before it existed (lazy import after an install)
    _pc = ev.point_chi2 if hasattr(ev, "point_chi2") else (lambda r: ev._plain_data_rows(r) ** 2)
    cw = _pc(rw)
    co = _pc(ro)
    name = np.empty(ev.npts, dtype=object)
    for key, (a, b) in ev.row_ranges:
        name[a:b] = dataset_name(ev.segments.by_key(key))
    dist = np.abs(ex - float(e_r))
    ok = np.isfinite(dist)
    out = dict(e_r=float(e_r), gamma_mev=float(gamma_mev), total_without=float(co.sum()),
               total_with=float(cw.sum()), total_delta=float(cw.sum() - co.sum()), windows=[], datasets=[])
    sel = None
    for m in multiples:
        half = max(float(m) * float(gamma_mev), float(min_half_mev))
        sel = ok & (dist <= half)
        d_in = float(cw[sel].sum() - co[sel].sum())
        out["windows"].append(dict(m=float(m), half=half, lo=float(e_r) - half, hi=float(e_r) + half,
                                   n=int(sel.sum()), without=float(co[sel].sum()), **{"with": float(cw[sel].sum())},
                                   delta=d_in, outside=out["total_delta"] - d_in))
    # 2026-12-16 (a benchmark fit: a narrow level fitted beside its four points, so +-3 Gamma of the fitted level
    # left its own data outside and the level was called a re-polish twice): a window that the data, not the fitted
    # width, sets -- +-max(3 Gamma, WIDE_MIN_HALF_MEV, 3 x the median point spacing of the data near E_R).  The level-add
    # gate decides on it (local_gate; the evaluator 2026-12-16 "Yes, gate on the wider data window").
    # Spacing: the COARSEST (max) median step of distinct Ex within +-200 keV among the data sets that carry the gain
    # (>= 10 % of the total gain within +-200 keV), so the coarsest carrying set has its points inside; if none
    # qualifies, among all sets with >= 3 distinct Ex there.  Same definition as the window rule of the
    # fitting methods (data window, item 3).  The spacing term is capped at +-200 keV (the scope it is
    # measured in), so one sparse set cannot open the window over the whole spectrum.
    near = ok & (dist <= 0.2)
    gain_near = float(co[near].sum() - cw[near].sum())
    steps, carry = {}, []
    for key, (a, b) in ev.row_ranges:
        nm = name[a]
        m_ = near[a:b]
        e = np.unique(np.round(ex[a:b][m_], 6))
        if e.size >= 3:
            steps[nm] = max(steps.get(nm, 0.0), float(np.median(np.diff(e))))
        g = float(co[a:b][m_].sum() - cw[a:b][m_].sum())
        if gain_near > 0 and g >= 0.1 * gain_near and e.size >= 3:
            carry.append(nm)
    pool = [steps[n] for n in dict.fromkeys(carry)] or list(steps.values())
    spacing = float(max(pool)) if pool else 0.0
    half = max(3.0 * float(gamma_mev), WIDE_MIN_HALF_MEV, min(3.0 * spacing, WIDE_MAX_SPACING_HALF_MEV), float(min_half_mev))
    wsel = ok & (dist <= half)
    d_in = float(cw[wsel].sum() - co[wsel].sum())
    pts = np.flatnonzero(wsel)
    gains = co[pts] - cw[pts]
    top = [dict(name=str(name[i]), ex=float(ex[i]), gain=float(gains[k]), without=float(co[i]), **{"with": float(cw[i])})
           for k, i in ((k, pts[k]) for k in np.argsort(-gains)[:8]) if gains[k] > 0]
    out["wide"] = dict(half=half, spacing=spacing, carrying=list(dict.fromkeys(carry)), lo=float(e_r) - half,
                       hi=float(e_r) + half, n=int(wsel.sum()), without=float(co[wsel].sum()), **{"with": float(cw[wsel].sum())},
                       delta=d_in, outside=out["total_delta"] - d_in, top_points=top)
    if sel is not None:
        by: Dict[str, list] = {}
        for i in np.flatnonzero(sel):
            r = by.setdefault(name[i], [0, 0.0, 0.0])
            r[0] += 1; r[1] += co[i]; r[2] += cw[i]
        out["datasets"] = sorted((dict(name=k, n=v[0], without=v[1], **{"with": v[2]}, delta=v[2] - v[1])
                                  for k, v in by.items()), key=lambda r: r["delta"])
    return out


def local_gain(res: dict, m: float = 3.0) -> dict:
    """Where a level's gain is (trial method 3, the evaluator 2026-11-29; worked case: 22,104 of a 23,112 gain came from more
    than 3 Gamma away, i.e. from the re-polish and not from the level).  From a :func:`window_delta` result: the plain
    data chi2 gain (positive = better with the level) inside E_R +- m Gamma, outside it, and the inside share.

    ``verdict``: "local" (at least half of a positive total gain is inside), "nonlocal" (a positive total gain, less
    than half of it inside -- a re-polish, not a level), "no-gain" (total gain <= 0)."""
    w = min(res["windows"], key=lambda q: abs(q["m"] - m))
    total, inside = -float(res["total_delta"]), -float(w["delta"])
    outside = total - inside
    frac = (inside / total) if total > 0 else None
    verdict = "no-gain" if total <= 0 else ("local" if frac >= 0.5 else "nonlocal")
    wide = None
    if res.get("wide"):
        ww = res["wide"]
        wi = -float(ww["delta"])
        wf = (wi / total) if total > 0 else None
        wide = dict(half=ww["half"], spacing=ww["spacing"], carrying=ww.get("carrying", []), top_points=ww.get("top_points", []),
                    lo=ww["lo"], hi=ww["hi"], n=ww["n"], inside=wi,
                    outside=total - wi, frac=wf, verdict="no-gain" if total <= 0 else ("local" if wf >= 0.5 else "nonlocal"))
    return dict(m=float(w["m"]), lo=w["lo"], hi=w["hi"], n=w["n"], total=total, inside=inside, outside=outside,
                frac=frac, verdict=verdict, wide=wide)


# Default of policy.min_local_gain_frac (the evaluator 2026-12-08, "go ahead and gate adds on the local split", after a drive
# adopted two NONLOCAL levels, one with -11 % and one with 42 % of its gain inside +-3 Gamma).
# 0 in a campaign's policy turns the gate off (report only, the behaviour before).
MIN_LOCAL_GAIN_FRAC = 0.5


def local_gate(lg: Optional[dict], frac_min: float = MIN_LOCAL_GAIN_FRAC):
    """Does the local split stop an accepted level add?  Returns (stop, why).  ``lg`` is a :func:`local_gain` result, or
    None when the window table could not be made (then nothing is stopped: the add stands on the other criteria, and
    ``why`` says the split was not measured).  Stopped: a positive data-chi2 gain with less than ``frac_min`` of it
    inside E_R +- 3 Gamma (a re-polish, not a level), and no data-chi2 gain at all (the objective gained only through
    the penalties).  ``frac_min`` <= 0: never stopped.

    The window is the DATA window of :func:`window_delta` (``lg["wide"]``: +-max(3 Gamma, 50 keV, 3 x point spacing))
    when it was measured -- the evaluator 2026-12-16, "Yes, gate on the wider data window", after a narrow level fitted 15 keV
    beside its data was called a re-polish at +-3 Gamma (a benchmark fit) -- and +-3 Gamma for a split made
    before it existed."""
    if frac_min is None or float(frac_min) <= 0:
        return False, "local gate off (policy min_local_gain_frac 0)"
    if lg is None:
        return False, "local split not measured: not gated"
    if lg.get("wide"):
        w = lg["wide"]
        where = f"the data window +-{1e3 * w['half']:.0f} keV"
        if w.get("frac") is None:
            return True, (f"no data-chi2 gain (total {lg['total']:+.1f}; the objective gained only through the penalties)")
        if w["frac"] < float(frac_min):
            return True, (f"{100 * w['frac']:.0f}% of the gain ({w['inside']:+.1f} of {lg['total']:+.1f}) is inside {where}, "
                          f"below min_local_gain_frac {float(frac_min):g}: a re-polish, not a level")
        return False, (f"{100 * w['frac']:.0f}% of the gain inside {where}"
                       + (f" ({100 * lg['frac']:.0f}% inside +-{lg['m']:g} Gamma)" if lg.get("frac") is not None else ""))
    if lg.get("frac") is None:
        return True, (f"no data-chi2 gain (total {lg['total']:+.1f}; the objective gained only through the penalties)")
    if lg["frac"] < float(frac_min):
        return True, (f"{100 * lg['frac']:.0f}% of the gain ({lg['inside']:+.1f} of {lg['total']:+.1f}) is inside "
                      f"+-{lg['m']:g} Gamma, below min_local_gain_frac {float(frac_min):g}: a re-polish, not a level")
    return False, f"{100 * lg['frac']:.0f}% of the gain inside +-{lg['m']:g} Gamma"


def format_local_gain(lg: dict) -> str:
    return (f"LOCAL GAIN (plain data chi2, level vs equal-budget control): {lg['inside']:+.1f} inside E_R +-{lg['m']:g} Gamma "
            f"(Ex {lg['lo']:.3f}-{lg['hi']:.3f}, N {lg['n']}), {lg['outside']:+.1f} outside, total {lg['total']:+.1f}"
            + (f" -> {100 * lg['frac']:.0f}% inside" if lg["frac"] is not None else "") + f": {lg['verdict'].upper()}"
            + ("  -- most of the gain is away from the level: a re-polish, not a level" if lg["verdict"] == "nonlocal" else "")
            + ("" if not lg.get("wide") else
               f"\n  LOCAL GAIN, data window +-{1e3 * lg['wide']['half']:.0f} keV (max of 3 Gamma, 50 keV, 3 x point spacing "
               f"{1e3 * lg['wide']['spacing']:.1f} keV of the coarsest set carrying the gain"
               + (f" [{', '.join(lg['wide']['carrying'][:4])}]" if lg['wide'].get('carrying') else " [no set carries 10 %: all sets]")
               + f"; Ex {lg['wide']['lo']:.3f}-{lg['wide']['hi']:.3f}, N {lg['wide']['n']}): "
               f"{lg['wide']['inside']:+.1f} inside"
               + (f" -> {100 * lg['wide']['frac']:.0f}%" if lg['wide']['frac'] is not None else "")
               + f": {lg['wide']['verdict'].upper()} (the gate decides on this window, the evaluator 2026-12-16)"
               + ("  -- NONLOCAL at +-3 Gamma but LOCAL in the data window: the fitted level sits beside its data; "
                  "look at the points" if lg["verdict"] == "nonlocal" and lg["wide"]["verdict"] == "local"
                  else ""))
            + ("" if not (lg.get("wide") or {}).get("top_points") else
               "\n  points carrying the gain in the data window (data set, Ex, chi2 without -> with): "
               + "; ".join(f"{q['name'][:28]} {q['ex']:.4f} {q['without']:.1f}->{q['with']:.1f}" for q in lg["wide"]["top_points"])))


def stop_kind(status: str, message: str = "") -> str:
    """How a polish ended, for comparisons: "converged" (ftol or gtol), "xtol" (the step became small: in one campaign 14 of
    18 variants stopped this way after 17-264 evaluations, far from a minimum), "max_nfev", or the status itself
    (crashed, rejected)."""
    st, msg = (status or "").lower(), (message or "").lower()
    if st == "converged":
        if "xtol" in msg and "ftol" not in msg and "gtol" not in msg:
            return "xtol"
        return "converged"
    return st or "unknown"


def pair_verdict(obj_a: float, stop_a: str, nfev_a: int, obj_b: float, stop_b: str, nfev_b: int,
                 noise: Optional[float] = None, budget_tol: float = 0.15) -> dict:
    """Is a comparison of two fits decided?  Trial method 4 (the evaluator 2026-11-29): a structure, J^pi or data-treatment
    verdict counts only if BOTH fits converged (ftol/gtol) or ran the SAME evaluation budget (both stopped on max_nfev
    with evaluation counts within ``budget_tol``), and the difference exceeds the fit's polish-path noise.  One-sided
    cases also count: the WORSE fit converged, or stopped on max_nfev with at least the better fit's budget (the better
    fit could only improve further).  A better fit that simply had more effort does not count.

    ``stop_*``: :func:`stop_kind` values.  ``noise``: the campaign's measured polish-path noise in objective units
    (policy.polish_noise; None = not measured, the result then says so and decides on the pair condition alone).
    Returns dict(delta = obj_b - obj_a (negative: b is better), comparable, why, noise, decided, verdict) with verdict
    "a better" | "b better" | "not decided"."""
    delta = float(obj_b) - float(obj_a)
    both_conv = stop_a == "converged" and stop_b == "converged"
    hi = max(int(nfev_a), int(nfev_b), 1)
    equal_budget = (stop_a == "max_nfev" and stop_b == "max_nfev" and abs(int(nfev_a) - int(nfev_b)) <= budget_tol * hi)
    if both_conv:
        comparable, why = True, "both converged"
    elif equal_budget:
        comparable, why = True, f"equal budget ({nfev_a} and {nfev_b} evaluations, both at max_nfev)"
    else:
        # one-sided cases: more evaluations can only lower a fit's objective, so the comparison still stands when the
        # LOSER cannot gain from more effort than the winner had: it converged, or it ran at least the winner's budget
        lose_stop, lose_n, win_n = (stop_a, int(nfev_a), int(nfev_b)) if delta < 0 else (stop_b, int(nfev_b), int(nfev_a))
        if delta != 0.0 and lose_stop == "converged":
            comparable, why = True, (f"the worse fit converged ({lose_n} evaluations); the better one stopped on "
                                     f"{stop_b if delta < 0 else stop_a} after {win_n} and can only improve")
        elif delta != 0.0 and lose_stop == "max_nfev" and lose_n >= win_n * (1.0 - budget_tol):
            comparable, why = True, (f"the worse fit had at least the better one's budget ({lose_n} vs {win_n} evaluations)")
        else:
            comparable, why = False, f"unequal pair: {stop_a} after {nfev_a} evaluations vs {stop_b} after {nfev_b}"
    above = True if noise is None else abs(delta) > float(noise)
    decided = bool(comparable and above and delta != 0.0)
    if comparable and not above:
        why += f"; |difference| {abs(delta):.1f} is within the polish-path noise {float(noise):.1f}"
    if noise is None:
        why += "; polish-path noise not measured (policy.polish_noise)"
    verdict = ("b better" if delta < 0 else "a better") if decided else "not decided"
    return dict(delta=delta, comparable=comparable, why=why, noise=noise, decided=decided, verdict=verdict)


def format_window_delta(res: dict, top: int = 6) -> List[str]:
    """Log lines for :func:`window_delta`: one per window, then the largest gains and losses inside the widest."""
    lines = [f"chi2 with / without the level inside E_R +- m Gamma (E_R {res['e_r']:.4f} MeV, Gamma "
             f"{1e3 * res['gamma_mev']:.1f} keV; plain data chi2, same evaluator):"]
    for w in res["windows"]:
        lines.append(f"  +-{w['m']:g} Gamma  Ex {w['lo']:.3f}-{w['hi']:.3f}  N {w['n']:6d}  without {w['without']:11.1f}  "
                     f"with {w['with']:11.1f}  diff {w['delta']:+9.1f}   outside {w['outside']:+9.1f}")
    ds = res["datasets"]
    if ds:
        m = res["windows"][-1]["m"]
        gains = [r for r in ds if r["delta"] < 0][:top]
        losses = [r for r in reversed(ds) if r["delta"] > 0][:top]
        lines.append(f"  inside +-{m:g} Gamma, by data set (N, without -> with, diff):")
        for r in gains + losses:
            lines.append(f"    {r['name'][:44]:44s} {r['n']:5d} {r['without']:10.1f} -> {r['with']:10.1f}  {r['delta']:+8.1f}")
    return lines


def _main(argv=None):
    """``python3 -m rmfit.diagnose pair OBJ_A STOP_A NFEV_A OBJ_B STOP_B NFEV_B [--noise N]``: the pair verdict for two
    fits made by hand (STOP: converged | xtol | max_nfev | crashed).  Exit 0 decided, 3 not decided."""
    import argparse
    p = argparse.ArgumentParser(prog="python3 -m rmfit.diagnose")
    sub = p.add_subparsers(dest="cmd", required=True)
    q = sub.add_parser("pair", help="is a comparison of two fits decided (trial method 4)?")
    for n in ("a", "b"):
        q.add_argument(f"obj_{n}", type=float)
        q.add_argument(f"stop_{n}")
        q.add_argument(f"nfev_{n}", type=int)
    q.add_argument("--noise", type=float, default=None, help="the fit's measured polish-path noise (objective units)")
    a = p.parse_args(argv)
    v = pair_verdict(a.obj_a, a.stop_a, a.nfev_a, a.obj_b, a.stop_b, a.nfev_b, noise=a.noise)
    print(f"b - a = {v['delta']:+.3f}; {v['why']} -> {v['verdict']}")
    return 0 if v["decided"] else 3


if __name__ == "__main__":
    import sys
    sys.exit(_main())
