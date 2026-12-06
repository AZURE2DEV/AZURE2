"""Model-free level finder: rational (AAA) approximation of excitation curves.

A cross section near a level of width Gamma behaves like |A|^2 with A ~ r / (E - E_r + i Gamma/2), so a rational function
fitted to one excitation curve has a conjugate pole pair at E_r -+ i Gamma/2.  For each detector curve (one detector of one
data set, ``review.PointTable.curves``) inside an Ex window, AAA (Nakatsukasa, Sete, Trefethen, SIAM J. Sci. Comput. 40
(2018) A1494) is fitted to (Ex, normalised data), adding support points until the error-weighted rms residual reaches the
reference fit's sqrt(chi^2/N) on that curve (at least 1; so the rational function does not fit the noise), at most
``mmax`` of them.  Poles inside the window with 0 < |Im z| < 3 MeV give (E_r = Re z, Gamma = 2 |Im z|).  A bootstrap of
``boot`` resamplings within the errors keeps a pole when its cluster appears in at least half of them; poles seen in at
least ``min_curves`` curves (consensus) are the candidate levels.

Validated (see DESIGN.md, 2026-12-05) as a finder of NARROW and MEDIUM levels: on a full-range alpha-capture/scattering
reference fit it matched 17 of 36 levels with the strict rule below and produced no spurious pole, for seconds per 1-MeV
window.  It does NOT find levels wider than about 0.5 MeV (2 of 12): inside a window a level several MeV wide cannot be told
apart from penetrabilities and the tails of other levels.  1-MeV windows did better than 3-MeV windows (the support-point
cap).  Use it for the level list and as seeds of a level scan, not as a broad-level detector.

API: ``scan(tab, ...)`` -> dict(windows=[...], poles=[Pole]); ``match_levels(poles, levels)``; ``unmatched(...)``;
``format_md(...)``.  CLI: ``python3 -m rmfit.aaa <file.azr>`` on a finished run's output (engine-free), and
``rmfit <dir> aaa`` on a campaign's incumbent."""
from dataclasses import asdict, dataclass, field
import json
import os
import sys
from typing import List, Optional, Sequence, Tuple

import numpy as np

MIN_PTS = 15          # points of one curve inside a window
MAX_CURVES = 40       # curves per window (most points first)
MMAX = 14             # AAA support points
MIN_CURVES = 3        # consensus
BOOT = 30             # bootstrap resamplings (the first is the data itself)
WINDOW = 1.0          # MeV


@dataclass
class Pole:
    energy: float                 # Ex (MeV), median over the consensus cluster
    gamma: float                  # MeV, 2 |Im z|, median over the cluster
    ncurves: int                  # curves whose bootstrap-stable poles fall in the cluster
    window: Tuple[float, float]
    curves: List[str] = field(default_factory=list)     # "<data set> seg <key> @ <angle>"
    match: Optional[str] = None   # label of the model level it matches (match_levels), None = not in the model
    width_ok: Optional[bool] = None

    def to_json(self):
        d = asdict(self)
        d["window"] = list(self.window)
        return d


def aaa(z, f, w, target, mmax=MMAX):
    """AAA on real samples (z, f) with weights w = 1/sigma, stopping when rms(w (r - f)) <= target.  Returns the poles."""
    z = np.asarray(z, complex)
    f = np.asarray(f, complex)
    w = np.asarray(w, float)
    J = np.ones(z.size, bool)
    zj, fj, wj = [], [], None
    R = np.full(z.size, f.mean())
    for _ in range(min(mmax, z.size - 1)):
        j = int(np.argmax(np.abs(w * (f - R)) * J))
        zj.append(z[j]); fj.append(f[j]); J[j] = False
        Zj, Fj = np.array(zj), np.array(fj)
        C = 1.0 / (z[J][:, None] - Zj[None, :])
        A = (f[J][:, None] - Fj[None, :]) * C
        _, _, Vh = np.linalg.svd(A * w[J][:, None], full_matrices=False)
        wj = Vh[-1].conj()
        R = f.copy()
        R[J] = (C @ (wj * Fj)) / (C @ wj)
        if np.sqrt(np.mean(np.abs(w * (R - f)) ** 2)) <= target:
            break
    m = len(zj)
    if m < 2:
        return np.array([], complex)
    import scipy.linalg as sl
    B = np.eye(m + 1, dtype=complex); B[0, 0] = 0
    E = np.zeros((m + 1, m + 1), complex)
    E[0, 1:] = wj; E[1:, 0] = 1; E[1:, 1:] = np.diag(np.array(zj))
    ev = sl.eigvals(E, B)
    return ev[np.isfinite(ev)]


def curve_poles(E, y, s, lo, hi, target, boot, rng, mmax=MMAX) -> List[Tuple[float, float, float]]:
    """Bootstrap-stable poles of one curve: [(E_r, Gamma, frequency)]."""
    w = 1.0 / s
    allp = []
    for b in range(boot):
        yb = y if b == 0 else y + rng.normal(0, s)
        p = aaa(E, yb, w, target, mmax)
        p = p[(p.real >= lo) & (p.real < hi) & (np.abs(p.imag) > 1e-4) & (np.abs(p.imag) < 3.0)]
        allp.append([(float(q.real), float(2 * abs(q.imag))) for q in p if q.imag < 0] or
                    [(float(q.real), float(2 * abs(q.imag))) for q in p])
    pts = sorted((e, g, b) for b, ps in enumerate(allp) for e, g in ps)
    clusters = []
    for e, g, b in pts:
        for c in clusters:
            ce = np.mean([x[0] for x in c]); cg = np.mean([x[1] for x in c])
            if abs(e - ce) <= max(0.03, 0.25 * max(g, cg)) and 0.33 < (g + 1e-6) / (cg + 1e-6) < 3:
                c.append((e, g, b)); break
        else:
            clusters.append([(e, g, b)])
    out = []
    for c in clusters:
        freq = len({b for _, _, b in c}) / boot
        if freq >= 0.5:
            out.append((float(np.median([x[0] for x in c])), float(np.median([x[1] for x in c])), freq))
    return out


def consensus(per_curve, min_curves=MIN_CURVES):
    """Clusters of (E, Gamma) over the curves' poles seen in >= ``min_curves`` curves -> [(E, Gamma, [curve indices])]."""
    pts = sorted((e, g, k) for k, pc in enumerate(per_curve) for e, g, _ in pc["poles"])
    clusters = []
    for e, g, k in pts:
        for c in clusters:
            ce = np.median([x[0] for x in c]); cg = np.median([x[1] for x in c])
            if abs(e - ce) <= max(0.03, 0.5 * max(g, cg)) and 0.25 < (g + 1e-6) / (cg + 1e-6) < 4:
                c.append((e, g, k)); break
        else:
            clusters.append([(e, g, k)])
    return [(float(np.median([x[0] for x in c])), float(np.median([x[1] for x in c])), sorted({x[2] for x in c}))
            for c in clusters if len({x[2] for x in c}) >= min_curves]


def window_poles(tab, lo, hi, boot=BOOT, rng=None, min_curves=MIN_CURVES, max_curves=MAX_CURVES, min_pts=MIN_PTS,
                 mmax=MMAX) -> Tuple[List[Pole], int]:
    """Consensus poles of the curves of PointTable ``tab`` inside [lo, hi) MeV -> (poles, number of curves used)."""
    rng = rng if rng is not None else np.random.default_rng(0)
    y_all = tab.norm * tab.data
    s_all = tab.norm * tab.err
    ok = np.isfinite(y_all) & np.isfinite(s_all) & (s_all > 0) & np.isfinite(tab.ex)
    cand = []
    for ci, (k, lab, idx) in enumerate(tab.curves(min_points=1)):
        sel = idx[ok[idx] & (tab.ex[idx] >= lo) & (tab.ex[idx] < hi)]
        if sel.size:
            cand.append((int(sel.size), ci, k, lab, sel))
    cand.sort(key=lambda c: (c[0], c[1]), reverse=True)      # most points first; ties by curve index (the validated order)
    per_curve = []
    for n, ci, k, lab, sel in cand[:max_curves]:
        if n < min_pts:
            continue
        sel = np.sort(sel)                                              # row order, then numpy's default sort by Ex:
        sel = sel[np.argsort(tab.ex[sel])]                              # the order (and kept duplicate) of the validation
        _, first = np.unique(tab.ex[sel], return_index=True)           # duplicate energies: keep the first of each
        sel = sel[np.sort(first)]
        fit = tab.fit[sel]
        chi = float(np.sqrt(np.mean(((fit - y_all[sel]) / s_all[sel]) ** 2))) if np.all(np.isfinite(fit)) else 1.0
        ps = curve_poles(tab.ex[sel], y_all[sel], s_all[sel], lo, hi, max(chi, 1.0), boot, rng, mmax)
        ang = "" if lab < 0 else f" @ {lab:g} deg"
        per_curve.append(dict(label=f"{tab.name[sel[0]]} seg {k}{ang}", poles=ps))
    out = [Pole(e, g, len(ks), (float(lo), float(hi)), [per_curve[i]["label"] for i in ks])
           for e, g, ks in consensus(per_curve, min_curves)]
    return out, len(per_curve)


def windows(ex_lo, ex_hi, width=WINDOW) -> List[Tuple[float, float]]:
    """Consecutive windows of ``width`` MeV from floor(ex_lo) over the data; a last piece under half a window joins the one before."""
    if not (np.isfinite(ex_lo) and np.isfinite(ex_hi)) or ex_hi <= ex_lo:
        return []
    start = np.floor(ex_lo / width) * width
    edges = list(np.arange(start, ex_hi, width)) + [ex_hi + 1e-9]
    if len(edges) > 2 and edges[-1] - edges[-2] < 0.5 * width:
        edges.pop(-2)
    return [(float(a), float(b)) for a, b in zip(edges[:-1], edges[1:])]


def scan(tab, window=WINDOW, lo=None, hi=None, boot=BOOT, min_curves=MIN_CURVES, seed=0, log=None) -> dict:
    """AAA consensus poles over the data's Ex range (or [lo, hi]) in windows of ``window`` MeV."""
    ex = tab.ex[np.isfinite(tab.ex)]
    if ex.size == 0:
        return dict(windows=[], poles=[])
    lo = float(ex.min()) if lo is None else float(lo)
    hi = float(ex.max()) if hi is None else float(hi)
    wins, poles = [], []
    for a, b in windows(lo, hi, window):
        # one generator per window, so a window's poles do not depend on the windows before it
        ps, nc = window_poles(tab, a, b, boot=boot, rng=np.random.default_rng(seed), min_curves=min_curves)
        wins.append(dict(lo=a, hi=b, curves=nc, poles=len(ps)))
        poles += ps
        if log:
            log(f"  aaa window {a:g}-{b:g} MeV: {nc} curves, {len(ps)} consensus poles")
    return dict(windows=wins, poles=poles, window=window, boot=boot, min_curves=min_curves)


def width_ok(pg, lg) -> bool:
    """The strict width rule: within a factor 3, or both below 10 keV."""
    return (pg < 0.01 and lg < 0.01) or (1 / 3 <= (pg + 1e-9) / (lg + 1e-9) <= 3)


def match_levels(poles: Sequence[Pole], levels, floor=0.03, frac=0.5) -> List[Pole]:
    """Pair poles with model levels, nearest first, within max(floor, frac x the broader width); sets ``Pole.match`` (the
    level's label) and ``Pole.width_ok`` (strict width rule).  ``levels``: objects with ``energy``, ``gamma_mev`` (None =
    unknown) and ``label`` (review.Level), or tuples (label, energy, gamma)."""
    lv = []
    for L in levels:
        if isinstance(L, tuple):
            lv.append((str(L[0]), float(L[1]), None if L[2] is None else float(L[2])))
        else:
            lv.append((str(getattr(L, "label", "")), float(L.energy), getattr(L, "gamma_mev", None)))
    cand = sorted((abs(p.energy - e), i, k) for i, p in enumerate(poles) for k, (_, e, g) in enumerate(lv)
                  if abs(p.energy - e) <= max(floor, frac * max(p.gamma, g or 0.0)))
    used_p, used_l = set(), set()
    for _, i, k in cand:
        if i in used_p or k in used_l:
            continue
        used_p.add(i); used_l.add(k)
        poles[i].match = lv[k][0]
        poles[i].width_ok = None if lv[k][2] is None else width_ok(poles[i].gamma, lv[k][2])
    return list(poles)


def unmatched(poles: Sequence[Pole]) -> List[Pole]:
    return [p for p in poles if p.match is None]


def _fmt_g(g):
    return f"{1e3 * g:.0f} keV" if g >= 1e-3 else f"{1e6 * g:.0f} eV"


def format_md(res: dict, title="AAA poles (model-free level finder)") -> List[str]:
    P = res["poles"]
    L = [f"## {title}", "",
         f"Rational (AAA) approximation of each detector curve in {res.get('window', WINDOW):g}-MeV windows, bootstrap "
         f"{res.get('boot', BOOT)}, consensus in >= {res.get('min_curves', MIN_CURVES)} curves.  Finds narrow and medium levels; "
         f"blind to levels wider than about 0.5 MeV.", "",
         "| window (MeV) | curves | consensus poles |", "|---|---:|---:|"]
    L += [f"| {w['lo']:g}-{w['hi']:g} | {w['curves']} | {w['poles']} |" for w in res["windows"]]
    L += ["", "| Ex (MeV) | Gamma | curves | model level | width agrees |", "|---:|---:|---:|---|---|"]
    for p in sorted(P, key=lambda p: p.energy):
        wo = "" if p.width_ok is None else ("yes" if p.width_ok else "NO")
        L.append(f"| {p.energy:.4f} | {_fmt_g(p.gamma)} | {p.ncurves} | {p.match or '**not in the model**'} | {wo} |")
    um = unmatched(P)
    L += ["", f"{len(um)} of {len(P)} poles have no model level within max(30 keV, half the broader width)" +
          (": candidates for the level list and the level scan (`rmfit <dir> levelscan --aaa`)." if um else ".")]
    return L


def to_json(res: dict) -> dict:
    return dict(windows=res["windows"], window=res.get("window"), boot=res.get("boot"), min_curves=res.get("min_curves"),
                poles=[p.to_json() for p in res["poles"]])


def campaign_aaa(campaign, window=WINDOW, lo=None, hi=None, boot=BOOT, min_curves=MIN_CURVES, cid=None, out_dir=None) -> dict:
    """AAA poles of a campaign's incumbent (or ledger candidate ``cid``) through a fresh single session; writes
    ``<campaign>/AAA.md`` and ``aaa.json`` (or into ``out_dir``) and logs one line."""
    from .engine import SingleSession
    from .keys import take
    from .model import single_variant
    from .review import levels_from_evaluator, table_from_evaluator
    c = campaign
    if cid is None:
        cid, x, obj, keys = c.incumbent()
        base_azr = c.base_azr
    else:
        x, keys = c.ledger.load(cid)
        base_azr = c.ledger.structure(c.ledger.candidate(cid)["structure_id"])["azr"]
    src = single_variant(base_azr, "aaa", c.vdir)
    with SingleSession(src, cwd=c.vdir, flags=c.flags, name="aaa", objective=c.objective) as ev:
        xb = take(x, keys, ev.keys, ev.x0)
        tab = table_from_evaluator(ev, xb)
        levels = levels_from_evaluator(ev, xb)
    res = scan(tab, window=window, lo=lo, hi=hi, boot=boot, min_curves=min_curves, log=c.log)
    match_levels(res["poles"], levels)
    out = out_dir or c.dir
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, "AAA.md")
    open(path, "w").write("\n".join([f"campaign `{c.dir}`, candidate {cid}, model `{base_azr}`", ""] + format_md(res)) + "\n")
    json.dump(dict(to_json(res), candidate=cid), open(os.path.join(out, "aaa.json"), "w"), indent=1)
    um = unmatched(res["poles"])
    c.log(f"aaa: {path}: {len(res['poles'])} consensus poles, {len(um)} not in the model"
          + ("" if not um else " (" + ", ".join(f"{q.energy:.3f}/{1e3 * q.gamma:.0f} keV" for q in um) + ")"))
    return dict(path=path, result=res, unmatched=um, candidate=cid)


def main(argv=None):
    import argparse
    from .review import levels_from_azr, levels_from_parameters_out, output_dir_of, table_from_output
    p = argparse.ArgumentParser(description="model-free level finder (AAA poles of the excitation curves) on a finished AZURE2 "
                                            "run's output; engine-free.  Writes AAA.md and aaa.json.")
    p.add_argument("azr")
    p.add_argument("--output", help="output directory (default: the .azr's <fileDir> or output/ next to it)")
    p.add_argument("--out", help="where AAA.md and aaa.json go (default <azr dir>/review/)")
    p.add_argument("--window", type=float, default=WINDOW, help="window width in MeV (default 1)")
    p.add_argument("--lo", type=float); p.add_argument("--hi", type=float)
    p.add_argument("--boot", type=int, default=BOOT)
    p.add_argument("--min-curves", type=int, default=MIN_CURVES)
    a = p.parse_args(argv)
    azr = os.path.abspath(a.azr)
    odir = a.output or output_dir_of(azr)
    tab = table_from_output(azr, odir)
    pout = os.path.join(odir, "parameters.out")
    levels = levels_from_parameters_out(pout) if os.path.exists(pout) else levels_from_azr(azr)
    res = scan(tab, window=a.window, lo=a.lo, hi=a.hi, boot=a.boot, min_curves=a.min_curves, log=print)
    match_levels(res["poles"], levels)
    out = a.out or os.path.join(os.path.dirname(azr), "review")
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, "AAA.md"), "w").write("\n".join([f"model `{azr}`", ""] + format_md(res)) + "\n")
    json.dump(to_json(res), open(os.path.join(out, "aaa.json"), "w"), indent=1)
    um = unmatched(res["poles"])
    print(f"aaa: {len(res['poles'])} consensus poles, {len(um)} not in the model -> {os.path.join(out, 'AAA.md')}")
    for q in sorted(um, key=lambda q: q.energy):
        print(f"   not in the model: Ex {q.energy:.4f} MeV, Gamma {_fmt_g(q.gamma)}, {q.ncurves} curves")
    return 0


if __name__ == "__main__":
    sys.exit(main())
