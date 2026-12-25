"""Resonances seen in the DATA with no model level to make them: the direct check of the level list (2026-12-16).

Why (the evaluator 2026-12-16: "It is obvious that there is a resonance ... that is missing from the fit.  Why isn't it being
included?  I feel like I've been seeing this thing a lot.  What is the logical error ...?" -> "Add a direct
missing-resonance check to the level list").  The level list compared the model with ENSDF, the mirror and TUNL, and the
level search ranked windows by excess chi2: neither ever asked "is there a peak or a dip in the measured data that no
model level makes?".  Cases it would have caught:
  - a deuteron-induced benchmark fit: a narrow ENSDF level showed in elastic scattering and in every angle of a transfer
    channel just below the fitted window: data in the project, never fitted, and the level list's Ex range was the
    fitted range, so it was "outside the data" by construction.
  - an alpha-induced benchmark fit at high excitation: a resonance in an (a,p0) excitation function and other sets.  A
    nearby ENSDF level counted as present, but in the fit its energy was fixed and its width sat at the 3x cap: a broad
    term, not the level.  Candidates were seeded at the ENSDF energy or a guessed centre and the local optimizer moved
    none far; no seed was put at the data's feature.

What it does: every data set of the project (inactive ones and the rows outside the energy and angle windows too) is
read from its file; each excitation function (one angle, or the whole set for an angle-integrated quantity) with at
least MIN_POINTS energies is scanned for local maxima AND minima whose topographic prominence (scipy.signal) exceeds
NSIG combined errors.  Detections are converted to Ex with the entrance pair
(Ex = S + E_lab M/(m+M); a fitted energy shift is not applied) and clustered in Ex across all curves.  A cluster is
"explained" when a model level lies within max(match_kev, Gamma_feature) of it AND that level is not much broader than
the feature (total width <= BROAD_FACTOR x Gamma_feature, or <= 100 keV): a level that is present but broad (a pinned
level at its cap, a broad term) is reported as "covered only by a broad level", which is open, like no level at all.
An unexplained cluster seen in >= 2 curves, or in one at >= STRONG_NSIG with >= 2 points in the feature, is a DATA
ONLY row of LEVELS.md and needs a disposition (rmfit.levels); a weaker one is listed but does not count as open.  The
row's Ex and Gamma are the data's: the seed of a level test belongs THERE (not at an ENSDF energy some tens of keV
away), with a J^pi scan.

With a point table of the fit (``rmfit review`` saves ``review_points.npz``; ``--fit-table``), the FITTED curve is
compared too: a cluster that a level "explains" but whose peak or dip the fitted curve does not make (no extremum of
its kind within max(15 keV, Gamma/2) in one fitted curve at >= 5 sigma with >= 2 points, or in two curves, and in
at least a third of the fitted curves of comparable width) is FIT MISSES, open like
DATA ONLY.  This is the 15N 14.0 MeV case: a level is there and the check of the level list alone passes.

Blind spot: a missing member of a close pair.  Two levels closer than their widths make one feature in the data,
and the remaining level explains it (13N: with the 3/2- 3.503 removed, the 5/2+ 3.547, 44 keV away, still covers the
blended 3.50 feature).  The chi2 map and the level test are what see that.
Not a substitute for the chi2 map: a shoulder, an interference pattern without a local extremum, or structure in an
angular distribution is not seen here; a smooth wrong cross section is not a resonance.  Cusps at a channel threshold
and contaminant peaks are found too: the row names a pair threshold within THRESHOLD_HINT_KEV; dispose of those as
"not a resonance" with the reason.
"""
from __future__ import annotations

import math
import os
import warnings
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

MIN_POINTS = 6              # distinct energies in an excitation function
NSIG = 3.0                  # prominence in combined errors for a detection
STRONG_NSIG = 5.0           # one curve suffices at this prominence (with >= 2 points in the feature)
W = 3                       # (unused since 2026-12-16: the prominence is topographic, scipy.signal)
ANGLE_TOL_DEG = 0.5         # rows within this angle form one excitation function
CLUSTER_KEV = 30.0          # a cluster takes the detections within max(this, Gamma_seed / 2) of its seed ...
CLUSTER_CAP_KEV = 150.0     # ... but never more than this
WIDTH_RATIO = 3.0           # ... and only those whose width is within this factor of the seed's (2026-12-16, from a benchmark
                            # fit: a narrow peak shared a cluster with two broad dips of another set, took their width,
                            # and was then "explained" by a broad level and outvoted in the FIT MISSES count)
BROAD_FACTOR = 5.0          # a model level broader than this x the feature (and than 100 keV) does not explain it
THRESHOLD_HINT_KEV = 20.0
_EU = {"MeV": 1.0, "keV": 1e-3, "eV": 1e-6}


def read_table(seg, base_dir: str) -> Tuple[Optional[np.ndarray], str]:
    """(rows, why): every data row of the file of ``seg`` as columns E_lab (MeV), angle (deg or NaN), value, error
    (absolute), with the record's windows NOT applied; rows None with the reason when the columns cannot be read."""
    cols = (seg.get("columns") or "").split()
    ie = next((i for i, r in enumerate(cols) if r.startswith("E_lab[")), None)
    if ie is None or cols[ie][6:-1] not in _EU:
        return None, f"no E_lab column ({' '.join(cols) or 'columns from_file'})"
    ia = next((i for i, r in enumerate(cols) if r.startswith("theta_") and r.endswith("[deg]")), None)
    iv = next((i for i, r in enumerate(cols) if r == "value"), None)
    ir = next((i for i, r in enumerate(cols) if r.startswith("error")), None)
    other = [r for i, r in enumerate(cols) if i not in (ie, ia, iv, ir) and r != "_"]
    if iv is None or ir is None or other:
        return None, f"columns not read here ({' '.join(cols)})"
    pct = "%" in cols[ir] or "percent" in cols[ir]
    path = seg.data_file_resolved or os.path.join(base_dir, seg.data_file)
    out = []
    try:
        with open(path) as fh:
            for line in fh:
                s = line.strip()
                if not s or s[0] in "#!":
                    continue
                t = s.split()
                try:
                    v, er = float(t[iv]), float(t[ir])
                    out.append((float(t[ie]) * _EU[cols[ie][6:-1]], float(t[ia]) if ia is not None else math.nan,
                                v, abs(er * v / 100.0) if pct else abs(er)))
                except (ValueError, IndexError):
                    continue
    except OSError as err:
        return None, f"file not read ({err})"
    return np.array(out, float).reshape(-1, 4), ""


def in_windows(seg, rows: np.ndarray) -> np.ndarray:
    """Rows the engine fits: inside the energy window and, for a quantity at an angle, the angle window."""
    e, a = rows[:, 0], rows[:, 1]
    ok = (e >= seg.energy_min) & ((seg.energy_max <= 0) | (e <= seg.energy_max))
    if getattr(seg, "differential", False) and seg.angle_min is not None:
        ok &= (a >= seg.angle_min - 1e-6) & (a <= seg.angle_max + 1e-6)
    return ok


def curves(rows: np.ndarray) -> List[np.ndarray]:
    """Index arrays of the excitation functions in ``rows``: one per angle (within ANGLE_TOL_DEG), or one for an
    angle-integrated set; only those with >= MIN_POINTS distinct energies."""
    a = rows[:, 1]
    if np.all(np.isnan(a)):
        groups = [np.arange(rows.shape[0])]
    else:
        key = np.where(np.isnan(a), -999.0, np.round(a / ANGLE_TOL_DEG) * ANGLE_TOL_DEG)
        groups = [np.flatnonzero(key == k) for k in np.unique(key)]
    return [g for g in groups if np.unique(np.round(rows[g, 0], 7)).size >= MIN_POINTS]


def _merge_duplicates(e, y, s):
    """Weighted means of rows at the same energy (repeated runs), sorted by energy."""
    o = np.argsort(e, kind="stable")
    e, y, s = e[o], y[o], s[o]
    ue, inv = np.unique(np.round(e, 7), return_inverse=True)
    if ue.size == e.size:
        return e, y, s
    w = 1.0 / np.maximum(s, 1e-300) ** 2
    ys = np.bincount(inv, w * y) / np.bincount(inv, w)
    ss = 1.0 / np.sqrt(np.bincount(inv, w))
    es = np.bincount(inv, e) / np.bincount(inv)
    return es, ys, ss


def features(x, y, s, nsig: float = NSIG, w: int = W) -> List[dict]:
    """Local maxima (kind "peak") and minima ("dip") of y(x) (x sorted) whose topographic prominence (scipy.signal:
    the height above the higher of the two lowest points between it and the nearest higher point on each side, or the
    curve's end) exceeds ``nsig`` combined errors (the extremum's and that base point's).  ``w`` is not used any more
    (kept for callers): a fixed neighbourhood made a resonance wider than a few points look small (2026-12-16).  Each
    feature: i, x, kind, nsig, npts (points above half the prominence), width (FWHM in x at half prominence; at least
    the local point spacing)."""
    from scipy.signal import peak_prominences, peak_widths
    x = np.asarray(x, float); y = np.asarray(y, float); s = np.asarray(s, float)
    n = y.size
    out = []
    if n < 3:
        return out
    for sign, kind in ((1.0, "peak"), (-1.0, "dip")):
        z = sign * y
        idx = np.array([i for i in range(1, n - 1) if z[i] > z[i - 1] and z[i] >= z[i + 1]], int)
        if idx.size == 0:
            continue
        with warnings.catch_warnings():                      # flat tops give prominence / width 0: skipped below
            warnings.simplefilter("ignore")
            prom, lb, rb = peak_prominences(z, idx)
            wid, _, lp, rp = peak_widths(z, idx, rel_height=0.5, prominence_data=(prom, lb, rb))
        for i, pr, l, r, a, b in zip(idx, prom, lb, rb, lp, rp):
            base = l if z[l] >= z[r] else r
            comb = math.hypot(s[i], s[base])
            if not (comb > 0 and pr > nsig * comb):
                continue
            xl, xr = np.interp(a, np.arange(n), x), np.interp(b, np.arange(n), x)
            spacing = 0.5 * (x[min(n - 1, i + 1)] - x[max(0, i - 1)])
            half = z[i] - 0.5 * pr
            ia, ib = int(math.floor(a)), int(math.ceil(b))
            npts = int(np.sum(z[max(0, ia):min(n, ib + 1)] > half))
            out.append(dict(i=int(i), x=float(x[i]), kind=kind, nsig=float(pr / comb), npts=max(npts, 1),
                            width=float(max(xr - xl, spacing))))
    return out


def detections(segs, base_dir: str, sep: Dict[int, float], cmf: Dict[int, float], nsig: float = NSIG) -> Tuple[List[dict], List[str]]:
    """Every feature of every excitation function of every data set, with its Ex (MeV) and width (keV)."""
    dets, skipped = [], []
    for sg in segs:
        k = sg.entrance_key
        if k not in sep or k not in cmf:
            skipped.append(f"{sg.name}: entrance pair {k} has no separation energy here")
            continue
        rows, why = read_table(sg, base_dir)
        if rows is None:
            skipped.append(f"{sg.name}: {why}")
            continue
        fit = in_windows(sg, rows) & bool(sg.active)
        for g in curves(rows):
            e, y, s = _merge_duplicates(rows[g, 0], rows[g, 2], rows[g, 3])
            if not np.all(np.isfinite(y)) or not np.all(np.isfinite(s)):
                continue
            ef = np.sort(rows[g, 0][fit[g]])
            ang = rows[g[0], 1]
            for f in features(e, y, s, nsig):
                ex = sep[k] + cmf[k] * f["x"]
                fitted = bool(ef.size and np.min(np.abs(ef - f["x"])) <= 1e-6)
                dets.append(dict(ex=float(ex), gamma_kev=1e3 * cmf[k] * f["width"], kind=f["kind"], nsig=f["nsig"],
                                 npts=f["npts"], set=sg.name, file=os.path.basename(sg.data_file or ""),
                                 angle=None if math.isnan(ang) else float(ang), active=bool(sg.active), fitted=fitted,
                                 e_lab=f["x"]))
    return dets, skipped


def cluster(dets: Sequence[dict], kev: float = CLUSTER_KEV, cap_kev: float = CLUSTER_CAP_KEV) -> List[dict]:
    """Detections grouped in Ex without chaining: the strongest unassigned detection seeds a cluster that takes every
    unassigned detection within min(max(kev, Gamma_seed / 2), cap_kev) of the seed whose width is within WIDTH_RATIO of
    the seed's (a narrow and a broad feature at one Ex are two rows).  Each cluster: ex
    (prominence-weighted median), gamma_kev (median), ncurves (distinct (angle, E_lab) detections: one measurement
    copied into two files counts once), nfiles, nsig (max), npts (max), kinds, fitted (any detection on fitted rows),
    sets (names, strongest first), dets."""
    left = sorted(dets, key=lambda d: -d["nsig"])
    out = []
    while left:
        seed = left[0]
        rad = min(max(kev, 0.5 * seed["gamma_kev"]), cap_kev) * 1e-3
        def _with(d):
            a, b = max(d["gamma_kev"], 1e-6), max(seed["gamma_kev"], 1e-6)
            return abs(d["ex"] - seed["ex"]) <= rad and max(a, b) / min(a, b) <= WIDTH_RATIO
        g = [d for d in left if _with(d)]
        left = [d for d in left if not _with(d)]
        w = np.array([q["nsig"] for q in g]); x = np.array([q["ex"] for q in g])
        o = np.argsort(x); cw = np.cumsum(w[o]) / w.sum()
        ex = float(x[o][min(int(np.searchsorted(cw, 0.5)), x.size - 1)])
        names = list(dict.fromkeys(q["set"] + (f" {q['angle']:g}deg" if q["angle"] is not None else "") for q in g))
        sig = {(None if q["angle"] is None else round(q["angle"], 1), round(q["e_lab"], 4)) for q in g}
        out.append(dict(ex=ex, gamma_kev=float(np.median([q["gamma_kev"] for q in g])), ncurves=len(sig),
                        nfiles=len({q["file"] for q in g}), nsig=float(w.max()), npts=int(max(q["npts"] for q in g)),
                        kinds=sorted({q["kind"] for q in g}), fitted=any(q["fitted"] for q in g), sets=names, dets=g))
    return sorted(out, key=lambda c: c["ex"])


FIT_MATCH_KEV = 15.0        # the fitted curve must have an extremum of the same kind within max(this, Gamma/2)
FIT_NSIG = 1.0              # ... standing this many data errors above its neighbourhood
FIT_MISS_SHARE = 1.0 / 3.0  # FIT MISSES needs at least this share of the comparable fitted curves to miss


def load_fit_table(path: str) -> Optional[dict]:
    """A point table saved by rmfit review (review_points.npz) or model_vs_data (mvd_*.npz): name, ex, ang, fit, data,
    err, norm per point.  None when absent or unreadable."""
    try:
        z = np.load(path, allow_pickle=True)
        t = {k: z[k] for k in ("name", "ex", "ang", "fit", "data", "err", "norm")}
        t["meta"] = {k[5:]: str(z[k]) for k in z.files if k.startswith("meta_")}
        t["path"] = path
        return t
    except Exception:  # noqa: BLE001
        return None


def fit_misses(tab: dict, nsig: float = NSIG) -> List[dict]:
    """Data features of the FITTED points (per data set and c.m. angle, in Ex) and whether the fitted curve (fit / norm,
    in data units) has an extremum of the same kind within max(FIT_MATCH_KEV, Gamma/2).  Each: ex, gamma_kev, kind,
    nsig, name, angle, matched, offset_kev (to the nearest same-kind extremum of the fit, None if it has none)."""
    out = []
    name = np.asarray(tab["name"]).astype(str); ang = np.asarray(tab["ang"], float)
    akey = np.where(np.isnan(ang), -999.0, np.round(ang / ANGLE_TOL_DEG) * ANGLE_TOL_DEG)
    for nm in np.unique(name):
        for ak in np.unique(akey[name == nm]):
            g = np.flatnonzero((name == nm) & (akey == ak))
            if np.unique(np.round(tab["ex"][g], 7)).size < MIN_POINTS:
                continue
            o = g[np.argsort(tab["ex"][g], kind="stable")]
            x = np.asarray(tab["ex"][o], float); d = np.asarray(tab["data"][o], float); e = np.asarray(tab["err"][o], float)
            m = np.asarray(tab["fit"][o], float) / np.asarray(tab["norm"][o], float)
            if not (np.all(np.isfinite(d)) and np.all(np.isfinite(m)) and np.all(np.isfinite(e))):
                continue
            xd, yd, sd = _merge_duplicates(x, d, e)
            xm, ym, sm = _merge_duplicates(x, m, e)
            mf = features(xm, ym, sm, FIT_NSIG)
            for f in features(xd, yd, sd, nsig):
                same = [q for q in mf if q["kind"] == f["kind"]]
                off = min((1e3 * (q["x"] - f["x"]) for q in same), key=abs, default=None)
                tol = max(FIT_MATCH_KEV, 0.5 * 1e3 * f["width"])
                out.append(dict(ex=f["x"], gamma_kev=1e3 * f["width"], kind=f["kind"], nsig=f["nsig"], npts=f["npts"], name=nm,
                                angle=None if ak == -999.0 else float(ak), matched=off is not None and abs(off) <= tol,
                                offset_kev=off))
    return out


def model_widths(model_path: str) -> List[Tuple[str, float, float, bool]]:
    """(jpi, Ex MeV, total width keV = sum of |partial widths| of the particle channels as written, energy fixed) of the
    model's active, switched-on levels."""
    from .backend import AzrModel
    from .structure import channel_width_ev
    out = []
    for lv in AzrModel.from_file(model_path).active_levels:
        ch = list(lv.channels)
        if ch and all(bool(c.channel_fixed) and float(c.gamma) == 0.0 for c in ch):
            continue
        tot = sum((channel_width_ev(c, float(lv.energy)) or 0.0) for c in ch if not getattr(c, "is_photon", False)) * 1e-3
        out.append((lv.jpi, float(lv.energy), float(tot), bool(getattr(lv, "fixed", False))))
    return out


def classify(clusters: Sequence[dict], model: Sequence[Tuple[str, float, float, bool]], known_rows: Sequence[dict] = (),
             thresholds: Sequence[Tuple[str, float]] = (), match_kev: float = 30.0, fitf: Optional[Sequence[dict]] = None) -> List[dict]:
    """One row per cluster: status "explained" (a model level of comparable width near it), "BROAD ONLY" (only a level
    much broader than the feature is near it, within 1 MeV), "DATA ONLY" (no model level near it), and with ``fitf``
    (:func:`fit_misses` of a fit table) "FIT MISSES" for an otherwise explained cluster whose feature the fitted curve
    does not make (no extremum of its kind within max(15 keV, Gamma/2)) in one fitted curve at >= STRONG_NSIG with >= 2
    points, or in two fitted curves, and in at least FIT_MISS_SHARE of them; only fitted features of comparable width
    (WIDTH_RATIO) count: a level is present,
    but it is not doing the job.  ``strong`` says whether the row counts as open; ``fitted``
    whether any detection is on rows the fit uses."""
    rows = []
    for c in clusters:
        tol = max(match_kev, c["gamma_kev"]) * 1e-3
        near = sorted(((abs(e - c["ex"]), jp, e, g, fx) for jp, e, g, fx in model
                       if abs(e - c["ex"]) <= max(tol, min(0.5 * g * 1e-3, 1.0))))
        ok = [n for n in near if n[0] <= tol and n[3] <= max(100.0, BROAD_FACTOR * c["gamma_kev"])]
        broad = [n for n in near if n not in ok]
        strong = c["ncurves"] >= 2 or (c["nsig"] >= STRONG_NSIG and c["npts"] >= 2)
        if ok:
            d, jp, e, g, fx = ok[0]
            status, model_txt = "explained", f"{jp} {e:.4f} (Gamma {g:.3g} keV{', E fixed' if fx else ''})"
        elif broad:
            d, jp, e, g, fx = broad[0]
            status = "BROAD ONLY"
            model_txt = (f"only {jp} {e:.4f} (Gamma {g:.3g} keV{', E fixed' if fx else ''}) at {1e3 * (e - c['ex']):+.0f} keV, "
                         f"{g / max(c['gamma_kev'], 1e-9):.0f}x the feature's width")
        else:
            status, model_txt = "DATA ONLY", ""
        kn = sorted(((abs(r["energy"] - c["ex"]), r) for r in known_rows
                     if abs(r["energy"] - c["ex"]) <= max(tol, 0.5 * float(r.get("width_kev") or 0.0) * 1e-3)), key=lambda q: q[0])
        known_txt = "; ".join(f"ENSDF {r['energy']:.4f} {r.get('jp') or '?'}" + (f" (G {r['width_kev']:g})" if r.get("width_kev") else "")
                              + f" {r['status']}" for _, r in kn[:2])
        thr = [f"{n} threshold {e:.3f}" for n, e in thresholds if abs(e - c["ex"]) <= THRESHOLD_HINT_KEV * 1e-3]
        fit_txt = ""
        if fitf is not None:
            lo = min(q["ex"] for q in c["dets"]) - 0.5 * c["gamma_kev"] * 1e-3 - 0.005
            hi = max(q["ex"] for q in c["dets"]) + 0.5 * c["gamma_kev"] * 1e-3 + 0.005
            gw = max(c["gamma_kev"], 1e-6)
            inf = [q for q in fitf if lo <= q["ex"] <= hi
                   and max(q["gamma_kev"], gw) / max(min(q["gamma_kev"], gw), 1e-6) <= WIDTH_RATIO]
            if inf:
                miss = [q for q in inf if not q["matched"]]
                offs = sorted(abs(q["offset_kev"]) for q in miss if q["offset_kev"] is not None)
                fit_txt = (f"fit makes it in {len(inf) - len(miss)} of {len(inf)} fitted curves"
                           + (f" (missed: {', '.join(sorted({q['name'] for q in miss})[:3])}; nearest fit extremum "
                              f"{offs[len(offs) // 2]:.0f} keV away, median)" if offs else
                              (" (missed: no extremum of its kind)" if miss else "")))
                # a strong miss in one curve, or misses in two, is enough: a majority vote let broad features the fit
                # does make outvote a narrow one it does not (a benchmark fit, 2026-12-16)
                # ... but the misses must also be a real share (FIT_MISS_SHARE): in a cluster seen in 70 curves a few
                # misplaced extrema are fit quality, not a missing resonance
                hard = any(q["nsig"] >= STRONG_NSIG and q.get("npts", 1) >= 2 for q in miss)
                ncm = len({(q["name"], None if q.get("angle") is None else round(float(q["angle"]), 1)) for q in miss})   # distinct curves, not a dip + peak of one
                if status == "explained" and (hard or ncm >= 2) and len(miss) >= FIT_MISS_SHARE * len(inf):
                    status = "FIT MISSES"
        rows.append(dict(data_energy=round(c["ex"], 4), gamma_kev=round(c["gamma_kev"], 2), kinds=c["kinds"],
                         ncurves=c["ncurves"], nfiles=c["nfiles"], nsig=round(c["nsig"], 1), npts=c["npts"],
                         fitted=c["fitted"], strong=bool(strong), status=status, model=model_txt, known=known_txt,
                         threshold="; ".join(thr), sets=c["sets"][:5], fit=fit_txt))
    return rows


def merge_rows(rows: Sequence[dict], kev: float = CLUSTER_KEV) -> List[dict]:
    """Report one row per structure: neighbouring rows of the same non-explained status (sorted in Ex) whose distance is
    at most max(kev, the narrower row's width) are merged into the strongest of them (ncurves summed, nsig and strong
    the maximum, widths kept as a range).  Classification happens before, per width-homogeneous cluster, so a narrow
    feature is still judged on its own width; this only stops one resonance seen with scattered width estimates (the
    14N 11.51: 1-76 keV in 48 curves) from filling several rows."""
    out: List[dict] = []
    for r in sorted(rows, key=lambda q: q["data_energy"]):
        if out and r["status"] != "explained" and out[-1]["status"] == r["status"]:
            p = out[-1]
            if abs(r["data_energy"] - p["data_energy"]) * 1e3 <= max(kev, min(r["gamma_kev"], p["gamma_kev"])):
                lo, hi = min(p.get("gamma_lo", p["gamma_kev"]), r["gamma_kev"]), max(p.get("gamma_hi", p["gamma_kev"]), r["gamma_kev"])
                keep, other = (p, r) if p["nsig"] >= r["nsig"] else (r, p)
                m = dict(keep)
                m.update(ncurves=p["ncurves"] + r["ncurves"], nfiles=max(p["nfiles"], r["nfiles"]), strong=p["strong"] or r["strong"],
                         fitted=p["fitted"] or r["fitted"], kinds=sorted(set(p["kinds"]) | set(r["kinds"])),
                         sets=list(dict.fromkeys(keep["sets"] + other["sets"]))[:5], gamma_lo=lo, gamma_hi=hi,
                         merged=p.get("merged", 1) + 1)
                out[-1] = m
                continue
        out.append(dict(r))
    return out


def scan(model_path: str, known_rows: Sequence[dict] = (), match_kev: float = 30.0, nsig: float = NSIG,
         fit_table: Optional[str] = None) -> dict:
    """Read every data set of ``model_path`` and return dict(rows=classify(...), ncurves, nsets, skipped, nsig,
    fit_table).  ``fit_table``: a point table of the fit (rmfit review's review_points.npz) for the FIT MISSES test."""
    from .backend import SegmentSet
    from .windows import pair_separation, cm_conversion
    from .backend import PYAZR3
    text = model_path if PYAZR3 else open(model_path).read()
    base = os.path.dirname(os.path.abspath(model_path))
    segs = list(SegmentSet.from_file(model_path))
    sep, cmf, thr = {}, {}, []
    for k in sorted({s.entrance_key for s in segs} | {s.exit_key for s in segs}):
        try:
            sep[k] = float(pair_separation(text, k)); cmf[k] = float(cm_conversion(text, k))
            thr.append((f"pair {k}", sep[k]))
        except Exception:  # noqa: BLE001  (a photon or unknown pair)
            continue
    dets, skipped = detections(segs, base, sep, cmf, nsig)
    cl = cluster(dets)
    tab = load_fit_table(fit_table) if fit_table else None
    fitf = fit_misses(tab, nsig) if tab is not None else None
    rows = merge_rows(classify(cl, model_widths(model_path), known_rows, thr, match_kev, fitf))
    ft = None if tab is None else dict(path=tab["path"], meta=tab["meta"], nfeatures=len(fitf),
                                       nmissed=sum(not q["matched"] for q in fitf))
    return dict(rows=rows, ndetections=len(dets), nclusters=len(cl), nsets=len(segs), skipped=skipped, nsig=nsig,
                fit_table=ft, fit_note="" if tab is not None else
                ("fit table not read: " + fit_table if fit_table else
                 "no fit table: the fitted curve was not compared (run `rmfit <campaign> review` first, or give --fit-table)"))


def open_data_rows(rows: Sequence[dict], closed: Sequence[str]) -> List[dict]:
    return [r for r in rows if r.get("strong") and r["status"] in ("DATA ONLY", "BROAD ONLY", "FIT MISSES")
            and r.get("disposition", "") not in closed]
