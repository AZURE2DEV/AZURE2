#!/usr/bin/env python3
"""Level screening with local-release fits: find the levels a converged AZURE2 fit is missing, one candidate at a
time on all the data, then fit the survivors together and test each by removal.

Commands (the base is a FITTED project that carries its fit in its records: Session.save_fit, or --sav / --x-json and
the script writes that fit into a copy first):

  map     One evaluation of the base.  The excess chi-squared sum(r^2 - 1) of the data rows (whitened where a data
          covariance joins points; each row is attributed to its point's E_x) in E_x bins of --bin MeV, worst first,
          with the model's levels in each bin and a warning for every data set whose fitted norm is off 1 by more
          than --norm-warn (screen only once every norm and channel scale is reasonable).
  screen  For each site (--from map.json, its --top worst bins, or --at E1,E2,...) and each J^pi (--jpi): add ONE
          level with the channels the J^pi allows (Project.allowed_channels, l <= --l-max; the group's channels when
          the project has the J^pi), seeded at two energies (the site's centre -+ a quarter bin) and at each
          fraction theta^2 of --seed-theta2 of each open channel's Wigner width Gamma_W = 2 P_l gamma_W^2 at the seed
          (Session.dimensionless_widths of a probe with 1 eV widths; the rows stay widths in eV; channels closed at
          the seed, photon channels and channels without a Wigner width (a beta pair) 0, fixed).  A fraction above 1
          (the Wigner limit) is capped at 1 with a note; a project states no theta^2 cap of its own for a level it
          does not have yet, so none is read.  The seed is SCORED before it is fitted: while its objective exceeds
          base x (1 + --seed-max-rise), theta^2 is divided by --seed-shrink (at most --seed-shrinks times) instead
          of spending the fit's evaluations on coming back down.
          Only the candidate's energy and free widths vary; every other parameter is held; the objective is over ALL
          data.  The control is the base itself (the candidate with zero widths).  Selection is by the gain inside
          the candidate's data window around its fitted energy E: +-max(3 Gamma, --min-window, 3 x the coarsest point
          spacing of the data sets that gain within 200 keV, that term capped at 200 keV); the total gain is
          reported beside it.  Kept: window gain >= --min-gain and >= --min-fraction of the total.  A fit that ends
          at or above the base, or never leaves its start, is repeated with theta^2 / --seed-shrink (at most
          --seed-retries times, --max-nfev each; the best end point is the candidate's).  One that still ends at or
          above the base is a FAILED SEED: a seed failure, not decided, reported apart and never a rejected level;
          a candidate with no channel open at its seed has nothing to fit ("no open channel").  Each row keeps the
          theta^2 used, the seeded widths per channel, the start objective, the shrinks and every seed tried
          (seeds_tried); the table prints theta^2 and the seeded total width beside the fitted Gamma.
  joint   Every selected candidate (--from screen.json, or --add "J^pi:E_x,...") added at once, each with its
          screened widths, and every existing level within +---release MeV of one of them released (the parameters
          its project leaves free); against an equal-budget control: the base with the same release and no new
          levels (--max-nfev for both).  Writes joint.azr (the fitted joint model).
  prune   For each added level (--from joint.json, or --levels LABEL,...): the joint model without it, refitted
          with the same local release and budget, against the joint model refitted the same way.  A removal cost
          below --noise (the measured polish noise of the fit) is "not decided".
  score   The objective and data chi-squared of a project at its own values, in a fresh session.

Every score (base, candidate, control) is the end point's objective in a fresh session of the saved fitted project:
data-covariance terms that scale with the model are frozen at a session's first evaluation, and a score against
another point's reference is not comparable.  A free parameter that starts on one of its bounds is held for that fit
(least squares reports convergence at once otherwise) and listed.  A seed within 3 keV of a level of the same J^pi
moves 3 keV away from it (the widths would otherwise go to that level): the level energies of the project file
given, of the fit written into its copy (--sav, --x-json) and of the session's current values all count.  A candidate
of a J^pi the model does not have adds that group's channels: where the model with the group at zero widths already
scores above the base, no seed can end below it (every seed tried starts above the base however small).  The general
refit of all parameters between rounds, and the decision which levels to keep, are not part of this script
(azure2-fit; the evaluator).

Data paths: a project written by Session.save_fit names its data relative to its own directory, a Project.save copy
as its source does; the script opens each accordingly.

Reads:  the base project and its data (relative to its directory).
Writes: the variant projects under --workdir; --out JSON; a table on standard output.

    python3 level_screen.py fit.azr map --bin 0.1 --out map.json
    python3 level_screen.py fit.azr screen --from map.json --top 3 --jpi 2-,1+ --out screen.json
    python3 level_screen.py fit.azr joint --from screen.json --out joint.json
    python3 level_screen.py fit.azr prune --from joint.json --noise 600 --out prune.json

Exit status: 0 done, 2 bad arguments, 3 engine error in the base (a failing candidate is reported, not fatal).
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

SEED_GAP = 0.003      # MeV: a seed this close to a level of the same J^pi moves away from it
WINDOW_CAP = 0.200    # MeV: cap of the resolution / spacing term of the data window


def jpi(text):
    """'3/2-' -> (1.5, -1)."""
    j, p = text[:-1], text[-1]
    if p not in "+-":
        raise ValueError(f"J^pi {text!r} ends in + or -")
    num, _, den = j.partition("/")
    return float(num) / float(den or 1), (1 if p == "+" else -1)


def open_session(path, cwd):
    import pyazr
    return pyazr.Session(path, cwd=cwd)


def point_terms(session, x):
    """Per data point at x: E_x, data-set name, chi-squared term (the data row of Objective.residuals, whitened where
    a covariance joins points), and the evaluation."""
    ev = session.evaluate(x)
    r = session.objective().residuals(x)
    ex, name, term = [], [], []
    for d in ev.data:
        rows = r[d.rows]
        rows = rows if len(rows) == d.n else np.asarray(d.residuals, float)
        ex += list(d.excitation_energies)
        name += [d.name] * d.n
        term += list(rows ** 2)
    return np.asarray(ex, float), np.asarray(name), np.asarray(term, float), ev


def subset_fit(f, x0, cols, max_nfev, extra_bounds=None):
    """Least squares over the free columns `cols` of the objective `f`, every other column held at x0.  A column
    starting on a bound is held (returned in `held`).  Returns (x, objective, nfev, held)."""
    lo = np.array([b[0] for b in f.bounds])
    hi = np.array([b[1] for b in f.bounds])
    for c, (a, b) in (extra_bounds or {}).items():
        lo[c], hi[c] = max(lo[c], a), min(hi[c], b)
    span = np.where(np.isfinite(hi - lo), hi - lo, 1.0)
    x = np.clip(np.asarray(x0, float), lo, hi)
    held = [c for c in cols if (np.isfinite(lo[c]) and x[c] - lo[c] <= 1e-9 * span[c])
            or (np.isfinite(hi[c]) and hi[c] - x[c] <= 1e-9 * span[c])]
    cols = [c for c in cols if c not in held]
    if not cols:
        return x, f(x), 0, held
    skip = [c for c in range(len(x)) if c not in set(cols)]

    def full(z):
        y = x.copy()
        y[cols] = z
        return y

    r = least_squares(lambda z: f.residuals(full(z)), x[cols], jac=lambda z: f.jacobian(full(z), skip=skip)[:, cols],
                      bounds=(lo[cols], hi[cols]), method="trf", x_scale="jac", xtol=1e-10, ftol=1e-10, gtol=1e-10,
                      max_nfev=max_nfev)
    y = full(r.x)
    return y, f(y), int(r.nfev), [f.names[c] for c in held]


def level_columns(session, labels):
    """Free columns of the levels named by `labels` (Parameter.level_label)."""
    want = set(labels)
    return sorted(p.free_index for p in session.parameters if p.level_label in want and p.free_index is not None)


def save_and_rescore(session, x, path):
    """Write the fit at x to `path` (data paths relative to its directory); return (objective, data chi2) in a fresh
    session of it (its own reference)."""
    session.save_fit(path, x, param_sav=False)
    with open_session(path, os.path.dirname(path)) as s:
        f = s.objective()
        x0 = f.x0
        return float(f(x0)), float(s.evaluate(x0).chi2)


def new_level(project, before_ids):
    """The ProjectLevel whose ids are not among `before_ids`."""
    return next(lv for lv in project.levels() if not set(lv.ids) & before_ids)


def thresholds(project):
    """{pair key: (kind, E_x threshold MeV)}, kind "photon" or "particle" (a beta pair counts as a particle pair)."""
    return {p.key: ("photon" if p.kind == 10 else "particle", p.threshold) for p in project.pairs()}


def level_channels(session, x, label):
    """The rows of Session.dimensionless_widths(x) of level `label`."""
    rows = list(session.parameters.of_level(label))
    jg, lv = rows[0].jgroup, rows[0].level
    return [c for c in session.dimensionless_widths(x) if (c.jgroup, c.level) == (jg, lv)]


def level_gamma(session, x, label):
    """Total observed width (MeV) of level `label` at x: its open particle and photon widths (rows in eV)."""
    return sum(abs(c.value or 0.0) for c in level_channels(session, x, label) if c.is_photon or c.is_open) * 1e-6


def window(e, gamma, ex, name, gain, min_window):
    """Half-width (MeV) of the data window around E: max(3 Gamma, min_window, 3 x coarsest spacing of the sets
    that gain within the cap, that term capped)."""
    near = np.abs(ex - e) <= WINDOW_CAP
    spacing = 0.0
    for n in np.unique(name[near]):
        m = near & (name == n)
        if gain[m].sum() <= 0:
            continue
        u = np.unique(np.round(ex[name == n], 7))
        if len(u) > 1:
            spacing = max(spacing, float(np.median(np.diff(u))))
    return max(3.0 * gamma, min_window, min(3.0 * spacing, WINDOW_CAP))


def cmd_map(a, base, cwd):
    import pyazr
    with open_session(base, cwd) as s:
        ex, name, term, ev = point_terms(s, s.objective().x0)
        norms = [(d.name, float(d.norm)) for d in ev.data if abs(d.norm - 1.0) > a.norm_warn]
    levels = [(lv.label, lv.energy) for lv in pyazr.Project.open(base).levels() if lv.active]
    lo = np.floor(ex.min() / a.bin) * a.bin
    k = np.floor((ex - lo) / a.bin).astype(int)
    bins = []
    for b in np.unique(k):
        m = k == b
        e0 = lo + b * a.bin
        sets = {n: float((term[m & (name == n)] - 1).sum()) for n in np.unique(name[m])}
        bins.append({"lo": e0, "hi": e0 + a.bin, "centre": e0 + a.bin / 2, "points": int(m.sum()),
                     "excess": float((term[m] - 1).sum()), "sets": dict(sorted(sets.items(), key=lambda t: -t[1])[:3]),
                     "levels": [lb for lb, e in levels if e0 <= e < e0 + a.bin]})
    bins.sort(key=lambda r: -r["excess"])
    for n, v in norms:
        print(f"WARNING: data set {n} has norm {v:.3f}: screen only once every norm and channel scale is reasonable")
    print(f"objective {ev.objective:.6g}  data chi2 {ev.chi2:.6g}  N {len(term)}  excess {float((term - 1).sum()):.6g}")
    print(f"{'E_x bin (MeV)':>20s} {'points':>7s} {'excess':>12s}  levels / largest sets")
    for r in bins[:a.top]:
        print(f"{r['lo']:9.4f}-{r['hi']:<9.4f} {r['points']:7d} {r['excess']:12.4g}  {', '.join(r['levels']) or '-'}"
              f"  [{', '.join(f'{n} {v:.3g}' for n, v in r['sets'].items())}]")
    return {"command": "map", "base": base, "objective": ev.objective, "chi2": ev.chi2, "bin": a.bin,
            "norm_warnings": norms, "bins": bins}


def clear_of_levels(e_seed, energies):
    """The seed energy moved SEED_GAP away from every energy of `energies` it is closer to (at most a few moves)."""
    for _ in range(len(energies) + 1):
        near = [e for e in energies if abs(e_seed - e) < SEED_GAP * (1 - 1e-9)]
        if not near:
            break
        e = min(near, key=lambda v: abs(e_seed - v))
        e_seed = e + (SEED_GAP if e_seed >= e else -SEED_GAP)
    return e_seed


def seed_attempt(probe, cwd, workdir, tag, before, rows, gw, e_seed, theta2, a):
    """One attempt of a candidate from the probe project: the open channels seeded at theta2 x their Wigner widths
    `gw`, the seed SCORED before it is fitted and theta2 divided by --seed-shrink while its objective is above
    base x (1 + --seed-max-rise) (at most --seed-shrinks times); then the candidate alone is fitted and the end
    point re-scored.  Returns the attempt: theta2 used, start objective, shrinks, objective, moved, project."""
    import pyazr
    limit = a._base_objective + a.seed_max_rise * abs(a._base_objective)
    seedable = any(not c["fixed"] and gw.get((c["pair"], c["l"], round(2 * c["s"]))) for c in rows)
    out = {}
    shrinks = 0
    while True:
        p = pyazr.Project.open(probe)
        label = new_level(p, before).label
        for c in rows:
            w = gw.get((c["pair"], c["l"], round(2 * c["s"])))
            if not c["fixed"] and w:
                p.set_channel(label, c["pair"], c["l"], c["s"], width=theta2 * w)
            elif not c["fixed"]:  # no Wigner width (a beta pair): nothing to seed in units of theta^2
                p.set_channel(label, c["pair"], c["l"], c["s"], width=0.0, fixed=True)
        path = p.save(os.path.join(workdir, f"screen_{tag}.azr"))
        label = new_level(pyazr.Project.open(path), before).label
        with open_session(path, cwd) as s:
            f = s.objective()
            x0 = f.x0
            start = float(f(x0))
            if seedable and not start <= limit and shrinks < a.seed_shrinks:  # (a NaN start shrinks too)
                theta2, shrinks = theta2 / a.seed_shrink, shrinks + 1
                continue
            cols = level_columns(s, [label])
            ecol = [p_.free_index for p_ in s.parameters if p_.level_label == label and p_.kind == "energy"]
            extra = {c: (e_seed - a.energy_range, e_seed + a.energy_range) for c in ecol if c is not None}
            x, end, nfev, held = subset_fit(f, x0, cols, a.max_nfev, extra)
            fitted = os.path.join(workdir, f"screen_{tag}_fit.azr")
            try:
                obj, chi2 = save_and_rescore(s, x, fitted)
            except RuntimeError as e:  # an end point the project file cannot state (widths out of reach)
                obj, chi2, fitted, out = None, None, None, {"error": str(e)}
        return dict(out, theta2=theta2, start_objective=start, shrinks=shrinks, objective=obj, chi2=chi2, nfev=nfev,
                    held=held, moved=bool(end < start - 1e-9 * max(1.0, abs(start))), project=fitted)


def screen_one(task):
    """One candidate (a worker of `screen`): returns its row."""
    base, cwd, workdir, k, site, jp, e_seed, theta2, a = task
    import pyazr
    J, parity = jpi(jp)
    row = {"site": site, "jpi": jp, "seed_energy": e_seed, "seed_theta2": theta2, "seed_theta2_requested": theta2}
    try:
        p = pyazr.Project.open(base)
        pairs = thresholds(p)
        before = {i for lv in p.levels() for i in lv.ids}
        e_seed = clear_of_levels(e_seed, a._level_energies.get(jp, []))
        if e_seed != row["seed_energy"]:
            row["seed_moved_from"] = row["seed_energy"]
        row["seed_energy"] = e_seed
        chans = p.allowed_channels(J, parity, l_max=a.l_max)
        rows = []
        for c in chans:
            kind, thr = pairs[c["pair"]]
            free = kind != "photon" and e_seed > thr
            rows.append(dict(c, width=1.0 if free else 0.0, fixed=not free))
        has_group = any(lv.active and lv.jpi == jp for lv in p.levels())
        if has_group:  # the group's channel set: give only the channels it has
            group = {(c.pair, c.l, round(2 * c.s)) for lv in p.levels() if lv.jpi == jp for c in lv.channels}
            rows = [r for r in rows if (r["pair"], r["l"], round(2 * r["s"])) in group]
        p.add_level(J, parity, e_seed, rows, fixed=False)
        probe = p.save(os.path.join(workdir, f"screen_{k}_probe.azr"))
        label = new_level(pyazr.Project.open(probe), before).label
        with open_session(probe, cwd) as s:  # each open channel's Wigner width at the seed, by (pair key, l, 2s)
            table = {c.name: c.wigner_width for c in level_channels(s, s.objective().x0, label)}
            gw = {(r.pair_key, r.L, round(2 * r.S)): table.get(r.name) for r in s.parameters.of_level(label)
                  if r.kind == "width"}
        free = [(c, w) for c, w in ((c, gw.get((c["pair"], c["l"], round(2 * c["s"])))) for c in rows
                                    if not c["fixed"]) if w]  # the seeded channels and their Wigner widths (eV)
        tol = 1e-9 * max(1.0, abs(a._base_objective))
        tries = []
        for n in range(a.seed_retries + 1):  # a fit that ends at or above the base, or never moves: a smaller seed
            t = seed_attempt(probe, cwd, workdir, f"{k}_r{n}" if n else str(k), before, rows, gw, e_seed, theta2, a)
            tries.append(t)
            if not free or (t["objective"] is not None and a._base_objective - t["objective"] > tol and t["moved"]):
                break
            theta2 = t["theta2"] / a.seed_shrink
        if all(t["objective"] is None for t in tries):
            raise ValueError(tries[-1]["error"])
        best = min((t for t in tries if t["objective"] is not None), key=lambda t: t["objective"])
        fitted, obj, t2 = best["project"], best["objective"], best["theta2"]
        q = pyazr.Project.open(fitted)
        lv = new_level(q, before)
        with open_session(fitted, workdir) as s:
            ex, name, term, _ = point_terms(s, s.objective().x0)
            gamma = level_gamma(s, s.objective().x0, lv.label)
        gain_pts = a._base_terms - term
        half = window(lv.energy, gamma, ex, name, gain_pts, a.min_window)
        inside = np.abs(ex - lv.energy) <= half
        total = a._base_objective - obj
        top = np.argsort(-gain_pts)[:5]
        row.update(project=fitted, label=lv.label, energy=lv.energy, gamma_MeV=gamma, objective=obj,
                   chi2=best["chi2"], nfev=sum(t["nfev"] for t in tries), held=best["held"], total_gain=total,
                   window_halfwidth=half, window_gain=float(gain_pts[inside].sum()),
                   seed_theta2=t2, start_objective=best["start_objective"], seed_shrinks=best["shrinks"],
                   seed_gamma_MeV=sum(t2 * w for _, w in free) * 1e-6,
                   seed_channels=[{"pair": c["pair"], "l": c["l"], "s": c["s"], "theta2": t2, "wigner_width_eV": w,
                                   "width_eV": t2 * w} for c, w in free],
                   seeds_tried=[{k_: v for k_, v in t.items() if k_ not in ("project", "held", "chi2")}
                                for t in tries],
                   points=[{"set": str(name[i]), "E_x": float(ex[i]), "gain": float(gain_pts[i])} for i in top],
                   channels=[{"pair": c.pair, "l": c.l, "s": c.s, "width": c.width, "fixed": c.fixed}
                             for c in lv.channels])
        row["status"] = ("no open channel" if not free else "failed seed" if total <= tol else
                         "selected" if row["window_gain"] >= a.min_gain and
                         row["window_gain"] >= a.min_fraction * total else "rejected")
    except (pyazr.Error, KeyError, ValueError, StopIteration) as e:
        row.update(status="error", error=str(e))
    return row


def seed_fractions(text):
    """The theta^2 values of --seed-theta2, each capped at 1 (the Wigner limit) with a printed note."""
    out = []
    for w in (float(v) for v in text.split(",")):
        if not w > 0:
            raise ValueError(f"--seed-theta2 {w:g}: a seed fraction is positive")
        if w > 1.0:
            print(f"NOTE: --seed-theta2 {w:g} is above the Wigner limit; capped at theta^2 = 1")
            w = 1.0
        if w not in out:
            out.append(w)
    return out


def cmd_screen(a, base, cwd):
    import pyazr
    sites = []
    if a.at:
        sites = [float(e) for e in a.at.split(",")]
    elif a.from_:
        sites = [b["centre"] for b in json.load(open(a.from_))["bins"][:a.top]]
    else:
        raise ValueError("screen needs --at or --from map.json")
    if not a.jpi:
        raise ValueError("screen needs --jpi (e.g. 1/2+,3/2-)")
    if a.seed_shrink <= 1 or a.seed_shrinks < 0 or a.seed_retries < 0 or a.seed_max_rise < 0:
        raise ValueError("--seed-shrink > 1; --seed-shrinks, --seed-retries and --seed-max-rise >= 0")
    widths = seed_fractions(a.seed_theta2)
    a._level_energies = {}  # by J^pi: the energies in the project FILE(s) and the fit's current ones
    for path in {os.path.abspath(a.project), base}:
        for lv in pyazr.Project.open(path).levels():
            if lv.active:
                a._level_energies.setdefault(lv.jpi, []).append(lv.energy)
    with open_session(base, cwd) as s:
        f = s.objective()
        a._base_objective = float(f(f.x0))
        _, _, a._base_terms, _ = point_terms(s, f.x0)
        for c in s.dimensionless_widths(f.x0):
            a._level_energies.setdefault(c.jpi, []).append(c.level_energy)
    tasks, k = [], 0
    for site in sites:
        for jp in a.jpi.split(","):
            for e in (site - a.bin / 4, site + a.bin / 4):
                for w in widths:
                    tasks.append((base, cwd, a.workdir, k, site, jp, e, w, a))
                    k += 1
    if a.jobs > 1:
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(a.jobs) as pool:
            rows = pool.map(screen_one, tasks)
    else:
        rows = [screen_one(t) for t in tasks]
    print(f"base objective {a._base_objective:.6g}; {len(rows)} candidates; seed = theta^2 x Wigner width per open "
          f"channel, 'seed G' their sum (MeV); 'tries' = fits/shrinks before the fit")
    print(f"{'site':>8s} {'J^pi':>5s} {'seed E':>9s} {'theta^2':>8s} {'seed G':>9s} {'tries':>5s} {'E':>9s} "
          f"{'Gamma':>9s} {'window':>7s} {'win gain':>10s} {'total':>10s}  status")
    for r in rows:
        if r["status"] == "error":
            print(f"{r['site']:8.4f} {r['jpi']:>5s} {r['seed_energy']:9.4f}  error: {r['error']}")
            continue
        tries = f"{len(r['seeds_tried'])}/{sum(t['shrinks'] for t in r['seeds_tried'])}"
        print(f"{r['site']:8.4f} {r['jpi']:>5s} {r['seed_energy']:9.4f} {r['seed_theta2']:8.2g} "
              f"{r['seed_gamma_MeV']:9.3g} {tries:>5s} {r['energy']:9.4f} {r['gamma_MeV']:9.3g} "
              f"{r['window_halfwidth']:7.3f} {r['window_gain']:10.4g} {r['total_gain']:10.4g}  {r['status']}")
    for r in rows:
        if "seed_moved_from" in r:
            print(f"NOTE: {r['jpi']} seed {r['seed_moved_from']:.4f} moved to {r['seed_energy']:.4f} MeV: within "
                  f"{SEED_GAP * 1e3:g} keV of a {r['jpi']} level (project file or current fit)")
    n_failed = sum(r["status"] == "failed seed" for r in rows)
    if n_failed:
        print(f"{n_failed} failed seed(s): seed failure, NOT DECIDED (the fit ended at or above the base after "
              f"{a.seed_retries} smaller seed(s)); not a rejection -- try other --seed-theta2 or a larger --max-nfev")
    best = {}
    for r in rows:  # the best seed of each (site, J^pi)
        key = (r["site"], r["jpi"])
        if r["status"] == "selected" and (key not in best or r["window_gain"] > best[key]["window_gain"]):
            best[key] = r
    return {"command": "screen", "base": base, "base_objective": a._base_objective, "candidates": rows,
            "selected": sorted(best.values(), key=lambda r: -r["window_gain"]),
            "failed_seeds": [r for r in rows if r["status"] == "failed seed"]}


def released(project, energies, release):
    """Labels of the active levels within +-release MeV of any of `energies`."""
    return [lv.label for lv in project.levels() if lv.active and any(abs(lv.energy - e) <= release for e in energies)]


def local_fit(path, cwd, labels, out_path, max_nfev):
    """Free the levels `labels` of the project at `path`, fit, save to out_path; (objective, chi2, nfev, held)."""
    with open_session(path, cwd) as s:
        f = s.objective()
        x, _, nfev, held = subset_fit(f, f.x0, level_columns(s, labels), max_nfev)
        obj, chi2 = save_and_rescore(s, x, out_path)
    return obj, chi2, nfev, held


def cmd_joint(a, base, cwd):
    import pyazr
    if a.from_:
        sel = json.load(open(a.from_))["selected"]
        adds = [(r["jpi"], r["energy"], r["channels"]) for r in sel]
    elif a.add:
        adds = [(t.split(":")[0], float(t.split(":")[1]), "allowed") for t in a.add.split(",")]
    else:
        raise ValueError("joint needs --from screen.json or --add")
    if not adds:
        raise ValueError("no candidate to add")
    p = pyazr.Project.open(base)
    before = {i for lv in p.levels() for i in lv.ids}
    rel = released(p, [e for _, e, _ in adds], a.release)
    for jp, e, chans in adds:
        J, parity = jpi(jp)
        if chans != "allowed":
            chans = [dict(c, fixed=bool(c["fixed"])) for c in chans]
        p.add_level(J, parity, e, chans, fixed=False)
    path = p.save(os.path.join(a.workdir, "joint_start.azr"))
    new = [lv.label for lv in pyazr.Project.open(path).levels() if not set(lv.ids) & before]
    out = os.path.join(a.workdir, "joint.azr")
    obj, chi2, nfev, held = local_fit(path, cwd, new + rel, out, a.max_nfev)
    cobj, cchi2, cnfev, cheld = local_fit(base, cwd, rel, os.path.join(a.workdir, "control.azr"), a.max_nfev)
    q = pyazr.Project.open(out)
    with open_session(out, a.workdir) as s:
        x = s.objective().x0
        levels = [{"label": lv.label, "jpi": lv.jpi, "energy": lv.energy, "gamma_MeV": level_gamma(s, x, lv.label)}
                  for lv in q.levels() if not set(lv.ids) & before]
    print(f"released {len(rel)} existing levels within +-{a.release} MeV: {', '.join(rel) or '-'}")
    print(f"control (no new level)  objective {cobj:.8g}  nfev {cnfev}")
    print(f"joint ({len(new)} new levels)   objective {obj:.8g}  nfev {nfev}")
    print(f"gain of the new levels over the control: {cobj - obj:.6g}")
    for lv in levels:
        print(f"  {lv['label']:24s} E {lv['energy']:.5f} MeV  Gamma {lv['gamma_MeV']:.4g} MeV")
    return {"command": "joint", "base": base, "project": out, "objective": obj, "chi2": chi2, "nfev": nfev,
            "held": held, "control": {"project": os.path.join(a.workdir, "control.azr"), "objective": cobj,
                                      "chi2": cchi2, "nfev": cnfev, "held": cheld},
            "gain_over_control": cobj - obj, "released": rel, "new_levels": levels}


def cmd_prune(a, base, cwd):
    import pyazr
    if a.from_:
        j = json.load(open(a.from_))
        base, labels = j["project"], [lv["label"] for lv in j["new_levels"]]
        cwd = os.path.dirname(base)  # written by Session.save_fit
    elif a.levels:
        labels = a.levels.split(",")
    else:
        raise ValueError("prune needs --from joint.json or --levels")
    p = pyazr.Project.open(base)
    by_label = {lv.label: lv for lv in p.levels()}
    rows = []
    for k, label in enumerate(labels):
        e = by_label[label].energy
        rel = [lb for lb in released(p, [e], a.release) if lb != label]
        cobj, *_ = local_fit(base, cwd, rel, os.path.join(a.workdir, f"prune_{k}_control.azr"), a.max_nfev)
        q = pyazr.Project.open(base)
        q.remove_level(label)
        path = q.save(os.path.join(a.workdir, f"prune_{k}_start.azr"))
        obj, *_ = local_fit(path, cwd, rel, os.path.join(a.workdir, f"prune_{k}.azr"), a.max_nfev)
        cost = obj - cobj
        verdict = "not decided" if a.noise and abs(cost) < a.noise else ("keep" if cost > 0 else "drop")
        rows.append({"label": label, "energy": e, "control_objective": cobj, "removed_objective": obj, "cost": cost,
                     "verdict": verdict})
        print(f"{label:24s} removal cost {cost:12.6g}  {verdict}")
    return {"command": "prune", "project": base, "noise": a.noise, "removals": rows}


def cmd_score(a, base, cwd):
    with open_session(base, cwd) as s:
        f = s.objective()
        obj, chi2 = float(f(f.x0)), float(s.evaluate(f.x0).chi2)
    print(f"objective {obj:.10g}  data chi2 {chi2:.10g}")
    return {"command": "score", "project": base, "objective": obj, "chi2": chi2}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("project", help="the fitted base project")
    ap.add_argument("command", choices=["map", "screen", "joint", "prune", "score"])
    ap.add_argument("--sav", help="load this parameter file and write it into a copy of the base first")
    ap.add_argument("--x-json", help="write this fit ('x') into a copy of the base first")
    ap.add_argument("--workdir", default="level_screen", help="where the variant projects are written")
    ap.add_argument("--out", help="JSON result")
    ap.add_argument("--bin", type=float, default=0.1, help="E_x bin of map; seeds of screen at centre -+ bin/4 (MeV)")
    ap.add_argument("--top", type=int, default=10, help="bins listed by map; sites taken from --from map.json")
    ap.add_argument("--norm-warn", type=float, default=0.3, help="map: warn when |norm - 1| exceeds this")
    ap.add_argument("--from", dest="from_", help="the JSON of the previous stage")
    ap.add_argument("--at", help="screen: site energies E_x (MeV), comma separated")
    ap.add_argument("--jpi", help="screen: J^pi of the candidates, comma separated (e.g. 1/2+,3/2-)")
    ap.add_argument("--l-max", type=int, default=2, help="screen: highest l of a new J^pi group's channels")
    ap.add_argument("--seed-theta2", default="0.005,0.1", help="screen: seed widths, fractions theta^2 of each open "
                    "channel's Wigner width (a value above 1 is capped at 1)")
    ap.add_argument("--seed-max-rise", type=float, default=1.0, help="screen: a seed whose objective before the fit "
                    "exceeds base x (1 + this) is shrunk first (default 1: more than twice the base)")
    ap.add_argument("--seed-shrink", type=float, default=10.0, help="screen: factor by which theta^2 is divided at "
                    "each shrink or retry (default 10)")
    ap.add_argument("--seed-shrinks", type=int, default=3, help="screen: most shrinks before a fit (0: no pre-score "
                    "shrink; default 3)")
    ap.add_argument("--seed-retries", type=int, default=2, help="screen: most refits with a smaller seed after a "
                    "fit that ended at or above the base or never moved (0: none; default 2)")
    ap.add_argument("--energy-range", type=float, default=0.25, help="screen: the candidate stays within this of its "
                    "seed (MeV)")
    ap.add_argument("--min-window", type=float, default=0.05, help="smallest half-width of the data window (MeV)")
    ap.add_argument("--min-gain", type=float, default=25.0, help="screen: least window gain to select")
    ap.add_argument("--min-fraction", type=float, default=0.5, help="screen: least window share of the total gain")
    ap.add_argument("--add", help="joint: candidates 'J^pi:E_x,...' with the allowed channels (widths 0, fixed)")
    ap.add_argument("--release", type=float, default=0.25, help="joint, prune: existing levels within this many MeV "
                    "are released")
    ap.add_argument("--levels", help="prune: labels of the levels to test, comma separated")
    ap.add_argument("--noise", type=float, default=0.0, help="prune: polish noise; a smaller cost is 'not decided'")
    ap.add_argument("--max-nfev", type=int, default=100, help="evaluations of each fit (equal for test and control)")
    ap.add_argument("--jobs", type=int, default=1, help="screen: candidates fitted in parallel (one session each)")
    a = ap.parse_args(argv)
    import pyazr
    os.makedirs(a.workdir, exist_ok=True)
    a.workdir = os.path.abspath(a.workdir)
    cwd = os.path.dirname(os.path.abspath(a.project))
    base = os.path.abspath(a.project)
    try:
        if a.x_json or a.sav:
            with pyazr.Session(base, parameter_file=a.sav, cwd=cwd) as s:
                x = s.objective().x0
                if a.x_json:
                    with open(a.x_json) as fh:
                        x = np.asarray(json.load(fh)["x"], float)
                base = os.path.join(a.workdir, "base_fit.azr")
                s.save_fit(base, x, param_sav=False)
            cwd = a.workdir
        result = {"map": cmd_map, "screen": cmd_screen, "joint": cmd_joint, "prune": cmd_prune,
                  "score": cmd_score}[a.command](a, base, cwd)
    except ValueError as e:
        print(f"level_screen: {e}", file=sys.stderr)
        return 2
    except pyazr.Error as e:
        print(f"level_screen: the base project: {e}", file=sys.stderr)
        return 3
    if a.out:
        with open(a.out, "w") as fh:
            json.dump(result, fh, indent=1, default=float)
    return 0


if __name__ == "__main__":
    sys.exit(main())
