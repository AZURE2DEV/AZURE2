"""rmfit review sin-jacobian (2026-12-05): angular distributions whose values still carry a sin(theta) factor (counts per
theta bin, or d(sigma)/d(theta), digitized as d(sigma)/d(Omega)).  Engine-free: synthetic point tables.

  (a) data = fit x sin(theta) x scale (+ noise): MEDIUM sin-jacobian, naming the data set;
  (b) data = fit x scale: nothing;
  (c) a capture-like distribution (fit ~ sin^2 theta, vanishing at 0 and 180 deg) with data that follow it: nothing --
      the case that makes a data-only test impossible;
  (d) the same with the Jacobian left in (data ~ sin^3 theta): MEDIUM;
  (e) distributions over a narrow angular range near 90 deg (sin theta ~ flat) and analyzing powers are not tested;
  (f) the whole review runs with the check in it (Review.run) and writes its section.
Why: a sin(theta) Jacobian left in digitized angular data distorted a fit for weeks and was found by hand; the history is
in DESIGN.md (2026-12-05)."""
import os
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit import review as rv  # noqa: E402

fails = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        fails.append(msg)


def table(sets):
    """sets: [(name, key, energies, angles, fit(theta) callable, data(theta, fit) callable, rel_err)]"""
    cols = {k: [] for k in ("key", "name", "ecm", "ex", "ang", "fit", "data", "err", "norm")}
    rng = np.random.default_rng(1)
    for name, key, energies, angles, fit, data, rel in sets:
        for e in energies:
            a = np.asarray(angles, float)
            f = fit(a, e)
            d = data(a, f)
            err = rel * np.abs(d) + 1e-3 * np.max(np.abs(d))
            d = d + rng.normal(0.0, 1.0, a.size) * err
            n = a.size
            cols["key"].append(np.full(n, key)); cols["name"].append(np.array([name] * n, dtype=object))
            cols["ecm"].append(np.full(n, e)); cols["ex"].append(np.full(n, e + 7.0)); cols["ang"].append(a)
            cols["fit"].append(f); cols["data"].append(d); cols["err"].append(err); cols["norm"].append(np.ones(n))
    return rv.PointTable(**{k: np.concatenate(v) for k, v in cols.items()})


class Segs:
    def __init__(self, obs):
        self.obs = obs

    def by_key(self, k):
        return SimpleNamespace(key=k, observable=self.obs.get(k, "differential"), vary_norm=False, norm_error=0.0,
                               entrance_key=1, exit_key=1, norm_group=None, covariance=None, active=True, folded=False,
                               differential=True)

    def __iter__(self):
        return iter([self.by_key(k) for k in (1, 2, 3, 4, 5)])


def flags(tab, obs=None):
    r = rv.Review(tab, [], Segs(obs or {}))
    r.sin_jacobian()
    return [f for f in r.findings if f.code == "sin-jacobian"], r


def main():
    ang = np.arange(10.0, 171.0, 10.0)
    el = lambda a, e: 1.0 + 0.6 * np.cos(np.radians(a)) + 0.8 * np.cos(np.radians(a)) ** 2       # an elastic-like shape
    cap = lambda a, e: np.sin(np.radians(a)) ** 2 * (1.0 + 0.3 * np.cos(np.radians(a)))            # E1-like capture
    sinf = lambda a, f: 3.0 * f * np.sin(np.radians(a))
    plain = lambda a, f: 3.0 * f
    E = [2.0, 2.5, 3.0]

    f, _ = flags(table([("jac_set", 1, E, ang, el, sinf, 0.03)]))
    check(len(f) == 1 and f[0].severity == "MEDIUM" and "jac_set" in f[0].message, f"(a) data x sin(theta): one MEDIUM ({[x.message[:90] for x in f]})")
    f, _ = flags(table([("good_set", 1, E, ang, el, plain, 0.03)]))
    check(f == [], f"(b) data = fit x scale: nothing ({[x.message[:90] for x in f]})")
    f, _ = flags(table([("capture", 2, E, ang, cap, plain, 0.05)]))
    check(f == [], f"(c) capture sin^2 shape followed by the data: nothing ({[x.message[:90] for x in f]})")
    f, _ = flags(table([("capture_jac", 2, E, ang, cap, sinf, 0.05)]))
    check(len(f) == 1 and "capture_jac" in f[0].message, f"(d) capture data with the Jacobian left in: MEDIUM ({[x.message[:90] for x in f]})")
    f, _ = flags(table([("narrow", 3, E, np.arange(70.0, 111.0, 5.0), el, sinf, 0.03)]))
    check(f == [], "(e) a distribution near 90 deg only (sin flat): not tested")
    f, _ = flags(table([("ay_set", 4, E, ang, el, sinf, 0.03)]), obs={4: rv.RATIO_OBS_SKIP[0]})
    check(f == [], "(e) analyzing powers are not tested")
    f, _ = flags(table([("few", 5, E, ang[::5], el, sinf, 0.03)]))
    check(f == [], "(e) fewer than the minimum angles per distribution: not tested")
    # (f) the whole review, two sets, one with the factor: one flag, the section lists both
    tab = table([("jac_set", 1, E, ang, el, sinf, 0.03), ("good_set", 2, E, ang, el, plain, 0.03)])
    r = rv.Review(tab, [], Segs({})).run()
    fl = [x for x in r.findings if x.code == "sin-jacobian"]
    sec = dict(r.sections).get("sin(theta) factor in angular distributions", [])
    check(len(fl) == 1 and "jac_set" in fl[0].message, "(f) Review.run flags the set with the factor only")
    check(any("good_set" in ln for ln in sec) and any("jac_set" in ln for ln in sec), "(f) the section lists both sets")
    out = os.path.join(tempfile.mkdtemp(prefix="rmfit_sinj_"), "REVIEW.md")
    r.write(out)
    txt = open(out).read()
    check("sin-jacobian" in txt and "## sin(theta) factor in angular distributions" in txt, "(f) REVIEW.md carries the flag and the section")
    print("FAILED: " + "; ".join(fails) if fails else "ALL OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
