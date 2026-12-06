"""rmfit.aaa (2026-12-05): the model-free AAA level finder.  Runs under either backend.

  (a) engine-free, synthetic: six detector curves over 10-11 MeV with two Breit-Wigner levels (10.30 MeV 40 keV,
      10.70 MeV 120 keV) on a smooth background, different interference per curve, 2 % noise: both levels are found as
      consensus poles with their energies and widths; smooth curves alone give no pole; windows() splits the data range;
      match_levels pairs a pole with a model level and leaves the other "not in the model"; format_md says so.
  (b) the CLI on a finished 13N run (stored output on pyazr 2, `AZURE2 calculate` of a copy on pyazr 3):
      `python3 -m rmfit.aaa` writes AAA.md + aaa.json; `python3 -m rmfit.review` carries the AAA section, --no-aaa drops it.
  (c) through the campaign CLI: `rmfit <dir> init` on the 13N model, then `rmfit <dir> aaa` writes <dir>/AAA.md and logs.
Seconds for (a); (b) and (c) a minute or two."""
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
from rmfit import aaa  # noqa: E402

FAILS = []


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + (f"  -- {info}" if info and not ok else ""))
    if not ok:
        FAILS.append(name)


class Table:
    """The PointTable fields rmfit.aaa reads, without the engine backend."""

    def __init__(self, curves):
        ex, y, s, fit, key, name, ang = [], [], [], [], [], [], []
        for k, (E, Y, S, F, a) in enumerate(curves):
            ex += list(E); y += list(Y); s += list(S); fit += list(F)
            key += [k + 1] * len(E); name += [f"set{k + 1}"] * len(E); ang += [a] * len(E)
        self.ex, self.data, self.err, self.fit = map(np.asarray, (ex, y, s, fit))
        self.key, self.name, self.ang = np.asarray(key), np.asarray(name), np.asarray(ang, float)
        self.norm = np.ones(self.ex.size)

    def curves(self, min_points=1):
        out = []
        for k in np.unique(self.key):
            idx = np.flatnonzero(self.key == k)
            idx = idx[np.argsort(self.ex[idx], kind="stable")]
            if idx.size >= min_points:
                out.append((int(k), float(self.ang[idx[0]]), idx))
        return out


def synthetic(levels, n=150, seed=1):
    rng = np.random.default_rng(seed)
    E = np.linspace(10.0, 10.999, n)
    curves = []
    for c in range(6):
        A = (0.8 + 0.1 * c) + 0.05 * (E - 10.5)
        for i, (er, g) in enumerate(levels):
            ph = np.exp(1j * (0.4 * c + 1.1 * i))
            A = A + ph * (0.3 + 0.05 * c) * (g / 2) / (er - E - 1j * g / 2)
        y = np.abs(A) ** 2
        s = 0.02 * y
        curves.append((E, y + rng.normal(0, s), s, y, 30.0 + 20 * c))
    return Table(curves)


def part_a():
    tab = synthetic([(10.30, 0.040), (10.70, 0.120)])
    ps, nc = aaa.window_poles(tab, 10.0, 11.0, rng=np.random.default_rng(0))
    check("(a) all six curves used", nc == 6, str(nc))
    near = lambda e0, g0: [p for p in ps if abs(p.energy - e0) < 0.02 and 0.5 < p.gamma / g0 < 2]
    check("(a) 10.30 MeV 40 keV found (consensus)", len(near(10.30, 0.040)) == 1, [(round(p.energy, 4), round(p.gamma, 4), p.ncurves) for p in ps])
    check("(a) 10.70 MeV 120 keV found (consensus)", len(near(10.70, 0.120)) == 1, [(round(p.energy, 4), round(p.gamma, 4), p.ncurves) for p in ps])
    check("(a) no other pole", len(ps) == 2, [(round(p.energy, 4), round(p.gamma, 4)) for p in ps])
    flat, _ = aaa.window_poles(synthetic([]), 10.0, 11.0, rng=np.random.default_rng(0))
    check("(a) smooth curves only: no pole", len(flat) == 0, [(round(p.energy, 4), round(p.gamma, 4)) for p in flat])
    check("(a) windows: 1-MeV pieces, a short last piece joins the one before",
          aaa.windows(9.2, 16.43) == [(9.0, 10.0), (10.0, 11.0), (11.0, 12.0), (12.0, 13.0), (13.0, 14.0), (14.0, 15.0), (15.0, 16.43 + 1e-9)],
          aaa.windows(9.2, 16.43))
    res = aaa.scan(tab)
    aaa.match_levels(res["poles"], [("1/2+ 10.3", 10.302, 0.045), ("bg 20.0", 20.0, 5.0)])
    um = aaa.unmatched(res["poles"])
    check("(a) match_levels: 10.30 matched (width agrees), 10.70 not in the model",
          len(um) == 1 and abs(um[0].energy - 10.70) < 0.02 and any(p.match == "1/2+ 10.3" and p.width_ok for p in res["poles"]),
          [(p.energy, p.match, p.width_ok) for p in res["poles"]])
    md = "\n".join(aaa.format_md(res))
    check("(a) format_md marks the unmatched pole", "**not in the model**" in md and "1 of 2 poles" in md, md[-300:])
    js = json.loads(json.dumps(aaa.to_json(res)))
    check("(a) to_json round-trips", len(js["poles"]) == 2 and js["poles"][0]["window"][0] == 10.0 and abs(js["poles"][0]["window"][1] - 10.999) < 1e-6, str(js)[:200])


def finished_13n_run(src, root):
    """A directory holding a finished 13N run: the stored output (pyazr 2), or `AZURE2 calculate` of a copy (pyazr 3)."""
    from rmfit.backend import PYAZR3
    fx = os.path.join(src, "tests", "13N")
    d = tempfile.mkdtemp(prefix="rmfit_aaa_run_")
    shutil.copy(os.path.join(fx, "13N.azr"), d)
    shutil.copytree(os.path.join(fx, "data"), os.path.join(d, "data"))
    if not PYAZR3:
        shutil.copytree(os.path.join(fx, "output"), os.path.join(d, "output"))
        os.makedirs(os.path.join(d, "checks"))
        return d
    exe = os.environ.get("AZURE2_BIN") or next((p for p in (os.path.join(root, "build", "src", "AZURE2"), os.path.join(root, "bin", "AZURE2"))
                                                if os.path.isfile(p)), None)
    if exe is None:
        return None
    for sub in ("output", "checks"):
        os.makedirs(os.path.join(d, sub))
    r = subprocess.run([exe, "calculate", "13N.azr"], cwd=d, stdin=subprocess.DEVNULL, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("AZURE2 calculate failed on the 13N copy:\n" + (r.stdout + r.stderr)[-1500:])
    return d


def run(args, cwd=None):
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([ROOT] + [p for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p]))
    return subprocess.run([sys.executable, "-m"] + args, capture_output=True, text=True, env=env, cwd=cwd or tempfile.gettempdir())


def part_b(src, root):
    d = finished_13n_run(src, root)
    if d is None:
        print("  skip (b): no AZURE2 binary for the pyazr 3 run")
        return
    out = os.path.join(d, "aaa_out")
    r = run(["rmfit.aaa", os.path.join(d, "13N.azr"), "--out", out])
    check("(b) python3 -m rmfit.aaa exits 0", r.returncode == 0, (r.stdout + r.stderr)[-800:])
    ok = os.path.exists(os.path.join(out, "AAA.md")) and os.path.exists(os.path.join(out, "aaa.json"))
    check("(b) AAA.md and aaa.json written", ok)
    if ok:
        js = json.load(open(os.path.join(out, "aaa.json")))
        check("(b) aaa.json has windows and poles", isinstance(js.get("windows"), list) and isinstance(js.get("poles"), list) and js["windows"], str(js)[:300])
        print("     13N: " + r.stdout.strip().splitlines()[-1] if r.stdout.strip() else "")
    rv = os.path.join(d, "rv"); rv2 = os.path.join(d, "rv2")
    r1 = run(["rmfit.review", os.path.join(d, "13N.azr"), "--out", rv, "--figures", "0"])
    r2 = run(["rmfit.review", os.path.join(d, "13N.azr"), "--out", rv2, "--figures", "0", "--no-aaa"])
    t1 = open(os.path.join(rv, "REVIEW.md")).read() if os.path.exists(os.path.join(rv, "REVIEW.md")) else ""
    t2 = open(os.path.join(rv2, "REVIEW.md")).read() if os.path.exists(os.path.join(rv2, "REVIEW.md")) else ""
    check("(b) review carries the AAA section", r1.returncode == 0 and "## AAA poles (model-free level finder)" in t1, (r1.stdout + r1.stderr)[-600:])
    check("(b) review --no-aaa drops it", r2.returncode == 0 and t2 and "AAA poles" not in t2, (r2.stdout + r2.stderr)[-600:])


def part_c(src):
    from rmfit.backend import AzrModel
    tmp = tempfile.mkdtemp(prefix="rmfit_aaa_camp_")
    shutil.copytree(os.path.join(src, "tests", "13N", "data"), os.path.join(tmp, "data"))
    os.makedirs(os.path.join(tmp, "output"))
    mdl = AzrModel.from_file(os.path.join(src, "tests", "13N", "13N.azr"))
    mdl.set_output_dir(os.path.join(tmp, "output"))
    base = mdl.write(os.path.join(tmp, "13N.azr"))
    camp = os.path.join(tmp, "camp")
    r = run(["rmfit.cli", camp, "init", "--base", base, "--nshards", "2", "--flags", "{}", "--zero-open-ok", "13N test fixture: two closed-in-practice channels left at zero on purpose"])
    check("(c) rmfit <dir> init", r.returncode == 0, (r.stdout + r.stderr)[-800:])
    if r.returncode != 0:
        return
    r = run(["rmfit.cli", camp, "aaa", "--boot", "10"])
    check("(c) rmfit <dir> aaa exits 0", r.returncode == 0, (r.stdout + r.stderr)[-800:])
    check("(c) <dir>/AAA.md and aaa.json written", os.path.exists(os.path.join(camp, "AAA.md")) and os.path.exists(os.path.join(camp, "aaa.json")))
    log = open(os.path.join(camp, "campaign.log")).read() if os.path.exists(os.path.join(camp, "campaign.log")) else ""
    check("(c) the campaign log has the aaa line", "aaa: " in log, log[-400:])
    r = run(["rmfit.cli", camp, "levelscan", "--aaa", "--top", "0"])      # the AAA source inside the scan, no template screen
    log = open(os.path.join(camp, "campaign.log")).read() if os.path.exists(os.path.join(camp, "campaign.log")) else ""
    check("(c) levelscan --aaa runs the finder inside the scan", r.returncode == 0 and "with no model level" in log,
          (r.stdout + r.stderr)[-600:] + log[-400:])


def main():
    part_a()
    try:
        from rmfit import AZURE2_ROOT
        from rmfit.backend import PYAZR3  # noqa: F401  (raises when no engine imports)
        sys.path.insert(0, HERE)
        from _fixtures import AZURE2_SRC
    except Exception as err:
        print(f"  skip (b), (c): no engine ({err})")
        AZURE2_SRC = None
    if AZURE2_SRC:
        part_b(AZURE2_SRC, AZURE2_ROOT)
        part_c(AZURE2_SRC)
    print("FAILED: " + "; ".join(FAILS) if FAILS else "ALL OK")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
