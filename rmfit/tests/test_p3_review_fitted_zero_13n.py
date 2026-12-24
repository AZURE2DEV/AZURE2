#!/usr/bin/env python3
"""The excess map's open channels at width 0 come from the FIT, not from the .azr's seeds (2026-12-18).  Before,
review.zero_open_channels read the .azr's <levels> only: on a campaign it named 15 channels that were nonzero in the fit's
parameter file, at unfitted level energies (one landed in another 200 keV window).
On a copy of 13N with the 7/2- 20 MeV level switched on through its photon channel (proton channel at width 0):
  (a) seeds: the proton channel is listed, at 20 MeV
  (b) --param with that channel at a nonzero value: not listed; the level's energy is the file's
  (c) --param with the channel still 0 and the level moved: listed at the FITTED energy
  (d) a level with every width exactly 0 (switched off) is not listed (rows from the engine)
  (e) parameters.out levels (fitted G and energies): G = 0 listed, G > 0 not, a switched-off level not
  (f) Evaluator.channel_rows (SingleSession and Sharded) = the session rows; the review CLI takes --param
  (g) that channel, far above the data (like a background pole), gets its own row "OUTSIDE every data window" and a
      zero-open-outside finding: the windows of the map can never name it (2026-12-19: a campaign had 66 on background poles)
  (h) with --param and no AZUREOut files the review evaluates the model itself (compute_output), into its own directory
Run: python3 rmfit/tests/test_p3_review_fitted_zero_13n.py   (about a minute)"""
import os, sys, tempfile, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("AZURE2_ROOT", os.path.normpath(os.path.join(HERE, "..", ".."))))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test (parameter files are applied through a pyazr 3 session)")
    sys.exit(77)

fails = 0
def check(name, ok, info=""):
    global fails
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  {info}"))
    fails += 0 if ok else 1


def main():
    import pyazr
    from pyazr import Project
    from _fixtures import copy_13n
    from rmfit import review as rv
    from rmfit.review import Level
    from rmfit.bgpoles import engine_channel_rows
    from rmfit.engine import SingleSession, Sharded

    azr = copy_13n()
    work = os.path.dirname(azr)
    p = Project.open(azr)
    lv = [l for l in p.levels() if l.jpi == "7/2-"][0]
    p.set_channel(lv, 2, 3, 0.5, width=1.0)                 # the photon channel switches the level on
    p.save()

    def mine(z):
        return [q for q in (z or []) if q[0] == "7/2-" and q[2] == 1]

    a = mine(rv.zero_open_channels(azr))
    check("(a) seeds: the 7/2- proton channel at width 0 is listed at 20 MeV", len(a) == 1 and abs(a[0][1] - 20.0) < 1e-9, a)

    s = pyazr.Session(azr, cwd=work)
    P = s.parameters
    w = [q for q in P.of_kind("width") if q.jpi == "7/2-" and q.pair_key == 1][0]
    e = [q for q in P.of_kind("energy") if q.jpi == "7/2-"][0]
    x = s.parameters.x0.copy()
    s.close()

    def param_file(width, energy):
        path = tempfile.mktemp(suffix=".sav", dir=work)
        P.write(path, x)
        txt = open(path).read().splitlines()
        out = []
        for ln in txt:
            t = ln.split()
            if t and t[0] == w.name:
                ln = f"{w.name:>28s} {width: .16e} {0.0: .7e}"
            elif t and t[0] == e.name:
                ln = f"{e.name:>28s} {energy: .16e} {0.0: .7e}"
            out.append(ln)
        open(path, "w").write("\n".join(out) + "\n")
        return path

    pf1 = param_file(0.3, 19.5)
    b = mine(rv.zero_open_channels(azr, pf1))
    lb = [l for l in rv.levels_from_azr(azr, pf1) if l.jpi == "7/2-"]
    check("(b) --param, channel nonzero in the fit: not listed", b == [], b)
    check("(b) ... and the level's energy is the file's", len(lb) == 1 and abs(lb[0].energy - 19.5) < 1e-6, [l.energy for l in lb])

    pf0 = param_file(0.0, 19.5)
    c = mine(rv.zero_open_channels(azr, pf0))
    check("(c) --param, channel 0 in the fit: listed at the fitted energy", len(c) == 1 and abs(c[0][1] - 19.5) < 1e-6, c)

    rows = [("1/2+", 5.0, 1, 0, 0.5, 0.0, 1e6, False, True), ("1/2+", 5.0, 2, 1, 0.5, 0.0, None, True, True),
            ("3/2+", 6.0, 1, 2, 0.5, 0.0, 1e6, False, True), ("3/2+", 6.0, 2, 1, 0.5, 3.0, None, True, False)]
    d = rv.zero_open_from_rows(rows)
    check("(d) rows: a switched-off level is not listed, a live level's zero channel is", [q[0] for q in d] == ["3/2+"], d)

    levels = [Level(jpi="7/2-", energy=19.5, gamma_mev=1e-6, channels=[(1, 3, 0.5, 0.0), (2, "E1", 0.5, 1e-6)]),
              Level(jpi="7/2+", energy=20.0, gamma_mev=0.0, channels=[(1, 4, 0.5, 0.0), (2, "M1", 0.5, 0.0)]),
              Level(jpi="5/2+", energy=3.5453, gamma_mev=0.049, channels=[(1, 2, 0.5, 0.049), (2, "E1", 0.5, 0.0)])]
    z = rv.zero_open_from_levels(azr, levels)
    check("(e) parameters.out levels: only the live level's zero particle channel",
          [(q[0], q[2], q[3]) for q in z] == [("7/2-", 1, 3)] and abs(z[0][1] - 19.5) < 1e-9, z)

    s = pyazr.Session(azr, cwd=work)
    ref = engine_channel_rows(s)
    s.close()
    with SingleSession(azr, cwd=work, flags={}, name="rows") as ev:
        r1 = ev.channel_rows(ev.x0)
        os.makedirs(os.path.join(work, "output"), exist_ok=True)
        ev.write_output_files(ev.x0)              # AZUREOut_*.out for the CLI review below
    H = Sharded(azr, tempfile.mkdtemp(prefix="rmfit_rows_sh_"), nshards=2, flags={})
    try:
        r2 = H.channel_rows(H.x0)
    finally:
        H.close()
    same = lambda A, B: len(A) == len(B) and all(a[:5] == b[:5] and abs(a[5] - b[5]) <= 1e-9 * max(1.0, abs(b[5])) for a, b in zip(A, B))
    check("(f) SingleSession.channel_rows = the session's rows", same(r1, ref), (len(r1), len(ref)))
    check("(f) Sharded.channel_rows = the session's rows", same(r2, ref), (len(r2), len(ref)))

    out = tempfile.mkdtemp(prefix="rmfit_rev_param_")
    run_env = dict(os.environ, PYTHONPATH=os.pathsep.join([os.path.normpath(os.path.join(HERE, "..", "..")), os.environ.get("PYTHONPATH", "")]))
    run = subprocess.run([sys.executable, "-m", "rmfit.review", azr, "--param", pf0, "--out", out, "--figures", "0", "--no-aaa"],
                         capture_output=True, text=True, cwd=work, env=run_env)
    rep = open(os.path.join(out, "REVIEW.md")).read() if os.path.exists(os.path.join(out, "REVIEW.md")) else ""
    check("(f) CLI --param: REVIEW.md names the parameter file as the level source", run.returncode == 0 and pf0 in rep,
          (run.returncode, run.stderr[-800:]))
    # (g) a zero channel far above the data (like a background pole) is named in its own row and as a finding (2026-12-19)
    far = [ln for ln in rep.splitlines() if ln.startswith("Open channels at width 0 OUTSIDE every data window")]
    check("(g) the 7/2- proton channel at 0, far above the data, is listed outside every window",
          len(far) == 1 and "7/2- 19.500: p1 L3" in far[0] and "zero-open-outside" in rep, far or rep[-1500:])

    # (h) a campaign that writes no AZUREOut files: --param alone evaluates the model into <out>/computed_output (2026-12-19),
    # the same table as the run's files, and nothing new is written into the project directory
    import shutil, numpy as np
    shutil.move(os.path.join(work, "output"), os.path.join(work, "output_moved"))
    os.makedirs(os.path.join(work, "output"))
    before = sorted(os.listdir(work))
    out2 = tempfile.mkdtemp(prefix="rmfit_rev_compute_")
    run2 = subprocess.run([sys.executable, "-m", "rmfit.review", azr, "--param", pf0, "--out", out2, "--figures", "0", "--no-aaa"],
                          capture_output=True, text=True, cwd=work, env=run_env)
    rep2 = open(os.path.join(out2, "REVIEW.md")).read() if os.path.exists(os.path.join(out2, "REVIEW.md")) else ""
    comp = os.path.join(out2, "computed_output")
    check("(h) --param, no AZUREOut: the review computes them and says so", run2.returncode == 0 and "computed by rmfit.review" in rep2
          and any(f.startswith("AZUREOut_") for f in os.listdir(comp)) if os.path.isdir(comp) else False, (run2.returncode, run2.stderr[-800:]))
    check("(h) ... and writes nothing into the project directory", sorted(os.listdir(work)) == before and not os.listdir(os.path.join(work, "output")),
          (before, sorted(os.listdir(work))))
    s = pyazr.Session(azr, cwd=work, parameter_file=pf0)
    ref_out = tempfile.mkdtemp(prefix="rmfit_rev_ref_")
    t_comp = rv.table_from_output(azr, comp)
    s.close()
    proj = Project.open(azr); proj.set_config(output_dir=ref_out + "/"); cp = proj.save(os.path.join(ref_out, "ref.azr"))
    s = pyazr.Session(cp, cwd=work, parameter_file=pf0); s.write_outputs(); s.close()
    t_ref = rv.table_from_output(azr, ref_out)
    check("(h) ... the same points and fit values as the engine's own output with that file",
          t_comp.n == t_ref.n and np.allclose(t_comp.fit, t_ref.fit, rtol=1e-12, atol=0), (t_comp.n, t_ref.n))
    shutil.rmtree(os.path.join(work, "output")); shutil.move(os.path.join(work, "output_moved"), os.path.join(work, "output"))

    print("PASS" if not fails else f"FAIL ({fails})")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
