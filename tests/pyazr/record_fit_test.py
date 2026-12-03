#!/usr/bin/env python3
"""pyazr.record_fit.fit_record_settings: settings of a potential record fitted from outside the engine
(docs/upgrade/potential_background.md section 14.4).

On tests/potential_capture/models/capture_a40.azr.in (3He + 4He, the Gaussian potential VD, E1 capture from the s and
d waves with interior capture) with `charge_e1 0.02` on the s wave: the model's own ground-state cross sections at
11 energies are written as data (5 % errors), so the answer is known.
  (1) from charge_e1 = 0.012 the fit returns 0.02 to 1e-6 with an objective below 1e-6 (the number after a keyword
      of one `wave` line, the line picked by its first words);
  (2) the interval of delta = 1: at both ends an independent session gives the minimum + 1 to 1e-3, the ends lie
      on either side of 0.02, and the linear error from the Jacobian is half the interval to 5 % (the cross section is
      quadratic in the charge);
  (3) two settings of the same `wave` line, the interior charge and the s wave's depth (true values 0.02 and
      67.5 MeV), from 0.017 and 67.45: the objective found is below 0.01 and both values lie within 3 of their joint
      linear errors of the truth;
  (5) with a free parameter of the project's own (the data set's norm, prior 1 +- 0.5 %: with a looser prior the
      norm takes up most of what the charge does to this one cross section), so that every trial runs
      the engine's fit: from 0.016 the charge comes back to 0.02 within 1e-4 with the norm at 1 (1e-3), and the
      linear error is half the profile interval to 10 %; starts=("best",) alone gives the same charge here;
  (6) the interval search keeps every profile value it has computed: with a profile that answers differently when
      asked twice at the same value, the crossing is still found, and a bound before the crossing gives None;
  (7) a `wave` setting without match, and a match that begins two lines, are refused;
  (4) a start the engine refuses (a zero depth) raises with the engine's reason; the project file is unchanged
      and no trial file is left.
  fit_record_settings_jointly (section 14.4), the settings and the project's free parameters in one least-squares
  problem:
  (8) with the norm free (prior 0.5 %): from 0.016 the charge comes back to 0.02 (1e-5) and the norm to 1 (1e-4) with
      an objective below 1e-6, and the charge's linear error is the profile's (5) to 10 %; --write gives a project
      whose own session has that objective;
  (9) a prior on the setting (centre 0.03, sigma 0.002), profile and joint fit: the objective is an independent
      session's at the values plus ((v - 0.03)/0.002)^2 (1e-6), the value lies between 0.02 and 0.03, the two fits
      agree (1e-5);
  (10) a tie: data made with the d3/2 and d5/2 depths both 67.0 MeV, one setting written into both lines from
      66.5 MeV: 67.0 (1e-4) in both lines of the written project;
  (11) tan_scale: the coordinate atan(v/s) and back, the value written is s tan(theta), and limits are refused.
Needs the compiled engine and scipy; skips cleanly without them.

Run from anywhere:  python3 tests/pyazr/record_fit_test.py
"""
import hashlib
import math
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
SRC = os.path.join(ROOT, "tests", "potential_capture", "models", "capture_a40.azr.in")
REACTION = "4He(h,g)7Be"
S_WAVE = "    wave            l 0 J 1/2 depth 67.5 MeV background interior boundary 0.0 capture interior"

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


try:
    sys.path.insert(0, ROOT)
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    import scipy  # noqa: F401
    from pyazr import Project, Session
    from pyazr.record_fit import Setting, fit_record_settings
except ImportError as e:
    print(f"SKIP: {e}")
    sys.exit(77)

work = tempfile.mkdtemp(prefix="record_fit_")
try:
    for d in ("output", "checks", "data"):
        os.makedirs(os.path.join(work, d))
    text = open(SRC).read()
    listed = [line for line in text.split("\n") if line.startswith("    energies       list ")]
    assert len(listed) == 2 and listed[0] == listed[1] and S_WAVE + "\n" in text and "<data>\n</data>" in text
    text = text.replace(listed[0], "    energies       list 0.1 0.3 0.5 0.7 1.0 1.5 2.0 2.5 3.0 3.5 4.0 MeV cm")
    truth = os.path.join(work, "truth.azr")
    with open(truth, "w") as f:
        f.write(text.replace(S_WAVE, S_WAVE + " charge_e1 0.02"))
    ev = Session(truth, cwd=work, extrapolations=True, ignore_externals=False).evaluate()
    curve = ev.data[0]
    with open(os.path.join(work, "data", "sigma.dat"), "w") as f:
        for e_cm, value in zip(curve.energies, curve.model):
            e_lab = e_cm * (3.0160293 + 4.0026032) / 4.0026032  # the project's masses, non-relativistic as the engine
            f.write(f"{e_lab:.10e} 0 {value:.10e} {0.05 * value:.10e}\n")
    dataset = ("<data>\ndataset synthetic\n    reaction       " + REACTION + "\n    quantity       sigma\n"
               "    unit           b\n    file           data/sigma.dat\n    columns        E_lab[MeV] _ value error\n"
               "    norm           1 fixed\n</data>")
    project = os.path.join(work, "fit.azr")
    with open(project, "w") as f:
        f.write(text.replace(S_WAVE, S_WAVE + " charge_e1 0.012").replace("<data>\n</data>", dataset))
    before = hashlib.sha256(open(project, "rb").read()).hexdigest()
    q = Setting("he3he4", "wave", match="l 0 J 1/2", keyword="charge_e1", start=0.012, step=0.003)

    r = fit_record_settings(project, [q], intervals=True)
    check("(1) interior_charge_e1 from 0.012: 0.02 to 1e-6, objective below 1e-6",
          abs(r.values[0] - 0.02) < 1e-6 and r.objective < 1e-6 and r.converged,
          f"{r.values[0]!r} {r.objective!r} after {len(r.evaluations)} trials")
    lower, upper = r.intervals[0]
    at = []
    for end in (lower, upper):
        if end is None:
            at.append(float("nan"))
            continue
        ended = Project.open(project)
        ended.set("he3he4", wave=q.written(ended["he3he4"].fields.get("wave"), end))
        f_end = os.path.join(work, "end.azr")
        ended.save(f_end)
        at.append(float(Session(f_end, cwd=work, ignore_externals=False).evaluate().objective))
    check("(2) the interval of delta = 1: the objective at both ends is the minimum + 1 (1e-3), 0.02 between them",
          lower is not None and upper is not None and lower < 0.02 < upper and all(abs(v - r.objective - 1.0) < 1e-3 for v in at),
          f"{lower!r} {upper!r} {at!r}")
    check("(2) the linear error of the setting is half the interval to 5 %",
          r.errors is not None and lower is not None and upper is not None and abs(r.errors[0] / (0.5 * (upper - lower)) - 1.0) < 0.05,
          f"{r.errors!r} {lower!r} {upper!r}")

    depth = Setting("he3he4", "wave", match="l 0 J 1/2", keyword="depth", start=67.45, step=0.02)
    q2 = Setting("he3he4", "wave", match="l 0 J 1/2", keyword="charge_e1", start=0.017, step=0.002)
    r2 = fit_record_settings(project, [q2, depth], tolerance=1e-4)
    e2 = r2.errors
    check("(3) the interior charge and the s wave's depth, two numbers of one wave line: objective below 0.01, both "
          "within 3 joint errors of the truth",
          r2.objective < 1e-2 and e2 is not None and abs(r2.values[0] - 0.02) < 3 * e2[0] and abs(r2.values[1] - 67.5) < 3 * e2[1],
          f"{r2.values!r} {e2!r} {r2.objective!r} after {len(r2.evaluations)} trials")

    fitted = os.path.join(work, "fit_norm.azr")
    with open(fitted, "w") as f:
        f.write(open(project).read().replace("    norm           1 fixed\n", "    norm           1 fit prior 1 0.5%\n"))
    r5 = fit_record_settings(fitted, [Setting("he3he4", "wave", match="l 0 J 1/2", keyword="charge_e1", start=0.016, step=0.005)], intervals=True)
    lo5, up5 = r5.intervals[0]
    warm_only = fit_record_settings(fitted, [Setting("he3he4", "wave", match="l 0 J 1/2", keyword="charge_e1", start=0.016, step=0.005)],
                                    starts=("best",))
    check("(5) starts=('best',), half the fits: the same charge (1e-5)",
          abs(warm_only.values[0] - r5.values[0]) < 1e-5, f"{warm_only.values!r} {r5.values!r}")
    norm = float(r5.fit.x[0]) if r5.fit is not None and len(r5.fit.x) == 1 else float("nan")
    check("(5) with the data set's norm fitted in every trial: 0.02 (1e-4), norm 1 (1e-3), linear error = half the interval (10 %)",
          abs(r5.values[0] - 0.02) < 1e-4 and abs(norm - 1.0) < 1e-3 and r5.errors is not None and lo5 is not None and up5 is not None
          and abs(r5.errors[0] / (0.5 * (up5 - lo5)) - 1.0) < 0.10,
          f"{r5.values!r} norm {norm!r} errors {r5.errors!r} interval {lo5!r} {up5!r} after {len(r5.evaluations)} trials")

    from pyazr.record_fit import _crossing
    asked = {}

    def twice(v):  # the true rise the first time a value is asked, -1 (no rise) every time after
        asked[v] = asked.get(v, 0) + 1
        return (v - 1.0) ** 2 - 1.0 if asked[v] == 1 else -1.0

    up = _crossing(twice, 1.0, 0.3, -1.0, xtol=1e-9)
    down = _crossing(twice, 1.0, -0.3, -1.0, xtol=1e-9)
    check("(6) a profile that changes when asked twice: crossings at 2 and 0 (1e-6), no value asked twice, None at a bound",
          up is not None and down is not None and abs(up - 2.0) < 1e-6 and abs(down) < 1e-6 and max(asked.values()) == 1
          and _crossing(twice, 1.0, 0.3, -1.0, upper=1.5) is None, f"{up!r} {down!r} {max(asked.values())}")

    refused = []
    for bad in (Setting("he3he4", "wave", keyword="depth", start=67.5), Setting("he3he4", "wave", match="l 2", keyword="depth", start=66.0)):
        try:
            fit_record_settings(project, [bad])
            refused.append("no error")
        except ValueError as e:
            refused.append(str(e))
    check("(7) a wave setting without match, and a match that begins two lines, are refused",
          all("it must begin exactly one" in m for m in refused), repr(refused))

    from pyazr.record_fit import fit_record_settings_jointly
    j8 = fit_record_settings_jointly(fitted, [Setting("he3he4", "wave", match="l 0 J 1/2", keyword="charge_e1", start=0.016,
                                                      step=0.005)], write=os.path.join(work, "joint8.azr"))
    reopened = float(Session(j8.project, cwd=work, ignore_externals=False).evaluate().objective) if j8.project else float("nan")
    check("(8) joint: charge 0.02 (1e-5), norm 1 (1e-4), objective below 1e-6, error = the profile's (10 %), the written "
          "project's own objective",
          abs(j8.values[0] - 0.02) < 1e-5 and len(j8.x) == 1 and abs(j8.x[0] - 1.0) < 1e-4 and j8.objective < 1e-6 and j8.converged
          and j8.errors is not None and r5.errors is not None and abs(j8.errors[0] / r5.errors[0] - 1.0) < 0.10
          and abs(reopened - j8.objective) < 1e-6,
          f"{j8.values!r} x {j8.x!r} {j8.objective!r} errors {j8.errors!r} vs {r5.errors!r} reopened {reopened!r} {j8.message}")

    pq = Setting("he3he4", "wave", match="l 0 J 1/2", keyword="charge_e1", start=0.012, step=0.003, prior=(0.03, 0.002))
    p9 = fit_record_settings(project, [pq])
    j9 = fit_record_settings_jointly(project, [pq])
    at9 = Project.open(project)
    at9.set("he3he4", wave=pq.written(at9["he3he4"].fields.get("wave"), j9.values[0]))
    f9 = os.path.join(work, "prior9.azr")
    at9.save(f9)
    data9 = float(Session(f9, cwd=work, ignore_externals=False).evaluate().objective)
    expected9 = data9 + ((j9.values[0] - 0.03) / 0.002) ** 2
    check("(9) a prior on the setting: objective = data + prior (1e-6), 0.02 < value < 0.03, profile = joint (1e-5)",
          abs(j9.objective - expected9) < 1e-6 * max(1.0, expected9) and 0.02 < j9.values[0] < 0.03
          and abs(p9.values[0] - j9.values[0]) < 1e-5 and abs(p9.objective - j9.objective) < 1e-5 * max(1.0, j9.objective),
          f"joint {j9.values!r} {j9.objective!r} (prior {j9.prior!r}) expected {expected9!r}; profile {p9.values!r} {p9.objective!r}")

    D32 = "    wave            l 2 J 3/2 depth 66.0 MeV background interior boundary 0.0 capture interior"
    D52 = "    wave            l 2 J 5/2 depth 69.0 MeV background interior boundary 0.0 capture interior"
    assert D32 in text and D52 in text
    truth10 = os.path.join(work, "truth10.azr")
    with open(truth10, "w") as f:
        f.write(text.replace(S_WAVE, S_WAVE + " charge_e1 0.02").replace(D32, D32.replace("66.0", "67.0"))
                .replace(D52, D52.replace("69.0", "67.0")))
    ev10 = Session(truth10, cwd=work, extrapolations=True, ignore_externals=False).evaluate().data[0]
    with open(os.path.join(work, "data", "sigma10.dat"), "w") as f:
        for e_cm, value in zip(ev10.energies, ev10.model):
            f.write(f"{e_cm * (3.0160293 + 4.0026032) / 4.0026032:.10e} 0 {value:.10e} {0.05 * value:.10e}\n")
    tied = os.path.join(work, "tied.azr")
    with open(tied, "w") as f:
        f.write(text.replace(S_WAVE, S_WAVE + " charge_e1 0.02")
                .replace("<data>\n</data>", dataset.replace("data/sigma.dat", "data/sigma10.dat")))
    tie = Setting("he3he4", "wave", match=("l 2 J 3/2", "l 2 J 5/2"), keyword="depth", start=66.5, step=0.2)
    r10 = fit_record_settings(tied, [tie], tolerance=1e-5, write=os.path.join(work, "tied_fit.azr"))
    lines10 = Project.open(r10.project)["he3he4"].fields.get("wave")
    depths10 = [float(l.split()[l.split().index("depth") + 1]) for l in lines10 if l.split()[:2] == ["l", "2"]]
    check("(10) one depth tied across the d3/2 and d5/2 waves: 67.0 MeV (1e-4) in both lines",
          abs(r10.values[0] - 67.0) < 1e-4 and len(depths10) == 2 and all(abs(d - r10.values[0]) < 1e-9 for d in depths10),
          f"{r10.values!r} {r10.objective!r} lines {depths10!r}")

    tb = Setting("he3he4", "wave", match="l 0 J 1/2", keyword="boundary", start=-3.0, tan_scale=5.0)
    theta = tb.coordinate(-3.0)
    line11 = tb.written([S_WAVE.split(None, 1)[1]], tb.value(theta + 1.0))[0]  # the field text, without "wave"
    refused11 = ""
    try:
        Setting("he3he4", "wave", match="l 0 J 1/2", keyword="boundary", tan_scale=5.0, lower=-1.0)
    except ValueError as e:
        refused11 = str(e)
    check("(11) tan_scale: atan(v/s) and back, s tan(theta) written, limits refused",
          abs(tb.value(theta) + 3.0) < 1e-12 and abs(theta - math.atan(-0.6)) < 1e-12 and tb.first_step() == 0.05
          and abs(float(line11.split()[line11.split().index("boundary") + 1]) - 5.0 * math.tan(theta + 1.0)) < 1e-9
          and "no lower or upper" in refused11, f"{theta!r} {line11!r} {refused11!r}")

    zero = Setting("he3he4", "central", keyword="depth", start=0.0, step=1.0)
    message = ""
    try:
        fit_record_settings(project, [zero])
    except RuntimeError as e:
        message = str(e)
    leftovers = [n for n in os.listdir(work) if ".recordfit." in n]
    check("(4) a zero depth raises with the engine's reason; the project is unchanged, no trial file is left",
          "refused" in message and hashlib.sha256(open(project, "rb").read()).hexdigest() == before and not leftovers,
          f"{message!r} {leftovers!r}")
finally:
    shutil.rmtree(work, ignore_errors=True)

print("FAILED: " + ", ".join(failures) if failures else "all checks passed")
sys.exit(1 if failures else 0)
