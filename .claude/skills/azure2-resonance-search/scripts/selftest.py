#!/usr/bin/env python3
"""Self-test of the azure2-resonance-search scripts on tests/upgrade/T3 (8Be, synthetic) in a temporary directory:
dump_residuals.py, rank_map.py, peakfind.py, eval_peaks.py, blur_map.py, make_broad_only.py, blur_compare.py,
blur_figure.py, level_test.py, level_screen.py.

The truth of T3 has a 2- level at E_x = 19.0006 MeV (p + 7Li and n + 7Be, l = 0).  The best fit of T3_start.azr
(azure2-fit's lsq_fit.py, objective 509.348) is the base; the same model with that level removed and refitted
(objective about 89939) is the model that misses it.
  1. dump_residuals.py: sum(res^2) equals the data chi-squared (1e-9).
  2. The locators find the missing level: rank_map.py's first region and blur_map.py's first region on the
     reduced model peak within 200 keV of 19.0006 MeV; peakfind.py's first candidate on the data alone lies within
     20 keV of it.
  3. level_test.py scan adds a 2- level at 18.5, 19.0 and 19.5 MeV to the reduced model and refits each: the best
     is the one started at 19.0, it ends within 5 keV of 19.0006 MeV, the F test's p < 1e-10 and BIC falls.
  4. level_test.py removing the level from the base with n7be_total held out: the held-out chi-squared grows
     (more than tenfold) and the removal's Delta is negative.
  5. level_screen.py on the reduced model: map's worst E_x bin holds 19.0006 MeV; screen of that site with 2- and a
     1+ decoy selects the 2- first, within 5 keV, with most of its gain inside its data window; joint gains more
     than 80000 over its control; prune keeps the 2- and finds the 1+ worth less than 1 % of it; a screen of a quiet
     site (18.35 MeV) on the full model selects nothing.
  6. level_screen.py's seeds, on a 4- candidate (l = 2 and 4 in p + 7Li) at 18.325 MeV in the full model:
     --seed-theta2 5 is capped at 1 with a note; the seed at theta^2 = 1 scores more than 100 x the base and is
     shrunk before its fit, which then starts within base x 2 (without the shrink it starts at the oversized seed);
     with the shrink off and 3 evaluations the first fit ends above the base and the retry at theta^2 / 1000 ends
     below it; with 2 evaluations both end above the base: "failed seed", listed apart, not rejected, both seeds
     in the row.  A project file whose 2- level stands at 19.30 MeV with the fit (--x-json) at 19.0006 MeV: the
     seeds 1 keV from the file's energy and 1 keV from the fit's both move 3 keV off.
  7. make_broad_only.py zeroes the two levels narrower than 200 keV; blur_compare.py and blur_figure.py run on the
     full and broad tables; eval_peaks.py runs.
Prints PASS / FAIL lines; exit 0 all passed, 1 a failure, 77 the engine or the program is missing.  About 110 s at
one thread.  Run: python3 selftest.py   (PYTHONPATH: the checkout; PYAZR_ENGINE_DIR; AZURE2_BIN: the program)
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))
FIT = os.path.join(ROOT, ".claude", "skills", "azure2-fit", "scripts", "lsq_fit.py")
TRUE_E = 19.000623
failed = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail and not ok else ""), flush=True)
    if not ok:
        failed.append(name)


def run(script, *args, cwd):
    path = script if os.path.isabs(script) else os.path.join(HERE, script)
    p = subprocess.run([sys.executable, path, *args], cwd=cwd, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def first_peak(path, column):
    """The value of `column` (0-based, whitespace split) of the first ranked row of a locator's text output."""
    for line in open(path):
        t = line.split()
        if t and t[0] == "1":
            return float(t[column].rstrip("k"))
    return float("nan")


def main():
    try:
        import numpy as np
        import pyazr
        pyazr.kinds()
    except Exception as e:
        print(f"skip: the engine cannot be imported ({type(e).__name__}: {e})")
        return 77
    if not os.environ.get("AZURE2_BIN"):
        print("skip: AZURE2_BIN (the program, for parameters.out) is not set")
        return 77
    try:
        import matplotlib  # noqa: F401  (an optional package: pyproject.toml, the extra "examples")
    except ImportError as e:
        print(f"skip: matplotlib is not installed ({e}); the self-test draws the blurred map's figure")
        return 77
    t0 = time.time()
    with tempfile.TemporaryDirectory(prefix="azure2-resonance-search-selftest-") as tmp:
        t3 = os.path.join(tmp, "T3")
        shutil.copytree(os.path.join(ROOT, "tests", "upgrade", "T3"), t3,
                        ignore=shutil.ignore_patterns("output", "checks"))
        for d in ("output", "checks"):
            os.makedirs(os.path.join(t3, d))
        code, out = run(FIT, "T3_start.azr", "--starts", "8", "--jitter", "3", "--seed", "1", "--save-fit", "best.azr",
                        cwd=t3)
        if code != 0:
            check("the best fit of T3 (azure2-fit's lsq_fit.py)", False, out[-300:])
            return 1
        p = pyazr.Project.open(os.path.join(t3, "best.azr"))
        label = next(lv.label for lv in p.levels() if lv.jpi == "2-")
        p.remove_level(label)
        p.save(os.path.join(t3, "reduced.azr"))
        run(FIT, "reduced.azr", "--save-fit", "reduced_fit.azr", cwd=t3)
        subprocess.run([os.environ["AZURE2_BIN"], "calculate", "best.azr"], stdin=subprocess.DEVNULL, text=True,
                       cwd=t3, capture_output=True)
        par = os.path.join("output", "parameters.out")

        code, out = run("dump_residuals.py", "best.azr", "full.npz", cwd=t3)
        with pyazr.Session(os.path.join(t3, "best.azr")) as s:
            chi2 = s.evaluate(s.objective().x0).chi2
        res = np.load(os.path.join(t3, "full.npz"))["res"] if code == 0 else np.array([np.nan])
        check(f"dump_residuals: sum(res^2) {np.sum(res ** 2):.8f} = data chi2 {chi2:.8f}",
              abs(np.sum(res ** 2) - chi2) <= 1e-9 * chi2, out[-300:])

        run("dump_residuals.py", "reduced_fit.azr", "reduced.npz", cwd=t3)
        code, out = run("rank_map.py", "reduced.npz", "regions.txt", cwd=t3)
        e = first_peak(os.path.join(t3, "regions.txt"), 2) if code == 0 else float("nan")
        check(f"rank_map: first region of the reduced model peaks at {e:.3f} MeV", abs(e - TRUE_E) < 0.2, out[-300:])
        code, out = run("blur_map.py", "reduced.npz", "blur.txt", cwd=t3)
        e = first_peak(os.path.join(t3, "blur.txt"), 2) if code == 0 else float("nan")
        check(f"blur_map: first region of the reduced model peaks at {e:.3f} MeV", abs(e - TRUE_E) < 0.2, out[-300:])
        code, out = run("peakfind.py", "full.npz", "peaks.txt", "--levels", par, cwd=t3)
        e = first_peak(os.path.join(t3, "peaks.txt"), 1) if code == 0 else float("nan")
        check(f"peakfind: first candidate from the data alone at {e:.4f} MeV", abs(e - TRUE_E) < 0.02, out[-300:])
        code, out = run("eval_peaks.py", "peaks.txt", par, cwd=t3)
        check("eval_peaks runs on the candidates", code == 0 and "sets >= 1" in out, out[-300:])

        code, out = run("level_test.py", "reduced_fit.azr", "--variant",
                        "scan:2-:18.5,19.0,19.5:2/0/2/100000,3/0/2/50000", "--workdir", "scan", "--out", "scan.json",
                        cwd=t3)
        rows = json.load(open(os.path.join(t3, "scan.json"))) if code == 0 else []
        best = min((r for r in rows[1:] if "objective" in r), key=lambda r: r["objective"], default=None)
        ok = best is not None and best["name"] == "add 2- 19"
        if ok:
            found = [v for n, v in zip(best["names"], best["x"]) if n.startswith("energy_") and abs(v - 19.0) < 0.1]
            ok = len(found) == 1 and abs(found[0] - TRUE_E) < 0.005 and best["p_value"] < 1e-10 and \
                best["bic"] < rows[0]["objective"] + rows[0]["k"] * np.log(rows[0]["N"])
            detail = f"{best['name']}: E = {found[0] if found else None}, Delta {best['delta_objective']:.0f}, " \
                     f"p {best['p_value']:.1e}"
        else:
            detail = out[-300:]
        check(f"level_test scan finds the removed level ({detail})", ok)

        code, out = run("level_test.py", "best.azr", "--variant", f"remove:{label}", "--hold-out", "n7be_total",
                        "--workdir", "remove", "--out", "remove.json", cwd=t3)
        rows = json.load(open(os.path.join(t3, "remove.json"))) if code == 0 else [{}, {}]
        ok = code == 0 and rows[1].get("held_out_chi2", 0) > 10 * rows[0]["held_out_chi2"] and \
            rows[1]["delta_objective"] < 0
        check("level_test remove with n7be_total held out: held-out chi2 "
              f"{rows[0].get('held_out_chi2', 0):.1f} -> {rows[1].get('held_out_chi2', 0):.1f}", ok, out[-300:])

        code, out = run("level_screen.py", "reduced_fit.azr", "map", "--bin", "0.1", "--workdir", "ls",
                        "--out", "map.json", cwd=t3)
        bins = json.load(open(os.path.join(t3, "map.json")))["bins"] if code == 0 else [{"lo": 0, "hi": 0}]
        check(f"level_screen map: worst bin {bins[0]['lo']:.2f}-{bins[0]['hi']:.2f} MeV holds the removed level",
              bins[0]["lo"] <= TRUE_E < bins[0]["hi"], out[-300:])
        code, out = run("level_screen.py", "reduced_fit.azr", "screen", "--from", "map.json", "--top", "1", "--jpi",
                        "2-,1+", "--workdir", "ls", "--out", "screen.json", cwd=t3)
        sel = json.load(open(os.path.join(t3, "screen.json")))["selected"] if code == 0 else []
        ok = bool(sel) and sel[0]["jpi"] == "2-" and abs(sel[0]["energy"] - TRUE_E) < 0.005 and \
            sel[0]["window_gain"] > 0.8 * sel[0]["total_gain"]
        check("level_screen screen selects the 2- first" + (f" (E = {sel[0]['energy']:.4f}, window gain "
              f"{sel[0]['window_gain']:.0f} of {sel[0]['total_gain']:.0f})" if sel else ""), ok, out[-300:])
        code, out = run("level_screen.py", "reduced_fit.azr", "joint", "--from", "screen.json", "--workdir", "ls",
                        "--out", "joint.json", cwd=t3)
        joint = json.load(open(os.path.join(t3, "joint.json"))) if code == 0 else {"gain_over_control": 0}
        check(f"level_screen joint gains {joint['gain_over_control']:.0f} over its control",
              joint["gain_over_control"] > 80000, out[-300:])
        code, out = run("level_screen.py", "reduced_fit.azr", "prune", "--from", "joint.json", "--workdir", "ls",
                        "--out", "prune.json", cwd=t3)
        cost = {r["label"].split()[0]: r["cost"] for r in json.load(open(os.path.join(t3, "prune.json")))["removals"]} \
            if code == 0 else {}
        ok = cost.get("2-", 0) > 10000 and cost.get("1+", 1e9) < 0.01 * cost.get("2-", 0)
        check(f"level_screen prune: removal costs {cost}", ok, out[-300:])
        code, out = run("level_screen.py", "best.azr", "screen", "--at", "18.35", "--jpi", "2-", "--workdir", "ls_q",
                        "--out", "quiet.json", cwd=t3)
        quiet = json.load(open(os.path.join(t3, "quiet.json"))) if code == 0 else {"selected": [None]}
        check("level_screen screen of a quiet site on the full model selects nothing", not quiet["selected"],
              out[-300:])

        def seeds(name, *args, project="best.azr", at="18.35", jp="4-"):
            """A screen of `jp` at `at` with a seed of theta^2 = 5 asked: (the row of the lower seed energy of the
            first site, all rows, the result, the output)."""
            code, out = run("level_screen.py", project, "screen", "--at", at, "--jpi", jp, "--l-max", "4",
                            "--seed-theta2", "5", *args, "--workdir", name, "--out", name + ".json", cwd=t3)
            res = json.load(open(os.path.join(t3, name + ".json"))) if code == 0 else {"candidates": [{}]}
            return res["candidates"][0], res["candidates"], res, out

        row, rows, res, out = seeds("seed_a", "--max-nfev", "4")
        base = res.get("base_objective", 0.0)
        check("level_screen caps a seed of theta^2 = 5 at the Wigner limit, with a note",
              "capped at theta^2 = 1" in out and all(r.get("seed_theta2_requested") == 1.0 for r in rows), out[-300:])
        raw, _, _, out2 = seeds("seed_b", "--max-nfev", "4", "--seed-shrinks", "0", "--seed-retries", "0")
        ok = raw.get("start_objective", 0) > 100 * base and raw.get("seed_theta2") == 1.0 and \
            row.get("seed_shrinks", 0) >= 1 and row.get("seed_theta2", 1) <= 0.1 and \
            base < row.get("start_objective", 0) <= 2 * base and \
            abs(row["seed_gamma_MeV"] / raw["seed_gamma_MeV"] - row["seed_theta2"]) < 1e-9 and \
            row["status"] in ("rejected", "selected")
        check("level_screen scores the seed first: at theta^2 = 1 it starts at "
              f"{raw.get('start_objective', 0):.0f} (base {base:.0f}); shrunk {row.get('seed_shrinks')} times to "
              f"theta^2 = {row.get('seed_theta2')}, it starts at {row.get('start_objective', 0):.0f}", ok,
              (out + out2)[-300:])
        retry = ("--seed-shrinks", "0", "--seed-shrink", "1000", "--seed-retries", "1")
        row, _, res, out = seeds("seed_c", "--max-nfev", "3", *retry)
        tried = row.get("seeds_tried", [])
        ok = len(tried) == 2 and tried[0]["objective"] > base > tried[1]["objective"] and \
            abs(tried[1]["theta2"] - 1e-3) < 1e-12 and row["seed_theta2"] == tried[1]["theta2"] and \
            row["status"] != "failed seed" and not res["failed_seeds"]
        check("level_screen retries a fit that ended above the base with a smaller seed"
              + (f" ({tried[0]['objective']:.2f} at theta^2 = 1, {tried[1]['objective']:.2f} at 0.001)" if ok else ""),
              ok, out[-300:])
        row, _, res, out = seeds("seed_d", "--max-nfev", "2", *retry)
        tried = row.get("seeds_tried", [])
        ok = len(tried) == 2 and min(t["objective"] for t in tried) > base and row["status"] == "failed seed" and \
            row["total_gain"] < 0 and any(r["seed_energy"] == row["seed_energy"] for r in res["failed_seeds"]) and \
            not res["selected"] and "NOT DECIDED" in out
        check("level_screen reports a candidate that ends above the base with every seed as a failed seed, "
              "not as rejected", ok, out[-300:])
        with pyazr.Session(os.path.join(t3, "best.azr")) as s:
            json.dump({"x": list(s.objective().x0)}, open(os.path.join(t3, "best_x.json"), "w"))
        p = pyazr.Project.open(os.path.join(t3, "best.azr"))
        p.set_level(label, energy=19.30)
        p.save(os.path.join(t3, "file_energy.azr"))
        _, rows, _, out = seeds("seed_e", "--max-nfev", "2", "--x-json", "best_x.json", project="file_energy.azr",
                                at="19.326,19.0266", jp="2-")
        got = [round(r.get("seed_energy", 0), 4) for r in rows]
        check(f"level_screen moves a seed off a level of the project file and off a fitted one (seeds {got})",
              got == [19.303, 19.351, 19.0036, 19.0516] and "moved to 19.3030" in out, out[-300:])

        code, out = run("make_broad_only.py", "best.azr", par, "broad.azr", "--gmax", "200", cwd=t3)
        check("make_broad_only zeroes the two levels narrower than 200 keV", code == 0 and out.startswith("2 levels"),
              out[-300:])
        run("dump_residuals.py", "broad.azr", "broad.npz", cwd=t3)
        code, out = run("blur_compare.py", "full.npz", "broad.npz", "compare.txt", cwd=t3)
        check("blur_compare writes its table", code == 0 and os.path.getsize(os.path.join(t3, "compare.txt")) > 0,
              out[-300:])
        code, out = run("blur_figure.py", "full.npz", "broad.npz", par, "blur.png", "0.1", "--panel",
                        "p7li_pa:-:18.0:20.0:7Li(p,a)", cwd=t3)
        check("blur_figure draws its figure", code == 0 and os.path.exists(os.path.join(t3, "blur.png")), out[-300:])
    print(f"{'FAIL' if failed else 'PASS'}: azure2-resonance-search self-test, {time.time() - t0:.1f} s")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
