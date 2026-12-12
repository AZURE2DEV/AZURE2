#!/usr/bin/env python3
"""`rmfit init` without --flags uses AZURE2's own defaults (the evaluator 2026-12-12), through the CLI.

Until 2026-12-12 a campaign initialised without --flags evaluated with ARCHIVE_FLAGS (long-wavelength approximation off),
unlike AZURE2 on the same project.  Now:
  (a) `rmfit <dir> init` without --flags writes ENGINE_DEFAULT_FLAGS (long-wavelength on) into campaign.json and logs
      where they came from;
  (b) re-running init without --flags keeps the flags campaign.json already holds (here: the old archive flags);
  (c) pyazr 3: a project's <config> keys (use_long_wavelength=0) win over the defaults, as in pyazr.Session;
  (d) a campaign.json written before init recorded its flags (no "flags" key) still reads as ARCHIVE_FLAGS.
Runs on both engines ((c) only on pyazr 3).  Run:  python3 rmfit/tests/test_init_default_flags.py"""
import json, os, subprocess, sys, tempfile, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ.setdefault("OMP_NUM_THREADS", "1")
from _fixtures import copy_13n  # noqa: E402
from rmfit import ARCHIVE_FLAGS, ENGINE_DEFAULT_FLAGS  # noqa: E402
from rmfit.backend import PYAZR3  # noqa: E402

failures = []
WHY = "test fixture: AZURE2 tests/13N as published (test_init_default_flags)"


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}")); sys.stdout.flush()
    if not ok:
        failures.append(name)


def cli(*args):
    env = dict(os.environ, PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
    return subprocess.run([sys.executable, "-m", "rmfit.cli", *args], capture_output=True, text=True, env=env, cwd=ROOT)


def flags_of(d):
    with open(os.path.join(d, "campaign.json")) as f:
        return json.load(f).get("flags")


def main():
    azr = copy_13n()
    tmp = tempfile.mkdtemp(prefix="rmfit_flags_")
    try:
        # (a) no --flags: AZURE2's defaults
        ca = os.path.join(tmp, "a")
        r = cli(ca, "init", "--base", azr, "--nshards", "1", "--zero-open-ok", WHY)
        check("(a) init without --flags runs", r.returncode == 0, (r.stdout + r.stderr)[-1500:])
        fa = flags_of(ca) if r.returncode == 0 else None
        check("(a) campaign.json holds AZURE2's defaults (long-wavelength on)", fa == ENGINE_DEFAULT_FLAGS, str(fa))
        log = open(os.path.join(ca, "campaign.log")).read() if os.path.exists(os.path.join(ca, "campaign.log")) else r.stdout
        check("(a) the init log says where the flags came from", "AZURE2's defaults" in (log + r.stdout), (log + r.stdout)[-800:])

        # (b) an existing campaign keeps its flags on a re-init without --flags
        cb = os.path.join(tmp, "b")
        r = cli(cb, "init", "--base", azr, "--nshards", "1", "--zero-open-ok", WHY, "--flags", json.dumps(ARCHIVE_FLAGS))
        check("(b) init with the archive flags runs", r.returncode == 0, (r.stdout + r.stderr)[-1500:])
        r = cli(cb, "init", "--base", azr, "--nshards", "1", "--zero-open-ok", WHY)
        fb = flags_of(cb) if r.returncode == 0 else None
        check("(b) re-init without --flags keeps the campaign's own flags", r.returncode == 0 and fb == ARCHIVE_FLAGS,
              str(fb) + (r.stdout + r.stderr)[-800:])

        # (c) pyazr 3: the project's <config> key wins over the default
        if PYAZR3:
            from rmfit.campaign import default_flags
            src = os.path.join(os.path.dirname(azr), "13N_nolw.azr")
            text = open(azr).read()
            assert "format=3\n" in text
            open(src, "w").write(text.replace("format=3\n", "use_long_wavelength=0\nformat=3\n", 1))
            fc, why = default_flags(src)
            check("(c) a project's use_long_wavelength=0 wins over the default",
                  fc == dict(ENGINE_DEFAULT_FLAGS, use_long_wavelength=False) and "use_long_wavelength=0" in why, f"{fc} {why}")
        else:
            print("  skip  (c) pyazr 2 has no <config> option keys")

        # (d) a campaign.json without "flags" (written before init recorded them) reads as ARCHIVE_FLAGS
        if fa is not None:
            cj = os.path.join(ca, "campaign.json")
            cfg = json.load(open(cj))
            cfg.pop("flags", None)
            json.dump(cfg, open(cj, "w"), indent=2)
            from rmfit.campaign import Campaign
            c = Campaign(ca, enforce_engine=False)
            check("(d) a campaign.json without flags reads as the archive flags", c.flags == ARCHIVE_FLAGS, str(c.flags))
            c.close()
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print()
    if failures:
        print(f"FAILED: {len(failures)}: {', '.join(failures)}"); sys.exit(1)
    print("all init-default-flags checks passed")


if __name__ == "__main__":
    main()
