"""zero-open gate default (2026-12-05): on both project formats the audit's zero-open finding is HIGH by default and
RMFIT_ZERO_OPEN_GATE=0 turns it down to MEDIUM (format 2 followed format 3 the same day).
HIGH is what makes `rmfit init` refuse (unless --zero-open-ok records a reason) and the drive ask audit-high.

Part 1 is engine-free (the severity rule under each backend flag and setting).  Part 2 goes through the CLI on a copy of
the 13N test model, whose two open channels sit at width 0: `rmfit <dir> init` is refused or not as the backend and the
setting say.  The init that passes the gate is stopped right after it by a spec file that does not exist, so no
engine session is started (seconds).  History: DESIGN.md (2026-11-29, 2026-12-05)."""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
from rmfit import audit  # noqa: E402

fails = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        fails.append(msg)


def severity(p3, gate):
    old_p3, old_env = audit.PYAZR3, os.environ.get("RMFIT_ZERO_OPEN_GATE")
    try:
        audit.PYAZR3 = p3
        if gate is None:
            os.environ.pop("RMFIT_ZERO_OPEN_GATE", None)
        else:
            os.environ["RMFIT_ZERO_OPEN_GATE"] = gate
        return audit._zero_open_severity()
    finally:
        audit.PYAZR3 = old_p3
        if old_env is None:
            os.environ.pop("RMFIT_ZERO_OPEN_GATE", None)
        else:
            os.environ["RMFIT_ZERO_OPEN_GATE"] = old_env


def unit():
    check(severity(True, None) == "HIGH", "format 3, no setting: HIGH (the new default)")
    check(severity(True, "0") == "MEDIUM", "format 3, RMFIT_ZERO_OPEN_GATE=0: MEDIUM (opt-out)")
    check(severity(True, "1") == "HIGH", "format 3, RMFIT_ZERO_OPEN_GATE=1: HIGH")
    check(severity(False, None) == "HIGH", "format 2, no setting: HIGH")
    check(severity(False, "1") == "HIGH", "format 2, RMFIT_ZERO_OPEN_GATE=1: HIGH")
    check(severity(False, "0") == "MEDIUM", "format 2, RMFIT_ZERO_OPEN_GATE=0: MEDIUM")


def bench_job():
    """`rmfit.bench` writes --zero-open-ok on the reference init line when the case records zero_open_ok, else nothing."""
    from rmfit.bench import bench
    tmp = tempfile.mkdtemp(prefix="rmfit_zopen_bench_")
    try:
        # 13N_tier0, not its pyazr-3 twin 13N_tier0_p3: the twin pins a site engine path and is not exported
        # (tools/export_public.py), and this part writes a job file only; both record the same zero_open_ok.
        case = bench.load_case(os.path.join(ROOT, "rmfit", "bench", "cases", "13N_tier0.json"))
        case["_base"] = tmp
        run = next(iter(case["runs"]))
        line = next((ln for ln in open(bench.write_job(case, run)).read().splitlines() if " init --base " in ln), "")
        check("--zero-open-ok '13N test fixture" in line, f"bench job: the 13N case's recorded reason is on its init line ({line.strip()[:160]})")
        case["reference"].pop("zero_open_ok", None)
        for r in case["runs"].values():
            (r.get("start") or {}).pop("zero_open_ok", None)
        txt = open(bench.write_job(case, run)).read()
        check("--zero-open-ok" not in txt, "bench job: no --zero-open-ok when the case records none")
        case["reference"]["zero_open_ok"] = "fixture's two closed channels (it's the yardstick)"
        txt = open(bench.write_job(case, run)).read()
        line = next((ln for ln in txt.splitlines() if " init --base " in ln), "")
        check("--zero-open-ok 'fixture's" not in line and "--zero-open-ok 'fixtures two closed channels" in line,
              f"bench job: the reference init carries the case's reason, quoted for the shell ({line.strip()[:160]})")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def cli():
    try:
        from _fixtures import AZURE2_SRC
        from rmfit.backend import AzrModel, PYAZR3
    except Exception as err:
        print(f"  skip  CLI part: {err}")
        return
    src = os.path.join(AZURE2_SRC, "tests", "13N")
    if not os.path.isfile(os.path.join(src, "13N.azr")):
        print(f"  skip  CLI part: no fixture in {src}")
        return
    tmp = tempfile.mkdtemp(prefix="rmfit_zopen_")
    try:
        shutil.copytree(os.path.join(src, "data"), os.path.join(tmp, "data"))
        os.makedirs(os.path.join(tmp, "output"))
        m = AzrModel.from_file(os.path.join(src, "13N.azr"))
        m.set_output_dir(os.path.join(tmp, "output"))
        base = m.write(os.path.join(tmp, "13N.azr"))
        zf = audit.zero_open_finding(base)
        check(zf is not None, f"the 13N fixture has open channels at width 0 ({zf and zf.message[:60]})")

        def init(gate, extra=()):
            env = dict(os.environ, PYTHONPATH=os.pathsep.join([ROOT, os.environ.get("PYTHONPATH", "")]))
            env.pop("RMFIT_ZERO_OPEN_GATE", None)
            if gate is not None:
                env["RMFIT_ZERO_OPEN_GATE"] = gate
            camp = tempfile.mkdtemp(prefix="camp_", dir=tmp)
            # the spec file does not exist: an init that passes the gate stops at it, before any engine session
            r = subprocess.run([sys.executable, "-m", "rmfit.cli", camp, "init", "--base", base, "--nshards", "1",
                                "--spec", os.path.join(tmp, "no_such_spec.json"), *extra],
                               env=env, capture_output=True, text=True, timeout=300, cwd=tmp)
            out = r.stdout + r.stderr
            return r.returncode, ("rmfit init refused" in out), out

        fmt = "format 3" if PYAZR3 else "format 2"
        rc, refused, out = init(None)
        check(rc != 0 and refused and "zero-open-ok" in out, f"{fmt}, default: init refused ({out.strip().splitlines()[-1][:120] if out.strip() else ''})")
        rc, refused, out = init("0")
        check(not refused and "no_such_spec" in out, f"{fmt}, RMFIT_ZERO_OPEN_GATE=0: init passes the gate")
        rc, refused, out = init(None, ("--zero-open-ok", "test fixture: two channels left at zero on purpose"))
        check(not refused and "no_such_spec" in out, f"{fmt}, default with --zero-open-ok: init passes the gate")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    unit()
    bench_job()
    cli()
    print("FAILED: " + "; ".join(fails) if fails else "ALL OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
