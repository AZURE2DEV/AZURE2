"""RMFIT_CMD split at its commas by qsub -v / sbatch --export (2026-12-17): the job must stop, not run the first piece.

Run: PYTHONPATH=<R-matrix> python3 rmfit/tests/test_split_cmd.py"""
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from rmfit import site

ok = True


def check(name, cond, info=""):
    global ok
    print(("OK   " if cond else "FAIL ") + name + (f"  ({info})" if info else ""))
    ok = ok and bool(cond)


# the environment SGE gave a queue job for  qsub -v RMFIT_CMD="levelscan --scales 0.5,1,2 --ex-offsets=-0.01,0,0.01 --jpi 2+"
split_env = {"RMFIT_CMD": "levelscan --scales 0.5", "1": "", "2 --ex-offsets": "-0.01", "0": "", "0.01 --jpi 2+": "",
             "BASH_FUNC_ml%%": "() { :; }", "PATH": "/usr/bin", "JOB_ID": "1"}
check("pieces found", sorted(site.split_cmd_pieces(split_env)) == sorted(["1", "2 --ex-offsets", "0", "0.01 --jpi 2+"]),
      site.split_cmd_pieces(split_env))
check("whole command: no pieces", site.split_cmd_pieces({"RMFIT_CMD": "polish --nfev 1000", "BASH_FUNC_ml%%": "x",
                                                         "PATH": "/usr/bin"}) == [])
check("no RMFIT_CMD: no pieces", site.split_cmd_pieces({"1": ""}) == [])

os.environ["RMFIT_SCHEDULER"] = "sge"
h = site.submit_hint("run_crc_rmfit", "levelscan --scales 0.5,1,2")
check("hint with a comma writes the command into the script", "setenv RMFIT_CMD" in h and "qsub -v" not in h.split("then")[0], h)
check("hint without a comma unchanged", site.submit_hint("run_crc_rmfit", "polish --nfev 10") ==
      'qsub -v RMFIT_CMD="polish --nfev 10" run_crc_rmfit')

root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
base = {k: v for k, v in os.environ.items() if k not in ("JOB_ID", "SLURM_JOB_ID", "RMFIT_SHELL_JOB", "RMFIT_CMD")}
env = dict(base, **split_env)
env["PATH"] = os.environ["PATH"]; env["PYTHONPATH"] = root + os.pathsep + os.environ.get("PYTHONPATH", "")
p = subprocess.run([sys.executable, "-m", "rmfit.cli", "/nonexistent_campaign", "levelscan", "--scales", "0.5"],
                   env=env, capture_output=True, text=True)
check("cli stops a split command with exit 2", p.returncode == 2 and "split at its commas" in p.stderr, p.stderr.strip()[:160])
env_ok = {k: v for k, v in env.items() if site._ENV_NAME.match(k) or k.startswith("BASH_FUNC_")}
p = subprocess.run([sys.executable, "-m", "rmfit.cli", "/nonexistent_campaign", "status"], env=env_ok,
                   capture_output=True, text=True)
check("cli does not stop a whole command", "split at its commas" not in p.stderr and "rmfit" in (p.stdout + p.stderr) and "shared libraries" not in p.stderr, p.stderr.strip()[-160:])
env_login = {k: v for k, v in env.items() if k != "JOB_ID"}
p = subprocess.run([sys.executable, "-m", "rmfit.cli", "/nonexistent_campaign", "status"], env=env_login,
                   capture_output=True, text=True)
check("not in a job: no guard", "split at its commas" not in p.stderr and "shared libraries" not in p.stderr, p.stderr.strip()[-120:])
print("ALL OK" if ok else "FAILED")
sys.exit(0 if ok else 1)
