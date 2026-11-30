"""rmfit.flatline: the flat-line test of a running AZURE2 fit and its job-script guard (engine-free)."""
import os
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from rmfit.flatline import parse_iterations, flat_status, check_log, guard  # noqa: E402

fails = []


def check(name, ok, extra=""):
    print(("  ok   " if ok else "  FAIL ") + name + (f"  -- {extra}" if extra and not ok else ""))
    if not ok:
        fails.append(name)


def line(it, x, tail=""):
    return f"\tIteration: {it:<6d} Chi-Squared: {x:g}{tail}\n"


# the shape of a real flat-lined fit: falls to 9214.74 by iteration 3570, then flat with excursions and thread noise
pts = [(10 * i, 12000.0 - (12000.0 - 9214.74) * min(1.0, i / 357.0)) for i in range(1, 358)]
flat = [(3570 + 10 * i, 9214.74 + (0.03 if i % 3 == 0 else 0.0)) for i in range(1, 400)]
flat[50] = (flat[50][0], 2.5e5)                                   # an excursion that comes back
log_lines = [line(it, x, "**WARNING: Park norm J = -1.69349e-05 is not positive") for it, x in pts + flat]

p = parse_iterations(log_lines)
check("parse: every line, warning text glued to the number", len(p) == len(pts) + len(flat))
st = flat_status(p)
check("flat after the plateau", st["flat"] and abs(st["best"] - 9214.74) < 1e-6, str(st))
check("plateau start is the iteration of the last real gain", st["best_iter"] == 3570, str(st["best_iter"]))
st = flat_status([q for q in p if q[0] <= 5000])
check("not flat before patience runs out (iteration 5000)", not st["flat"] and "improving" in st["why"], st["why"])
st = flat_status([q for q in p if q[0] <= 5070])
check("flat exactly at best_iter + patience (5070)", st["flat"], st["why"])
st = flat_status([(10 * i, 100.0) for i in range(1, 180)])
check("too early below min_iter even when flat", not st["flat"] and "too early" in st["why"], st["why"])
st = flat_status([(10 * i, 1.0e5 - 0.2 * i) for i in range(1, 1000)])
check("a slow steady gain above tol is not flat", not st["flat"], st["why"])
st = flat_status([(10 * i, 1.0e5 - 0.2 * i) for i in range(1, 1000)], tol=500.0)
check("the same gain is flat under a larger per-fit tol", st["flat"], st["why"])
st = flat_status([(10 * i, 6.0e5 - 0.01 * i) for i in range(1, 1000)])
check("relative tol on a large chi2 (gains of 0.1 per 100 iterations on 6e5)", st["flat"], st["why"])
p2 = parse_iterations(log_lines + [line(10, 9300.0), line(20, 9250.0)])
check("a restart (iteration number goes down) starts over", len(p2) == 2 and not flat_status(p2)["flat"])
check("no iteration lines", flat_status(parse_iterations(["hello\n"]))["n"] == 0)
check("nan is skipped", len(parse_iterations([line(10, 5.0), "Iteration: 20 Chi-Squared: nan\n"])) == 1)

tmp = tempfile.mkdtemp(prefix="flatline_")
log = os.path.join(tmp, "log_fit_0.txt")
open(log, "w").writelines(log_lines)
check("check_log reads a file", check_log(log)["flat"])
r = subprocess.run([sys.executable, "-m", "rmfit.flatline", log], capture_output=True, text=True,
                   cwd=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
check("CLI exit 3 and FLAT line", r.returncode == 3 and "FLAT at 9214.74 since iteration 3570" in r.stdout, r.stdout + r.stderr)

# guard: a shell (the "job") runs a long child named AZURE2_test; the guard snapshots param.fit and stops the child
fake = os.path.join(tmp, "AZURE2_test")
open(fake, "w").write("#!/bin/sh\nexec sleep 120\n")
import shutil
shutil.copy("/bin/sleep", fake)
param = os.path.join(tmp, "param.fit")
open(param, "w").write("params\n")
job = subprocess.Popen(["/bin/sh", "-c", f"{fake} 120; echo after > {tmp}/after"])
time.sleep(1.0)
rc = guard(log, job.pid, name="AZURE2", param=param, interval=0.2, max_checks=5)
job.wait(timeout=20)
snaps = [f for f in os.listdir(tmp) if f.startswith("param.fit.flat_")]
check("guard returns 3", rc == 3, str(rc))
check("guard snapshot of param.fit", len(snaps) == 1, str(snaps))
check("guard stopped the fit and the job script went on", os.path.exists(os.path.join(tmp, "after")))
check("guard wrote the .flatline note", os.path.exists(log + ".flatline"))
open(log, "w").writelines(log_lines[:100])
job = subprocess.Popen(["/bin/sh", "-c", f"{fake} 3"])
rc = guard(log, job.pid, name="AZURE2", param=param, interval=0.5)
check("guard leaves an improving fit alone and exits 0 when the job ends", rc == 0 and job.wait(timeout=10) == 0, str(rc))

print("test_flatline: " + ("PASS" if not fails else f"FAILED {len(fails)}: " + ", ".join(fails)))
sys.exit(1 if fails else 0)
