#!/usr/bin/env python3
"""polish judges its result against the start AS GIVEN, not against the start clipped into the bounds (2026-12-04), with
the real engine on 13N (either backend).  One campaign adopted 529,735.6 from an actual start of 522,809.2 because the
"never hand back something worse" test inside the fit saw only the clipped start.
  - a start whose free width is clipped to a tenth of its value, polished for one evaluation: status "rejected", the
    start returned unchanged, objective = the start's, the clip report kept on the result;
  - the same start inside the bounds: no clip report, the usual result.
Run: python3 rmfit/tests/test_polish_unclipped_13n.py   (under a minute)"""
import os, sys, shutil, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from _fixtures import AZURE2_SRC  # noqa: E402
from rmfit.backend import AzrModel  # noqa: E402
from rmfit.engine import SingleSession  # noqa: E402
from rmfit import local as L  # noqa: E402
fails = []


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  -- {info}"), flush=True)
    if not ok:
        fails.append(name)


def main():
    tmp = tempfile.mkdtemp(prefix="rmfit_unclip_")
    try:
        shutil.copytree(os.path.join(AZURE2_SRC, "tests", "13N", "data"), os.path.join(tmp, "data"))
        os.makedirs(os.path.join(tmp, "output"))
        m = AzrModel.from_file(os.path.join(AZURE2_SRC, "tests", "13N", "13N.azr"))
        m.set_output_dir(os.path.join(tmp, "output"))
        azr = m.write(os.path.join(tmp, "13N.azr"))
        with SingleSession(azr, cwd=tmp, flags=dict(use_brune=True), name="unclip") as ev:
            pol = L.BoundsPolicy(theta2_cap=50.0, bg_theta2_cap=500.0, bg_energy=20.0)
            x0 = np.asarray(ev.x0, float)
            b = L.default_bounds(ev, x0, pol)
            gW = ev.wigner_amplitudes()
            o0 = float(ev.objective(x0))
            # the free width whose clip to a tenth raises the objective most (the fixture is not at its minimum, so some
            # clips lower it)
            rise = {}
            for jj, k in enumerate(ev.keys):
                if k.kind == "width" and jj in gW and not b.fixed[jj] and x0[jj] != 0:
                    xt = x0.copy(); xt[jj] *= 0.1
                    rise[jj] = float(ev.objective(xt)) - o0
            j = max(rise, key=rise.get)
            check("a width whose clip raises the objective exists", rise[j] > 0, str(rise))
            b.lb[j], b.ub[j] = -0.1 * abs(x0[j]), 0.1 * abs(x0[j])
            lines = []
            r = L.polish(ev, x0, bounds=b, policy=pol, max_nfev=1, log=lines.append, judge_unclipped=True)
            check("clip reported with the key", any(str(ev.keys[j]) in l for l in lines), "\n".join(lines)[:400])
            check("status rejected, the start returned unchanged", r.status == "rejected" and np.array_equal(r.x, x0), f"{r.status}")
            check("objective = the start as given", abs(r.objective - o0) <= 1e-9 * max(1.0, abs(o0)), f"{r.objective} vs {o0}")
            check("the clip report is on the result", r.clipped is not None and r.clipped["n"] == 1 and r.clipped["objective_after"] > o0,
                  str(r.clipped))
            r3 = L.polish(ev, x0, bounds=b, policy=pol, max_nfev=1, log=lambda *a: None)
            check("without judge_unclipped (a tightening stage clips on purpose): not rejected for it", r3.status != "rejected"
                  and not np.array_equal(r3.x, x0), r3.status)
            b2 = L.default_bounds(ev, x0, pol)
            r2 = L.polish(ev, x0, bounds=b2, policy=pol, max_nfev=3, log=lambda *a: None)
            check("inside the bounds: no clip report, not rejected for it", r2.clipped is None and r2.objective <= o0 * (1 + 1e-12),
                  f"{r2.status} {r2.objective} {o0}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("FAILED: " + ", ".join(fails) if fails else "all ok")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
