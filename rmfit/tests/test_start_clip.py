#!/usr/bin/env python3
"""local.start_clip_report / polish (2026-12-03): a start outside the bounds is reported parameter by parameter with the
objective before and after the clip, never clipped in silence (engine-free: a quadratic evaluator)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from rmfit import local as L

fails = []


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  -- {info}"))
    if not ok:
        fails.append(name)


class Q:
    """objective = sum (x - t)^2 with the minimum at t."""
    def __init__(self, t):
        self.t = np.asarray(t, float)
        self.keys = [f"p{i}" for i in range(len(t))]

    def objective(self, x):
        return float(np.sum((np.asarray(x) - self.t) ** 2))


ev = Q([0.0, 3.0, -2.0, 0.5])
b = L.Bounds(lb=np.array([-1.0, -1.0, -1.0, -1.0]), ub=np.array([1.0, 1.0, 1.0, 1.0]), fixed=np.zeros(4, bool))
r = L.start_clip_report(ev, [0.0, 3.0, -2.0, 0.5], b)
check("two parameters outside: n 2, keys p1 and p2", r["n"] == 2 and [x[1] for x in r["rows"]] == ["p1", "p2"], str(r and r["rows"]))
check("objective before 0, after 4 + 1 (to within the clip margin)", r["objective_before"] == 0.0 and abs(r["objective_after"] - 5.0) < 1e-6, str(r))
check("a clip that raises the objective is a WARNING with the old and new values", r["text"].startswith("WARNING") and "p1: 3 -> 1" in r["text"], r["text"])
check("inside the bounds: None", L.start_clip_report(ev, [0.0, 0.9, -0.9, 0.5], b) is None)
check("exactly on a bound (the clip's own margin): not a change", L.start_clip_report(ev, [1.0, -1.0, 0.0, 0.0], b) is None)
ev2 = Q([0.0, 0.0, 0.0, 0.0])
r2 = L.start_clip_report(ev2, [0.0, 3.0, 0.0, 0.0], b)
check("a clip that lowers the objective is a note, not a warning", r2["text"].startswith("note:"), r2["text"])
r3 = L.start_clip_report(ev, [0.2, 3.0, -2.0, 0.5], b, evaluate=False)
check("evaluate=False: no objectives", r3["objective_before"] is None and "objective" not in r3["text"].split(";")[0])
many = L.Bounds(lb=-np.ones(60), ub=np.ones(60), fixed=np.zeros(60, bool))
r4 = L.start_clip_report(Q(np.zeros(60)), 5 * np.ones(60), many, max_lines=10)
check("a long list is cut and counted", r4["n"] == 60 and "... 50 more" in r4["text"])
print(f"FAILED {len(fails)}: " + ", ".join(fails) if fails else "all ok")
sys.exit(1 if fails else 0)
