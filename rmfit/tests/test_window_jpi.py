#!/usr/bin/env python3
"""Window scoping by J^pi, window-edge notes and parameters outside the box (2026-12-04), engine-free."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from rmfit import local as L
from rmfit.keys import ParamKey

fails = []


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  -- {info}"))
    if not ok:
        fails.append(name)


p = L.BoundsPolicy(theta2_cap=1.0, bg_energy=20.0,
                   width_bound_windows=[[12.9915, 12.9955, 188000.0, None, "7/2-"], [10.0, 10.1, 5000.0]],
                   theta2_cap_windows=[[8.0, 8.2, 4.0, "1/2+"], [9.0, 9.1, 2.0]],
                   width_floor_windows=[[11.0, 11.1, 50.0, 2, "3/2-"]])
check("width bound: a 5/2+ level inside a 7/2- window is not bounded", p.width_bound_for(12.9939, 1, "5/2+") is None)
check("width bound: the 7/2- level is", p.width_bound_for(12.9939, 1, "7/2-") == 188000.0)
check("width bound: no J^pi asked (a level-wide question) still matches", p.width_bound_for(12.9939) == 188000.0)
check("width bound: an unscoped window applies to every J^pi", p.width_bound_for(10.05, 3, "2+") == 5000.0)
check("cap: scoped window", p.cap_for(8.1, "1/2+") == 4.0 and p.cap_for(8.1, "3/2+") == 1.0 and p.cap_for(9.05, "3/2+") == 2.0)
check("floor: scoped window and pair", p.width_floor_for(11.05, 2, "3/2-") == 50.0 and p.width_floor_for(11.05, 2, "1/2-") is None
      and p.width_floor_for(11.05, 1, "3/2-") is None)
check("old 3- and 4-element entries unchanged", L.BoundsPolicy(width_bound_windows=[[1, 2, 7.0, 3]]).width_bound_for(1.5, 3, "1+") == 7.0
      and L.BoundsPolicy(theta2_cap_windows=[[1, 2, 5.0]]).cap_for(1.5, "1+") == 5.0)


class Ev:
    def __init__(self):
        self.keys = [ParamKey("energy", level="5/2+#13"), ParamKey("width", level="5/2+#13", pair=1, L=2, S=0.5),
                     ParamKey("energy", level="3/2+#2"), ParamKey("width", level="3/2+#2", pair=1, L=2, S=0.5)]
        self.level_energy = {"5/2+#13": 12.986449, "3/2+#2": 9.5}
        self.n_rmatrix = 4

    def wigner_amplitudes(self):
        return {1: 1.0, 3: 1.0}


ev = Ev()
pu = L.BoundsPolicy(bg_energy=20.0, width_bound_windows=[[12.9915, 12.9955, 188000.0]])
x = np.array([12.993904, 0.5, 9.5, 0.2])
notes = L.window_notes(ev, x, pu)
check("window edge between seed (12.986449) and current energy (12.993904): one note for that level",
      len(notes) == 1 and notes[0].startswith("5/2+#13") and "12.986449" in notes[0] and "12.993904" in notes[0], str(notes))
check("no note when the window is scoped to another J^pi",
      L.window_notes(ev, x, L.BoundsPolicy(bg_energy=20.0, width_bound_windows=[[12.9915, 12.9955, 188000.0, None, "7/2-"]])) == [])
check("no note when the level stays on one side", L.window_notes(ev, np.array([12.9870, 0.5, 9.5, 0.2]), pu) == [])
check("no windows: nothing to say", L.window_notes(ev, x, L.BoundsPolicy()) == [])
b = L.Bounds(lb=np.array([12.0, -0.3, 9.0, -1.0]), ub=np.array([13.0, 0.3, 10.0, 1.0]), fixed=np.zeros(4, bool))
rep = L.sanity(ev, x, L.BoundsPolicy(theta2_cap=10.0, bg_energy=20.0, e_window=1.0), bounds=b, transform=False)
check("sanity: the width at 0.5 against a bound of 0.3 is OUTSIDE, not 'at bound'",
      len(rep.bounds_outside) == 1 and "5/2+#13" in rep.bounds_outside[0] and not rep.bounds_hit, f"{rep.bounds_outside} {rep.bounds_hit}")
check("sanity summary says so and stays ok", rep.ok and "1 OUTSIDE the bounds" in rep.summary(), rep.summary())
print(f"FAILED {len(fails)}: " + ", ".join(fails) if fails else "all ok")
sys.exit(1 if fails else 0)
