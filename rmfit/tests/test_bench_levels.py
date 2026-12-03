#!/usr/bin/env python3
"""bench.level_difference (2026-11-25): a run that beats its reference with a different level set is EXTRA-LEVELS, not
REFERENCE-SUSPECT.  Engine-free: two synthetic REVIEW.md level tables."""
import os, sys, tempfile
sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from rmfit.bench import bench as bb

HEAD = "## Levels inside the data range\n\n| level | Ex | Gamma | data sets | points | local Ex spacing | target-int segments |\n|---|---|---|---|---|---|---|\n"
REF = HEAD + "| 2+ | 12.9487 | 357 keV | a | 1 | | |\n| 3- | 13.1374 | 105 keV | a | 1 | | |\n\n## Figures\n| 9- | 1.0 | 1 keV | x | 1 | | |\n"
RUN = (HEAD + "| 2+ | 12.9482 | 358 keV | a | 1 | | |\n| 3- | 12.9897 | 233 eV | a | 1 | | |\n| 3- | 13.1371 | 104 keV | a | 1 | | |\n"
       "| 6+ | 11.4389 | ? | a | 1 | | |\n")
fails = []


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  -- {info}"))
    if not ok:
        fails.append(name)


with tempfile.TemporaryDirectory() as d:
    pr, pu = os.path.join(d, "ref.md"), os.path.join(d, "run.md")
    open(pr, "w").write(REF)
    open(pu, "w").write(RUN)
    lv = bb.review_levels(pr)
    check("only the level table is read (the row after ## Figures is not)", [x[0] for x in lv] == ["2+", "3-"], str(lv))
    extra, missing = bb.level_difference(pu, pr)
    check("extra = the narrow 3- only (matched within 30 keV, '?' = switched off)", extra == ["3- 12.9897 (233 eV)"], str(extra))
    check("nothing missing", missing == [], str(missing))
    check("same file: no difference", bb.level_difference(pr, pr) == ([], []))
    check("no REVIEW.md: (None, None)", bb.level_difference(os.path.join(d, "x.md"), pr) == (None, None))
    # 2026-12-02: the energy window scales with the width
    row = lambda j, e, g: f"| {j} | {e} | {g} | a | 1 | | |\n"
    p1, p2 = os.path.join(d, "a.md"), os.path.join(d, "b.md")
    open(p1, "w").write(HEAD + row("4+", 14.50, "400 keV") + row("1-", 9.585, "390 keV") + row("2+", 11.52, "71 keV") + row("0+", 12.05, "1.5 keV"))
    open(p2, "w").write(HEAD + row("4+", 14.62, "380 keV") + row("1-", 9.90, "410 keV") + row("2+", 11.60, "75 keV") + row("0+", 12.09, "1.4 keV"))
    extra, missing = bb.level_difference(p1, p2)
    check("a 400 keV level moved by 120 keV is the same level", not any(x.startswith("4+") for x in extra + missing), str((extra, missing)))
    check("moved by 315 keV (more than half the broader width, 205 keV) it is not", "1- 9.5850 (390 keV)" in extra and "1- 9.9000 (410 keV)" in missing)
    check("a 71 keV level moved by 80 keV is not (half width 37.5 keV)", any(x.startswith("2+") for x in extra) and any(x.startswith("2+") for x in missing))
    check("a narrow level 40 keV away is not (30 keV floor)", any(x.startswith("0+") for x in extra))
    check("width_frac 0 gives the fixed window back", len(bb.level_difference(p1, p2, width_frac=0.0)[0]) == 4)
    open(p1, "w").write(HEAD + row("4+", 14.5729, "470 keV"))
    open(p2, "w").write(HEAD + row("4+", 14.5684, "349 keV") + row("4+", 14.5822, "217 keV"))
    extra, missing = bb.level_difference(p1, p2)
    check("one level against a close pair: nearest first, the other one is missing", extra == [] and missing == ["4+ 14.5822 (217 keV)"], str((extra, missing)))
    check("widths: units read", abs(bb._gamma_mev("233 eV") - 2.33e-4) < 1e-12 and bb._gamma_mev("2.13 MeV") == 2.13 and bb._gamma_mev("?") == 0.0)
print(f"FAILED {len(fails)}: " + ", ".join(fails) if fails else "all ok")
sys.exit(1 if fails else 0)
