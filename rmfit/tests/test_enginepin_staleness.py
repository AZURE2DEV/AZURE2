#!/usr/bin/env python3
"""enginepin.pin_staleness (2026-12-03): a campaign's pin against the shared pointer (CURRENT, CURRENT_LOG), engine-free."""
import os, sys, tempfile, datetime as dt
sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
# the cases below build their own engines directories: keep the machine's site file (its engines_dir) and
# $RMFIT_ENGINES_DIR out, or the real pointer is read instead of the fixture's
os.environ.pop("RMFIT_ENGINES_DIR", None)
os.environ["RMFIT_SITE"] = os.path.join(tempfile.gettempdir(), "rmfit_staleness_no_site.json")
from rmfit import enginepin as E

fails = []


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + ("" if ok else f"  -- {info}"))
    if not ok:
        fails.append(name)


with tempfile.TemporaryDirectory() as d:
    open(os.path.join(d, "CURRENT"), "w").write("commit cccccccc1234\nengine x\n")
    open(os.path.join(d, "CURRENT_LOG"), "w").write(
        "2026-11-29 17:18 aaaaaaaa (was none) by u\n2026-12-05 10:00 bbbbbbbb (was AZURE2_frozen_aaaaaaaa) by u\n"
        "2026-12-08 09:00 cccccccc (was AZURE2_frozen_bbbbbbbb) by u\n")
    rec = lambda sha: dict(azure2_root=os.path.join(d, f"AZURE2_frozen_{sha}"), manifest_commit=sha + "77")
    t = lambda s: dt.datetime.strptime(s, "%Y-%m-%d %H:%M")
    s = E.pin_staleness(rec("cccccccc"), now=t("2026-12-20 00:00"))
    check("pin = pointer: current, no line", s["status"] == "current" and E.staleness_line(rec("cccccccc")) is None, str(s))
    s = E.pin_staleness(rec("aaaaaaaa"), now=t("2026-12-09 10:00"))
    check("clock from the move away from the pin (12-05 10:00): due, 3 days left", s["status"] == "due" and abs(s["days"] - 3.0) < 1e-6, str(s))
    s = E.pin_staleness(rec("aaaaaaaa"), now=t("2026-12-14 10:00"))
    check("OVERDUE by 2 days", s["status"] == "OVERDUE" and abs(s["days"] - 2.0) < 1e-6, str(s))
    line = E.staleness_line(rec("aaaaaaaa"), now=t("2026-12-14 10:00"))
    check("the OVERDUE line is a WARNING that names the parity check and the readme", line.startswith("WARNING") and "parity check" in line and "readme" in line, line)
    s = E.pin_staleness(rec("bbbbbbbb"), now=t("2026-12-09 09:00"))
    check("a later pin counts from its own move (12-08 09:00)", s["status"] == "due" and abs(s["days"] - 6.0) < 1e-6, str(s))
    s = E.pin_staleness(rec("dddddddd"), now=t("2026-12-04 21:00"))
    check("a pin never on the pointer: from the first move, not before the rule's start (12-03 21:00)", s["status"] == "due" and abs(s["days"] - 6.0) < 1e-6, str(s))
    check("no manifest commit: the commit from the directory name", E.pin_commit(dict(azure2_root="/x/AZURE2_frozen_1234abcd")) == "1234abcd")
check("a private build (no CURRENT beside it): None", E.pin_staleness(dict(azure2_root="/nowhere/AZURE2_frozen_aaaaaaaa")) is None)
check("no record: None", E.pin_staleness(None) is None and E.staleness_line({}) is None)
print(f"FAILED {len(fails)}: " + ", ".join(fails) if fails else "all ok")
sys.exit(1 if fails else 0)
