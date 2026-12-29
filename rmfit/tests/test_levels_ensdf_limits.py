"""rmfit.levels, ENSDF widths given as limits (2026-12-16): a bound is never taken as the width.

ENSDF gives some widths and half-lives as limits; pyazr's fetch_levels dropped the limit until 2026-12-16, so 19F at
8.199 MeV ("LT 0.8 keV") entered LEVELS.md and the drive's broad-first order as a 0.8 keV width.  pyazr now gives
Level.half_life_limit / half_life_unit (and width_limit for width_kev).  Checks, engine-free on stand-in levels with
the values the services gave for 19F on 2026-12-16: a limit quoted on a width keeps its direction, one quoted on a
half-life turns round; an upper limit gives no width for matching and ordering, a lower limit and "AP" give the value;
the table prints "<0.8", ">0.0024", "~300"; an upper limit does not widen the match window; a limited width is a width
for the capture-state test; a level from an older pyazr (no limit fields) is read as before; drive uses the same rule."""
import os
import sys
import tempfile

sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from rmfit import levels as lv  # noqa: E402
from rmfit import drive  # noqa: E402

fails = []


def check(cond, msg, info=""):
    print(("  ok    " if cond else "  FAIL  ") + msg + ("" if cond or not info else f"  -- {info}"))
    if not cond:
        fails.append(msg)


class Lv:
    """A pyazr Level as fetch_levels gives it (only the fields rmfit reads)."""

    def __init__(self, e, half_life_sec=None, limit=None, unit=None, width_kev=None, width_limit=None, jp=""):
        self.energy_mev, self.jp, self.half_life_sec, self.width_kev = e, jp, half_life_sec, width_kev
        if limit is not None:                       # pyazr >= 2026-12-16
            self.half_life_limit, self.half_life_unit = limit, unit or ""
        if width_limit is not None:
            self.width_limit = width_limit


def main():
    f8199 = Lv(8.199, 5.702971438392322e-19, "LT", "keV", jp="(5/2+)")             # LiveChart: LT 0.8 keV
    f6500 = Lv(6.500, 1.9009904794641071e-16, "GT", "eV", jp="11/2+")              # GT 2.4 eV
    f8650 = Lv(8.650, 1.5207923835712858e-21, "AP", "keV", jp="1/2+")              # AP 300 keV
    t_lt = Lv(5.0, 1e-14, "LT", "fs")                                              # half-life below 10 fs
    nndc = Lv(8.199, 5.702971438392322e-19, "LT", "keV", width_kev=0.8, width_limit="LT")
    old = Lv(8.199, 5.702971438392322e-19)                                         # pyazr before the limit
    nounit = Lv(8.199, 5.702971438392322e-19, "LT", "")

    check(lv.ensdf_width(f8199) == (0.8, "LT") and lv.ensdf_width_kev(f8199) is None and lv.ensdf_width_text(f8199) == "<0.8",
          "19F 8.199 'LT 0.8 keV': an upper limit on the width, no width for matching, '<0.8'",
          (lv.ensdf_width(f8199), lv.ensdf_width_kev(f8199), lv.ensdf_width_text(f8199)))
    check(lv.ensdf_width(nndc) == (0.8, "LT") and lv.ensdf_width_kev(nndc) is None,
          "the same from the NNDC source (width_kev 0.8 with width_limit LT)", lv.ensdf_width(nndc))
    check(lv.ensdf_width(f6500) == (0.0024, "GT") and lv.ensdf_width_kev(f6500) == 0.0024 and lv.ensdf_width_text(f6500) == ">0.0024",
          "19F 6.5 'GT 2.4 eV': a lower limit is used (at least that broad), '>0.0024'", lv.ensdf_width(f6500))
    check(lv.ensdf_width_kev(f8650) == 300.0 and lv.ensdf_width_text(f8650) == "~300", "AP 300 keV: the value, '~300'",
          (lv.ensdf_width_kev(f8650), lv.ensdf_width_text(f8650)))
    w, limit = lv.ensdf_width(t_lt)
    check(limit == "GT" and abs(w - 4.562e-5) < 1e-8 and lv.ensdf_width_kev(t_lt) == w,
          "a half-life below 10 fs is a width ABOVE 46 eV (the limit turns round)", (w, limit))
    check(lv.ensdf_width(nounit)[1] == "?" and lv.ensdf_width_kev(nounit) is None and lv.ensdf_width_text(nounit) == "?0.8",
          "a limit without its unit: direction unknown, no width", lv.ensdf_width(nounit))
    check(lv.ensdf_width(old) == (0.8, "") and lv.ensdf_width_kev(old) == 0.8,
          "an older pyazr level (no limit fields): read as before", lv.ensdf_width(old))
    check(drive._ensdf_width_kev(f8199) is None and drive._ensdf_width_kev(f8650) == 300.0,
          "drive._ensdf_width_kev follows the same rule")

    # an upper limit does not widen the match window: "<50 keV" at 8.160 with a model level 20 keV away
    known = [dict(energy=8.160, jp="", width_kev=lv.ensdf_width_kev(Lv(8.16, 9.124754301427715e-21, "LT", "keV")),
                  width_text="<50")]
    rows, extra = lv.match_levels(known, [("5/2+", 8.180)], match_kev=10.0)
    check(rows[0]["status"] == "MISSING" and rows[0]["width_text"] == "<50", "'<50 keV' is not a 50 keV width in the match", rows[0])
    rows, extra = lv.match_levels([dict(known[0], width_kev=50.0, width_text="")], [("5/2+", 8.180)], match_kev=10.0)
    check(rows[0]["status"] == "in model", "(control: a 50 keV width matches 20 keV away)", rows[0])

    check(lv.at_threshold(dict(energy=8.199, width_kev=None, width_text="<0.8"), [("S_x", 8.199)]) is None
          and lv.at_threshold(dict(energy=8.199, width_kev=None, width_text=""), [("S_x", 8.199)]) == "S_x 8.1990",
          "a limited width is a width for the capture-state test")

    with tempfile.TemporaryDirectory() as d:
        known = [dict(energy=8.199, jp="(5/2+)", width_kev=None, width_text="<0.8"),
                 dict(energy=8.650, jp="1/2+", width_kev=300.0, width_text="~300")]
        rows, extra = lv.match_levels(known, [("1/2+", 8.66)])
        path = os.path.join(d, "LEVELS.md")
        lv.write_table(path, "19F", (8.0, 9.0), rows, extra, "model.azr")
        text = open(path).read()
        check("| 8.1990 | (5/2+) | <0.8 |" in text and "| 8.6500 | 1/2+ | ~300 |" in text, "LEVELS.md prints the limits",
              [l for l in text.splitlines() if l.startswith("| 8.")])

    print("FAILED: " + ", ".join(fails) if fails else "PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
