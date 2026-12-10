"""rmfit.levels, mirror levels (2026-12-09, trial method 9): the mirror nucleus's ENSDF levels against the compound
nucleus's known levels and the model.  Engine-free (synthetic level lists, a hand-written levels.json), both backends,
seconds; the AME2020 separation energies are used when pyazr 3 provides them.

Cases from the 17O/17F and 13C/13N pairs: a pair within the window; a Thomas-Ehrman shift beyond it paired by order
(13C 1/2+ 3.089 -> 13N 2.365, -724 keV); a capture-state entry at S_n (17O "1/2+ 4143.27") that is not a level; a
mirror level with no partner (MIRROR ONLY, open until a disposition); one covered by a model level of its J^pi; a J^pi
hint from a known level of tentative J^pi; self-conjugate nuclei have no mirror; the gate counts MIRROR ONLY rows."""
import json
import os
import sys
import tempfile

sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from rmfit import levels as lv  # noqa: E402

fails = []


def check(cond, msg, info=""):
    print(("  ok    " if cond else "  FAIL  ") + msg + ("" if cond or not info else f"  -- {info}"))
    if not cond:
        fails.append(msg)


def L(e, jp, w=None):
    return dict(energy=e, jp=jp, width_kev=w)


def main():
    check(lv.mirror_of("17F") == "17O" and lv.mirror_of("17o") == "17F" and lv.mirror_of("13N") == "13C"
          and lv.mirror_of("9Li") == "9C" and lv.mirror_of("26Mg") == "26Si", "mirror_of: Z and N exchanged")
    check(all(lv.mirror_of(x) is None for x in ("14N", "20Ne", "10B", "16O", "nonsense")), "self-conjugate or unreadable: no mirror")

    # compound nucleus 13N (known), mirror 13C
    known = [L(0.0, "1/2-"), L(2.365, "1/2+", 31.7), L(3.502, "3/2-", 62), L(3.547, "5/2+", 47), L(6.36, "(3/2,5/2)+")]
    mirror = [L(0.0, "1/2-"), L(3.0894, "1/2+"), L(3.6845, "3/2-"), L(3.8538, "5/2+"), L(4.9463, "1/2+"),
              L(6.40, "7/2+", 5.0), L(6.86, "5/2+", 6.0), L(7.55, "5/2-", 1.2)]
    model = [("1/2-", 0.0), ("1/2+", 2.37), ("3/2-", 3.50), ("5/2+", 3.55), ("5/2-", 7.30)]
    seps = [("S_n", 4.9463), ("S_p", 17.5334), ("S_a", 10.6484)]
    rows, shift = lv.match_mirror(known, mirror, model, (1.9, 8.0), mirror_seps=seps)
    by = {round(r["mirror_energy"], 4): r for r in rows}
    check(by[3.6845]["status"] == "partner" and "3.5020" in by[3.6845]["partner"], "3/2- pairs within the window", by[3.6845])
    check(by[3.0894]["status"] == "partner" and "by order" in by[3.0894]["partner"] and "2.3650" in by[3.0894]["partner"],
          "the 1/2+ Thomas-Ehrman shift (-724 keV) pairs by order", by[3.0894])
    check(by[4.9463]["status"] == "at threshold", "a widthless entry at S_n is a capture state, not a level", by[4.9463])
    check(-0.35 < shift < -0.15, f"median shift from the window pairs ({shift * 1e3:+.0f} keV)")
    check(by[6.86]["status"] == "MIRROR ONLY" and "6.3600" in by[6.86]["hint"],
          "a mirror 5/2+ with no partner is MIRROR ONLY, with the tentative (3/2,5/2)+ as a J^pi hint", by[6.86])
    check(by[6.40]["status"] == "MIRROR ONLY", "a mirror 7/2+ with no partner and no model level is MIRROR ONLY", by[6.40])
    check(by[7.55]["status"] == "in model" and "7.3000" in by[7.55]["model"], "a model 5/2- within the window covers the mirror 5/2-", by[7.55])
    check(round(min(r["expected"] for r in rows), 3) >= 1.9, "only rows whose expected energy is in the range")
    check(len(lv.open_rows(rows)) == 2, "two open rows (the two MIRROR ONLY)", [lv._row_label(r) for r in lv.open_rows(rows)])

    # the table, dispositions and the gate through levels.json
    with tempfile.TemporaryDirectory() as tmp:
        for r in rows:
            r.setdefault("disposition", "")
        res = dict(cn="13N", ex=[1.9, 8.0], ex_given=True, model=os.path.join(tmp, "m.azr"), source="test", rows=[], extra=[],
                   mirror=dict(cn="13C", shift=shift, npairs=2, window_kev=lv.MIRROR_KEV, note=""), mirror_rows=rows)
        json.dump(res, open(os.path.join(tmp, "levels.json"), "w"))
        lv.write_table(os.path.join(tmp, "LEVELS.md"), "13N", (1.9, 8.0), [], [], "m.azr", mirror=lv._mirror_of_res(res))
        md = open(os.path.join(tmp, "LEVELS.md")).read()
        check("## Mirror levels: ENSDF 13C" in md and "MIRROR ONLY" in md and "**2 open**" in md, "LEVELS.md has the mirror table", md[:400])
        why = lv.gate_reason(tmp, {})
        check(why is not None and "mirror 6.4000 7/2+" in why, "the gate names the open mirror rows", why)
        lv.set_disposition(tmp, 6.40, "outside the data", why="no data near 6.3 MeV", who="test")
        lv.set_disposition(tmp, 6.86, "to test")
        why = lv.gate_reason(tmp, {})
        check(why is not None and "6.8600" in why and "6.4000" not in why, "'to test' keeps a mirror row open, a closing one clears it", why)
        lv.set_disposition(tmp, 6.86, "evaluator: leave out", why="test", who="test")
        check(lv.gate_reason(tmp, {}) is None, "all rows closed: the gate opens")
        try:
            lv.set_disposition(tmp, 3.6845, "outside the data", why="x")
            ok = False
        except SystemExit as err:
            ok = "partner" in str(err)
        check(ok, "a partner row takes no disposition")
        # dispositions survive a re-run (apply_mirror_dispositions)
        again, _ = lv.match_mirror(known, mirror, model, (1.9, 8.0), mirror_seps=seps)
        again = lv.apply_mirror_dispositions(again, json.load(open(os.path.join(tmp, "levels.json"))))
        check(not lv.open_rows(again), "dispositions carried over on a re-run")

    # the AME2020 table, where pyazr 3 has it
    seps = lv.separation_energies("17O")
    if seps:
        sn = dict(seps).get("S_n")
        check(sn is not None and abs(sn - 4.1431) < 1e-3, f"S_n(17O) from AME2020 ({sn})")
        check(lv.at_threshold(L(4.14327, "1/2+"), seps) == f"S_n {sn:.4f}" and lv.at_threshold(L(4.14327, "1/2+", 1.0), seps) is None,
              "the 17O capture state is at S_n; an entry with a width is not flagged")
    else:
        print("  skip  AME2020 separation energies (pyazr.sources.masses not in this pyazr)")
    print(f"{'FAIL' if fails else 'PASS'}: {len(fails)} failure(s)" + (f": {fails}" if fails else ""))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
