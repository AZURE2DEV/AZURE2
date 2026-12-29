#!/usr/bin/env python3
"""The drive's broad-level step (2026-12-15, trial method 6), engine-free on the dry-drive stub campaign:
  (a) defaults (rev 6, 2026-12-16): broadscan_flags 5, broad_jpi_each True, broad_seed_kev 100, window 1.0; the step is
      not due with broadscan_flags 0, nor with broadscan_flags set while broad_seed_kev is 0.
  (b) _broad_flags: only HIGH broad-level-averages-peaks flags inside the fit window, ranked by excess chi2 within
      +-0.5 MeV, at least 0.15 MeV apart, at most broadscan_flags.
  (c) _broadscan: the review (stubbed) -> run_levelscan at the flagged energies with the broad template settings ->
      one candidate per flag (top broadscan_jpis distinct J^pi, no channels, width broadscan_gamma_kev, energy free,
      source broadscan, a hypothesis); once per cycle; a review that raises or has no per-point table gives None.
  (d) _broad_add with broad_jpi_each: every J^pi tested with adopt=False, local release and policy e_window widened to
      broad_seed_window_mev during the tests and restored after; the accepted J^pi with the larger gain adopted; none
      accepted -> nothing adopted.
  (e) STRUCTURE_ADD on a broadscan candidate counts one level test per J^pi and records the adopted level; with an empty
      broad queue and the step due it goes to LEVELSCAN.
  (f) Campaign._run_level_add takes adopt (default True).
Seconds; no engine evaluation.  Run:  python3 rmfit/tests/test_p3_drive_broadscan.py"""
import dataclasses, inspect, json, os, shutil, sys, tempfile, types
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ.pop("JOB_ID", None)
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test; this process runs pyazr 2")
    sys.exit(77)
import numpy as np  # noqa: E402
import test_p3_drive_dry as tdd  # noqa: E402
from rmfit import drive as dv  # noqa: E402
from rmfit import review as rv_mod  # noqa: E402
from rmfit.spec import Finding  # noqa: E402
from rmfit.local import BoundsPolicy  # noqa: E402

FAILS = []


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + (f"  -- {info}" if info and not ok else ""), flush=True)
    if not ok:
        FAILS.append(name)


def fake_review():
    fs = [Finding("HIGH", "broad-level-averages-peaks", "2+ 3.0000 G=1.2 MeV: a level 1.2 MeV wide spans 4 visible unfitted peaks"),
          Finding("HIGH", "broad-level-averages-peaks", "3- 3.0500 G=1.5 MeV: a level 1.5 MeV wide spans 3 visible unfitted peaks"),
          Finding("HIGH", "broad-level-averages-peaks", "0+ 4.2000 G=2 MeV: a level 2 MeV wide spans 5 visible unfitted peaks"),
          Finding("HIGH", "broad-level-averages-peaks", "1- 6.0000 G=1.1 MeV: outside the fit window"),
          Finding("MEDIUM", "broad-level-averages-peaks", "2- 2.0000 G=500 keV: a MEDIUM flag"),
          Finding("HIGH", "grid-exploited", "another HIGH flag")]
    # chi2 per point: heavy near 4.2 (excess 5 x 99), then near 2.6 (inside +-0.5 of 3.0 and of 3.05); 2.52 only inside 3.0's
    ex = np.array([4.1, 4.2, 4.25, 4.3, 4.4, 2.6, 2.6, 2.6, 2.52, 3.65, 2.0, 2.0])
    chi2 = np.array([100.0, 100, 100, 100, 100, 50, 50, 50, 11, 20, 1000, 1000])
    tab = types.SimpleNamespace(ex=ex, chi2=chi2)
    return dict(path="REVIEW_broadscan.md", counts={"HIGH": 5}, findings=fs, review=types.SimpleNamespace(tab=tab))


class Rec(tdd.StubCampaign):
    def __init__(self, d, decisions):
        super().__init__(d, decisions)
        self.policy = BoundsPolicy(e_window=0.3)
        self.add_log = []
        self.scan_kw = None
        self.script = {}

    def run_levelscan(self, top=3, gamma_kev=None, ex_range=None, refit=0, note="", **kw):
        self.scan_kw = dict(kw, top=top, gamma_kev=gamma_kev, refit=refit)
        res = []
        for e in kw.get("ex") or []:
            if abs(e - 4.2) < 1e-6:
                bg = [dict(jpi="5/2-", ex=4.5, gain=10.0), dict(jpi="5/2-", ex=4.2, gain=8.0),
                      dict(jpi="3/2+", ex=4.2, gain=5.0), dict(jpi="1/2+", ex=3.9, gain=1.0)]
            else:
                bg = [dict(jpi="1/2-", ex=2.7, gain=3.0), dict(jpi="3/2-", ex=3.0, gain=-2.0)]
            res.append(dict(ex=e, gamma_kev=gamma_kev, best_global=bg))
        return dict(candidates=[], results=res)

    def run_level_add(self, cand, jpis=None, global_nfev=150, pinned_nfev=60, note="", **kw):
        j = (jpis or [cand.jpi])[0]
        self.add_log.append(dict(jpi=j, adopt=kw.get("adopt"), local_release=kw.get("local_release"),
                                 e_window=self.policy.e_window, broad_seed_kev=kw.get("broad_seed_kev")))
        out, delta, sid = self.script.get(j, ("marginal", 10.0, 50))
        return dict(outcome=out, jpi=j, delta=delta, structure=sid, energy=cand.energy, energy_fit=cand.energy)


def driver(tmp):
    base = tdd.make_dir(tmp)
    d = dv.Driver(tmp, base=base, local=True)
    d._campaign = Rec(tmp, d.decisions)
    return d


def part_a(tmp):
    S = dv.DEFAULT_STRUCTURE
    check("(a) defaults (rev 6): broadscan_flags 5, broad_jpi_each True, broad_seed_kev 100, window 1.0, gamma 2500, jpis 2",
          S.get("broadscan_flags") == 5 and S.get("broad_jpi_each") is True and S.get("broad_seed_window_mev") == 1.0
          and S.get("broad_seed_kev") == 100.0
          and S.get("broadscan_gamma_kev") == 2500.0 and S.get("broadscan_jpis") == 2, str({k: S.get(k) for k in S if "broad" in k}))
    d = driver(tmp)
    d.structure["broadscan_flags"] = 0
    check("(a) not due with broadscan_flags 0", d._broadscan_due() is False)
    d.structure["broadscan_flags"] = 2
    d.structure["broad_seed_kev"] = 0.0
    check("(a) not due with broadscan_flags 2 but broad_seed_kev 0", d._broadscan_due() is False)
    d.structure["broad_seed_kev"] = 100.0
    check("(a) due with broadscan_flags 2 and broad_seed_kev 100 (empty bank)", d._broadscan_due() is True)


def part_b(tmp):
    d = driver(tmp)
    fl = d._broad_flags(fake_review(), 2, 1.9, 4.5, [])
    got = [(round(f[0], 3), f[1]) for f in fl]
    check("(b) HIGH flags in the window ranked by excess chi2, 0.15 MeV apart, at most 2: 0+ 4.2 then 2+ 3.0", got == [(4.2, "0+"), (3.0, "2+")],
          str(fl))
    check("(b) excess chi2 of the 4.2 flag = 5 x 99", fl and abs(fl[0][3] - 495.0) < 1e-6, str(fl))
    fl3 = d._broad_flags(fake_review(), 5, 1.9, 4.5, [dict(energy=4.1, source="broadscan")])
    check("(b) a flag within 0.3 MeV of an earlier broadscan candidate is skipped; the 3.05 flag stays out (0.05 MeV from 3.0, smaller excess)",
          [round(f[0], 3) for f in fl3] == [3.0], str(fl3))


def part_c(tmp):
    d = driver(tmp)
    c = d._campaign
    d.structure.update(broadscan_flags=2, broad_seed_kev=100.0)
    orig = rv_mod.review_campaign
    seen = {}

    def fake(cmp, **kw):
        seen.update(kw)
        return fake_review()
    rv_mod.review_campaign = fake
    try:
        r = d._broadscan()
    finally:
        rv_mod.review_campaign = orig
    check("(c) the review is run without figures or grid check, into broadscan/",
          seen.get("figures") == 0 and seen.get("grid_check") is False and os.path.basename(os.path.dirname(str(seen.get("path", "")))) == "broadscan", str(seen))
    kw = c.scan_kw or {}
    check("(c) run_levelscan at the two flags with the broad template settings",
          kw.get("ex") == [4.2, 3.0] and kw.get("gamma_kev") == 2500.0 and tuple(kw.get("ex_offsets") or ()) == (-0.3, 0.0, 0.3)
          and tuple(kw.get("scales") or ()) == (0.4, 1.0, 2.0) and kw.get("refit") == 0, str(kw))
    bank = json.load(open(os.path.join(tmp, "candidates.json")))["candidates"]
    bs = [b for b in bank if b.get("source") == "broadscan"]
    check("(c) two broadscan candidates appended", len(bs) == 2, str(bank))
    if len(bs) == 2:
        a, b = bs
        check("(c) candidate 1: energy of the screen's best (4.5), J^pi top two distinct (5/2-, 3/2+), no channels, width 2500, energy free",
              a["energy"] == 4.5 and a["jpis"] == ["5/2-", "3/2+"] and a["jpi"] == "5/2-" and a["channels"] == []
              and a["width_kev"] == 2500.0 and a["energy_fixed"] is False and "broad-level-averages-peaks" in a["hypothesis"], str(a))
        check("(c) candidate 2: a negative screen gain still names the J^pi (1/2-, 3/2-)", b["jpis"] == ["1/2-", "3/2-"], str(b))
    check("(c) returns next with a message", isinstance(r, tuple) and r[0] == "next", str(r))
    check("(c) once per cycle: not due again", d._broadscan_due() is False)
    d.counters["broadscan_rounds"] = 0
    d.state["tested_candidates"] = []
    check("(c) not due while broad candidates are untested", d._broadscan_due() is False)
    # the step is on by default since rev 6: a review that fails or has no per-point table must not stop the drive
    d2 = driver(os.path.join(tmp, "robust"))
    d2.structure.update(broadscan_flags=2, broad_seed_kev=100.0)

    def boom(cmp, **kw):
        raise RuntimeError("no output")
    rv_mod.review_campaign = boom
    try:
        r2 = d2._broadscan()
    finally:
        rv_mod.review_campaign = orig
    check("(c) a review that raises: None (the residual scan goes on), counted as this cycle's round",
          r2 is None and d2.counters.get("broadscan_rounds") == 1, str(r2))
    check("(c) a review without a per-point table gives no flags",
          d2._broad_flags({"review": None, "findings": []}, 2, None, None, []) == [] and d2._broad_flags(None, 2, None, None, []) == [])


def part_d(tmp):
    d = driver(tmp)
    c = d._campaign
    d.structure.update(broad_seed_kev=100.0, broad_jpi_each=True, broad_seed_window_mev=1.0, local_release_mev=0.5)
    from rmfit.structure import LevelCandidate
    cand = LevelCandidate(energy=4.5, jpi="5/2-", channels=[], source="broadscan", note="h", energy_fixed=False, width_kev=2500.0)
    c.script = {"5/2-": ("accept", 100.0, 11), "3/2+": ("accept", 300.0, 12)}
    st = d._broad_add(c, cand, ["5/2-", "3/2+"])
    check("(d) each J^pi tested with adopt=False", [(r["jpi"], r["adopt"]) for r in c.add_log] == [("5/2-", False), ("3/2+", False)], str(c.add_log))
    check("(d) local release max(0.5, 1.0) = 1.0 and policy e_window 1.0 during the tests",
          all(r["local_release"] == 1.0 and r["e_window"] == 1.0 for r in c.add_log), str(c.add_log))
    check("(d) policy e_window restored to 0.3 after", c.policy.e_window == 0.3, str(c.policy.e_window))
    check("(d) the larger accepted gain adopted (structure 12)", ("adopt", 12) in c.calls and ("adopt", 11) not in c.calls, str(c.calls))
    check("(d) result: 3/2+, n_tests 2, jpi_each summary", st.get("jpi") == "3/2+" and st.get("n_tests") == 2 and "5/2- accept" in st.get("jpi_each", ""),
          str(st))
    c.calls.clear(); c.add_log.clear()
    c.script = {"5/2-": ("marginal", 50.0, 21), "3/2+": ("live-harmful", -9.0, 22)}
    st = d._broad_add(c, cand, ["5/2-", "3/2+"])
    check("(d) none accepted -> nothing adopted; best by gain returned (5/2- marginal)",
          not any(k[0] == "adopt" for k in c.calls) and st.get("outcome") == "marginal" and st.get("jpi") == "5/2-", str((c.calls, st)))
    c.add_log.clear()
    d.structure["broad_jpi_each"] = False
    st = d._broad_add(c, cand, ["5/2-", "3/2+"])
    check("(d) broad_jpi_each False: one test, adopt left to the campaign (True), window still widened",
          len(c.add_log) == 1 and c.add_log[0]["adopt"] is True and c.add_log[0]["e_window"] == 1.0, str(c.add_log))


def part_e(tmp):
    d = driver(tmp)
    c = d._campaign
    d.structure.update(broad_seed_kev=100.0, broad_jpi_each=True, broadscan_flags=2)
    d.budget["level_tests_max"] = 10
    json.dump(dict(candidates=[dict(energy=4.5, jpi="5/2-", jpis=["5/2-", "3/2+"], channels=[], width_kev=2500.0, energy_fixed=False,
                                    source="broadscan", hypothesis="broad flag")]), open(os.path.join(tmp, "candidates.json"), "w"))
    d.state["tested_candidates"] = []
    d.counters["level_tests"] = 0
    d.counters["broadscan_rounds"] = 1
    c.script = {"5/2-": ("marginal", 50.0, 21), "3/2+": ("accept", 400.0, 22)}
    r = d._s_structure_add()
    check("(e) STRUCTURE_ADD on a broadscan candidate: two level tests counted", int(d.counters.get("level_tests", 0)) == 2,
          str((r, d.counters)))
    da = d.state.get("drive_added") or []
    check("(e) the adopted level is recorded (3/2+, structure 22)", len(da) == 1 and da[0]["jpi"] == "3/2+" and da[0]["structure"] == 22, str(da))
    check("(e) the broad seed reached run_level_add (broad_seed_kev 100)", all(x["broad_seed_kev"] == 100.0 for x in c.add_log), str(c.add_log))
    # empty broad queue + the step due -> LEVELSCAN
    d.counters["broadscan_rounds"] = 0
    d.state["broad_done"] = False
    r = d._s_structure_add()
    check("(e) broad queue empty and the step due -> LEVELSCAN", isinstance(r, tuple) and r[0] == "LEVELSCAN" and "broadscan" in r[1], str(r))


def part_f(tmp):
    from rmfit.campaign import Campaign
    p = inspect.signature(Campaign._run_level_add).parameters
    check("(f) Campaign._run_level_add has adopt=True", "adopt" in p and p["adopt"].default is True, str(list(p)))
    src = inspect.getsource(Campaign._run_level_add)
    check("(f) the accept adopts only when adopt is True", 'if outcome == "accept" and adopt:' in src)


def part_g(tmp):
    """structure.jpi_each: the first n J^pi of a scan candidate each tested in full, the best accepted adopted."""
    from rmfit.drive import DEFAULT_STRUCTURE
    check("(g) structure.jpi_each is off by default", DEFAULT_STRUCTURE.get("jpi_each") == 0, str(DEFAULT_STRUCTURE.get("jpi_each")))
    d = driver(tmp)
    c = d._campaign
    d.budget["level_tests_max"] = 10
    narrow = dict(energy=4.5, jpi="5/2-", jpis=["5/2-", "3/2+", "1/2-"], channels=[dict(pair=1, L=1, S=0.5, gamma=1000.0)], width_kev=40.0,
                  energy_fixed=True, source="levelscan", hypothesis="residual-run cluster")

    def run(**structure):
        json.dump(dict(candidates=[dict(narrow)]), open(os.path.join(tmp, "candidates.json"), "w"))
        d.state["tested_candidates"] = []; d.state["drive_added"] = []; d.state["broad_done"] = True
        d.counters["level_tests"] = 0; d.counters["broadscan_rounds"] = 1; d.counters["marginal_in_a_row"] = 0
        d.structure.update(dict(dict(jpi_each=0, broad_jpi_each=True, broad_seed_kev=100.0), **structure))
        c.calls.clear(); c.add_log.clear()
        return d._s_structure_add()

    c.script = {"5/2-": ("accept", 100.0, 31), "3/2+": ("accept", 300.0, 32), "1/2-": ("accept", 900.0, 33)}
    r = run()
    check("(g) off: one test with the whole J^pi list, adopt left to the campaign",
          len(c.add_log) == 1 and c.add_log[0]["adopt"] is True and int(d.counters["level_tests"]) == 1, str((r, c.add_log)))
    r = run(jpi_each=2)
    check("(g) jpi_each 2: the first two J^pi each tested with adopt=False, the third not",
          [(x["jpi"], x["adopt"]) for x in c.add_log] == [("5/2-", False), ("3/2+", False)], str(c.add_log))
    check("(g) the policy window and local release are the narrow ones (0.3; not the broad 1.0)",
          all(x["e_window"] == 0.3 and x["local_release"] != 1.0 for x in c.add_log), str(c.add_log))
    da = d.state.get("drive_added") or []
    check("(g) the larger accepted gain adopted and recorded (3/2+, structure 32); two tests counted",
          ("adopt", 32) in c.calls and ("adopt", 31) not in c.calls and len(da) == 1 and da[0]["jpi"] == "3/2+"
          and int(d.counters["level_tests"]) == 2, str((c.calls, da, d.counters)))
    c.script = {"5/2-": ("marginal", 50.0, 41), "3/2+": ("relocated", 400.0, 42), "1/2-": ("accept", 900.0, 43)}
    r = run(jpi_each=2)
    check("(g) none accepted: nothing adopted, no level recorded", not any(k[0] == "adopt" for k in c.calls)
          and not d.state.get("drive_added"), str((r, c.calls)))
    narrow["source"] = "ensdf"
    r = run(jpi_each=3)
    check("(g) a candidate that is not from a scan keeps the single test", len(c.add_log) == 1 and c.add_log[0]["adopt"] is True, str(c.add_log))
    narrow["source"] = "levelscan"; narrow["jpis"] = ["5/2-"]
    r = run(jpi_each=3)
    check("(g) one J^pi: the single test", len(c.add_log) == 1 and c.add_log[0]["adopt"] is True, str(c.add_log))


def part_h(tmp):
    """structure.broadscan_entrance_lmax: every J^pi group of the first particle pair up to L, the screen's order first."""
    from _fixtures import copy_13n
    check("(h) DEFAULT_STRUCTURE broadscan_entrance_lmax is None (off)", dv.DEFAULT_STRUCTURE.get("broadscan_entrance_lmax", 0) is None)
    d = driver(tmp)
    c = d._campaign
    check("(h) off: no entrance list", d._entrance_jpis() == [])
    c.base_azr = copy_13n()
    from rmfit.backend import AzrModel
    from rmfit.structure import default_jpis
    mdl = AzrModel.from_file(c.base_azr)
    want = {L: [j for j in default_jpis(mdl) if any(ch.pair == 1 and int(round(ch.L)) <= L and not getattr(ch, "is_photon", False)
                                                     for lv in mdl.find(jpi=j) if lv.active for ch in lv.channels)] for L in (0, 1, 9)}
    d.structure["broadscan_entrance_lmax"] = 0
    g0 = d._entrance_jpis()
    d.structure["broadscan_entrance_lmax"] = 1
    g1 = d._entrance_jpis()
    d.structure["broadscan_entrance_lmax"] = 9
    g9 = d._entrance_jpis()
    check("(h) 13N: L <= 0 gives 1/2+ only; L <= 1 adds the p-wave groups; L <= 9 all groups of the pair",
          g0 == want[0] == ["1/2+"] and g1 == want[1] and set(g0) < set(g1) <= set(g9) and g9 == want[9], f"{g0} {g1} {g9}")
    c.base_azr = os.path.join(tmp, "missing.azr")
    check("(h) an unreadable model: [] (the option is ignored, the drive goes on)", d._entrance_jpis() == [])
    # _broadscan with the option: the screen's J^pi that are in the list first, then the rest of the list
    d.structure.update(broadscan_flags=2, broad_seed_kev=100.0)
    d._entrance_jpis = lambda: ["1/2+", "1/2-", "3/2-", "5/2-"]
    orig = rv_mod.review_campaign
    rv_mod.review_campaign = lambda cmp, **kw: fake_review()
    try:
        d._broadscan()
    finally:
        rv_mod.review_campaign = orig
    bs = [b for b in json.load(open(os.path.join(tmp, "candidates.json")))["candidates"] if b.get("source") == "broadscan"]
    check("(h) candidate 1 (screen 5/2-, 3/2+): 5/2- first, 3/2+ dropped (not of the entrance list), then the others",
          len(bs) == 2 and bs[0]["jpis"] == ["5/2-", "1/2+", "1/2-", "3/2-"] and bs[0]["jpi"] == "5/2-", str(bs))
    check("(h) candidate 2 (screen 1/2-, 3/2-): the screen's order, then 1/2+ and 5/2-",
          len(bs) == 2 and bs[1]["jpis"] == ["1/2-", "3/2-", "1/2+", "5/2-"] and "entrance pair up to L" in bs[1]["hypothesis"], str(bs))


def main():
    for part in (part_a, part_b, part_c, part_d, part_e, part_f, part_g, part_h):
        tmp = tempfile.mkdtemp(prefix=f"rmfit_broadscan_{part.__name__}_")
        try:
            part(tmp)
        except Exception as err:
            import traceback
            traceback.print_exc()
            check(f"{part.__name__} ran", False, repr(err))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    if FAILS:
        print(f"{len(FAILS)} FAILED")
        sys.exit(1)
    print("all drive broadscan checks passed")


if __name__ == "__main__":
    main()
