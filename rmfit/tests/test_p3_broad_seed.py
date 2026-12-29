#!/usr/bin/env python3
"""Broad seed for a broad candidate that names no channels (trial method 6; 2026-12-15).

A candidate without channels (an ENSDF level, a hand-written one) was seeded at 1 keV on the lowest wave of the first two
open pairs of its J^pi group, whatever its stated width.  In a benchmark fit, two deleted levels about 5 MeV wide gained
7,843 and 30,594 once seeded broad on several channels; from narrow seeds a broad structure is not reached.  ``broad_seed_kev`` (100 keV by default since defaults_rev 6) seeds such a candidate broad.
  (a) add_level_variant, 13N fixture, an existing J^pi group: broad_seed_kev None -> the old seed (1 keV on <= 2 pairs);
      width 500 keV >= broad_seed_kev 100 -> every OPEN particle pair's lowest wave, each min(share, 0.3 Gamma_W),
      no photon pair, all free; width below the threshold -> the old seed.
  (b) the same on the many-pair jpi_integer fixture (local only): more than two pairs seeded, none closed.
  (c) Campaign.run_level_add forwards broad_seed_kev to the window scan and to add_level_variant (stubbed).
  (d) the drive: structure.broad_seed_kev defaults to 100 (0 = off -> None passed); set, it is passed, and the candidate's
      width_kev reaches LevelCandidate (engine-free stub).
  (c, d, e) also broad_scales (2026-12-15): forwarded to the window scan; drive default [] -> None; CLI --broad-scales 1,0.1
      screens both fractions (logged "seed widths x 1, 0.1").
  (e) through the CLI: `rmfit <dir> structure add --candidate 0 --broad-seed-kev 100` on a 13N campaign logs the broad
      seed of a 500 keV candidate and finishes.
Run:  python3 rmfit/tests/test_p3_broad_seed.py (pyazr 3; exits 77 on pyazr 2)"""
import json, os, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.pop("JOB_ID", None)
os.environ.pop("RMFIT_SEED_OMITTED", None)
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test; this process runs pyazr 2")
    sys.exit(77)
import numpy as np  # noqa: E402

FAILS = []
WHY = "test fixture: AZURE2 tests/13N as published (test_p3_broad_seed)"


def check(name, ok, info=""):
    print(("  ok   " if ok else "  FAIL ") + name + (f"  -- {info}" if info and not ok else ""), flush=True)
    if not ok:
        FAILS.append(name)


class _Stop(Exception):
    pass


def _group_with_open_pairs(mdl, need_pairs):
    from rmfit.structure import channel_threshold
    for lv in mdl.levels:
        if not getattr(lv, "active", True):
            continue
        ch = [c for c in lv.channels if not getattr(c, "is_photon", False)]
        if len({c.pair for c in ch}) >= need_pairs:
            return lv, max(channel_threshold(c) for c in ch)
    return None, None


def _jpi(lv):
    if isinstance(lv.J, str):
        return lv.J
    J = float(lv.J)
    js = f"{int(round(2 * J))}/2" if abs(J - round(J)) > 1e-6 else f"{int(round(J))}"
    return js + ("+" if lv.parity > 0 else "-")


def _check_variant(name, src, tmp, need_pairs):
    from rmfit.structure import add_level_variant, LevelCandidate, channel_wigner_ev
    from rmfit.azr3 import Model as AzrModel
    mdl = AzrModel.from_file(src)
    lv, thr = _group_with_open_pairs(mdl, need_pairs)
    check(f"{name}: a J^pi group with >= {need_pairs} particle pair(s)", lv is not None)
    if lv is None:
        return
    jpi, e = _jpi(lv), thr + 1.0
    photon_pairs = {c.pair for c in lv.channels if getattr(c, "is_photon", False)}
    part_pairs = sorted({c.pair for c in lv.channels if not getattr(c, "is_photon", False)})
    cand = LevelCandidate(energy=e, jpi=jpi, channels=[], source="test", width_kev=500.0)
    a = add_level_variant(src, os.path.join(tmp, f"{name}_off.azr"), cand, jpi)
    check(f"{name} {jpi} @ {e:.2f}: broad_seed_kev None -> old seed (1 keV, <= 2 pairs), broad_seed False",
          a["broad_seed"] is False and len(a["channels"]) <= 2 and all(abs(q["gamma"] - 1000.0) < 1e-9 for q in a["channels"]),
          str(a["channels"]))
    b = add_level_variant(src, os.path.join(tmp, f"{name}_on.azr"), cand, jpi, broad_seed_kev=100.0)
    pairs_b = sorted({q["pair"] for q in b["channels"]})
    check(f"{name}: width 500 >= 100 -> broad_seed True, one channel per open particle pair, no photon pair",
          b["broad_seed"] is True and pairs_b == part_pairs and not (set(pairs_b) & photon_pairs)
          and len(b["channels"]) == len(part_pairs), f"{b['channels']} vs pairs {part_pairs}")
    share = 500e3 / max(1, len(b["channels"]))
    ok, info = True, []
    for q in b["channels"]:
        c = next(c for c in lv.channels if c.pair == q["pair"] and int(round(c.L)) == q["L"] and abs(c.S - q["S"]) < 1e-6)
        gw = channel_wigner_ev(c, e, L=q["L"])
        want = share if not gw else min(share, 0.3 * gw)
        info.append((q["pair"], q["L"], q["gamma"], want, gw))
        ok = ok and abs(q["gamma"] - want) <= 1e-6 * max(1.0, want) and not q["fixed"]
    check(f"{name}: each seed = min(width share, 0.3 Gamma_W), free", ok, str(info))
    check(f"{name}: the summed seed is far above the old 2 keV", sum(q["gamma"] for q in b["channels"]) > 1e5,
          str(sum(q["gamma"] for q in b["channels"])))
    newb = [l for l in AzrModel.from_file(b["path"]).find(jpi=jpi) if abs(l.energy - e) < 1e-6][-1]
    free_b = sum(1 for c in newb.channels if not c.channel_fixed)
    check(f"{name}: the written level has those channels free", free_b >= len(b["channels"]), f"{free_b} free")
    # 2026-12-24: a broad seed frees the group's other open channels by default; seed_omitted=False keeps them inert
    b0 = add_level_variant(src, os.path.join(tmp, f"{name}_on_inert.azr"), cand, jpi, broad_seed_kev=100.0, seed_omitted=False)
    lv0 = [l for l in AzrModel.from_file(b0["path"]).find(jpi=jpi) if abs(l.energy - e) < 1e-6][-1]
    free_0 = sum(1 for c in lv0.channels if not c.channel_fixed)
    check(f"{name}: broad seed frees the omitted open channels by default ({len(b.get('seeded_omitted') or [])} added), "
          f"seed_omitted=False does not", free_b == len(b["channels"]) + len(b.get("seeded_omitted") or [])
          and not (b0.get("seeded_omitted") or []) and free_0 == len(b0["channels"]) and free_b >= free_0,
          f"default {free_b} free, inert {free_0} free, seeded {b.get('seeded_omitted')}")
    c2 = LevelCandidate(energy=e, jpi=jpi, channels=[], source="test", width_kev=50.0)
    d = add_level_variant(src, os.path.join(tmp, f"{name}_narrow.azr"), c2, jpi, broad_seed_kev=100.0)
    check(f"{name}: width 50 < 100 -> old seed", d["broad_seed"] is False
          and all(abs(q["gamma"] - 1000.0) < 1e-9 for q in d["channels"]), str(d["channels"]))


def part_a(tmp):
    from _fixtures import copy_13n
    _check_variant("(a) 13N", copy_13n(), tmp, 1)


def part_b(tmp):
    from _fixtures import fixture
    fx = fixture("jpi_integer")
    if not os.path.isdir(fx):
        print("   (jpi_integer fixture not present: (b) skipped)")
        return
    src = os.path.join(fx, [f for f in os.listdir(fx) if f.endswith(".azr")][0])
    _check_variant("(b) jpi_integer", src, tmp, 3)


def part_c(tmp):
    from _fixtures import copy_13n
    from rmfit import campaign as cm
    from rmfit.structure import LevelCandidate, ScanResult
    azr = copy_13n()
    c = cm.Campaign.init(tmp, azr, flags={}, nshards=1, policy=dict(bg_energy=15.0, e_window=0.5), note="broad seed forwarding")
    seen = []
    orig_scan, orig_add = cm.scan_jpi_on_window, cm.add_level_variant

    def scan(*a, **k):
        seen.append(("scan", k.get("broad_seed_kev", "absent"), k.get("broad_scales", "absent")))
        return [ScanResult("1/2+", "+", 0.0, -1.0, np.zeros(1), "ok", "", None)]

    def add(*a, **k):
        seen.append(("add", k.get("broad_seed_kev", "absent")))
        raise _Stop()
    cm.scan_jpi_on_window, cm.add_level_variant = scan, add
    try:
        for arg in ({}, {"broad_seed_kev": 100.0, "broad_scales": [1.0, 0.1]}):
            try:
                c.run_level_add(LevelCandidate(energy=3.3, jpi="1/2+", channels=[], source="test", width_kev=500.0), **arg)
            except _Stop:
                pass
    finally:
        cm.scan_jpi_on_window, cm.add_level_variant = orig_scan, orig_add
        c.close()
    want = [("scan", None, None), ("add", None), ("scan", 100.0, [1.0, 0.1]), ("add", 100.0)]
    check("(c) run_level_add forwards broad_seed_kev (scan, add) and broad_scales (scan)", seen == want, str(seen))


def part_d(tmp):
    import test_p3_drive_dry as tdd
    from rmfit import drive as dv
    base = tdd.make_dir(tmp)
    d = dv.Driver(tmp, base=base, local=True)
    calls = []

    class Rec(tdd.StubCampaign):
        def run_level_add(self, cand, jpis=None, global_nfev=150, pinned_nfev=60, note="", **kw):
            calls.append((cand, kw))
            return dict(outcome="worse", jpi=cand.jpi or "1/2+", delta=-1.0)
    d._campaign = Rec(tmp, d.decisions)
    cpath = os.path.join(tmp, "candidates.json")

    def one(setting, scales=None):
        json.dump(dict(candidates=[dict(energy=3.3, jpi="1/2+", width_kev=500.0, source="ensdf", channels=[],
                                        hypothesis="broad ENSDF level without channels")]), open(cpath, "w"))
        d.state["tested_candidates"] = []
        d.counters["level_tests"] = 0
        d.counters["marginal_in_a_row"] = 0
        d.budget["level_tests_max"] = 5
        if setting is None:
            d.structure["broad_seed_kev"] = dv.DEFAULT_STRUCTURE["broad_seed_kev"]
        else:
            d.structure["broad_seed_kev"] = setting
        d.structure["broad_scales"] = dv.DEFAULT_STRUCTURE["broad_scales"] if scales is None else scales
        n = len(calls)
        d._s_structure_add()
        return calls[n] if len(calls) > n else (None, None)
    check("(d) DEFAULT_STRUCTURE broad_seed_kev is 100 (rev 6)", dv.DEFAULT_STRUCTURE.get("broad_seed_kev") == 100.0)
    cand, kw = one(0.0)
    check("(d) broad_seed_kev 0 (off): None passed; width_kev reaches the candidate",
          kw is not None and kw.get("broad_seed_kev") is None and cand.width_kev == 500.0, f"{kw} {cand}")
    cand, kw = one(None)
    check("(d) default broad_seed_kev 100 -> passed as 100.0", kw is not None and kw.get("broad_seed_kev") == 100.0, str(kw))
    check("(d) DEFAULT_STRUCTURE broad_scales is empty, passed as None",
          dv.DEFAULT_STRUCTURE.get("broad_scales") == [] and kw is not None and kw.get("broad_scales") is None, str(kw))
    cand, kw = one(100.0, [1, 0.1])
    check("(d) structure.broad_scales [1, 0.1] -> passed as [1.0, 0.1]", kw is not None and kw.get("broad_scales") == [1.0, 0.1], str(kw))


def part_e(tmp):
    from _fixtures import copy_13n
    from rmfit.azr3 import Model as AzrModel
    azr = copy_13n()
    env = dict(os.environ, PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))

    def cli(*args):
        return subprocess.run([sys.executable, "-m", "rmfit.cli", *args], capture_output=True, text=True, env=env, cwd=ROOT)
    camp = os.path.join(tmp, "camp")
    r = cli(camp, "init", "--base", azr, "--nshards", "1", "--zero-open-ok", WHY)
    check("(e) CLI init on 13N", r.returncode == 0, (r.stdout + r.stderr)[-1500:])
    if r.returncode != 0:
        return
    lv, thr = _group_with_open_pairs(AzrModel.from_file(azr), 1)
    jpi = _jpi(lv)
    e = round(thr + 1.0, 3)
    json.dump(dict(candidates=[dict(energy=e, jpi=jpi, width_kev=500.0, channels=[], source="test",
                                    hypothesis="broad candidate, no channels")]), open(os.path.join(camp, "candidates.json"), "w"))
    r = cli(camp, "structure", "add", "--candidate", "0", "--broad-seed-kev", "100", "--broad-scales", "1,0.1",
            "--nfev", "5", "--pinned-nfev", "5")
    out = r.stdout + r.stderr
    log = open(os.path.join(camp, "campaign.log")).read() if os.path.exists(os.path.join(camp, "campaign.log")) else ""
    check("(e) CLI structure add --broad-seed-kev runs", r.returncode == 0, out[-2000:])
    check("(e) the campaign log names the broad seed", "broad seed (width 500 keV >= 100)" in (log + out), (log + out)[-1500:])
    check("(e) the window scan screened the seed widths x 1 and x 0.1", "(seed widths x 1, 0.1)" in (log + out), (log + out)[-1500:])


def main():
    for part in (part_a, part_b, part_c, part_d, part_e):
        tmp = tempfile.mkdtemp(prefix=f"rmfit_broadseed_{part.__name__}_")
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
    print("all broad-seed checks passed")


if __name__ == "__main__":
    main()
