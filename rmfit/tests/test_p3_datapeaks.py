#!/usr/bin/env python3
"""rmfit.datapeaks + the data section of rmfit.levels (2026-12-16): resonances seen in the data with no model level.

Engine-free part (synthetic curves): a 4-sigma narrow peak and a 6-sigma dip are found, a 2-sigma bump is not; the width
of a Breit-Wigner peak comes out near its FWHM; two curves of one feature form one cluster, a copy of the same curve in
another file counts once; dense nearby features do not chain into one cluster; classify: explained by a model level of
comparable width, BROAD ONLY when only a level 50x broader covers it, DATA ONLY with no level; FIT MISSES when a level is
near but the fitted curve (fit / norm, a point table) puts its peak 60 keV off (the 15N 14.0 MeV case); strong/weak; the levels
table and gate count open data rows, a disposition closes one, and it is carried over to a re-run.
Engine part (AZURE2 tests/13N): the 1/2+ 2.368 and 3/2- 3.503 resonances are found in the data and explained; with the
1/2+ (isolated) removed from the model the 2.37 structure is an open DATA ONLY / BROAD ONLY row; the 3/2- is NOT a
usable case (with it removed the 5/2+ 3.547, 44 keV away, explains the blended feature: the documented blind spot); and
levels.run(..., known=[...], tunl=False) writes the section and the gate names it.
    AZURE2_ROOT=<engine> python3 rmfit/tests/test_p3_datapeaks.py      (under a minute)"""
import json
import os
import shutil
import stat
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit import datapeaks as dp  # noqa: E402
from rmfit import levels as lv  # noqa: E402

fails = []


def check(cond, msg, info=""):
    print(("  ok    " if cond else "  FAIL  ") + msg + ("" if cond or not info else f"  -- {info}"), flush=True)
    if not cond:
        fails.append(msg)


def bw(x, x0, g, h):
    return h * (0.5 * g) ** 2 / ((x - x0) ** 2 + (0.5 * g) ** 2)


def engine_free():
    print("== engine-free")
    x = np.linspace(1.0, 2.0, 201)                         # 5 keV steps
    s = np.full_like(x, 0.01)
    y = 1.0 + bw(x, 1.30, 0.020, 0.06) - bw(x, 1.70, 0.030, 0.09) + bw(x, 1.50, 0.020, 0.02)
    f = dp.features(x, y, s)
    pk = [q for q in f if q["kind"] == "peak" and abs(q["x"] - 1.30) < 0.006]
    dip = [q for q in f if q["kind"] == "dip" and abs(q["x"] - 1.70) < 0.006]
    check(len(pk) == 1 and len(dip) == 1, "a 4-6 sigma peak and dip are found", f)
    check(not [q for q in f if abs(q["x"] - 1.50) < 0.01], "a 2-sigma bump is not", f)
    check(pk and 0.012 <= pk[0]["width"] <= 0.03, "peak width near its FWHM (20 keV)", pk)
    # clustering
    d = lambda ex, ang, fil, ns=5.0, g=20.0, e=None: dict(ex=ex, gamma_kev=g, kind="peak", nsig=ns, npts=3, set=fil, file=fil,
                                                          angle=ang, active=True, fitted=True, e_lab=ex if e is None else e)
    cl = dp.cluster([d(11.510, 90.0, "a"), d(11.512, 125.0, "a"), d(11.510, 90.0, "b", e=11.510)])
    check(len(cl) == 1 and cl[0]["ncurves"] == 2 and cl[0]["nfiles"] == 2, "one cluster; a copied curve counts once",
          [(c["ncurves"], c["nfiles"]) for c in cl])
    chain = [d(12.30 + 0.025 * i, 90.0, "c", g=60.0) for i in range(30)]
    cl = dp.cluster(chain)
    span = max(max(q["ex"] for q in c["dets"]) - min(q["ex"] for q in c["dets"]) for c in cl)
    check(len(cl) >= 5 and span <= 0.301, "dense features do not chain into one cluster", (len(cl), span))
    # classify
    c1 = dp.cluster([d(11.51, 90.0, "k", ns=17.0, g=7.0), d(11.511, 120.0, "k", ns=9.0, g=7.0)])
    r = dp.classify(c1, [("2+", 11.5135, 8.0, False)])[0]
    check(r["status"] == "explained", "a model level of comparable width explains it", r)
    r = dp.classify(c1, [("2-", 11.4078, 351.0, False)])[0]
    check(r["status"] == "BROAD ONLY" and r["strong"], "only a level 50x broader near it: BROAD ONLY, strong", r)
    r = dp.classify(c1, [], known_rows=[dict(energy=11.5135, jp="2+ 3+", width_kev=7.0, status="MISSING")])[0]
    check(r["status"] == "DATA ONLY" and "11.5135" in r["known"], "no level: DATA ONLY, the ENSDF row named", r)
    weak = dp.classify(dp.cluster([d(14.25, 30.0, "z", ns=3.4)]), [])[0]
    check(not weak["strong"], "one curve at 3.4 sigma is weak", weak)
    # the fitted curve: a data peak the fit makes 60 keV too high is missed, one it makes in place is not
    xx = np.linspace(13.8, 14.2, 81)
    dat = 1.0 + bw(xx, 14.01, 0.040, 0.5); er = np.full_like(xx, 0.02)
    for off, want in ((0.060, False), (0.002, True)):
        fit = 1.0 + bw(xx, 14.01 + off, 0.040, 0.5)
        tab = dict(name=np.array(["G135"] * xx.size), ex=xx, ang=np.full_like(xx, 135.0), fit=2.0 * fit, data=dat, err=er,
                   norm=np.full_like(xx, 2.0))
        ff = dp.fit_misses(tab)
        pk = [q for q in ff if q["kind"] == "peak" and abs(q["ex"] - 14.01) < 0.006]
        check(len(pk) == 1 and pk[0]["matched"] is want, f"fit peak {1e3 * off:.0f} keV off: matched {want} (fit / norm compared)", ff)
        cl = dp.cluster([d(14.01, 135.0, "G135", ns=pk[0]["nsig"] if pk else 10.0, g=40.0), d(14.012, 90.0, "G90", g=40.0)])
        rf = dp.classify(cl, [("5/2+", 13.990, 98.0, True)], fitf=ff)[0]
        check(rf["status"] == ("explained" if want else "FIT MISSES"),
              f"level 20 keV away, fit {'in place' if want else '60 keV off'}: {('explained' if want else 'FIT MISSES')}", rf)
    # a benchmark case (2026-12-16): a narrow peak and two broad dips at one Ex are separate clusters, and the narrow miss is not
    # outvoted by broad features the fit makes
    mix = [d(14.023, 135.0, "Gio", ns=7.8, g=29.0), d(14.000, 113.0, "Spr", ns=6.0, g=634.0), d(13.990, 132.5, "Spr", ns=5.5, g=440.0)]
    cl = dp.cluster(mix)
    nar = [c for c in cl if c["gamma_kev"] < 100]
    check(len(cl) == 2 and len(nar) == 1 and nar[0]["ncurves"] == 1, "narrow and broad features at one Ex: separate clusters",
          [(c["ex"], c["gamma_kev"], c["ncurves"]) for c in cl])
    fitf = [dict(ex=14.023, gamma_kev=29.0, kind="peak", nsig=7.8, npts=3, name="Gio", angle=135.0, matched=False, offset_kev=103.0)]
    fitf += [dict(ex=14.00 + 0.001 * k, gamma_kev=500.0, kind="dip", nsig=6.0, npts=9, name=f"Spr{k}", angle=100.0 + k,
                  matched=True, offset_kev=5.0) for k in range(30)]
    rn = dp.classify(nar, [("5/2-", 14.010, 28.0, False)], fitf=fitf)[0]
    check(rn["status"] == "FIT MISSES", "a strong narrow miss is FIT MISSES next to 30 broad features the fit makes", rn)
    big = dp.cluster([d(15.22 + 0.001 * k, 100.0 + k, f"M{k}", ns=8.0, g=240.0) for k in range(20)])
    ff = [dict(ex=15.22, gamma_kev=240.0, kind="peak", nsig=8.0, npts=5, name=f"M{k}", angle=100.0 + k, matched=k >= 3,
               offset_kev=80.0 if k < 3 else 2.0) for k in range(20)]
    rb = dp.classify(big, [("3/2+", 15.26, 250.0, False)], fitf=ff)[0]
    check(rb["status"] == "explained", "3 misses in 20 curves (below a third) stay explained", rb)
    # levels: table, gate, disposition, carry-over
    tmp = tempfile.mkdtemp(prefix="rmfit_dpk_")
    try:
        rows = [dict(r, disposition=""), dict(weak, disposition="")]
        res = dict(cn="14N", ex=[10.0, 13.4], rows=[], extra=[], model=os.path.join(tmp, "m.azr"), mirror={}, mirror_rows=[],
                   tunl=None, data=dict(rows=rows, ndetections=3, nsets=1, skipped=[], nsig=3.0, note=""))
        json.dump(res, open(os.path.join(tmp, "levels.json"), "w"))
        lv.write_table(os.path.join(tmp, "LEVELS.md"), "14N", (10.0, 13.4), [], [], "m.azr", data=res["data"])
        md = open(os.path.join(tmp, "LEVELS.md")).read()
        check("Structure in the data" in md and "11.51" in md and "**OPEN**" in md and "(w)" in md, "LEVELS.md has the data section")
        why = lv.gate_reason(tmp, {})
        check(why is not None and "structure" in why and "11.51" in why, "the gate names the open data row", why)
        lv.set_disposition(tmp, r["data_energy"], "evaluator: leave out", why="test", who="test", data=True)
        check(lv.gate_reason(tmp, {}) is None, "a disposition closes it (the weak row never counted)")
        old = json.load(open(os.path.join(tmp, "levels.json")))
        again = lv.apply_data_dispositions([dict(r, data_energy=r["data_energy"] + 0.002)], old)
        check(again[0].get("disposition") == "evaluator: leave out", "carried over to a re-run within 3 keV", again[0])
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def engine():
    from rmfit.backend import PYAZR3
    if not PYAZR3:
        print("SKIP engine part: pyazr 3 only")
        return
    print("== engine (13N)")
    from _fixtures import AZURE2_SRC
    from rmfit.azr3 import Model as AzrModel
    tmp = tempfile.mkdtemp(prefix="rmfit_dpk13_")
    try:
        work = os.path.join(tmp, "13N")
        shutil.copytree(os.path.join(AZURE2_SRC, "tests", "13N"), work)
        for root, dirs, files in os.walk(work):                  # the source tree is read-only
            for n in dirs + files:
                p = os.path.join(root, n); os.chmod(p, os.stat(p).st_mode | stat.S_IWUSR)
        os.chmod(work, os.stat(work).st_mode | stat.S_IWUSR)
        full = os.path.join(work, "13N.azr")
        res = dp.scan(full)
        r35 = [r for r in res["rows"] if abs(r["data_energy"] - 3.503) <= 0.03]
        r24 = [r for r in res["rows"] if abs(r["data_energy"] - 2.368) <= 0.03]
        check(r24 and all(r["status"] == "explained" for r in r24), "1/2+ 2.368: found and explained", r24)
        check(r35 and all(r["status"] == "explained" for r in r35), "3/2- 3.503: found and explained", r35)
        mdl = AzrModel.from_file(full)
        mdl.remove_level(jpi="1/2+", energy=2.3682)
        base = mdl.write(os.path.join(work, "no12p.azr"))
        res2 = dp.scan(base)
        r24b = [r for r in res2["rows"] if abs(r["data_energy"] - 2.368) <= 0.03]
        check(r24b and any(r["status"] in ("DATA ONLY", "BROAD ONLY") and r["strong"] for r in r24b),
              "1/2+ removed: the 2.37 structure is an open DATA ONLY / BROAD ONLY row", r24b)
        out = os.path.join(tmp, "lv")
        known = [dict(energy=2.3649, jp="1/2+", width_kev=31.7), dict(energy=3.502, jp="3/2-", width_kev=62.0)]
        lres = lv.run(base, out, cn="13N", ex=(2.0, 4.0), known=known, mirror=False, tunl=False)
        why = lv.gate_reason(out, {})
        check(why is not None and ("2.36" in why or "2.37" in why), "levels.run: the gate names the MISSING 1/2+ or the data row", why)
        check(len(lv.open_data(lres["data"]["rows"])) >= 1 and "Structure in the data" in open(os.path.join(out, "LEVELS.md")).read(),
              "levels.run: the data section is written with an open row")
    finally:
        for root, dirs, files in os.walk(tmp):
            for n in dirs + files:
                try:
                    os.chmod(os.path.join(root, n), 0o700)
                except OSError:
                    pass
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    engine_free()
    engine()
    print("FAILED: " + "; ".join(fails) if fails else "ALL OK")
    sys.exit(1 if fails else 0)
