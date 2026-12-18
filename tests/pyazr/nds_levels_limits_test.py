#!/usr/bin/env python3
"""fetch_levels keeps ENSDF's limits: a half-life or width given as a bound arrives with it.

ENSDF gives some half-lives and widths as limits or approximate values: 19F at 8.199 MeV has "LT 0.8 keV".  LiveChart
writes the operator in its own column (operator_hl: LT, LE, GT, GE, AP) and the NNDC ENSDF API in the value's
uncertainty ({"type": "limit", "limitType": "upper", "isInclusive": ...} or {"type": "approximation"}).  Before
2026-12-16 fetch_levels dropped both, so the bound read as the value itself: half_life "0.8" (and, from the API,
width_kev 0.8) with nothing to say it is an upper limit.  Now Level.half_life_limit (and width_limit for width_kev)
carries LiveChart's spelling from either service, and Level.half_life_unit the unit (LiveChart's unit_hl): a limit on a
width (keV, eV) and one on a half-life (fs, ps, ...) bound the width in opposite directions.  half_life, half_life_sec
and width_kev are unchanged.

Offline: the answers of both services for eight 19F levels, saved 2026-12-16 (LiveChart's CSV rows below, with the
columns fetch_levels reads; the API's records in tests/pyazr/data/ensdf_api_19F_limits.json): the ground state (a
value), 6.5 MeV (GT 2.4 eV), 8.1377 (LE 0.3 keV), 8.160 (LT 50 keV), 8.199 (LT 0.8 keV), 8.2543 (LE 1.5 keV), 8.288
(LT 1 keV), 8.650 (AP 300 keV).  The whole 19F answer of that day had the same counts both ways (22 LT, 6 LE, 1 GT,
8 AP of 191 levels).  Also: an API record with a measured width keeps "" (tests/pyazr/data/ensdf_api_14N_levels.json),
and a LiveChart answer without the operator_hl column gives "" (older canned answers).

Run from anywhere:  python3 tests/pyazr/nds_levels_limits_test.py
"""
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
# load pyazr/sources/nds.py by path: it needs numpy only, not the compiled engine
spec = importlib.util.spec_from_file_location("pyazr_nds_standalone", os.path.join(ROOT, "pyazr", "sources", "nds.py"))
N = importlib.util.module_from_spec(spec)
spec.loader.exec_module(N)

API_19F = json.load(open(os.path.join(HERE, "data", "ensdf_api_19F_limits.json")))
API_14N = json.load(open(os.path.join(HERE, "data", "ensdf_api_14N_levels.json")))
LIVECHART_19F = """z,n,symbol,idx,energy,unc_e,jp,half_life,operator_hl,unc_hl,unit_hl,half_life_sec
9,10,F,0,0,,1/2+,STABLE,,,,
9,10,F,32,6500,0.9,11/2+,2.4,GT,0,eV,1.9009904794641071e-16
9,10,F,56,8137.7,1.2,1/2+,0.3,LE,0,keV,1.5207923835712858e-18
9,10,F,57,8160,,,50,LT,0,keV,9.124754301427715e-21
9,10,F,58,8199,1,(5/2+),0.8,LT,0,keV,5.702971438392322e-19
9,10,F,59,8254.3,2.6,(5/2 7/2)-,1.5,LE,0,keV,3.0415847671425717e-19
9,10,F,60,8288,2,13/2-,1,LT,0,keV,4.562377150713857e-19
9,10,F,66,8650,,1/2+,300,AP,0,keV,1.5207923835712858e-21
"""
LIVECHART_14N_OLD = ("z,n,symbol,idx,energy,unc_e,jp,half_life,half_life_sec\n"
                     "7,7,N,0,0.0,0,1+,STABLE,\n7,7,N,1,2312.798,0.011,0+,68,6.8e-14\n")
LIMITS = ["", "GT", "LE", "LT", "LT", "LE", "LT", "AP"]

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    if not ok:
        failures.append(name)


def answer(livechart, page):
    def get(url, params=None, timeout=60):
        if url == N.LIVECHART_URL:
            return livechart
        if url == f"{N.ENSDF_API_URL}/levels":
            return json.dumps(page)
        raise AssertionError(f"unexpected URL {url}")
    return get


def main():
    real = N._http_get
    try:
        N._http_get = answer(LIVECHART_19F, API_19F)
        lc = N.fetch_levels("19f", source="livechart")
        nn = N.fetch_levels("19f", source="nndc")
        check("LiveChart: operator_hl read as half_life_limit", [l.half_life_limit for l in lc] == LIMITS,
              [l.half_life_limit for l in lc])
        check("ENSDF API: the same limits from the values' uncertainty", [l.half_life_limit for l in nn] == LIMITS,
              [l.half_life_limit for l in nn])
        check("the two services agree level by level (energy, half_life, limit, unit)",
              [(l.energy, l.half_life, l.half_life_limit, l.half_life_unit) for l in lc] ==
              [(l.energy, l.half_life, l.half_life_limit, l.half_life_unit) for l in nn],
              [(l.energy, l.half_life, l.half_life_limit, l.half_life_unit) for l in nn])
        check("half_life_unit says what ENSDF quoted (keV/eV: a width; '' for the ground state)",
              [l.half_life_unit for l in nn] == ["", "eV", "keV", "keV", "keV", "keV", "keV", "keV"],
              [l.half_life_unit for l in nn])
        x = next(l for l in nn if l.energy == 8199.0)
        check("19F 8.199 MeV: 'LT 0.8 keV' is half_life '0.8' with limit LT, width_kev 0.8 with limit LT",
              (x.half_life, x.half_life_limit, x.width_kev, x.width_limit) == ("0.8", "LT", 0.8, "LT"),
              (x.half_life, x.half_life_limit, x.width_kev, x.width_limit))
        g = next(l for l in nn if l.energy == 6500.0)
        check("19F 6.5 MeV: a lower limit (GT 2.4 eV), width_kev 2.4e-3 with limit GT",
              (g.half_life_limit, round(g.width_kev, 12), g.width_limit) == ("GT", 2.4e-3, "GT"),
              (g.half_life_limit, g.width_kev, g.width_limit))
        check("the ground state: STABLE, no limit, no width", (nn[0].half_life, nn[0].half_life_limit,
                                                                nn[0].width_kev, nn[0].width_limit)
              == ("STABLE", "", None, ""), nn[0])
        check("repr shows the limit and unit", "LT 0.8 keV>" in repr(x), repr(x))

        N._http_get = answer(LIVECHART_14N_OLD, API_14N)
        old = N.fetch_levels("14n", source="livechart")
        api = N.fetch_levels("14n", source="nndc")
        check("a LiveChart answer without operator_hl: no limit", [l.half_life_limit for l in old] == ["", ""],
              [l.half_life_limit for l in old])
        check("API values with errors (14N, a 12 keV width): no limit",
              [(l.half_life_limit, l.width_limit) for l in api] == [("", "")] * 3,
              [(l.half_life_limit, l.width_limit) for l in api])
    finally:
        N._http_get = real

    print("PASS" if not failures else f"FAILED: {failures}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
