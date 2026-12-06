"""rmfit audit ecm-levels (2026-12-05): levels entered as E_cm where AZURE2 reads the excitation energy Ex.

Part 1 is engine-free (the rule on stand-in levels, windows and pairs).  Part 2 runs `rmfit audit` through its CLI on a
copy of the 13N test model whose three levels in the data were moved down by the entrance pair's separation energy
(about 10 s, either backend; skipped when the 13N fixture is not found).  Why: a level at E_cm instead of Ex makes no
structure where the data are, the fit absorbs the misfit, and nothing warned; the history is in DESIGN.md (2026-12-05)."""
import os
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit.audit import (ecm_level_findings, merge_ex_windows, segment_ex_window, data_extrema,  # noqa: E402
                         ECM_MIN_SHIFT_MEV)

fails = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        fails.append(msg)


def unit():
    S = 1.085                                  # separation energy of the entrance pair (pair 1)
    pair1 = SimpleNamespace(ptype=0, sep_energy=S, excitation=0.0, M1=1.0078, M2=39.9626)
    pairs = {1: pair1, 2: SimpleNamespace(ptype=1, sep_energy=S, excitation=0.0, M1=0.0, M2=40.97)}
    cm = pair1.M2 / (pair1.M1 + pair1.M2)
    # an elastic excitation function at one angle over E_cm 3.40-3.90 MeV with sharp resonances at E_cm 3.50, 3.70, 3.80
    ecm = np.arange(3.40, 3.90, 0.002)
    val = 100.0 + sum(400.0 / (1.0 + ((ecm - er) / 0.002) ** 2) for er in (3.50, 3.70, 3.80))
    rows = np.column_stack([ecm / cm, np.full(ecm.size, 160.0), val, 0.02 * val])
    seg = SimpleNamespace(entrance_key=1)
    w = segment_ex_window(seg, rows[:, 0], pairs, rows=rows)
    check(w is not None and abs(w[1] - (S + 3.40)) < 1e-9 and abs(w[2] - (S + ecm[-1])) < 1e-9 and w[3] == S,
          f"segment window in Ex = S + E_lab M2/(M1+M2): {w and w[:4]}")
    ext = np.array(w[4])
    check(all(np.min(np.abs(ext - (S + er))) < 0.003 for er in (3.50, 3.70, 3.80)), f"the three resonances are data extrema: {ext}")
    check(segment_ex_window(SimpleNamespace(entrance_key=2), rows[:, 0], pairs) is None, "a photon entrance pair gives no window")
    check(data_extrema(rows[:5]) == [], "too few points: no extrema")
    wins = merge_ex_windows([w])

    # (a) the resonances entered as E_cm (3.50, 3.70, 3.80), nothing in the data window: MEDIUM, all three on extrema
    ecm_levels = [(f"3/2+@{e}", e, {1, 2}) for e in (3.50, 3.70, 3.80)] + [("1/2-@20", 20.0, {1, 2})]
    f = ecm_level_findings(ecm_levels, wins)
    check(len(f) == 1 and f[0].code == "ecm-levels" and f[0].severity == "MEDIUM", f"E_cm levels on data peaks: one MEDIUM ({[(x.severity, x.message[:80]) for x in f]})")
    check(f and "3 of them" in f[0].message and "1.0850" in f[0].message, "names the count on extrema and the separation energy")
    # (b) the same levels entered as Ex (= E_cm + S): nothing
    ex_levels = [(lb, e + S, p) for lb, e, p in ecm_levels[:3]] + ecm_levels[3:]
    check(ecm_level_findings(ex_levels, wins) == [], "the same levels entered as Ex: no finding")
    # (c) E_cm levels in a window without structure (no extrema): LOW
    flat = rows.copy(); flat[:, 2] = 100.0; flat[:, 3] = 2.0
    wflat = merge_ex_windows([segment_ex_window(seg, flat[:, 0], pairs, rows=flat)])
    f = ecm_level_findings(ecm_levels, wflat)
    check(len(f) == 1 and f[0].severity == "LOW", f"no structure in the data: LOW ({[x.severity for x in f]})")
    # (d) one level in the shifted window is not enough
    check(ecm_level_findings(ecm_levels[:1] + ecm_levels[3:], wins) == [], "one shifted level: no finding")
    # (e) one level inside the data window (any pair) makes the window not empty
    check(ecm_level_findings(ecm_levels + [("5/2-@4.80", 4.80, {3})], wins) == [], "a level inside the window: no finding")
    # (f) levels of another compound nucleus (no channel in the entrance pair) do not count in the shifted window
    other = [(lb, e, {3}) for lb, e, _ in ecm_levels[:3]]
    check(ecm_level_findings(other, wins) == [], "levels without a channel in the entrance pair: no finding")
    check(len(ecm_level_findings([(lb, e) for lb, e, _ in ecm_levels], wins)) == 1, "levels without pair information count")
    # (g) a separation energy below the minimum: the window and its shifted copy cannot be told apart
    check(ecm_level_findings([("a", 2.86, None), ("b", 2.9, None)], [(1, 3.0, 3.1, 0.5 * ECM_MIN_SHIFT_MEV, [])]) == [],
          "a shift below ECM_MIN_SHIFT_MEV is skipped")
    # (h) windows of one pair merge when they overlap or nearly touch; other pairs stay apart
    m = merge_ex_windows([(1, 4.0, 4.3, S, [4.1]), (1, 4.35, 4.6, S, [4.5]), (1, 5.5, 5.8, S, []), (3, 4.0, 4.3, 2.0, [])])
    check([(k, round(lo, 3), round(hi, 3)) for k, lo, hi, _, _ in m] == [(1, 4.0, 4.6), (1, 5.5, 5.8), (3, 4.0, 4.3)],
          f"merge per pair: {[(k, lo, hi) for k, lo, hi, _, _ in m]}")
    check(m[0][4] == [4.1, 4.5], "merged windows keep their extrema")


def cli_13n():
    """`rmfit audit` (python3 -m rmfit.audit) on the 13N test model, and on a copy with its levels in the data at E_cm."""
    try:
        from _fixtures import AZURE2_SRC
        from rmfit.backend import AzrModel, PYAZR3
    except Exception as err:          # no engine importable: the unit part still counts
        print(f"  skip  13N part: {err}")
        return
    src = os.path.join(AZURE2_SRC, "tests", "13N")
    if not os.path.isfile(os.path.join(src, "13N.azr")):
        print(f"  skip  13N part: no fixture in {src}")
        return
    tmp = tempfile.mkdtemp(prefix="rmfit_ecm_")
    try:
        shutil.copytree(os.path.join(src, "data"), os.path.join(tmp, "data"))
        os.makedirs(os.path.join(tmp, "output"))
        m = AzrModel.from_file(os.path.join(src, "13N.azr"))
        m.set_output_dir(os.path.join(tmp, "output"))
        clean = m.write(os.path.join(tmp, "clean.azr"))
        m = AzrModel.from_file(clean)
        S = 1.9435                                     # S_p(13N)
        moved = []
        for lv in m.levels:
            if lv.active and 2.0 < float(lv.energy) < 5.0:
                lv.set_energy(float(lv.energy) - S)
                moved.append(lv.jpi)
        bad = m.write(os.path.join(tmp, "ecm.azr"))
        check(len(moved) == 3, f"three 13N levels moved to E_cm: {moved}")
        env = dict(os.environ, PYTHONPATH=os.pathsep.join([os.path.normpath(os.path.join(HERE, "..", "..")),
                                                           os.environ.get("PYTHONPATH", "")]))
        outs = {}
        for name, path in (("clean", clean), ("ecm", bad)):
            r = subprocess.run([sys.executable, "-m", "rmfit.audit", path, "--json", "--no-target-energies"], env=env,
                               capture_output=True, text=True, timeout=600, cwd=tmp)
            import json
            try:
                outs[name] = json.loads(r.stdout[r.stdout.index("["):])
            except ValueError:
                outs[name] = []
                print(r.stdout[-2000:], r.stderr[-2000:])
        e0 = [f for f in outs["clean"] if f["code"] == "ecm-levels"]
        e1 = [f for f in outs["ecm"] if f["code"] == "ecm-levels"]
        check(outs["clean"] and not e0, f"CLI, 13N as distributed: no ecm-levels ({[f['message'][:80] for f in e0]})")
        check(len(e1) == 1 and e1[0]["severity"] == "MEDIUM", f"CLI, 13N levels at E_cm: one MEDIUM ecm-levels ({[(f['severity'], f['message'][:120]) for f in e1]})")
        print(f"        ({'pyazr 3' if PYAZR3 else 'pyazr 2'}) {e1[0]['message'][:200] if e1 else ''}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    unit()
    cli_13n()
    print("FAILED: " + "; ".join(fails) if fails else "ALL OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
