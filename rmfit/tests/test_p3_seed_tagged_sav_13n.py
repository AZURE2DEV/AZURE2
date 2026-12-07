#!/usr/bin/env python3
"""A parameter file with a #levels line seeds level values after a level removal (2026-12-07).

An untagged parameter file names levels by number (energy_N, width_N_c), so after a level add or removal init seeds
only its norms and shifts.  pyazr from AZURE2 dev 020f1d0f reads a file's #levels line and renumbers the file onto the
run's levels by level key; init then takes the level values too.  Here: 13N with meyer_84's norm free, a short polish,
the export (.sav written by Session.save_fit, tagged); a second model from the original 13N with the second 1/2- level
(20 MeV) removed, so every later level moves down one number.  Its baseline must carry the parent's fitted level values
(by rmfit key).  The same file with the #levels line stripped must fall back to norms/shifts only.
Run:  python3 rmfit/tests/test_p3_seed_tagged_sav_13n.py (pyazr 3 from 020f1d0f; exit 77 on older pyazr)"""
import os, shutil, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
os.environ.setdefault("OMP_NUM_THREADS", "1")
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test; this process runs pyazr 2")
    sys.exit(77)
from pyazr import parameters as _pp  # noqa: E402
if not hasattr(_pp, "read_level_keys"):
    print("SKIP: this pyazr has no #levels reader (AZURE2 dev 020f1d0f and later)")
    sys.exit(77)
from _fixtures import AZURE2_SRC  # noqa: E402
from rmfit.campaign import Campaign  # noqa: E402
from rmfit.azr3 import Model as AzrModel  # noqa: E402

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}")); sys.stdout.flush()
    if not ok:
        failures.append(name)


def campaign_log(d):
    p = os.path.join(d, "campaign.log")
    return open(p).read() if os.path.exists(p) else ""


def main():
    tmp = tempfile.mkdtemp(prefix="rmfit_seed_tagged_", dir=os.environ.get("TMPDIR"))
    try:
        src = os.path.join(AZURE2_SRC, "tests", "13N")
        for sub in ("A", "B", "C"):
            shutil.copytree(os.path.join(src, "data"), os.path.join(tmp, sub, "data"))
            os.makedirs(os.path.join(tmp, sub, "output"))
        # parent: the whole model, polished a little so levels and the norm move off their starts
        mdl = AzrModel.from_file(os.path.join(src, "13N.azr"))
        mdl.set_segment_norm("meyer_84", vary=True, sys_error=5.0)
        mdl.set_output_dir(os.path.join(tmp, "A", "output"))
        base_a = mdl.write(os.path.join(tmp, "A", "13N.azr"))
        a = Campaign.init(os.path.join(tmp, "A", "camp"), base_a, flags={}, nshards=2,
                          policy=dict(bg_energy=15.0, e_window=0.5), note="tagged .sav test: parent")
        a.run_polish(max_nfev=40)
        _, xa, _, ka = a.incumbent()
        exp = a.export()
        sav = next(p for p in exp if isinstance(p, str) and p.endswith(".sav"))
        a.close()
        check("the export's .sav carries a #levels line (test setup)", _pp.read_level_keys(sav) is not None, sav)
        parent = {str(k): float(v) for k, v in zip(ka, xa)}
        kinds = {str(k): k.kind for k in ka}

        # children: the original 13N minus the second 1/2- level, seeded from the parent's .sav
        def child(sub, sav_file):
            m = AzrModel.from_file(os.path.join(src, "13N.azr"))
            m.set_segment_norm("meyer_84", vary=True, sys_error=5.0)
            n_rm = m.remove_level(jpi="1/2-", energy=20.0)
            m.set_output_dir(os.path.join(tmp, sub, "output"))
            base = m.write(os.path.join(tmp, sub, "13N.azr"))
            d = os.path.join(tmp, sub, "camp")
            c = Campaign.init(d, base, sav=sav_file, flags={}, nshards=2, policy=dict(bg_energy=15.0, e_window=0.5),
                              note=f"tagged .sav test: child {sub}")
            x, k = c.ledger.load(1)
            c.close()
            return n_rm, {str(kk): float(v) for kk, v in zip(k, x)}, campaign_log(d)

        n_rm, xb, log_b = child("B", sav)
        check("one level removed from the child (test setup)", n_rm == 1, str(n_rm))
        lvl = [k for k in xb if kinds.get(k) in ("energy", "width")]
        check("the child has free level parameters shared with the parent (test setup)", len(lvl) > 0, str(list(xb)))
        bad = [k for k in lvl if abs(parent[k] - xb[k]) > 1e-9 * max(1.0, abs(parent[k]))]
        check("tagged file: every shared level parameter starts at the parent's fitted value", not bad,
              "; ".join(f"{k}: child {xb[k]} parent {parent[k]}" for k in bad[:5]))
        check("tagged file: the log says the levels were matched by key", "#levels line" in log_b, log_b[-800:])
        check("tagged file: no 'IGNORED' fallback", "IGNORED" not in log_b, log_b[-800:])
        norms = [k for k in xb if kinds.get(k) == "norm"]
        check("tagged file: the norm starts at the parent's", bool(norms) and all(abs(parent[k] - xb[k]) < 1e-9 for k in norms),
              str([(k, xb.get(k), parent.get(k)) for k in norms]))

        # the same file without its #levels line: the old rule (level values ignored, norms/shifts seeded)
        plain = os.path.join(tmp, "C", "untagged.sav")
        with open(sav) as fi, open(plain, "w") as fo:
            fo.writelines(line for line in fi if not line.split()[:1] == ["#levels"])
        _, xc, log_c = child("C", plain)
        check("untagged file: falls back to norms/shifts only", "IGNORED" in log_c, log_c[-800:])
        same = [k for k in lvl if k in xc and abs(parent[k] - xc[k]) > 1e-9 * max(1.0, abs(parent[k]))]
        check("untagged file: some level parameter keeps its start, not the parent's value", len(same) > 0,
              str([(k, xc.get(k), parent.get(k)) for k in lvl]))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("ALL OK" if not failures else f"FAILED: {failures}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
