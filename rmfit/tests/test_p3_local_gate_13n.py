#!/usr/bin/env python3
"""The local gate of a level add (trial method 3, a gate by default since 2026-12-08, the evaluator "go ahead and gate adds on
the local split").  Remove the 3/2- 3.5032 MeV level of 13N, offer it back 30 keV high with its true widths (as in
test_p3_level_add_energy_13n), and require:
  (1) with policy min_local_gain_frac 2.0 (no gain can be 200 % inside): an add the criteria accept ends "nonlocal",
      the log says LOCAL GATE: NOT ADOPTED, the base model is unchanged and no decision is queued;
  (2) with nonlocal_to_decision true on top: the same add ends accept-pending with a queued decision (the old path);
  (3) with the key removed (the default 0.5): the same add passes the gate (its gain is at the level) and is adopted.
Slow (13N recomputes capture integrals per evaluation): ~20-40 min.
Run:  python3 rmfit/tests/test_p3_local_gate_13n.py"""
import json, os, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
os.environ.setdefault("OMP_NUM_THREADS", "1")
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test; this process runs pyazr 2")
    sys.exit(77)
from _fixtures import AZURE2_SRC  # noqa: E402  (AZURE2 test inputs; frozen engines have no tests/)
from rmfit.campaign import Campaign  # noqa: E402
from rmfit.structure import LevelCandidate  # noqa: E402
from rmfit.azr3 import Model as AzrModel  # noqa: E402

failures = []
E_TRUE, OFFSET = 3.5032, 0.030


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"))
    sys.stdout.flush()
    if not ok:
        failures.append(name)


def set_policy(c, **kv):
    pol = dict(c.cfg.get("policy") or {})
    for k, v in kv.items():
        if v is None:
            pol.pop(k, None)
        else:
            pol[k] = v
    c.cfg["policy"] = pol


def main():
    tmp = tempfile.mkdtemp(prefix="rmfit_lgate_")
    shutil.copytree(os.path.join(AZURE2_SRC, "tests", "13N", "data"), os.path.join(tmp, "data"))
    os.makedirs(os.path.join(tmp, "output"))
    mdl = AzrModel.from_file(os.path.join(AZURE2_SRC, "tests", "13N", "13N.azr"))
    true = mdl.find(jpi="3/2-", energy=E_TRUE)[0]
    chans = [dict(pair=q.pair, L=q.L, S=q.S, gamma=float(q.gamma)) for q in true.channels if float(q.gamma) != 0.0]
    mdl.remove_level(jpi="3/2-", energy=E_TRUE)
    mdl.set_output_dir(os.path.join(tmp, "output"))
    base = mdl.write(os.path.join(tmp, "13N.azr"))
    t0 = time.time()
    c = Campaign.init(tmp, base, flags={}, nshards=3, policy=dict(bg_energy=15.0, e_window=0.5), note="local gate test")
    logp = os.path.join(tmp, "campaign.log")

    def add(tag):
        n0 = len(open(logp).read())
        cand = LevelCandidate(energy=E_TRUE + OFFSET, jpi="3/2-", channels=chans, source="test")
        st = c.run_level_add(cand, jpis=["3/2-"], pinned_nfev=8, global_nfev=25, note=tag)
        new = open(logp).read()[n0:]
        lg = st.get("local_gain")
        lg = json.loads(lg) if isinstance(lg, str) and lg else lg
        print(f"  [{tag}] outcome {st.get('outcome')}, delta {st.get('delta')}, local {lg and lg.get('frac')}, "
              f"{(time.time() - t0) / 60:.1f} min")
        return st, new, lg

    # (1) impossible threshold: gated, not adopted, no decision
    set_policy(c, min_local_gain_frac=2.0)
    st, log, lg = add("gate 2.0")
    if st.get("outcome") not in ("accept", "nonlocal"):
        print(f"  the criteria did not accept the known level here ({st.get('outcome')}): the gate is not exercised")
        check("the known 3/2- is accepted by the criteria", False, str(st.get("outcome")))
    else:
        check("gated add ends 'nonlocal'", st.get("outcome") == "nonlocal", str(st.get("outcome")))
        check("log: LOCAL GATE: NOT ADOPTED", "LOCAL GATE: NOT ADOPTED" in log, log[-600:])
        check("base model unchanged", os.path.basename(c.cfg["base_azr"]) == os.path.basename(base), c.cfg["base_azr"])
        check("no decision queued", not any("adopt-level" in d["slug"] for d in c.decisions.pending()),
              str([d["slug"] for d in c.decisions.pending()]))
        check("local split stored in the round", lg is not None and lg.get("frac") is not None, str(lg))
        # (2) the old path on request
        set_policy(c, min_local_gain_frac=2.0, nonlocal_to_decision=True)
        st, log, lg = add("gate 2.0 to decision")
        check("nonlocal_to_decision: accept-pending", st.get("outcome") == "accept-pending", str(st.get("outcome")))
        check("nonlocal_to_decision: decision queued", any("adopt-level" in d["slug"] for d in c.decisions.pending()),
              str([d["slug"] for d in c.decisions.pending()]))
        # (3) the default: the gain of the known level is at the level
        set_policy(c, min_local_gain_frac=None, nonlocal_to_decision=None)
        st, log, lg = add("default")
        check("default gate: the known level passes", "LOCAL GATE: passed" in log, log[-600:])
        check("default gate: adopted", st.get("outcome") == "accept", str(st.get("outcome")))
        check("its gain is mostly inside", lg is not None and (lg.get("frac") or 0) >= 0.5, str(lg))
    c.close()
    print(f"  total {(time.time() - t0) / 60:.1f} min")
    shutil.rmtree(tmp, ignore_errors=True)
    print("\n%s" % ("ALL PASSED" if not failures else f"{len(failures)} FAILED: {failures}"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
