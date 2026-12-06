#!/usr/bin/env python3
"""rmfit uq --basins (2026-12-05) through the CLI with the real engine on 13N (either backend): the linear (Laplace) uq of
the incumbent and of each near-equal basin recorded by the population stage, compared.
  - no basin recorded: says so, exit 0, nothing written;
  - a synthetic population round with two basins (a gauge copy of the incumbent: every amplitude of one level flipped;
    and a copy with one amplitude flipped, another sign pattern): exit 0, uq/basins.json with three candidates, each
    exported to its own pair under uq/basins/c<cid>/, the gauge copy at the incumbent's objective and band, the flipped one
    at a sign distance >= 1, per-point spread / within on the grid, the section in UQ.md;
  - --basin-ids picks one basin (resumed: no stage redone); an id that is not a recorded basin exits 2;
  - uq without --basins is unchanged (no basins product touched, no linear-band stage in uq/uq_state.json).
Run: RMFIT_UQ_LOCAL=1 python3 rmfit/tests/test_uq_basins_13n.py   (about 2 minutes on pyazr 3)"""
import json, os, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ["RMFIT_UQ_LOCAL"] = "1"
from _fixtures import AZURE2_SRC  # noqa: E402  (AZURE2 test inputs; frozen engines have no tests/)
import numpy as np  # noqa: E402
from rmfit.backend import AzrModel, PYAZR3  # noqa: E402
from rmfit.campaign import Campaign  # noqa: E402
from rmfit import cli  # noqa: E402
failures = []
FLAGS = dict(use_brune=True, ignore_externals=True, use_long_wavelength=True)


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {detail}"), flush=True)
    if not ok:
        failures.append(name)


class _Score:            # a synthetic ledger score (the stage re-scores every candidate itself)
    def __init__(self, obj):
        self.objective, self.chi2, self.penalty = obj, obj, 0.0


def main():
    src = os.path.join(AZURE2_SRC, "tests", "13N")
    if not os.path.isdir(src):
        print(f"SKIP: no 13N fixture at {src}")
        sys.exit(77)
    tmp = tempfile.mkdtemp(prefix="rmfit_uqbasins13n_")
    try:
        os.makedirs(os.path.join(tmp, "output"))
        shutil.copytree(os.path.join(src, "data"), os.path.join(tmp, "data"))
        mdl = AzrModel.from_file(os.path.join(src, "13N.azr"))
        for f in ("artemov", "seagrave", "skowronski_fels", "kettner_0."):     # the target-integrated sets: slow sessions
            mdl.set_segment_active(f, False)
        mdl.set_output_dir(os.path.join(tmp, "output"))
        base = mdl.write(os.path.join(tmp, "13N.azr"))
        camp = os.path.join(tmp, "camp")
        rc = cli.main([camp, "init", "--base", base, "--nshards", "2", "--flags", json.dumps(FLAGS),
                       "--policy", json.dumps(dict(theta2_cap=10.0, bg_theta2_cap=10.0)), "--zero-open-ok", "13N test fixture: two closed-in-practice channels left at zero on purpose"])
        check("init through the CLI", rc in (0, None), str(rc))
        if PYAZR3:
            grid = dict(reaction="12C(p,g)13N[total]", quantity="sigma", unit="b",
                        energies="list " + " ".join(f"{0.1 + 0.05 * k:.2f}" for k in range(20)) + " MeV lab",
                        quantity_band="sfactor", label="12C(p,g)13N")
        else:
            grid = dict(entrance=1, exit=-1, e_min=0.1, e_max=1.05, e_step=0.05, observable="total-capture", quantity="sfactor", label="12C(p,g)13N")
        uqj = json.dumps(dict(bands=[grid]))

        rc = cli.main([camp, "uq", "--basins", "--uq", uqj])
        log = open(os.path.join(camp, "campaign.log")).read()
        check("no basin recorded: exit 0 and says so", rc == 0 and "no near-equal basins recorded" in log, str(rc))
        check("no basin recorded: nothing written", not os.path.exists(os.path.join(camp, "uq", "basins.json")))

        # a synthetic population round with two recorded basins
        c = Campaign(camp)
        inc, x, obj, keys = c.incumbent()
        sid = c.structure_id
        fixed = {str(k) for k in c.ledger.fixed_of(sid)}
        levels = {}
        for j, k in enumerate(keys):
            if k.kind == "width" and x[j] != 0:
                levels.setdefault(k.level, []).append(j)
        fixed_lv = {getattr(f, "level", None) for f in c.ledger.fixed_of(sid)}
        free_lv = [l for l in levels if l not in fixed_lv]       # no fixed amplitude: flipping all of it is an exact gauge
        lv = max(free_lv or list(levels), key=lambda l: len(levels[l]))
        xg = x.copy()
        xg[levels[lv]] *= -1.0                                   # every amplitude of one level: a gauge copy
        two = [l for l in levels if len(levels[l]) >= 2 and l != lv] or [lv]
        xf = x.copy()
        xf[levels[two[0]][0]] *= -1.0                            # one amplitude: another sign pattern
        bg = c.ledger.add_candidate(sid, xg, keys, move=dict(kind="population_restart", name="restart 1"), parent=inc, status="population")
        c.ledger.record(bg, _Score(obj), "global")
        bf = c.ledger.add_candidate(sid, xf, keys, move=dict(kind="population_restart", name="restart 2"), parent=inc, status="population")
        c.ledger.record(bf, _Score(obj * 1.001), "global")
        rid = c.ledger.start_round(sid, "population", "synthetic")
        c.ledger.finish_round(rid, before=obj, after=obj, basins=[dict(name="restart 1", cid=bg, obj=obj, rel=0.0, sign_distance=0, differs=[]),
                                                                  dict(name="restart 2", cid=bf, obj=obj * 1.001, rel=0.001, sign_distance=1, differs=[])])
        c.close()
        print(f"   gauge copy {bg}: level {lv} ({len(levels[lv])} amplitudes); flipped copy {bf}: one amplitude of {two[0]}; fixed {sorted(fixed)[:4]}")

        t0 = time.time()
        rc = cli.main([camp, "uq", "--basins", "--uq", uqj])
        t1 = time.time() - t0
        check("uq --basins: exit 0", rc == 0, str(rc))
        jp = os.path.join(camp, "uq", "basins.json")
        R = json.load(open(jp)) if os.path.exists(jp) else {}
        cand = {t["cid"]: t for t in R.get("candidates", [])}
        check("basins.json: the incumbent and both basins", set(cand) == {inc, bg, bf} and cand.get(inc, {}).get("role") == "incumbent", str(list(cand)))
        check("each candidate exported to its own pair under uq/basins/c<cid>/",
              all(os.path.exists(cand[k]["azr"]) and os.path.exists(cand[k]["sav"]) and f"c{k:06d}" in cand[k]["azr"] for k in cand), str(cand))
        from rmfit.review import output_dir_of
        check("a basin's exported .azr writes into its own output/, not the campaign's",
              all(os.path.realpath(output_dir_of(cand[k]["azr"])).startswith(os.path.realpath(os.path.join(camp, "uq", "basins")))
                  for k in cand if k != inc), str({k: output_dir_of(cand[k]["azr"]) for k in cand}))
        if set(cand) == {inc, bg, bf}:
            oi, og, of = cand[inc]["objective"], cand[bg]["objective"], cand[bf]["objective"]
            print(f"   objectives: incumbent {oi:.4f}, gauge copy {og:.4f}, flipped {of:.4f} ({t1:.0f} s)")
            check("the gauge copy re-scores at the incumbent's objective (its own vector was exported)", abs(og - oi) <= 1e-6 * oi, f"{og} {oi}")
            check("the flipped copy re-scores differently (its own vector was exported)", abs(of - oi) > 1e-6 * oi, f"{of} {oi}")
            check("Delta objective is to the best candidate (>= 0, one at 0)", min(t["delta_objective"] for t in cand.values()) == 0.0
                  and all(t["delta_objective"] >= 0 for t in cand.values()))
            check("sign distance to the incumbent: 0 for the gauge copy, >= 1 for the flipped copy",
                  cand[bg]["sign_distance"] == 0 and cand[bf]["sign_distance"] >= 1, str((cand[bg]["sign_distance"], cand[bf]["sign_distance"])))
            check("sign patterns recorded", all(isinstance(t["signs"], str) and t["signs"] for t in cand.values()))
            P = {p["name"]: p for p in R["params"]}
            sd_ok = [p for p in P.values() if any(s is not None for s in p["sd"])]
            check("parameter errors from each candidate's Laplace covariance", len(sd_ok) > 0 and all(s is None or s >= 0 for p in sd_ok for s in p["sd"]))
            check("the gauge level's amplitudes: sign differs, compared in magnitude",
                  any(p["sign_differs"] for p in P.values()), str([(n, p["values"]) for n, p in P.items()][:6]))
            G = R.get("grids", [])
            check("a linear band per candidate on the uq grid", len(G) == 1 and len(G[0]["best"]) == 3 and len(G[0]["ratio"]) == G[0]["npts"] >= 15,   # 20 points (pyazr 3), 19 (pyazr 2 grid)
                  str([(g["label"], g["npts"]) for g in G]))
            if G:
                order = [t["cid"] for t in R["candidates"]]
                bi, bgv = np.array(G[0]["best"][order.index(inc)]), np.array(G[0]["best"][order.index(bg)])
                si = np.array(G[0]["sigma_lin"][order.index(inc)])
                check("linear sigma positive and finite", np.all(np.isfinite(si)) and np.all(si > 0), str(si[:3]))
                check("the gauge copy's band equals the incumbent's", np.allclose(bi, bgv, rtol=1e-6), str((bi[:3], bgv[:3])))
                within = np.array(G[0]["within"]); spread = np.array(G[0]["spread"])
                check("within = the largest candidate sigma; spread = max - min",
                      np.allclose(within, np.max(G[0]["sigma_lin"], axis=0)) and np.allclose(spread, np.ptp(G[0]["best"], axis=0)))
                print(f"   grid {G[0]['label']}: ratio at {G[0]['e_cm'][0]:.3g} MeV {G[0]['ratio0']:.2f}, max {G[0]['ratio_max']:.2f}, "
                      f"{G[0]['n_exceed']} of {G[0]['npts']} above 1")
        md = open(os.path.join(camp, "UQ.md")).read() if os.path.exists(os.path.join(camp, "UQ.md")) else ""
        check("UQ.md carries the basins section once", md.count("<!-- rmfit uq --basins: begin -->") == 1 and "## Basins" in md)
        print(md[:2500])

        t0 = time.time()
        rc = cli.main([camp, "uq", "--basins", "--uq", uqj, "--basin-ids", str(bf)])
        t2 = time.time() - t0
        R2 = json.load(open(jp))
        check("--basin-ids: the incumbent and that basin only", rc == 0 and [t["cid"] for t in R2["candidates"]] == [inc, bf]
              or sorted(t["cid"] for t in R2["candidates"]) == sorted([inc, bf]), str([t["cid"] for t in R2["candidates"]]))
        check("a re-run resumes every candidate (no stage redone)", t2 < max(20.0, 0.25 * t1), f"{t2:.0f} s vs {t1:.0f} s")
        md = open(os.path.join(camp, "UQ.md")).read()
        check("the re-run replaces the section (one copy)", md.count("<!-- rmfit uq --basins: begin -->") == 1)
        rc = cli.main([camp, "uq", "--basins", "--uq", uqj, "--basin-ids", "99999"])
        check("an id that is not a recorded basin: exit 2", rc == 2, str(rc))

        mt = os.path.getmtime(jp)
        rc = cli.main([camp, "uq", "--uq", uqj, "--stop-after", "SETUP"])
        st = json.load(open(os.path.join(camp, "uq", "uq_state.json")))
        check("uq without --basins: its own stages only, no basins product touched",
              "SETUP" in st["stages"] and "BANDS_LINEAR" not in st["stages"] and os.path.getmtime(jp) == mt, str(list(st["stages"])))
    finally:
        if not failures:
            shutil.rmtree(tmp, ignore_errors=True)
        else:
            print("   kept", tmp)
    print("FAILED: " + "; ".join(failures) if failures else "ALL OK")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
