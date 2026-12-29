"""``rmfit drive``: the closed loop (DESIGN.md Phase 2.1; retrospective finding 2.2 "nobody closes the loop").

A campaign is driven by a resumable state machine whose every state is one checkpoint in ``drive_state.json``::

    build phase (needs --base <azr> [--sav] and <dir>/spec.json; no campaign.json yet)
      PIN_CHECK -> AUDIT -> REPRODUCE -> SPEC_CHECK -> SCALE_ANCHOR -> SEED_CHANNELS -> PAIR_COMPLETENESS -> LADDER
      -> CANDIDATES -> INIT
    loop phase (campaign.json exists)
      TIGHTEN -> SIGN -> SHIFTS_FREE -> STRUCTURE_ADD -> SIGN_POST -> DATASET_OFF -> REVIEW -> EXPORT -> CYCLE
      CYCLE -> TIGHTEN (another pass) | DONE

What each state does is the skill's process (rmfit-campaign SKILL.md section 2 "First fits", section 3 steps 1-7, section 4
stopping rules) with the thresholds read from ``spec.json`` (``budget``, ``stop_rules``, ``pre_authorized``).  Anything the
spec does not answer becomes a ``DECISIONS.md`` entry; a pending entry whose default is ``wait`` ends the leg with status
WAITING, and the next leg applies the answers (``adopt-level-*`` answered "adopt" adopts the structure).  Nothing here
decides data treatment: dataset-off tests, missing pairs and review flags are recorded and queued, never acted on.

One leg = one ``rmfit <dir> drive`` call (one SGE job of ``run_crc_drive``): states run until the state machine stops
(DONE / WAITING / STOP), the wall cap ``--max-minutes`` is reached (status CONTINUE: the job script resubmits itself), or
``<dir>/STOP_DRIVE`` exists.  Engine states refuse the login node unless ``--local`` (fixture tests).  ``--dry-run`` prints
the plan from the current state without touching anything.  ``DRIVE.md`` is rewritten after every state for the supervisor.

Build-phase scope (honest limits, 2026-11-08): SCALE_ANCHOR applies the spec's data-set roles (anchor = norm fixed, free =
norm free with the prior as its systematic, excluded = segments off) to a working copy ``<stem>_drive.azr``; SEED_CHANNELS
lifts every FREE width that sits at exactly zero to ``seed_frac`` x gamma_W in the engine and bakes (zero amplitudes never
move, skill 2026-09-25); it does not add channel lines.  PAIR_COMPLETENESS lists the ENSDF excited states of the model's
residual nuclei whose partition opens below the top of the fit window and has no pair -- a finding and a non-blocking
decision for the supervisor, who writes the pair builder (an archived campaign pattern).
LADDER runs only when the spec gives ``model.ladder_Ex`` (a from-scratch device).  CANDIDATES writes ``candidates.json``
from ENSDF (broad first) when none exists; every candidate needs a ``hypothesis``.
"""
import dataclasses
import json
import os
import re
import shutil
import socket
import time
from typing import List, Optional
import numpy as np

from . import AZURE2_ROOT  # noqa: F401
from .backend import PYAZR3
from .spec import FitSpec, Finding, write_findings_md

BUILD_STATES = ["PIN_CHECK", "AUDIT", "REPRODUCE", "SPEC_CHECK", "SCALE_ANCHOR", "SEED_CHANNELS", "PAIR_COMPLETENESS",
                "LADDER", "CANDIDATES", "INIT", "RECALL"]
LOOP_STATES = ["TIGHTEN", "SIGN", "POPULATION", "SHIFTS_FREE", "LEVELSCAN", "STRUCTURE_ADD", "PRUNE", "SIGN_POST", "DATASET_OFF", "REVIEW", "EXPORT",
               "CYCLE", "UQ"]
STATES = BUILD_STATES + LOOP_STATES
ENGINE_STATES = {"REPRODUCE", "SEED_CHANNELS", "LADDER", "INIT", "TIGHTEN", "SIGN", "POPULATION", "SHIFTS_FREE", "LEVELSCAN", "STRUCTURE_ADD", "PRUNE",
                 "SIGN_POST", "DATASET_OFF", "REVIEW", "EXPORT", "UQ"}
STATUS_WORDS = ("CONTINUE", "WAITING", "DONE", "STOP", "ERROR")
STATE_FILE = "drive_state.json"
STOP_FILE = "STOP_DRIVE"

# spec defaults (budget / stop_rules), SKILL.md sections 3-4 and templates/SPEC_TEMPLATE.json
DEFAULT_BUDGET = dict(polish_nfev=150, polish_rounds_max=4, sign_rounds_max=4, level_tests_max=10, level_nfev=150,
                      pinned_nfev=60, dataset_off_max=2, dataset_off_nfev=100, ladder_nfev=100, cycles_max=3,
                      node_hours_max=0, grid_check=True, figures=6,
                      # POPULATION (2026-11-08): restarts + crossover per cycle; restart_nfev 0 = polish_nfev
                      restarts_per_cycle=4, restart_nfev=0, crossover_passes=2, population_rounds_max=3,
                      # 2026-12-02 (defaults_rev 4): this many further population members restart the background
                      # configuration (pole amplitudes scaled and sign-flipped, levels untouched; rmfit.bgpoles)
                      bg_restarts_per_cycle=2)
DEFAULT_STRUCTURE = dict(seed_omitted=True, broad_first_kev=10.0, narrow_phase=True, levelscan_per_cycle=1, levelscan_top=3,
                         levelscan_aaa=False,
                         levelscan_gamma_kev=None, local_release_mev=0.5, local_nfev=80, recall_levels=2, recall_min_pass=0.5,
                         # PRUNE (the evaluator 2026-11-21 "prune-own"): backward elimination over the levels THIS run adopted only
                         prune_own=True, prune_nfev=None,
                         # 2026-11-24 (the evaluator "yes" to a method proposal from benchmark diagnostics):
                         # add_first: cycle 1 runs TIGHTEN -> STRUCTURE_ADD over the broad queue -> TIGHTEN -> SIGN -> POPULATION
                         # (the SIGN/POPULATION before the first add bought nothing at the add step in those diagnostics);
                         # norm_range_first: the data norms' box (x nominal) during that first polish and those adds, released
                         # after (a clearly better basin than the unboxed drive; [0.9, 1.1] worse); retest_at_cap: an add
                         # rejected only for amplitudes at the theta^2 cap is re-tested once with those channels closed;
                         # split_retest_tau: an add rejected as "splits" with a gain >= this x tau is re-tested once with the
                         # partner inside the local release, then queued as a non-blocking decision (0 = off)
                         add_first=True, norm_range_first=[0.5, 2.0], retest_at_cap=True, split_retest_tau=10.0,
                         # 2026-11-26 (the evaluator "yes" to method change 5, ladder diagnostics G/H): a broad-queue add whose test
                         # ends marginal / collapse / relocated is re-tested once with ONE broad seed (the level's lowest wave in
                         # its lowest pair, physical width broad_retest_gamma_kev; the other channels seeded tiny) and the
                         # energy free within +-broad_retest_window_mev (policy.e_window is 0.3).  Rung 3: the default tiny
                         # seed never produced the deleted broad 5-/4+/0+; 1 MeV seeds with a 1 MeV window found all three
                         # (H3, 1.07M -> 160k).  broad_retest_pair None = the lowest pair among the level's channels.
                         # 0 = off.
                         broad_retest_gamma_kev=1000.0, broad_retest_window_mev=1.0, broad_retest_pair=None,
                         # 2026-12-12 (the evaluator "yes"; defaults_rev 5): PRUNE may remove a level this run added even when it is
                         # the only level of its J^pi.  The bench case 15N_p_a_tier0 drop1m: a 2+ accepted while the removed
                         # 1- was missing stayed after the 1- came back, kept as "the only level of 2+", and the run failed the
                         # yardstick by 0.1 %.  The exemption protects a group's hard-sphere term in the BASE model; a group
                         # the run itself opened had none before.
                         prune_sole_own=True,
                         # 2026-12-16 (the evaluator "yes turn it on by default"; defaults_rev 6): broad_seed_kev 100, broadscan_flags 5
                         # and broad_jpi_each on.  Evidence: the drive step alone, on a copy of the serial rung-4 drive (195,371),
                         # found the deleted 5- (15.947 vs 15.955 MeV, +61,608 vs control, 100 % local) -> 113,894; the serial and
                         # the lanes drives never did (an archived campaign, campL).
                         # 2026-12-15 (trial method 6): a candidate that names no channels
                         # and states width_kev >= broad_seed_kev is seeded broad -- every open pair's lowest wave sharing the
                         # width, <= 0.3 of each Wigner limit (structure.add_level_variant).  0 = off: the 1 keV two-channel
                         # seed as before.  an archived campaign has the evidence.
                         broad_seed_kev=100.0,
                         # 2026-12-15: with a broad seed, the window scan also screens these fractions of the seeded widths
                         # for every sign pattern (structure.scan_jpi_on_window); empty = the seed as is
                         broad_scales=[],
                         # 2026-12-15 (trial method 6, drive step; all off until proposed): broadscan_flags > 0 turns up to that
                         # many HIGH review flags "broad-level-averages-peaks" (a MeV-wide level spanning unfitted peaks; ranked
                         # by excess chi2 within +-0.5 MeV, 0.15 MeV apart) into broad candidates once per cycle, when the broad queue is empty:
                         # a template screen at Gamma broadscan_gamma_kev (x 0.4, 1, 2; offsets +-0.3 MeV) gives the position
                         # and the top broadscan_jpis J^pi; the candidate names no channels and states that width, so it is
                         # seeded broad (needs broad_seed_kev > 0).  broad_jpi_each: a broad-seeded candidate with several J^pi
                         # has EACH J^pi tested in full on the same incumbent and the best accepted one adopted -- the window
                         # scan's ranking cannot choose a broad J^pi (rung 4: it put the 5- that gained 51,757 at +17,551).
                         # broad_seed_window_mev: energy window and local release of a broad-seeded test (rung 4 used 1.0).
                         # Evidence: an archived campaign (runs E-K).
                         # 2026-12-24 (on trial, off): broadscan_entrance_lmax L -> a flag tests every J^pi group with a
                         # channel of the first particle pair at orbital momentum <= L (two spin-0 particles: the natural-
                         # parity J^pi up to L), the screen's order first.  A benchmark's deleted broad level was missed
                         # only because its J^pi was not in the screen's top two (ranked about 12th of 18; the frozen
                         # screen cannot rank broad levels), while the broad seed found it when asked.
                         broadscan_entrance_lmax=None,
                         broadscan_flags=5, broadscan_gamma_kev=2500.0, broadscan_jpis=2, broad_jpi_each=True,
                         broad_seed_window_mev=1.0,
                         # 2026-12-22 (on trial, off): jpi_each n >= 2 has the first n J^pi of a SCAN candidate (source
                         # levelscan; its list is ordered by screen gain) each tested in full on the same incumbent, the
                         # accepted one with the largest gain adopted -- as broad_jpi_each does for broad-seeded candidates.
                         # Without it the window scan picks one J^pi and only that one gets the full test; a finder test
                         # on narrow and medium deleted levels found every energy but took a 1+ as 2+ and a 2- as 1-.
                         # Each candidate then counts n level tests toward budget.level_tests_max.
                         jpi_each=0)
# defaults of a later revision apply to drives whose state file was created after them; an older drive keeps the previous
# behaviour unless its spec sets the keys (no method change in the middle of someone else's run).  Rev 2 = 2026-11-24
# (add-first, norm box, re-tests at the cap / large splits), rev 3 = 2026-11-26 (broad re-test), rev 4 = 2026-12-02
# (background restarts in the population stage), rev 5 = 2026-12-12 (PRUNE may remove the only level of a J^pi the run
# itself added), rev 6 = 2026-12-16 (broad seeds, broad candidates from the review's broad-level flags, each
# J^pi of a broad candidate tested in full).
DEFAULTS_REV = 6
OFF_BEFORE_REV2 = dict(structure=dict(add_first=False, norm_range_first=None, retest_at_cap=False, split_retest_tau=0.0),
                       stop=dict(marginal_rule_from_cycle=1))
OFF_BEFORE_REV3 = dict(structure=dict(broad_retest_gamma_kev=0.0), stop=dict())
OFF_BEFORE_REV4 = dict(structure=dict(), stop=dict(), budget=dict(bg_restarts_per_cycle=0))
OFF_BEFORE_REV5 = dict(structure=dict(prune_sole_own=False), stop=dict())
OFF_BEFORE_REV6 = dict(structure=dict(broad_seed_kev=0.0, broadscan_flags=0, broad_jpi_each=False), stop=dict())
OFF_BEFORE = {2: OFF_BEFORE_REV2, 3: OFF_BEFORE_REV3, 4: OFF_BEFORE_REV4, 5: OFF_BEFORE_REV5, 6: OFF_BEFORE_REV6}
DEFAULT_STOP = dict(polish_gain_rel_min=5e-4, sign_rounds_without_accept=2, level_adds_marginal_in_a_row=2,
                    cycle_gain_rel_min=1e-3, population_gain_rel_min=1e-3, dataset_off_extra_pct=5.0, reproduce_rtol=1e-3,
                    # sign rounds only after the polish converged (skill section 3, step 1 "when done" before step 2): a flip
                    # is credited with what it gains beyond the control polish, and an unconverged incumbent moves by more
                    # than any flip (in one benchmark 18 sign rounds accepted nothing while the polishes
                    # still gained 1-2 % per round).  0 disables the gate.
                    sign_after_converged_polish=1,
                    # DONE only after a residual scan on the final structure whose candidates were all tested (the evaluator
                    # 2026-11-21 "scan"); at most final_scans_max extra scan passes, then DONE with the reason noted
                    scan_before_done=1, final_scans_max=2,
                    # level_adds_marginal_in_a_row ends the BROAD queue only from this cycle on (2026-11-24: in a benchmark the first two
                    # broad ENSDF candidates were levels the start still had; their marginal results ended the queue before
                    # the missing level was tested, hours later).  The narrow phase applies the rule in every cycle.
                    marginal_rule_from_cycle=2)

SYMBOLS = ["n", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K",
           "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr",
           "Y", "Zr"]


class DriveStop(Exception):
    """Ends the leg with the given status word (STOP or ERROR) and message."""

    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def _now():
    return time.strftime("%Y-%m-%d %H:%M")


def _submit():
    """How to start the drive's job script on this site (qsub / sbatch / nohup ./run_crc_drive &)."""
    from . import site
    return site.submit_hint("run_crc_drive")


def in_sge_job():
    """Inside a scheduler job (SGE or Slurm; the name is historical)."""
    from . import site
    return site.in_batch_job()


class Driver:
    def __init__(self, directory, base=None, sav=None, local=False, log=None):
        self.dir = os.path.abspath(directory)
        os.makedirs(self.dir, exist_ok=True)
        self.local = local
        self._print = log or print
        self.spec_path = os.path.join(self.dir, "spec.json")
        if not os.path.exists(self.spec_path):
            raise DriveStop("ERROR", f"no spec.json in {self.dir}: the spec is the objective; copy rmfit/templates/SPEC_TEMPLATE.json, "
                                     "fill it in (or start from a spec_draft.json) and run `rmfit <dir> spec check` first")
        self.spec = FitSpec.load(self.spec_path)
        self.budget = dict(DEFAULT_BUDGET, **{k: v for k, v in (self.spec.get("budget") or {}).items() if _isnum(v) or isinstance(v, bool)})
        self.stop = dict(DEFAULT_STOP, **{k: v for k, v in (self.spec.get("stop_rules") or {}).items() if _isnum(v)})
        spec_structure = {k: v for k, v in (self.spec.get("structure") or {}).items()
                          if _isnum(v) or isinstance(v, bool) or v is None
                          or (isinstance(v, (list, tuple)) and all(_isnum(q) for q in v))}
        self.structure = dict(DEFAULT_STRUCTURE, **spec_structure)
        self.state_path = os.path.join(self.dir, STATE_FILE)
        self.state = self._load_state()
        rev = int(self.state.get("defaults_rev", 1))
        spec_stop = self.spec.get("stop_rules") or {}
        for r in sorted(OFF_BEFORE):
            if rev < r:
                for k, v in OFF_BEFORE[r]["structure"].items():
                    if k not in spec_structure:
                        self.structure[k] = v
                for k, v in OFF_BEFORE[r]["stop"].items():
                    if k not in spec_stop:
                        self.stop[k] = v
                for k, v in OFF_BEFORE[r].get("budget", {}).items():
                    if k not in (self.spec.get("budget") or {}):
                        self.budget[k] = v
        if base:
            base = os.path.abspath(base)
            if self.state.get("base") and os.path.abspath(self.state["base"]) != base:
                self.log(f"WARNING --base {base} differs from the recorded base {self.state['base']}; the recorded one is kept")
            else:
                self.state["base"] = base
        if sav:
            self.state["sav"] = os.path.abspath(sav)
        self._campaign = None
        self.t_leg = time.time()

    # -- state -------------------------------------------------------------------------------------
    def _load_state(self) -> dict:
        if os.path.exists(self.state_path):
            with open(self.state_path) as fh:
                st = json.load(fh)
        else:
            st = dict(defaults_rev=DEFAULTS_REV)
        st.setdefault("state", "PIN_CHECK")
        st.setdefault("status", "CONTINUE")
        st.setdefault("cycle", 1)
        st.setdefault("history", [])
        st.setdefault("tested_candidates", [])
        st.setdefault("applied_decisions", [])
        st.setdefault("consumed_decisions", [])
        st.setdefault("dataset_off_tested", [])
        st.setdefault("counters", {})
        st.setdefault("wall_hours", 0.0)
        st.setdefault("findings", {})
        st.setdefault("created", _now())
        return st

    def save(self):
        self.state["updated"] = _now()
        tmp = self.state_path + ".tmp"
        with open(tmp, "w") as fh:
            json.dump(self.state, fh, indent=1, default=str)
        os.replace(tmp, self.state_path)

    def log(self, *a):
        msg = " ".join(str(x) for x in a)
        line = f"{time.strftime('%H:%M:%S')} drive {msg}"
        self._print(line)
        with open(os.path.join(self.dir, "campaign.log"), "a") as fh:
            fh.write(line + "\n")

    def note(self, text):
        """A dated readme entry (the campaign's lab notebook; same format as Campaign.note)."""
        if self.campaign is not None:
            self.campaign.note("drive: " + text)
        else:
            with open(os.path.join(self.dir, "readme"), "a") as fh:
                fh.write(f"\n{_now()} (rmfit drive): {text}\n")

    @property
    def campaign(self):
        if self._campaign is None and os.path.exists(os.path.join(self.dir, "campaign.json")):
            from .campaign import Campaign
            self._campaign = Campaign(self.dir, enforce_engine=True)
        return self._campaign

    @property
    def decisions(self):
        if self.campaign is not None:
            return self.campaign.decisions
        from .decisions import DecisionQueue
        return DecisionQueue(os.path.join(self.dir, "DECISIONS.md"))

    @property
    def model(self) -> str:
        """The model the build phase works on (the working copy once SCALE_ANCHOR wrote it), or the campaign's base."""
        if self.campaign is not None:
            return self.campaign.base_azr
        m = self.state.get("model") or self.state.get("base")
        if not m:
            raise DriveStop("ERROR", "no base model: run `rmfit <dir> drive --base <file.azr> [--sav <file.sav>]` the first time")
        return m

    @property
    def counters(self) -> dict:
        return self.state["counters"]

    def _stem(self):
        return os.path.splitext(os.path.basename(self.state.get("base") or self.model))[0]

    # -- decisions ---------------------------------------------------------------------------------
    def ask(self, slug, question, options, default="wait", evidence="") -> Optional[str]:
        """The answer of the latest decision with this slug if it has one and was not consumed yet; otherwise queue it
        (unless one is pending) and return None.  A default other than ``wait`` lets the leg go on with that answer."""
        slug = slug.replace(" ", "-")
        for d in reversed(self.decisions.all()):
            if d["slug"] != slug:
                continue
            if d.pending:
                return None
            if d.id in self.state["consumed_decisions"]:
                break
            self.state["consumed_decisions"].append(d.id)
            self.save()
            return d.get("answer", "")
        did = self.decisions.add(slug, question, evidence=evidence, options=options, default=default)
        self.log(f"decision {did} queued ({slug}): {question}" + (f"  [default if unanswered: {default}]" if default != "wait" else ""))
        if default and default.lower() != "wait":
            self.decisions.answer(did, default, by="default", note="default_if_unanswered applied by rmfit drive")
            self.state["consumed_decisions"].append(did)
            self.save()
            return default
        return None

    def waiting_on(self) -> List[str]:
        return [f"{d.id} {d['slug']}" for d in self.decisions.pending()
                if (d.get("default_if_unanswered") or "wait").strip().lower() == "wait"]

    def apply_decisions(self):
        """Answered ``adopt-level-*`` decisions (queued by Campaign._run_level_add as accept-pending) are applied here."""
        c = self.campaign
        if c is None:
            return
        for d in self.decisions.all():
            if d.pending or d.id in self.state["applied_decisions"] or not d["slug"].startswith("adopt-level"):
                continue
            ans = (d.get("answer") or "").strip().lower()
            m = re.search(r"structure (\d+)", d.get("question", "") + " " + d.get("evidence", ""))
            self.state["applied_decisions"].append(d.id)
            if ans.startswith("adopt") and m:
                sid = int(m.group(1))
                c.adopt_structure(sid, note=f"(decision {d.id} answered '{d.get('answer')}' by {d.get('answered_by', '')})")
                self.counters["adopted_since_sign"] = 1
                self.counters["population_exhausted"] = 0      # a new structure: the population stage may pay again
                self.note(f"decision {d.id} applied: structure {sid} adopted as the base model ({d['slug']})")
            else:
                self.log(f"decision {d.id} ({d['slug']}) answered '{d.get('answer')}': nothing to apply"
                         + ("" if m else " (no structure id in the question)"))
            self.save()

    # -- the leg -----------------------------------------------------------------------------------
    def run(self, max_minutes: float = 0.0, dry_run: bool = False) -> str:
        if dry_run:
            self.print_plan()
            return self.state["status"]
        status = "CONTINUE"
        self.state["status"] = "RUNNING"
        self.state["leg_started"] = _now()
        self.state["leg_host"] = socket.gethostname()
        self.save()
        self.log(f"leg starts at {self.state['state']} (cycle {self.state['cycle']}) on {socket.gethostname()}"
                 + (f", wall cap {max_minutes:g} min" if max_minutes else ""))
        try:
            self.apply_decisions()
            while True:
                if os.path.exists(os.path.join(self.dir, STOP_FILE)):
                    os.remove(os.path.join(self.dir, STOP_FILE))
                    self.note("STOP_DRIVE found: the drive stopped after the current state")
                    status = "STOP"
                    break
                w = self.waiting_on()
                if w:
                    self.log("waiting on " + ", ".join(w))
                    status = "WAITING"
                    break
                if self.state["state"] == "DONE":
                    status = "DONE"
                    break
                nh = float(self.budget.get("node_hours_max") or 0)
                if nh > 0 and self.state["wall_hours"] + (time.time() - self.t_leg) / 3600 > nh:
                    self.note(f"budget.node_hours_max {nh:g} h reached: the drive stopped")
                    status = "STOP"
                    break
                if max_minutes and (time.time() - self.t_leg) / 60 > max_minutes:
                    self.log(f"wall cap {max_minutes:g} min reached: the leg ends, the next one resumes at {self.state['state']}")
                    status = "CONTINUE"
                    break
                st = self.state["state"]
                if st in ENGINE_STATES and not in_sge_job() and not self.local:
                    raise DriveStop("STOP", f"state {st} needs the engine: refusing the login node ({_submit()}, or --local "
                                            "for a fixture test)")
                self.step(st)
        except DriveStop as e:
            status = e.status
            self.log(f"{status}: {e}")
            self.state["message"] = str(e)
        except Exception as err:  # noqa: BLE001 -- the leg must leave a readable state behind
            import traceback
            status = "ERROR"
            self.state["message"] = f"{type(err).__name__}: {err}"
            self.log("ERROR in state", self.state["state"], ":", traceback.format_exc())
        finally:
            self.state["wall_hours"] = float(self.state["wall_hours"]) + (time.time() - self.t_leg) / 3600
            self.state["status"] = status
            self.state["leg_finished"] = _now()
            self.save()
            self.write_md()
            if self._campaign is not None:
                self._campaign.close()
                self._campaign.ledger.write_status_md()
            self.log(f"DRIVE_STATUS: {status} at {self.state['state']} (leg {(time.time()-self.t_leg)/60:.1f} min, "
                     f"total {self.state['wall_hours']:.2f} h)")
        return status

    def step(self, st):
        handler = getattr(self, "_s_" + st.lower())
        t0 = time.time()
        self.log(f"-- {st} --")
        result = handler() or "next"
        rec = dict(state=st, cycle=self.state["cycle"], when=_now(), minutes=round((time.time() - t0) / 60, 2),
                   result=result if isinstance(result, str) else result[0],
                   note=(result[1] if isinstance(result, tuple) and len(result) > 1 else ""))
        self.state["history"].append(rec)
        if rec["result"] == "next":
            self.state["state"] = self.next_state(st)
        elif rec["result"] == "stay":
            pass
        elif rec["result"] in STATES or rec["result"] == "DONE":
            self.state["state"] = rec["result"]
        self.save()
        self.write_md()

    @staticmethod
    def next_state(st):
        i = STATES.index(st)
        return STATES[i + 1] if i + 1 < len(STATES) else "DONE"

    def print_plan(self):
        cur = self.state["state"]
        self._print(f"rmfit drive plan for {self.dir}  (status {self.state['status']}, cycle {self.state['cycle']}, "
                    f"wall {self.state['wall_hours']:.2f} h)")
        self._print(f"  spec {self.spec_path} sha {str(self.spec.sha)[:10]}; campaign.json {'present' if self.campaign is not None else 'absent'}")
        try:
            self._print(f"  model {self.model}" + (f"  sav {self.state['sav']}" if self.state.get("sav") else ""))
        except DriveStop as e:
            self._print(f"  model: {e}")
        self._print(f"  budget {json.dumps(self.budget)}")
        self._print(f"  stop_rules {json.dumps(self.stop)}")
        done = {h["state"] for h in self.state["history"] if h["result"] != "stay"}
        for s in STATES:
            mark = "->" if s == cur else ("ok" if s in done else "  ")
            need = "engine" if s in ENGINE_STATES else "      "
            self._print(f"  {mark} {s:18s} {need}  {PLAN_TEXT.get(s, '')}")
        pend = self.decisions.pending()
        self._print(f"  pending decisions: {len(pend)}" + ("".join(f"\n     {d.id} {d['slug']}: {d.get('question', '')[:100]}" for d in pend)))
        if self.state.get("message"):
            self._print(f"  last message: {self.state['message']}")

    # -- DRIVE.md ----------------------------------------------------------------------------------
    def write_md(self):
        L = [f"# rmfit drive -- {os.path.basename(self.dir)} ({_now()})", "",
             f"status **{self.state['status']}** at state **{self.state['state']}**, cycle {self.state['cycle']}, "
             f"{self.state['wall_hours']:.2f} node-hours so far; state file `{STATE_FILE}`; stop cleanly with `touch {STOP_FILE}`.", ""]
        if self.state.get("message"):
            L += [f"last message: {self.state['message']}", ""]
        try:
            if self.campaign is not None:
                cid, x, obj, keys = self.campaign.incumbent()
                L += [f"incumbent: candidate {cid}, verified objective {obj:.3f}; base model `{os.path.relpath(self.campaign.base_azr, self.dir)}`", ""]
        except Exception as err:  # noqa: BLE001
            L += [f"incumbent: n/a ({err})", ""]
        pend = self.decisions.pending()
        L += ["## Decisions pending", ""]
        L += [f"- {d.id} `{d['slug']}` (default {d.get('default_if_unanswered', 'wait')}): {d.get('question', '')}" for d in pend] or ["- none"]
        L += ["", "## States", "", "| state | status | last run | min | result | note |", "|---|---|---|---:|---|---|"]
        last = {}
        for h in self.state["history"]:
            last[h["state"]] = h
        for s in STATES:
            h = last.get(s)
            stat = "current" if s == self.state["state"] else ("done" if h and h["result"] != "stay" else ("running" if h else "pending"))
            L.append(f"| {s} | {stat} | {h['when'] if h else ''} | {h['minutes'] if h else ''} | {h['result'] if h else ''} | "
                     f"{(h['note'] or '').replace('|', '/')[:160] if h else ''} |")
        if self.state["findings"]:
            L += ["", "## Build findings", ""]
            for k, rows in self.state["findings"].items():
                L.append(f"### {k}")
                L += [f"- {r}" for r in rows] or ["- none"]
                L.append("")
        L += ["", "## History (last 15)", ""]
        L += [f"- {h['when']} {h['state']} (cycle {h['cycle']}, {h['minutes']} min): {h['result']} {h['note']}" for h in self.state["history"][-15:]]
        with open(os.path.join(self.dir, "DRIVE.md"), "w") as fh:
            fh.write("\n".join(L) + "\n")

    # -- helpers -----------------------------------------------------------------------------------
    def _finding_rows(self, key, rows):
        self.state["findings"][key] = list(rows)[:60]

    def _ex_top(self) -> Optional[float]:
        """Top of the fit window in Ex (MeV): spec model.fit_window.Ex_MeV, else the highest data point of any active segment."""
        fw = (self.spec.get("model") or {}).get("fit_window") or {}
        if fw.get("Ex_MeV"):
            return float(fw["Ex_MeV"][1])
        try:
            from .backend import SegmentSet
            from .model import rows_in_segment
            if PYAZR3:
                from .windows import pair_separation, cm_conversion
                text = self.model                  # pyazr 3: both read the project file
            else:
                from .model import cm_conversion
                from .windows import pair_separation
                text = open(self.model).read()
            segs = SegmentSet.from_file(self.model)
            base = os.path.dirname(self.model)
            top = None
            for s in segs:
                if not s.active:
                    continue
                r = rows_in_segment(s, base)
                if r is None or r.shape[0] == 0:
                    continue
                e = float(r[:, 0].max())
                e = min(e, s.energy_max) if s.energy_max > 0 else e
                ex = pair_separation(text, s.entrance_key) + cm_conversion(text, s.entrance_key) * e
                top = ex if top is None else max(top, ex)
            return top
        except Exception as err:  # noqa: BLE001
            self.log(f"fit-window top from the segments failed ({err})")
            return None

    def _seed_vector(self, ev):
        from .campaign import Campaign
        return Campaign._seed_vector(self, ev, self.state.get("sav"))

    def _job_script(self, overwrite=False) -> str:
        return write_job_script(self.dir, self.spec, self.campaign.cfg if self.campaign is not None else None, overwrite=overwrite)

    # ==================================================================================================
    # build phase
    # ==================================================================================================
    def _s_pin_check(self):
        from . import enginepin
        cur = enginepin.fingerprint()
        self.state["engine"] = cur
        if self.campaign is not None:
            rec = self.campaign.cfg.get("engine")
            if rec and rec.get("so_md5") and rec["so_md5"] != cur["so_md5"]:
                raise DriveStop("STOP", f"engine pin mismatch: campaign {enginepin.short(rec)} vs imported {enginepin.short(cur)}")
            return "next", f"campaign pin {enginepin.short(rec) if rec else '(none)'} matches"
        eng = self.spec.get("engine") or {}
        if eng.get("so_md5") and eng["so_md5"] != cur["so_md5"]:
            raise DriveStop("STOP", f"spec.engine.so_md5 {eng['so_md5'][:8]} != imported engine {enginepin.short(cur)}: run from the "
                                    f"spec's azure2_root ({eng.get('azure2_root')})")
        if os.path.realpath(cur.get("azure2_root", "")) == os.path.realpath(os.path.expanduser("~/AZURE2")) and not self.local:
            self.log("WARNING the imported engine is the SHARED checkout ~/AZURE2 (weekly releases replace it): a campaign should "
                     "pin a frozen copy; INIT will pin what this job imports")
        self._job_script()
        return "next", f"imported engine {enginepin.short(cur)}"

    def _s_audit(self):
        from .audit import audit_model, write_audit
        cfg = self.campaign.cfg if self.campaign is not None else None
        fs = audit_model(self.model, campaign_dir=self.dir, campaign_cfg=cfg, run_target_energies=True)
        # 2026-11-09 (from-scratch demo): a data set the spec EXCLUDES is not fitted, so its data findings cannot block the build;
        # they are kept in AUDIT.md at INFO with the reason (SCALE_ANCHOR switches the set off after this state)
        excluded = [ds["file"] for ds in self.spec.data_sets if ds.get("file") and ds.get("role") in ("excluded", "excluded_in_window")]
        if excluded and self.campaign is None:
            fs2 = []
            for f in fs:
                hit = next((x for x in excluded if x in f.message), None)
                if hit and f.severity in ("HIGH", "MEDIUM") and f.code.startswith(("data-", "norm-")):
                    f = Finding("INFO", f.code, f.message + f" [data set excluded by spec.json: not fitted]", f.evidence)
                fs2.append(f)
            fs = fs2
        zok = self.spec.pre_authorized.get("zero_open_ok")
        if zok:        # the reason recorded in spec.json (fixtures, benchmarks whose reference structure is the yardstick)
            fs = [Finding("INFO", f.code, f.message + f" [accepted by spec.json pre_authorized.zero_open_ok: {zok}]", f.evidence)
                  if f.code == "zero-open" and f.severity == "HIGH" else f for f in fs]
        counts = write_audit(fs, os.path.join(self.dir, "AUDIT.md"), self.model)
        highs = [f for f in fs if f.severity == "HIGH"]
        self._finding_rows("AUDIT.md", [f.line() for f in sorted(fs, key=lambda f: {"HIGH": 0, "MEDIUM": 1}.get(f.severity, 2))][:30])
        if highs:
            ans = self.ask("audit-high", f"AUDIT.md has {len(highs)} HIGH finding(s): " + "; ".join(f.message[:90] for f in highs[:3])
                           + ". Fix the input and answer 'fixed' (the audit re-runs), or 'accepted' to go on with them recorded.",
                           ("fixed", "accepted"), default="wait", evidence="AUDIT.md")
            if ans is None:
                return "stay", f"{len(highs)} HIGH -> waiting"
            if ans.lower().startswith("fixed"):
                return "stay", "re-running the audit after 'fixed'"
            self.note(f"AUDIT.md HIGH findings accepted by decision ({', '.join(f.code for f in highs)})")
        if self.campaign is None and not self.spec.pre_authorized.get("skip_subagent_audits", False):
            r = self._subagent_audit_gate(fs)
            if r is not None:
                return r
        return "next", ", ".join(f"{k} {v}" for k, v in counts.items())

    def _subagent_audit_gate(self, machine_findings):
        """The three idle-time reviews (skill section 3b: input, data, literature) BEFORE the first engine state.  In a from-scratch
        demo (2026-11-09) the lab-frame error the data audit found had been fitted for an hour, because the audits ran
        in the session's idle time after the job was submitted.  The drive cannot start a subagent: it writes the prompts
        (audits/<kind>/PROMPT.md, rmfit.audit_subagent) and waits for the supervising session to run them, verify every
        FINDINGS.md row (`rmfit <dir> audit --status KIND N confirmed|rejected|decision`) and answer 'done'; 'skip' builds
        without them (recorded in the readme; `pre_authorized.skip_subagent_audits` for fixtures and benchmarks).  A row
        left in status 'decision' is the evaluator's: one wait decision each, the answer recorded on the row."""
        from . import audit_subagent as asub
        written = []
        for kind in asub.KINDS:
            if not os.path.exists(os.path.join(self.dir, "audits", kind, "PROMPT.md")):
                try:
                    asub.write_subagent_audit(kind, self.model, self.dir, self.spec, machine_findings)
                    written.append(kind)
                except Exception as err:
                    self.log(f"audit prompt {kind} not written: {err}")
        if written:
            self.note(f"AUDIT: subagent prompts written under audits/ ({', '.join(written)}); the drive waits for their verified FINDINGS.md")
        summ = asub.findings_summary(self.dir)
        nrows = sum(x["n"] for x in summ)
        cand = sum(len(x["unverified"]) for x in summ)
        ans = self.ask("audit-subagents", f"three audit prompts under audits/{{input,data,literature}}/PROMPT.md: hand each to a background "
                       f"subagent (a cheaper model), verify every FINDINGS.md row against the files (`rmfit {self.dir} audit --status KIND N "
                       f"confirmed|rejected|decision`), then answer 'done' ({nrows} rows, {cand} unverified now); 'skip' builds without them.",
                       ("done", "skip"), default="wait", evidence="audits/*/FINDINGS.md")
        if ans is None:
            return "stay", f"subagent audits pending ({nrows} rows, {cand} unverified) -> waiting"
        if ans.lower().startswith("skip"):
            self.note("AUDIT: subagent audits skipped by decision")
            return None
        summ = asub.findings_summary(self.dir)
        cand = [(x["kind"], r["n"]) for x in summ for r in x["unverified"]]
        if cand:
            self.note(f"AUDIT: 'done' answered with {len(cand)} FINDINGS.md row(s) still 'candidate': {cand[:6]}")
            self.ask("audit-subagents", f"'done' was answered but {len(cand)} FINDINGS.md row(s) are still 'candidate' ({cand[:6]}): "
                     f"verify them (`rmfit {self.dir} audit --status KIND N ...`) and answer 'done' again, or 'skip'.",
                     ("done", "skip"), default="wait", evidence="audits/*/FINDINGS.md")
            return "stay", f"{len(cand)} audit row(s) unverified after 'done' -> waiting"
        pending, rows_out = [], []
        for x in summ:
            for r in asub.parse_findings(x["path"]):
                if r["status"] == "decision":
                    a = self.ask(f"audit-decision-{x['kind']}-{r['n']}", f"{x['kind']} audit finding {r['n']} ({r['severity']}) is the evaluator's: "
                                 f"{r['where']}: {r['what']} -- {r['why']}.  Record the treatment in spec.json (standing_decisions / data_sets) and "
                                 f"answer with it.", ("decided",), default="wait", evidence=x["path"])
                    if a is None:
                        pending.append(f"{x['kind']} {r['n']}")
                    else:
                        asub.set_status(x["path"], r["n"], "confirmed", f"evaluator: {a[:80]}")
                        self.note(f"audit {x['kind']} finding {r['n']} decided by the evaluator: {a}")
                elif r["status"] == "confirmed":
                    rows_out.append(f"{x['kind']} {r['n']} {r['severity']} confirmed: {r['where']}: {r['what'][:100]}")
        if pending:
            return "stay", f"{len(pending)} audit finding(s) await the evaluator ({', '.join(pending[:5])}) -> waiting"
        self._finding_rows("audits/*/FINDINGS.md", rows_out[:30])
        self.note(f"AUDIT: subagent audits verified ({nrows} rows: {sum(x['by_status'].get('confirmed', 0) for x in summ)} confirmed, "
                  f"{sum(x['by_status'].get('rejected', 0) for x in summ)} rejected)")
        return None

    def _s_reproduce(self):
        """Mode-1 reproduction before building (skill section 2 item 2): the base model + .sav must give the archived
        chiSquared.out total.  Plain chi2 is compared (the norm penalty's convention differs between the CLI and rmfit)."""
        from .review import output_dir_of, read_chisq_out
        from .engine import SingleSession
        from .model import single_variant
        if self.campaign is not None:
            return "next", "campaign exists: the baseline was verified at init"
        odir = output_dir_of(self.model)
        cs = os.path.join(odir, "chiSquared.out") if odir else None
        if not cs or not os.path.exists(cs):
            return "next", "no archived chiSquared.out next to the model: nothing to reproduce"
        tab = read_chisq_out(cs)
        ref = sum(d["chi2"] for d in tab.values())
        nref = sum(d["n"] for d in tab.values())
        flags = self.spec.flags()
        vdir = os.path.join(self.dir, "variants")
        os.makedirs(vdir, exist_ok=True)
        src = single_variant(self.model, "drive_reproduce", vdir)
        with SingleSession(src, cwd=vdir, flags=flags, name="drive_reproduce") as ev:
            x = self._seed_vector(ev)
            sc = ev.score(x)
        rel = abs(sc.chi2 - ref) / max(abs(ref), 1e-300)
        msg = f"plain chi2 {sc.chi2:.3f} (N {sc.npts}) vs chiSquared.out {ref:.3f} (N {nref}): {100*rel:.3f} %"
        self.state["reproduce"] = dict(chi2=sc.chi2, ref=ref, n=sc.npts, nref=nref, rel=rel)
        if rel > float(self.stop["reproduce_rtol"]) or sc.npts != nref:
            ans = self.ask("reproduce-mismatch", f"the base model does not reproduce its archived chiSquared.out ({msg}); flags "
                           f"{flags}. 'accept' to build on it anyway, 'stop' to fix the input first.", ("accept", "stop"),
                           default="wait", evidence="campaign.log REPRODUCE")
            if ans is None:
                return "stay", msg + " -> waiting"
            if ans.lower().startswith("stop"):
                raise DriveStop("STOP", "reproduction mismatch not accepted: " + msg)
            self.note(f"REPRODUCE mismatch accepted by decision: {msg}")
        else:
            self.note(f"REPRODUCE: the base model reproduces its archived chiSquared.out ({msg})")
        return "next", msg

    def _s_spec_check(self):
        cfg = self.campaign.cfg if self.campaign is not None else None
        fs = self.spec.check(self.model, campaign_cfg=cfg)
        out = os.path.join(self.dir, "SPEC_CHECK.md")
        counts = write_findings_md(out, "Spec check (rmfit drive)", fs, [f"spec `{self.spec_path}` vs model `{self.model}`", ""])
        highs = [f for f in fs if f.severity == "HIGH"]
        fixable = {"spec-excluded-active", "spec-norm-fixed"}        # SCALE_ANCHOR switches excluded sets off / fixes anchor norms
        blocking = [f for f in highs if f.code not in fixable or self.campaign is not None]
        self._finding_rows("SPEC_CHECK.md", [f.line() for f in fs][:30])
        if blocking:
            ans = self.ask("spec-high", f"spec check: {len(blocking)} HIGH disagreement(s) between spec.json and the model: "
                           + "; ".join(f.message[:90] for f in blocking[:3]) + ". Fix one of them and answer 'fixed', or 'accepted'.",
                           ("fixed", "accepted"), default="wait", evidence="SPEC_CHECK.md")
            if ans is None:
                return "stay", f"{len(blocking)} HIGH -> waiting"
            if ans.lower().startswith("fixed"):
                return "stay", "re-checking after 'fixed'"
            self.note(f"SPEC_CHECK HIGH findings accepted by decision ({', '.join(f.code for f in blocking)})")
        return "next", ", ".join(f"{k} {v}" for k, v in counts.items())

    def _s_scale_anchor(self):
        """Apply the spec's data-set roles to a working copy (First fits item 1): anchor -> norm fixed; free -> norm free,
        prior_sigma as the systematic (percent); excluded -> segments off."""
        if self.campaign is not None:
            return "next", "campaign exists: roles were applied before init"
        from .backend import AzrModel
        mdl = AzrModel.from_file(self.model)
        changed, rows = 0, []
        for ds in self.spec.data_sets:
            f = ds.get("file")
            if not f:
                continue
            role = ds.get("role", "free")
            norm = ds.get("norm") or {}
            try:
                if role == "excluded" or role == "excluded_in_window":
                    mdl.set_segment_active(f, False)
                    rows.append(f"{f}: {role} -> segments off")
                elif role in ("anchor", "anchor_geometry") or norm.get("fixed") is True:
                    n = mdl.set_segment_norm(f, vary=False)
                    rows.append(f"{f}: {role} -> norm fixed on {n} segment(s)")
                elif role == "free":
                    sig = norm.get("prior_sigma")
                    n = mdl.set_segment_norm(f, vary=(not norm.get("fixed", False)),
                                             sys_error=(100.0 * float(sig) if sig is not None else None))
                    rows.append(f"{f}: free -> norm {'free' if not norm.get('fixed') else 'fixed'}" + (f", systematic {100*float(sig):g} %" if sig is not None else "") + f" on {n} segment(s)")
                else:
                    continue
                changed += 1
            except KeyError as err:
                rows.append(f"{f}: no matching segment ({err})")
        if self.spec.pre_authorized.get("shifts_free", False) is True:
            # 2026-11-10: SHIFTS_FREE once polished in 7 evaluations without any change because the base varied no
            # shift, so no shift key existed; a shift is a parameter only when its segment line varies it (BoundsPolicy fixes
            # it until SHIFTS_FREE).  Every active segment with a shift uncertainty gets varyShift on here.
            nsh = _vary_shifts_with_error(mdl)
            rows.append(f"energy shifts: varyShift set on {nsh} segment(s) with a shift uncertainty (fixed by the policy until SHIFTS_FREE)")
        out = os.path.join(self.dir, self._stem() + "_drive.azr")
        os.makedirs(os.path.join(self.dir, "output"), exist_ok=True)
        os.makedirs(os.path.join(self.dir, "checks"), exist_ok=True)
        mdl.set_output_dir(os.path.join(self.dir, "output"))
        mdl.write(out)
        sav = self.state.get("sav")
        if sav and os.path.exists(sav):
            shutil.copy2(sav, os.path.splitext(out)[0] + ".sav")
            self.state["sav"] = os.path.splitext(out)[0] + ".sav"
        self.state["model"] = out
        self._finding_rows("SCALE_ANCHOR", rows)
        self.note(f"SCALE_ANCHOR: spec roles applied to {os.path.basename(out)} ({changed} data sets): " + "; ".join(rows))
        return "next", f"{changed} data sets -> {os.path.basename(out)}"

    def _s_seed_channels(self):
        """First fits item 2 for the channels that already exist: every FREE width at exactly zero is lifted to seed_frac x
        gamma_W (in the engine, skill 2026-09-18 / 09-25: never in keV, zero never moves) and the model is baked."""
        if self.campaign is not None:
            return "next", "campaign exists: seeds belong before init"
        from .engine import SingleSession, bake
        from .model import single_variant
        from .local import BoundsPolicy
        from .backend import AzrModel
        frac = float((self.spec.get("model") or {}).get("seed_frac", 0.01))
        eps = float((self.spec.get("bounds") or {}).get("sign_eps", BoundsPolicy().sign_eps))
        flags = self.spec.flags()
        vdir = os.path.join(self.dir, "variants")
        os.makedirs(vdir, exist_ok=True)
        # 2026-11-10 (from-scratch demo): a width of exactly 0 is FIXED whatever its flag (Golden rule 3), so the engine never
        # lists it and the search over ev.keys found "nothing to seed" on a from-scratch model whose 20 background channels were
        # all free zeros.  Every active channel flagged free with gamma == 0 first gets a placeholder (a tiny physical width, so
        # that the key exists), then the seed in units of gamma_W as before; photon channels, which have no Wigner limit, keep
        # the placeholder PHOTON_SEED_EV as their start.
        PHOTON_SEED_EV = float((self.spec.get("model") or {}).get("photon_seed_ev", 1.0))
        mdl0 = AzrModel.from_file(self.model)
        placed = []
        for lv in mdl0.active_levels:
            for ch in lv.channels:
                if not bool(ch.channel_fixed) and float(ch.gamma) == 0.0:
                    ch.gamma = PHOTON_SEED_EV if ch.is_photon else 1e-3
                    placed.append(f"{lv.jpi}@{float(lv.energy):.4f} p{ch.pair} L{ch.L} S{ch.S}" + (" (photon)" if ch.is_photon else ""))
        seed_src = self.model
        if placed:
            # next to the base, not in variants/: the model's relative data paths resolve from its own directory, and
            # single_variant links the data directories of the model it is given (demo 3: "Could Not Fill Segment #1")
            seed_src = os.path.join(os.path.dirname(self.model), self._stem() + "_placeholders.azr")
            mdl0.set_output_dir(os.path.join(self.dir, "output"))
            mdl0.write(seed_src)
            self.log(f"  {len(placed)} free channels at exactly zero given a placeholder so the engine lists them: " + ", ".join(placed[:12]))
        src = single_variant(seed_src, "drive_seed", vdir)
        with SingleSession(src, cwd=vdir, flags=flags, name="drive_seed") as ev:
            x = self._seed_vector(ev)
            gW = ev.wigner_amplitudes()
            zero = [j for j, k in enumerate(ev.keys) if k.kind == "width" and gW.get(j, 0) > 0 and abs(x[j]) < eps * gW[j]]
            if not zero and not placed:
                return "next", "no free width at zero: nothing to seed"
            sc0 = ev.score(x)
            x1 = x.copy()
            for j in zero:
                x1[j] = frac * gW[j]
            sc1 = ev.score(x1)
            if sc0.objective > 0 and sc1.objective > 1.2 * sc0.objective:
                self.log(f"seed {frac:g} gamma_W raises the objective {sc0.objective:.1f} -> {sc1.objective:.1f}: halving the seed")
                frac *= 0.5
                for j in zero:
                    x1[j] = frac * gW[j]
                sc1 = ev.score(x1)
            keys = list(ev.keys)
            labels = [str(keys[j]) for j in zero]
        out = os.path.join(self.dir, self._stem() + "_seeded.azr")
        azr, sav, scb = bake(seed_src, x1, keys, out, flags, workdir=vdir, output_dir=os.path.join(self.dir, "output"),
                             name="drive_seed_bake", separate=False)
        # non-seeded physical widths must survive the bake (seed_stage1.py width_check: a failed Brune transform at load
        # rescales a whole level)
        A, B = AzrModel.from_file(self.model), AzrModel.from_file(azr)      # the pre-placeholder model: placeholders are skipped as zeros
        bad = []
        for la, lb in zip(A.active_levels, B.active_levels):
            for ca, cb in zip(la.channels, lb.channels):
                if abs(ca.gamma) <= 1e-6:
                    continue
                if abs(cb.gamma / ca.gamma - 1) > 0.01:
                    bad.append(f"{la.jpi} {la.energy:.4f} pair {ca.pair} L{ca.L}: {ca.gamma:.5g} -> {cb.gamma:.5g}")
        if bad:
            raise DriveStop("ERROR", f"seed bake changed {len(bad)} non-seeded widths by > 1 %: " + "; ".join(bad[:4]))
        self.state["model"], self.state["sav"] = azr, sav
        self.state["seeds"] = dict(frac=frac, n=len(zero), before=sc0.objective, after=sc1.objective, baked=scb.objective)
        self._finding_rows("SEED_CHANNELS", [f"{len(zero)} free widths at zero seeded at {frac:g} gamma_W: objective {sc0.objective:.1f} -> "
                                             f"{sc1.objective:.1f} (baked {scb.objective:.1f}); {len(placed)} placeholders"] + labels[:40])
        self.note(f"SEED_CHANNELS: {len(zero)} free widths at exactly zero lifted to {frac:g} gamma_W and baked into "
                  f"{os.path.basename(azr)} (objective {sc0.objective:.1f} -> {sc1.objective:.1f}; non-seeded widths unchanged)")
        return "next", f"{len(zero)} seeds at {frac:g} gamma_W ({len(placed)} channels given a placeholder) -> {os.path.basename(azr)}"

    def _s_pair_completeness(self):
        """First fits item 3 as a check: excited states (ENSDF) of the model's residual nuclei whose partition opens below the
        top of the fit window and has no pair.  Reported and queued (default 'continue'); the pair builder is the
        supervisor's (reaction-specific radii, channel spins, summed segments)."""
        from .backend import AzrModel
        top = self._ex_top()
        if top is None:
            return "next", "fit-window top unknown: skipped"
        mdl = AzrModel.from_file(self.model)
        pairs = mdl.pair_lines()
        have = {}          # (z_light, a_light, z_heavy, a_heavy) -> {e2 values}, sepE
        rows, missing = [], []
        for key, c in pairs.items():
            if bool(getattr(c, "is_photon", False)):
                continue
            try:
                if PYAZR3:
                    z1, m1, z2, m2 = c.Z1, c.M1, c.Z2, c.M2
                    sep, e2 = c.sep_energy, c.heavy_excitation
                else:
                    z1, m1, z2, m2 = c._get("z1", int), c._get("m1", float), c._get("z2", int), c._get("m2", float)
                    sep, e2 = c._get("sepE", float), c._get("e2", float)
            except Exception:  # noqa: BLE001
                continue
            part = (z1, int(round(m1)), z2, int(round(m2)))
            d = have.setdefault(part, dict(e2=set(), sep=sep, keys=[]))
            d["e2"].add(round(e2, 3))
            d["keys"].append(key)
            rows.append(f"pair {key}: {_nuc(z1, m1)} + {_nuc(z2, m2)}(E* {e2:.4f}) threshold Ex {sep + e2:.4f}")
        try:
            from pyazr import fetch_levels                      # pyazr 2 and 3 alike
        except Exception as err:  # noqa: BLE001
            self._finding_rows("PAIR_COMPLETENESS", rows + [f"ENSDF client unavailable ({err})"])
            return "next", "pyazr.nds unavailable: pairs listed only"
        for part, d in have.items():
            z, a = part[2], part[3]
            try:
                levels = fetch_levels(f"{a}{SYMBOLS[z].lower()}" if z < len(SYMBOLS) else f"{a}z{z}")
            except Exception as err:  # noqa: BLE001
                rows.append(f"{_nuc(z, a)}: ENSDF fetch failed ({err})")
                continue
            for lv in levels:
                ex_state = float(lv.energy_mev)
                thr = d["sep"] + ex_state
                if ex_state <= 0.0 or thr >= top:
                    continue
                if any(abs(ex_state - e) < 0.005 for e in d["e2"]):
                    continue
                missing.append(f"{_nuc(part[0], part[1])} + {_nuc(z, a)}({ex_state:.4f} {lv.jp}) opens at Ex {thr:.4f} < {top:.3f}: no pair")
        self._finding_rows("PAIR_COMPLETENESS", rows + (missing or ["every ENSDF state of the residual nuclei below the window top has a pair"]))
        self.state["pairs_missing"] = missing
        if missing:
            self.note(f"PAIR_COMPLETENESS: {len(missing)} partition(s) open below Ex {top:.3f} MeV without a pair: " + "; ".join(missing[:6])
                      + ". First-fits rule 3: add a pair for each before fitting (builder pattern an archived campaign); "
                        "a window cap instead is a stop-gap to log.")
            self.ask("missing-pairs", f"{len(missing)} partition(s) open below the window top have no pair (DRIVE.md). Add them (the drive "
                     f"re-runs from SCALE_ANCHOR on the new base) or 'continue' without.", ("added", "continue"), default="continue",
                     evidence="DRIVE.md PAIR_COMPLETENESS")
        return "next", f"{len(pairs)} pairs, {len(missing)} missing partitions below Ex {top:.3f}"

    def _s_ladder(self):
        """First fits item 4 when the spec asks for it (model.ladder_Ex = [cutoffs]): data up to each cutoff, levels above
        fixed, polished and carried forward by key; the final vector is baked as the base for INIT."""
        if self.campaign is not None:
            return "next", "campaign exists"
        cuts = (self.spec.get("model") or {}).get("ladder_Ex")
        if not cuts:
            return "next", "no model.ladder_Ex in the spec: skipped"
        from .windows import ladder_variants
        from .engine import Sharded, SingleSession, bake
        from .local import polish, default_bounds, BoundsPolicy
        from .keys import take
        from .model import single_variant
        from .campaign import _dc_from
        flags = self.spec.flags()
        policy = _dc_from(BoundsPolicy, self.spec.get("bounds"))
        nshards = int(self.spec.get("nshards") or 8)
        nfev = int(self.budget["ladder_nfev"])
        vdir = os.path.join(self.dir, "variants", "ladder")
        steps = ladder_variants(self.model, vdir, [float(c) for c in cuts])
        src = single_variant(self.model, "drive_ladder_base", os.path.join(self.dir, "variants"))
        with SingleSession(src, cwd=os.path.join(self.dir, "variants"), flags=flags, name="drive_ladder_base") as ev0:
            x_full, keys_full = self._seed_vector(ev0), list(ev0.keys)
            obj0 = ev0.score(x_full).objective
        rows = []
        for i, info in enumerate(steps):
            path = os.path.join(vdir, f"step{i+1}_Ex{info['cutoff']:g}.azr")
            ev = Sharded(path, os.path.join(vdir, f"shards_step{i+1}"), nshards=nshards, flags=flags)
            try:
                xs = take(x_full, keys_full, ev.keys, ev.x0)
                s0 = ev.score(xs).objective
                fr = polish(ev, xs, bounds=default_bounds(ev, xs, policy), policy=policy, max_nfev=nfev, log=self.log)
                x_full = take(fr.x, ev.keys, keys_full, x_full)
                rows.append(f"step {i+1} Ex <= {info['cutoff']:g}: {s0:.1f} -> {fr.objective:.1f} ({fr.status}, {fr.nfev} evaluations, {len(ev.keys)} free)")
                self.log(rows[-1])
            finally:
                ev.close()
        out = os.path.join(self.dir, self._stem() + "_ladder.azr")
        azr, sav, sc = bake(self.model, x_full, keys_full, out, flags, workdir=os.path.join(self.dir, "variants"),
                            output_dir=os.path.join(self.dir, "output"), name="drive_ladder_bake")
        rows.append(f"full model: {obj0:.1f} -> {sc.objective:.1f} baked into {os.path.basename(azr)}")
        self.state["model"], self.state["sav"] = azr, sav
        self._finding_rows("LADDER", rows)
        self.note("LADDER: " + "; ".join(rows))
        return "next", rows[-1]

    def _s_candidates(self):
        """candidates.json: kept if present (every entry needs a hypothesis); else built from the ENSDF adopted levels of
        spec.compound_nucleus inside the fit window that have no active level of their J^pi within max(30 keV, Gamma/2)
        (rmfit.levels.match_levels, as LEVELS.md), and the mirror nucleus's levels
        with no partner (rmfit.levels.match_mirror, energy free), broad first."""
        path = os.path.join(self.dir, "candidates.json")
        if os.path.exists(path):
            bank = json.load(open(path)).get("candidates", [])
            lacking = [i for i, c in enumerate(bank) if not (c.get("hypothesis") or c.get("note"))]
            self._finding_rows("CANDIDATES", [f"{len(bank)} candidates in candidates.json; {len(lacking)} without a hypothesis (skipped by STRUCTURE_ADD): {lacking}"])
            return "next", f"{len(bank)} candidates kept ({len(lacking)} lack a hypothesis)"
        cn = self.spec.get("compound_nucleus")
        if not cn:
            json.dump(dict(candidates=[], note="no compound_nucleus in the spec: empty bank"), open(path, "w"), indent=1)
            return "next", "no compound_nucleus in the spec: empty candidates.json"
        from .backend import AzrModel
        top = self._ex_top()
        fw = (self.spec.get("model") or {}).get("fit_window") or {}
        lo = float(fw["Ex_MeV"][0]) if fw.get("Ex_MeV") else 0.0
        mdl = AzrModel.from_file(self.model)
        have = [(lv.jpi, float(lv.energy)) for lv in mdl.active_levels]
        try:
            from pyazr import fetch_levels                      # pyazr 2 and 3 alike
            levels = fetch_levels(cn.lower())
        except Exception as err:  # noqa: BLE001
            json.dump(dict(candidates=[], note=f"ENSDF fetch failed: {err}"), open(path, "w"), indent=1)
            return "next", f"ENSDF fetch failed ({err}): empty candidates.json"
        cands = []
        # The level list's matching (rmfit.levels.match_levels, as LEVELS.md): a known level is in the model only if a
        # model level of ITS J^pi (any J^pi when ENSDF's is not firm) lies within max(30 keV, Gamma/2).  Until
        # 2026-12-11 any model level within 30 keV hid it, whatever its J^pi: on AZURE2's tests/15N_p_a with the 1-
        # near 13.1 MeV removed, the model's 3- 17 keV away kept ENSDF's 1- 13.090 out of the queue.
        from .levels import match_levels, MATCH_KEV
        known = []
        for lv in levels:
            ex = float(lv.energy_mev)
            if ex < lo or (top is not None and ex > top):
                continue
            known.append(dict(energy=ex, jp=(lv.jp or "").strip(), width_kev=_ensdf_width_kev(lv)))
        rows, _ = match_levels(known, have)
        for r in rows:
            if r["status"] != "MISSING":
                continue
            ex, jp, w = r["energy"], r["jp"], r["width_kev"]
            # tentative assignments as firm ones: "(0+)", "4(-)", "(3)-" (rmfit.levels.clean_jpi; the hypothesis keeps
            # ENSDF's text)
            tol = max(MATCH_KEV, 0.5 * float(w or 0.0))
            cands.append(dict(energy=round(ex, 4), jpi=r["jpi"], energy_fixed=True, channels=[], source="ensdf",
                              width_kev=w, hypothesis=f"ENSDF adopted level {ex:.4f} MeV {jp or '(J unknown)'}"
                              + (f", Gamma {w:g} keV" if w else "")
                              + f" has no level of its J^pi in the model within {tol:g} keV"
                              + (f" ({r['near']})" if r.get("near") else "")))
        # mirror levels (2026-12-09, trial method 9): a level the mirror nucleus has with no partner among the known
        # levels and no model level of its J^pi within rmfit.levels.MIRROR_KEV of its expected energy; energy free
        # (Thomas-Ehrman shifts), J^pi from the mirror
        nmir = 0
        try:
            from . import levels as _lv
            mcn = _lv.mirror_of(cn)
            if mcn:
                hi = top if top is not None else 1e9
                w = _lv.MIRROR_KEV * 1e-3
                mk = _lv.known_levels(mcn, (0.0, hi + 2 * w))
                kk = _lv.known_levels(cn, (0.0, hi + 2 * w))
                mrows, shift = _lv.match_mirror(kk, mk, have, (lo, hi), mirror_seps=_lv.separation_energies(mcn))
                for r in mrows:
                    if r["status"] != "MIRROR ONLY" or any(abs(r["expected"] - c["energy"]) < 0.030 for c in cands):
                        continue
                    cands.append(dict(energy=round(r["expected"], 4), jpi=r["jpi"], energy_fixed=False, channels=[], source="mirror",
                                      width_kev=r.get("width_kev"),
                                      hypothesis=f"mirror level {mcn} {r['mirror_energy']:.4f} MeV {r['jp']}"
                                      + (f" (Gamma {r['width_kev']:g} keV in {mcn})" if r.get("width_kev") else "")
                                      + f" has no partner in {cn} ENSDF and no model level of its J^pi within {_lv.MIRROR_KEV:g} keV of "
                                      f"Ex {r['expected']:.3f} (mirror Ex {shift * 1e3:+.0f} keV); energy free"))
                    nmir += 1
        except Exception as err:  # noqa: BLE001  (the mirror is extra information: never stop the stage on it)
            self.note(f"CANDIDATES: mirror levels not compared ({type(err).__name__}: {err})")
        cands.sort(key=lambda c: (-(c["width_kev"] or 0.0), c["energy"]))     # broad first (skill: Gamma > 10 keV first)
        nmax = int(self.budget["level_tests_max"])
        json.dump(dict(candidates=cands[:nmax], dropped_by_budget=len(cands) - min(len(cands), nmax),
                       note=f"ENSDF {cn} levels in Ex {lo:g}-{top if top is not None else 'top'} MeV without a model level of their J^pi within "
                            f"max(30 keV, Gamma/2) (rmfit.levels.match_levels); "
                            f"broad first; written by rmfit drive {_now()}"), open(path, "w"), indent=1)
        self._finding_rows("CANDIDATES", [f"{c['energy']:.4f} {c['jpi'] or 'scan'} {c['hypothesis']}" for c in cands[:nmax]])
        self.note(f"CANDIDATES: candidates.json written from ENSDF {cn} ({nmir} of them mirror levels): {min(len(cands), nmax)} levels "
                  f"({len(cands) - min(len(cands), nmax)} more dropped by budget.level_tests_max {nmax}), broad first")
        return "next", f"{min(len(cands), nmax)} ENSDF candidates"

    def _s_init(self):
        if self.campaign is not None:
            return "next", "campaign exists"
        from .campaign import Campaign
        c = Campaign.init(self.dir, self.model, sav=self.state.get("sav"), spec=self.spec_path,
                          note=f"rmfit drive on {os.path.basename(self.model)}",
                          sav_fixed=str((self.spec.get("engine") or {}).get("sav_fixed", "ignore")) if self.spec else "ignore")
        c.write_job_script()
        self._campaign = c
        cid, x, obj, keys = c.incumbent()
        self.state["cycle_start_objective"] = obj
        self.state["baseline_objective"] = obj
        self._job_script(overwrite=True)
        return "next", f"campaign initialised: baseline {obj:.3f} (candidate {cid})"

    def _s_recall(self):
        """Validate the level-add procedure on levels the model already has before STRUCTURE_ADD is trusted (the evaluator
        2026-10-15; an archived campaign): the structure.recall_levels broadest physical levels are removed one at a time and
        searched for with no J^pi given.  Below structure.recall_min_pass the adds of this run are queued as decisions."""
        n = int(self.structure.get("recall_levels") or 0)
        if n <= 0:
            return "next", "structure.recall_levels 0: skipped"
        if int(self.budget["level_tests_max"]) <= 0:
            return "next", "budget.level_tests_max 0: no level adds to validate"
        c = self.campaign
        res = c.run_recall(n=n, min_width_kev=float(self.structure.get("broad_first_kev") or 0.0),
                           global_nfev=int(self.budget["level_nfev"]), pinned_nfev=int(self.budget["pinned_nfev"]),
                           local_release=float(self.structure.get("local_release_mev") or 0.0),
                           local_nfev=int(self.structure.get("local_nfev") or 80), note="rmfit drive RECALL")
        rows = [f"{r['level']} {r['energy']:.4f} MeV Gamma {r['gamma_kev']:.1f} keV -> {r.get('outcome')} as {r.get('jpi_found')}"
                f" @ {r.get('energy_found', float('nan')):.4f}: "
                + ("re-found" if r["passed"] else
                   ("LOCATED but rejected by the criteria" if r.get("located") else "NOT re-found") + f" ({r['why']})")
                for r in res["results"]]
        self._finding_rows("RECALL", rows or ["no physical level broad enough inside the window: nothing removed"])
        self.state["recall"] = dict(n=res["n"], n_pass=res["n_pass"], n_located=res.get("n_located", res["n_pass"]), fraction=res["fraction"])
        if res["n"] == 0:
            return "next", "no known level broad enough below bg_energy to remove: recall skipped"
        minp = float(self.structure.get("recall_min_pass") or 0.0)
        if res["fraction"] < minp:
            self.state["adds_untrusted"] = True
            nloc = int(res.get("n_located", res["n_pass"]))
            cause = (f"the search located {nloc} of {res['n']} (right J^pi, energy, width) but the criteria rejected them: "
                     f"see the RECALL table (a theta2 cap the incumbent's own level sits at is a spec bounds setting, not a search failure)"
                     if nloc > res["n_pass"] else "the search did not locate the removed level(s)")
            did = self.decisions.add("recall-low", f"the level-add procedure re-found {res['n_pass']} of {res['n']} known levels "
                                     f"(below structure.recall_min_pass {minp:g}): {cause}; its adds are queued as accept-pending "
                                     f"decisions instead of adopted.  Answer 'trust' to pre-authorize them anyway.",
                                     evidence="DRIVE.md RECALL table; recall/<level>/ child campaigns", options=("adopt-manually", "trust"),
                                     default="adopt-manually")
            self.note(f"RECALL: {res['n_pass']} of {res['n']} known levels re-found, {nloc} located (< {minp:g}): level adds untrusted, "
                      f"decision {did} (non-blocking)")
            return "next", (f"recall {res['n_pass']}/{res['n']} below {minp:g} ({nloc} located, rejected by the criteria): "
                            f"level adds become decisions until '{did}' is answered 'trust'")
        return "next", f"recall {res['n_pass']}/{res['n']} known levels re-found: level adds trusted"

    # ==================================================================================================
    # loop phase
    # ==================================================================================================
    def _incumbent_obj(self) -> float:
        return float(self.campaign.incumbent()[2])

    def _norm_box(self):
        """structure.norm_range_first as (lo, hi) x nominal, or None (off, or structure.add_first off)."""
        nr = self.structure.get("norm_range_first")
        if not self.structure.get("add_first") or not nr or len(nr) != 2:
            return None
        return float(nr[0]), float(nr[1])

    def _sync_norm_box(self):
        """The data norms' box: structure.norm_range_first while the add-first phase is active (state add_first ==
        "active"), the campaign policy's own norm_range otherwise.  It lives in the in-memory policy only (campaign.json
        is written from cfg, never from the policy object), so every leg re-applies it here."""
        c = self.campaign
        if c is None or getattr(c, "policy", None) is None:
            return
        from .local import BoundsPolicy
        default = tuple(float(q) for q in (((getattr(c, "cfg", None) or {}).get("policy") or {}).get("norm_range")
                                           or BoundsPolicy().norm_range))
        box = self._norm_box() if self.state.get("add_first") == "active" else None
        want = default if box is None else (max(box[0], default[0]), min(box[1], default[1]))
        if tuple(float(q) for q in c.policy.norm_range) != want:
            c.policy = dataclasses.replace(c.policy, norm_range=want)
            self.log(f"data norms boxed {want[0]:g}-{want[1]:g} x nominal"
                     + (" (add-first phase, structure.norm_range_first)" if box else " (the campaign policy's own box)"))

    def _s_tighten(self):
        c = self.campaign
        if c is None:
            raise DriveStop("ERROR", "no campaign.json: the build phase did not reach INIT")
        if (int(self.state["cycle"]) == 1 and self.structure.get("add_first") and self.state.get("add_first") is None
                and int(self.budget["level_tests_max"]) > 0):
            self.state["add_first"] = "active"
            box = self._norm_box()
            self.note("add-first phase (structure.add_first, 2026-11-24): cycle 1 tests the broad "
                      "structure queue right after this polish, before SIGN / POPULATION"
                      + (f"; data norms boxed {box[0]:g}-{box[1]:g} x nominal until those adds are done (structure.norm_range_first)"
                         if box else ""))
            self.save()
        self._sync_norm_box()
        res = self._tighten_rounds(c)
        if isinstance(res, tuple) and res[0] == "next" and self.state.get("add_first") == "active":
            return "STRUCTURE_ADD", res[1] + " -> STRUCTURE_ADD first (add-first phase, cycle 1)"
        return res

    def _tighten_rounds(self, c):
        n = int(self.counters.get("polish_rounds", 0))
        if self.state.get("cycle_start_objective") is None:
            # a campaign that existed before the drive (perturb sibling, retrofit) never passed INIT: the cycle's
            # start is its incumbent when the loop phase begins (a benchmark run's CYCLE saw 0 % and stopped)
            self.state["cycle_start_objective"] = self._incumbent_obj()
            self.state.setdefault("baseline_objective", self.state["cycle_start_objective"])
            self.save()
        if n >= int(self.budget["polish_rounds_max"]):
            self.counters["polish_rounds"] = 0
            self.counters["polish_converged"] = 0
            return "next", f"budget.polish_rounds_max {self.budget['polish_rounds_max']} reached before convergence (last gain {100*float(self.counters.get('polish_last_gain', 0)):.3f} %)"
        before = self._incumbent_obj()
        fr = c.run_polish(max_nfev=int(self.budget["polish_nfev"]), tighten=(n == 0), note="rmfit drive TIGHTEN")
        after = self._incumbent_obj()
        gain = (before - after) / max(abs(before), 1e-300)
        self.counters["polish_rounds"] = n + 1
        self.counters["polish_last_gain"] = gain
        msg = f"round {n+1}: {before:.3f} -> {after:.3f} ({100*gain:.3f} %, {fr.status}, {fr.nfev} evaluations)"
        if gain < float(self.stop["polish_gain_rel_min"]) or fr.status == "crashed":
            self.counters["polish_rounds"] = 0
            self.counters["polish_converged"] = 1 if fr.status != "crashed" else 0
            return "next", msg + " -> converged" if fr.status != "crashed" else msg
        return "stay", msg

    def _polish_gate(self, what):
        """stop_rules.sign_after_converged_polish: SIGN and POPULATION wait for a converged TIGHTEN.  Returns the deferral note,
        or None when the stage runs: the polish converged, the gate is off, this is the last cycle (budget.cycles_max -- there is
        no next cycle to defer to), or the stage was already deferred once in this campaign (a polish that did not converge in
        polish_rounds_max rounds twice will not in a third: a from-scratch demo with 162 free parameters, 6 x 300 evaluations
        still gaining 10 % per round, every cycle deferred both stages and the drive would have ended with no sign round; the
        13N end-to-end test with its seeded channels and cycles_max 1 never reached POPULATION).  The stage then runs on the
        unconverged incumbent and the readme says so: the cure is a larger budget.polish_nfev / polish_rounds_max."""
        if not int(self.stop.get("sign_after_converged_polish", 1)) or self.counters.get("polish_converged", 1) != 0:
            return None
        gain = 100 * float(self.counters.get("polish_last_gain", 0))
        last = int(self.state["cycle"]) >= int(self.budget["cycles_max"])
        nd = int(self.counters.get(f"{what}_deferrals", 0))
        if last or nd >= 1:
            why = "the last cycle (budget.cycles_max)" if last else f"already deferred {nd} cycle(s)"
            self.note(f"{what.upper()} runs on an unconverged polish (last gain {gain:.3f} %): {why}; budget.polish_nfev "
                      f"{self.budget['polish_nfev']} x polish_rounds_max {self.budget['polish_rounds_max']} is too small for this model")
            return None
        self.counters[f"{what}_deferrals"] = nd + 1
        return (f"polish not converged (last gain {gain:.3f} %): {what} deferred to the next cycle "
                f"(stop_rules.sign_after_converged_polish)")

    def _sign_state(self, label):
        c = self.campaign
        if not self.counters.get(f"{label}_rounds"):
            gate = self._polish_gate(label)
            if gate:
                return "next", gate
        n = int(self.counters.get(f"{label}_rounds", 0))
        noacc = int(self.counters.get(f"{label}_noaccept", 0))
        if n >= int(self.budget["sign_rounds_max"]):
            self.counters[f"{label}_rounds"] = self.counters[f"{label}_noaccept"] = 0
            return "next", f"budget.sign_rounds_max {self.budget['sign_rounds_max']} reached"
        st = c.run_sign_round(note=f"rmfit drive {label}")
        acc = int(st.get("accepted", 0) or 0)
        n += 1
        noacc = 0 if acc else noacc + 1
        self.counters[f"{label}_rounds"], self.counters[f"{label}_noaccept"] = n, noacc
        msg = (f"round {n}: {st.get('proposed')} proposals, {st.get('improving_screen')} improving on screen, {acc} accepted, "
               f"{st.get('before', 0):.3f} -> {st.get('verified', st.get('after', 0)):.3f}")
        if n >= 2 and noacc >= int(self.stop["sign_rounds_without_accept"]):
            self.counters[f"{label}_rounds"] = self.counters[f"{label}_noaccept"] = 0
            self.counters["adopted_since_sign"] = 0
            return "next", msg + f" -> {noacc} rounds without an acceptance: converged for this structure"
        return "stay", msg

    def _s_sign(self):
        return self._sign_state("sign")

    def _s_sign_post(self):
        if not self.counters.get("adopted_since_sign"):
            return "next", "no structure change since the last sign rounds: skipped"
        return self._sign_state("sign_post")

    def _s_population(self):
        """Restarts + crossover (Campaign.run_population), the basin-crossing stage.  In a benchmark the drive's
        sign rounds left a basin 13.5 % above the reference (no single/pair/channel/group flip pays, even with a long
        polish), six polished restarts + one crossover pass came within 0.7 % of it.  Runs once per cycle after the sign rounds, on a
        converged polish only, until budget.population_rounds_max or a round that gains < stop_rules.population_gain_rel_min
        (then skipped until a structure change).  An improvement is a new basin: SIGN_POST finishes its last signs."""
        c = self.campaign
        k = int(self.budget.get("restarts_per_cycle", 0) or 0)
        if k <= 0:
            return "next", "budget.restarts_per_cycle 0: skipped"
        gate = self._polish_gate("population")
        if gate:
            return "next", gate
        n = int(self.counters.get("population_rounds", 0))
        if n >= int(self.budget.get("population_rounds_max", 3)):
            return "next", f"budget.population_rounds_max {self.budget.get('population_rounds_max', 3)} reached"
        if self.counters.get("population_exhausted"):
            return "next", "the last population round gained < stop_rules.population_gain_rel_min: skipped until a structure change"
        before = self._incumbent_obj()
        nfev = int(self.budget.get("restart_nfev") or 0) or int(self.budget["polish_nfev"])
        kb = int(self.budget.get("bg_restarts_per_cycle", 0) or 0)
        st = c.run_population(restarts=k, nfev=nfev, passes=int(self.budget.get("crossover_passes", 2)),
                              note="rmfit drive POPULATION", bg_restarts=kb)
        after = self._incumbent_obj()
        gain = (before - after) / max(abs(before), 1e-300)
        self.counters["population_rounds"] = n + 1
        self.counters["population_last_gain"] = gain
        msg = (f"round {n+1}: {k} restarts{' + %d background' % st['bg_restarts'] if st.get('bg_restarts') else ''}, {st.get('crossover_moves', 0)} crossover patterns, {st.get('polishes', 0)} polishes of "
               f"{nfev}; {before:.3f} -> {after:.3f} ({100*gain:.3f} %) via {st.get('best')}")
        if gain >= float(self.stop.get("population_gain_rel_min", 1e-3)):
            self.counters["adopted_since_sign"] = 1        # a new basin: SIGN_POST finishes the last signs
            self.counters["polish_converged"] = 1
            return "next", msg + " -> new basin adopted"
        self.counters["population_exhausted"] = 1
        return "next", msg + " -> below population_gain_rel_min: no further population rounds for this structure"

    def _s_shifts_free(self):
        c = self.campaign
        if not self.spec.pre_authorized.get("shifts_free", False) is True:
            return "next", "pre_authorized.shifts_free is not true: skipped"
        before = self._incumbent_obj()
        fr = c.run_polish(max_nfev=int(self.budget["polish_nfev"]), shifts_free=True, note="rmfit drive SHIFTS_FREE")
        after = self._incumbent_obj()
        return "next", f"{before:.3f} -> {after:.3f} ({fr.status}, {fr.nfev} evaluations)"

    def _bank(self):
        path = os.path.join(self.dir, "candidates.json")
        data = json.load(open(path)) if os.path.exists(path) else dict(candidates=[])
        return path, data, data.get("candidates", [])

    def _is_narrow(self, cand) -> bool:
        """Known width below structure.broad_first_kev (unknown widths count as broad: tested in the broad phase)."""
        bf = float(self.structure.get("broad_first_kev") or 0.0)
        w = _cand_width_kev_known(cand)
        return bf > 0 and w is not None and w < bf

    def _s_levelscan(self):
        """Residual-driven candidates when the bank's broad queue is exhausted (the evaluator 2026-09-14/10-12: one level of every
        J^pi at the width the residual shows, compared inside the model; a broad-level scan found the campaign's
        largest gain).  Campaign.run_levelscan; the best (J^pi, pattern) per residual cluster is appended to candidates.json
        with its screen as hypothesis and the next two J^pi as alternatives; STRUCTURE_ADD tests it like any candidate."""
        if self._broadscan_due():
            bs = self._broadscan()
            if bs is not None:
                return bs
        per = int(self.structure.get("levelscan_per_cycle") or 0)
        forced = bool(self.state.get("force_scan"))
        path, data, bank = self._bank()
        done = int(self.counters.get("levelscan_rounds", 0))
        if not forced:
            if per <= 0:
                return "next", "structure.levelscan_per_cycle 0: skipped"
            if int(self.counters.get("level_tests", 0)) >= int(self.budget["level_tests_max"]):
                return "next", "no level-test budget left this cycle: no scan"
            tested = set(int(i) for i in self.state["tested_candidates"])
            broad = [i for i in range(len(bank)) if i not in tested and not self._is_narrow(bank[i])
                     and (bank[i].get("hypothesis") or bank[i].get("note"))]
            if broad:
                return "next", f"{len(broad)} broad candidate(s) untested: no scan needed yet"
            if done >= per:
                return "next", f"structure.levelscan_per_cycle {per} reached this cycle"
        self.state["force_scan"] = False
        c = self.campaign
        top = self._ex_top()
        fw = (self.spec.get("model") or {}).get("fit_window") or {}
        lo = float(fw["Ex_MeV"][0]) if fw.get("Ex_MeV") else None
        from .levelscan import to_level_candidate
        res = c.run_levelscan(top=int(self.structure.get("levelscan_top") or 3), gamma_kev=self.structure.get("levelscan_gamma_kev"),
                              ex_range=((lo if lo is not None else 0.0, top) if top is not None else None), refit=0,
                              note="rmfit drive LEVELSCAN", aaa=bool(self.structure.get("levelscan_aaa")))
        added = []
        for r in res.get("results", []):
            bg = [row for row in (r.get("best_global") or []) if row.get("gain", 0) > 0]
            if not bg:
                continue
            row = bg[0]
            ex = float(row.get("ex", r["ex"]))
            # already in the bank (its J^pi or one of the J^pi it was tested with), or a level this run pruned
            if any(abs(ex - float(b.get("energy", 1e9))) < 0.030 and (b.get("jpi") in (None, row["jpi"]) or row["jpi"] in (b.get("jpis") or []))
                   for b in bank):
                continue
            if any(abs(ex - float(a.get("energy_fit") or a["energy"])) < 0.030 and a.get("jpi") == row["jpi"]
                   for a in self.state.get("drive_added", []) if a.get("pruned")):
                continue
            lc = to_level_candidate(row, ex)
            bank.append(dict(energy=lc.energy, jpi=lc.jpi, jpis=[q["jpi"] for q in bg[:3]], channels=lc.channels, energy_fixed=True,
                             source="levelscan", width_kev=float(row["gamma_total_ev"]) / 1e3, cycle=int(self.state["cycle"]),
                             hypothesis=f"residual-run cluster at Ex {r['ex']:.3f} MeV (chi2 {float(r.get('score') or 0):.0f} in runs, "
                                        f"run width {float(r.get('run_width') or 0) * 1e3:.0f} keV); template screen of every J^pi at Gamma "
                                        f"{r['gamma_kev']:g} keV: best {row['jpi']} {row['desc']} (screen gain {row['gain']:+.0f})"
                                        + (", then " + ", ".join(f"{q['jpi']} {q['gain']:+.0f}" for q in bg[1:3]) if len(bg) > 1 else "")))
            added.append(f"{lc.jpi} @ {lc.energy:.3f}")
        data["candidates"] = bank
        json.dump(data, open(path, "w"), indent=1)
        self.state["scan_on"] = dict(structure=getattr(c, "structure_id", None), changes=int(self.counters.get("structure_changes", 0)),
                                     appended=[len(bank) - len(added) + j for j in range(len(added))], forced=forced)
        self.counters["levelscan_rounds"] = done + 1
        self.counters["levelscan_last_added"] = len(added)
        msg = f"{len(res.get('results', []))} residual cluster(s) screened, {len(added)} candidate(s) appended: " + ", ".join(added)
        self.note("LEVELSCAN: " + msg)
        return "next", msg

    def _end_add_first(self, why):
        """The add-first phase is over: release the norm box and go on with cycle 1's TIGHTEN -> SIGN -> POPULATION."""
        self.state["add_first"] = "done"
        self._sync_norm_box()
        self.note(f"add-first phase done ({why}): norm box released; cycle 1 continues with TIGHTEN -> SIGN -> POPULATION")
        self.save()
        return "TIGHTEN", f"add-first phase done ({why}) -> TIGHTEN with the norms released"

    def _s_structure_add(self):
        c = self.campaign
        from .structure import LevelCandidate
        self._sync_norm_box()
        phase = self.state.get("add_first") == "active"
        path, data, bank = self._bank()
        tested = set(int(i) for i in self.state["tested_candidates"])
        marg = int(self.counters.get("marginal_in_a_row", 0))
        ntests = int(self.counters.get("level_tests", 0))
        cyc = int(self.state["cycle"])
        if ntests >= int(self.budget["level_tests_max"]):
            if phase:
                return self._end_add_first(f"budget.level_tests_max {self.budget['level_tests_max']} reached")
            return "next", f"budget.level_tests_max {self.budget['level_tests_max']} reached ({len(bank) - len(tested)} untested)"
        # a candidate without a hypothesis is never tested (every structure candidate needs one)
        for i in range(len(bank)):
            if i not in tested and not (bank[i].get("hypothesis") or bank[i].get("note")):
                self.log(f"candidate {i} ({bank[i].get('energy')} {bank[i].get('jpi')}) has no hypothesis: skipped (every structure candidate needs one)")
                self.state["tested_candidates"].append(i)
                tested.add(i)
        untested = [i for i in range(len(bank)) if i not in tested]
        # broad first (the evaluator 2026-09-14: Gamma > 10 keV first, narrow alignment later; DESIGN.md 2.2): known widths below
        # structure.broad_first_kev wait until the broad queue AND the residual scan are exhausted (structure.narrow_phase)
        broad = [i for i in untested if not self._is_narrow(bank[i])]
        narrow = [i for i in untested if self._is_narrow(bank[i])]
        # stop_rules.level_adds_marginal_in_a_row: ends the broad queue only from stop_rules.marginal_rule_from_cycle on
        # (2026-11-24); the narrow phase applies it in every cycle
        from_cycle = int(self.stop.get("marginal_rule_from_cycle", 1) or 1)
        if marg >= int(self.stop["level_adds_marginal_in_a_row"]) and not (broad and cyc < from_cycle):
            self.counters["marginal_in_a_row"] = 0
            if phase:
                return self._end_add_first(f"{marg} marginal adds in a row")
            return "next", f"{marg} marginal adds in a row: the queue ends here ({len(bank) - len(tested)} untested)"
        if phase and not broad:
            return self._end_add_first("broad structure queue tested")
        if broad:
            order = sorted(broad, key=lambda i: (-_cand_width_kev(bank[i]), i))
        else:
            if not self.state.get("broad_done"):
                per = int(self.structure.get("levelscan_per_cycle") or 0)
                done = int(self.counters.get("levelscan_rounds", 0))
                if self._broadscan_due():
                    return "LEVELSCAN", "broad queue empty: broad-level flags of the review -> broad candidates (structure.broadscan_flags)"
                if per > 0 and done < per and (done == 0 or int(self.counters.get("levelscan_last_added", 0)) > 0):
                    return "LEVELSCAN", "broad queue empty: residual-driven scan before the narrow phase"
                self.state["broad_done"] = True
                if narrow:
                    self.note(f"STRUCTURE_ADD: broad structure queue exhausted; {len(narrow)} narrow candidate(s) (Gamma < "
                              f"{self.structure.get('broad_first_kev')} keV) " + ("follow (narrow alignment)" if self.structure.get("narrow_phase", True) else "stay deferred (structure.narrow_phase false)"))
            if not narrow:
                return "next", f"every candidate tested ({len(bank)})"
            if not self.structure.get("narrow_phase", True):
                return "next", f"broad queue done; {len(narrow)} narrow candidate(s) deferred (structure.narrow_phase false)"
            order = sorted(narrow, key=lambda i: (-_cand_width_kev(bank[i]), i))
        i = order[0]
        spec = bank[i]
        cand = LevelCandidate(energy=float(spec["energy"]), jpi=spec.get("jpi"), channels=spec.get("channels", []),
                              source=spec.get("source", "drive"), note=(spec.get("hypothesis") or spec.get("note") or ""),
                              energy_fixed=spec.get("energy_fixed", True),
                              width_kev=(float(spec["width_kev"]) if _isnum(spec.get("width_kev")) else None))
        jpis = list(spec.get("jpis") or ([cand.jpi] if cand.jpi else [])) or None
        self.log(f"candidate {i}: {cand.jpi or 'scan'} @ {cand.energy} MeV -- hypothesis: {cand.note}"
                 + (f" (J^pi tested: {', '.join(jpis)})" if jpis and len(jpis) > 1 else ""))
        if self.state.get("adds_untrusted"):
            for d in self.decisions.all():
                if d["slug"] == "recall-low" and not d.pending and (d.get("answer") or "").strip().lower().startswith("trust"):
                    self.state["adds_untrusted"] = False
                    self.note(f"decision {d.id} answered 'trust': level adds pre-authorized again")
        if self.state.get("adds_untrusted") and getattr(c, "spec", None) is not None:
            c.spec.data.setdefault("pre_authorized", {})["adopt_level"] = False      # this process only: adds become decisions
            self.log("  level adds untrusted after RECALL: an accept is recorded as accept-pending (decision)")
        is_broad = not self._is_narrow(spec)
        if self._broad_seeded(spec):
            st = self._broad_add(c, cand, jpis)
        elif self._jpi_each_n(spec, jpis):
            ne = self._jpi_each_n(spec, jpis)
            self.log(f"  each of the first {ne} J^pi tested in full (structure.jpi_each): {', '.join(jpis[:ne])}")
            st = self._each_jpi(c, cand, jpis[:ne], "scan candidate")
        else:
            st = self._level_add(c, cand, jpis)
        st = self._retest(c, cand, jpis, st, broad=is_broad)
        self.state["tested_candidates"].append(i)
        self.counters["level_tests"] = ntests + max(1, int(st.get("n_tests") or 1))
        out = st.get("outcome", "?")
        if out == "accept":
            self.counters["marginal_in_a_row"] = 0
            self.counters["adopted_since_sign"] = 1
            self.counters["structure_changes"] = int(self.counters.get("structure_changes", 0)) + 1
            # the levels THIS run adopted: the only ones PRUNE may take out again (the evaluator 2026-11-21)
            self.state.setdefault("drive_added", []).append(dict(
                jpi=st.get("jpi", cand.jpi), energy=float(st.get("energy", cand.energy)),
                energy_fit=(float(st["energy_fit"]) if _isnum(st.get("energy_fit")) else None),
                structure=st.get("structure"), candidate=i, cycle=int(self.state["cycle"]), pruned=False))
            self.counters["population_exhausted"] = 0          # a new structure: the population stage may pay again
            self.state["broad_done"] = False                   # new residuals: the broad queue / scan may have more
        elif out == "accept-pending":
            self.counters["marginal_in_a_row"] = 0
        elif out == "scan_failed":
            # not a measured marginal level: nothing could be tested (e.g. no channel open at that energy); it must not
            # end the queue for the candidates behind it
            self.log(f"  candidate {i}: untestable ({out}); not counted toward level_adds_marginal_in_a_row")
        elif is_broad and cyc < int(self.stop.get("marginal_rule_from_cycle", 1) or 1):
            self.log(f"  candidate {i}: {out} in the cycle-{cyc} broad queue; not counted toward level_adds_marginal_in_a_row "
                     f"(stop_rules.marginal_rule_from_cycle {self.stop.get('marginal_rule_from_cycle')})")
        else:
            self.counters["marginal_in_a_row"] = marg + 1
        return "stay", (f"candidate {i} {st.get('jpi', cand.jpi) or 'scan'} @ {cand.energy}: {out} (delta {st.get('delta', float('nan')):+.1f})"
                        + (f" [{st['retest_of']}]" if st.get("retest_of") else ""))

    # -- broad levels from the review's flags (trial method 6, drive step; 2026-12-15) --------------------------------

    def _broad_seeded(self, spec) -> bool:
        """The candidate gets the broad seed of structure.add_level_variant: broad_seed_kev > 0, no channels named, and a
        stated width_kev >= broad_seed_kev."""
        bk = float(self.structure.get("broad_seed_kev") or 0.0)
        w = spec.get("width_kev")
        return bk > 0 and not spec.get("channels") and _isnum(w) and float(w) >= bk

    def _broadscan_due(self) -> bool:
        """structure.broadscan_flags > 0 with broad seeds on, not yet run this cycle, level-test budget left, and no broad
        candidate untested (known candidates first)."""
        if int(self.structure.get("broadscan_flags") or 0) <= 0 or float(self.structure.get("broad_seed_kev") or 0.0) <= 0:
            return False
        if int(self.counters.get("broadscan_rounds", 0)) >= 1:
            return False
        if int(self.counters.get("level_tests", 0)) >= int(self.budget["level_tests_max"]):
            return False
        _, _, bank = self._bank()
        tested = set(int(i) for i in self.state["tested_candidates"])
        return not any(i not in tested and not self._is_narrow(b) and (b.get("hypothesis") or b.get("note"))
                       for i, b in enumerate(bank))

    def _broad_flags(self, review: dict, n: int, lo: Optional[float], hi: Optional[float], bank) -> list:
        """Up to ``n`` HIGH broad-level-averages-peaks flags of a review_campaign result as (ex, jpi, gamma MeV, excess
        chi2 within +-0.5 MeV), ranked by that excess, inside [lo, hi], at least 0.15 MeV from each other and from an
        earlier broadscan candidate of the bank (the review lists one broad level twice when it moved: 2+ 14.9116 / 14.9135
        on rung 4; two different broad levels 0.24 MeV apart, 3- 15.737 / 15.979, are both kept)."""
        from .review import _level_subject
        rv = (review or {}).get("review") if isinstance(review, dict) else None
        tab = getattr(rv, "tab", None)
        if tab is None or getattr(tab, "ex", None) is None:
            return []          # no per-point table (a review that could not run, a stub): nothing to rank
        chi2 = np.asarray(tab.chi2, float)
        rows = []
        for f in (review.get("findings") or []):
            if f.code != "broad-level-averages-peaks" or f.severity != "HIGH":
                continue
            subj = _level_subject(f.message.split(":")[0])
            if not subj:
                continue
            jp, ex, g = subj
            if (lo is not None and ex < lo) or (hi is not None and ex > hi):
                continue
            m = np.abs(np.asarray(tab.ex, float) - ex) <= 0.5
            rows.append((ex, jp, g, float(np.sum(chi2[m] - 1.0))))
        rows.sort(key=lambda r: -r[3])
        out = []
        old = [float(b["energy"]) for b in bank if b.get("source") == "broadscan"]
        for r in rows:
            if any(abs(r[0] - e) < 0.15 for e in old + [q[0] for q in out]):
                continue
            out.append(r)
            if len(out) >= n:
                break
        return out

    def _broadscan(self):
        """Broad candidates from the review's broad-level flags (structure.broadscan_flags; see DEFAULT_STRUCTURE).  Returns
        None when nothing was appended (LEVELSCAN goes on with the residual scan), else (state, message)."""
        c = self.campaign
        self.counters["broadscan_rounds"] = int(self.counters.get("broadscan_rounds", 0)) + 1
        n = int(self.structure.get("broadscan_flags") or 0)
        gam = float(self.structure.get("broadscan_gamma_kev") or 2500.0)
        k = max(1, int(self.structure.get("broadscan_jpis") or 2))
        fw = (self.spec.get("model") or {}).get("fit_window") or {}
        lo = float(fw["Ex_MeV"][0]) if fw.get("Ex_MeV") else None
        hi = self._ex_top()
        path, data, bank = self._bank()
        from .review import review_campaign
        # its own directory: review_campaign writes claims.jsonl beside the report, and the REVIEW stage's must stay its own
        os.makedirs(os.path.join(c.dir, "broadscan"), exist_ok=True)
        try:
            r = review_campaign(c, grid_check=False, figures=0,
                                path=os.path.join(c.dir, "broadscan", f"REVIEW_cycle{int(self.state['cycle'])}.md"))
        except Exception as e:          # the broad step is an extra: a review that fails must not stop the drive
            self.note(f"BROADSCAN: review failed ({type(e).__name__}: {e}); the residual scan goes on without it")
            return None
        flags = self._broad_flags(r, n, lo, hi, bank)
        if not flags:
            self.note("BROADSCAN: no HIGH broad-level-averages-peaks flag to test (broadscan/REVIEW_cycle*.md)")
            return None
        self.log("BROADSCAN: review flags " + "; ".join(f"{jp} {ex:.3f} (Gamma {g:.2g} MeV, excess chi2 {x:.0f} within +-0.5 MeV)"
                                                       for ex, jp, g, x in flags))
        res = c.run_levelscan(ex=[f[0] for f in flags], top=len(flags), gamma_kev=gam, scales=(0.4, 1.0, 2.0),
                              stage_scales=(1.0, 2.0), differential_window_kev=2000.0, ex_offsets=(-0.3, 0.0, 0.3),
                              refit=0, note="rmfit drive BROADSCAN")
        added = []
        for flag, rr in zip(flags, res.get("results", [])):
            bg = [q for q in (rr.get("best_global") or []) if np.isfinite(float(q.get("gain", np.nan)))]
            if not bg:
                continue
            jl = []
            for q in bg:
                if q["jpi"] not in jl:
                    jl.append(q["jpi"])
            jl = jl[:k]
            ent = self._entrance_jpis()
            if ent:      # structure.broadscan_entrance_lmax: the screen's order first, then the entrance pair's other J^pi
                jl = [j for j in jl if j in ent] + [j for j in ent if j not in jl[:k]]
            ex = float(bg[0].get("ex", rr["ex"]))
            bank.append(dict(energy=ex, jpi=jl[0], jpis=jl, channels=[], energy_fixed=False, width_kev=gam, source="broadscan",
                             cycle=int(self.state["cycle"]),
                             hypothesis=(f"review HIGH broad-level-averages-peaks: {flag[1]} {flag[0]:.3f} MeV (Gamma {flag[2]:.2g} MeV) "
                                         f"spans unfitted peaks, excess chi2 {flag[3]:.0f} within +-0.5 MeV; broad template screen "
                                         f"(Gamma {gam:g} keV): " + ", ".join(f"{q['jpi']} @{float(q['ex']):.3f} {float(q['gain']):+.0f}"
                                                                         for q in bg[:k])
                                         + (f"; every J^pi of the entrance pair up to L {int(self.structure['broadscan_entrance_lmax'])}"
                                            if ent else "") + "; each J^pi tested with a broad seed")))
            added.append(f"{'/'.join(jl)} @ {ex:.3f}")
        if not added:
            self.note("BROADSCAN: the screen gave no J^pi at the flagged energies")
            return None
        data["candidates"] = bank
        json.dump(data, open(path, "w"), indent=1)
        msg = f"{len(flags)} broad-level flag(s) screened, {len(added)} broad candidate(s) appended: " + ", ".join(added)
        self.note("BROADSCAN: " + msg)
        return "next", msg

    def _entrance_jpis(self) -> list:
        """structure.broadscan_entrance_lmax L (None = off): the J^pi groups of the incumbent model with a channel of its
        first particle pair at orbital momentum <= L, by J -- for two spin-0 particles the natural-parity J^pi up to J = L.
        A broad flag then tests all of them, not the screen's top broadscan_jpis.  [] when off or the model is unreadable."""
        lmax = self.structure.get("broadscan_entrance_lmax")
        if lmax is None:
            return []
        try:
            from .backend import AzrModel
            from .structure import default_jpis
            mdl = AzrModel.from_file(self.campaign.base_azr)
            part = [c.pair for lv in mdl.levels if lv.active for c in lv.channels if not bool(getattr(c, "is_photon", False))]
            if not part:
                return []
            p0 = min(part)
            return [j for j in default_jpis(mdl)
                    if any(c.pair == p0 and int(round(c.L)) <= int(lmax) for lv in mdl.find(jpi=j) if lv.active for c in lv.channels)]
        except Exception as e:
            self.note(f"BROADSCAN: structure.broadscan_entrance_lmax ignored ({type(e).__name__}: {e})")
            return []

    def _broad_add(self, c, cand, jpis):
        """A broad-seeded candidate: energy window and local release widened to structure.broad_seed_window_mev for the
        test; with structure.broad_jpi_each and several J^pi, each J^pi is tested in full on the same incumbent (no adoption
        in between) and the accepted one with the largest gain is adopted.  ``n_tests`` in the result = tests run."""
        win = float(self.structure.get("broad_seed_window_mev") or 0.0)
        lr = float(self.structure.get("local_release_mev") or 0.0)
        pol = getattr(c, "policy", None)
        if win > 0 and pol is not None and hasattr(pol, "e_window") and win > float(pol.e_window):
            c.policy = dataclasses.replace(pol, e_window=win)
        try:
            each = bool(self.structure.get("broad_jpi_each")) and jpis is not None and len(jpis) > 1
            self.log(f"  broad seed (width {cand.width_kev:g} keV): energy window and local release +-{1000 * max(win, lr):.0f} keV"
                     + (f"; each J^pi tested in full: {', '.join(jpis)}" if each else ""))
            if not each:
                return self._level_add(c, cand, jpis, local_release=max(lr, win))
            return self._each_jpi(c, cand, jpis, "broad candidate", local_release=max(lr, win))
        finally:
            if pol is not None:
                c.policy = pol

    def _each_jpi(self, c, cand, jpis, what, **kw):
        """Each J^pi of ``jpis`` tested in full on the same incumbent (no adoption in between); the accepted one with the
        largest gain is adopted.  Returns that test's result (the largest gain if none is accepted) with ``jpi_each`` (the
        summary) and ``n_tests``.  Used by structure.broad_jpi_each and structure.jpi_each."""
        res = []
        for j in jpis:
            st = self._level_add(c, cand, [j], adopt=False, **kw)
            res.append(st)
            self.log(f"  {j} @ {cand.energy}: {st.get('outcome')} (delta {float(st.get('delta') or 0):+.1f})")
        acc = [r for r in res if r.get("outcome") == "accept"]
        best = max(acc or res, key=lambda r: float(r.get("delta") or -np.inf))
        summary = "; ".join(f"{r.get('jpi') or j} {r.get('outcome')} {float(r.get('delta') or 0):+.1f}" for r, j in zip(res, jpis))
        if acc:
            c.adopt_structure(best["structure"], note=f"level {best.get('jpi')} @ {cand.energy} MeV accepted (best of {len(res)} J^pi)")
        self.note(f"{what} @ {cand.energy} MeV, each J^pi in full: {summary} -> "
                  + (f"{best.get('jpi')} adopted" if acc else "none accepted"))
        return dict(best, jpi_each=summary, n_tests=len(res))

    def _jpi_each_n(self, spec, jpis) -> int:
        """structure.jpi_each (0 = off): how many of a candidate's J^pi are each tested in full (the first n of its list,
        which a scan orders by screen gain); 0 when the option is off, the candidate has one J^pi, or it is not a scan
        candidate (source levelscan)."""
        n = int(self.structure.get("jpi_each") or 0)
        if n < 2 or not jpis or len(jpis) < 2 or str(spec.get("source") or "") != "levelscan":
            return 0
        return min(n, len(jpis))

    def _level_add(self, c, cand, jpis, local_release=None, seed_omitted=None, adopt=True):
        return c.run_level_add(cand, jpis=jpis, adopt=adopt, global_nfev=int(self.budget["level_nfev"]), pinned_nfev=int(self.budget["pinned_nfev"]),
                               local_release=float(self.structure.get("local_release_mev") or 0.0) if local_release is None else float(local_release),
                               local_nfev=int(self.structure.get("local_nfev") or 80), note="rmfit drive",
                               # the J^pi group's other open channels FREE (tiny seed), not gamma 0 FIXED: an ENSDF candidate
                               # names no channels (structure.seed_omitted, default True since 2026-11-22)
                               seed_omitted=bool(self.structure.get("seed_omitted", True)) if seed_omitted is None else bool(seed_omitted),
                               broad_seed_kev=float(self.structure.get("broad_seed_kev") or 0.0) or None,
                               broad_scales=[float(f) for f in (self.structure.get("broad_scales") or [])] or None)

    def _retest(self, c, cand, jpis, st, broad=True):
        """The re-tests of a rejected add: _retest_rejected (theta^2 cap, large split), then, for a broad-queue candidate,
        _retest_broad (structure.broad_retest_gamma_kev)."""
        st = self._retest_rejected(c, cand, jpis, st)
        return self._retest_broad(c, cand, jpis, st) if broad else st

    BROAD_RETEST_OUTCOMES = ("marginal", "collapse", "relocated")

    def _retest_broad(self, c, cand, jpis, st):
        """structure.broad_retest_gamma_kev (2026-11-26, approved method change; benchmark diagnostics): a
        broad-queue add that ends marginal / collapse / relocated is tried once more as a BROAD level: one channel, the
        lowest wave of the lowest pair among the level's channels (structure.broad_retest_pair overrides the pair), seeded
        at physical width broad_retest_gamma_kev, the group's other open channels seeded tiny (seed_omitted), and the
        policy's energy window widened to structure.broad_retest_window_mev for this test only.  An ENSDF candidate sits at
        a narrow level's energy with a tiny seed, so a broad, background-like level there is never tried: rung 3's deleted
        5- 14.56 (667 keV), 4+ 14.58 (217 keV) and 0+ 13.47 (2.48 MeV) came back only with 1 MeV seeds and a 1 MeV window
        (H3; with the 0.3 MeV window the 0+ ended "relocated" at 14.032 - 0.300).  Not re-tested: an outcome outside
        BROAD_RETEST_OUTCOMES, a first test that already gave a level of >= 30 % of the seed width (the same test again),
        a result without the level's channels."""
        gam = float(self.structure.get("broad_retest_gamma_kev") or 0.0)
        out = st.get("outcome")
        if gam <= 0 or out not in self.BROAD_RETEST_OUTCOMES:
            return st
        lg = st.get("level_gamma_ev")
        # an already broad level is the same test again -- EXCEPT "relocated": there the window stopped it, not the seed
        # (2026-11-27, ladder rung 3: the ENSDF 0+ 14.032 ended relocated at the -300 keV edge, Gamma 1.9 MeV, +484,186,
        # and this rule skipped the wider-window re-test that diagnostic H3 had shown recovers it)
        if out != "relocated" and _isnum(lg) and float(lg) >= 0.3 * gam * 1e3:
            self.log(f"  no broad re-test: the {out} level was already {float(lg) / 1e3:.0f} keV wide")
            return st
        th = st.get("theta2") or {}
        if isinstance(th, str):
            try:
                th = json.loads(th)
            except ValueError:
                th = {}
        chans = []
        for k in th:
            m = re.match(r"g\[\S+ p(\d+) L(\d+) S([-0-9.]+)\]", k)
            if m:
                chans.append((int(m.group(1)), int(m.group(2)), float(m.group(3))))
        want = self.structure.get("broad_retest_pair")
        if want is not None:
            chans = [q for q in chans if q[0] == int(want)]
        if not chans:
            self.log(f"  no broad re-test of {st.get('jpi', cand.jpi)} @ {cand.energy}: the {out} result names none of the level's channels"
                     + (f" in pair {want}" if want is not None else ""))
            return st
        pair = min(q[0] for q in chans)
        L, S = min((q[1], q[2]) for q in chans if q[0] == pair)
        win = max(float(self.structure.get("broad_retest_window_mev") or 0.0), float(getattr(c.policy, "e_window", 0.0) or 0.0))
        why = (f"{out} with the default seed: re-tested broad (p{pair} L{L} S{S:g} at {gam:g} keV, energy window "
               f"+-{1000 * win:.0f} keV)")
        self.log(f"  re-test (structure.broad_retest_gamma_kev): {st.get('jpi', cand.jpi)} @ {cand.energy} was {out} "
                 f"(delta {float(st.get('delta') or 0):+.1f}); again as one broad level, p{pair} L{L} S{S:g} at {gam:g} keV, "
                 f"energy free within +-{1000 * win:.0f} keV")
        cand2 = dataclasses.replace(cand, channels=[dict(pair=pair, L=L, S=S, gamma=gam * 1e3)],
                                    note=(cand.note + f" [{why}]").strip())
        pol = c.policy
        if hasattr(pol, "e_window") and win > float(pol.e_window):
            c.policy = dataclasses.replace(pol, e_window=win)
        try:
            st2 = self._level_add(c, cand2, [st.get("jpi") or cand.jpi], seed_omitted=True)
        finally:
            c.policy = pol
        st2["retest_of"] = ((st.get("retest_of") + "; ") if st.get("retest_of") else "") + why
        self.note(f"re-test of {st.get('jpi', cand.jpi)} @ {cand.energy}: {why} -> {st2.get('outcome')} "
                  f"(delta {float(st2.get('delta') or 0):+.1f}"
                  + (f", E {float(st2['energy_fit']):.4f}" if _isnum(st2.get("energy_fit")) else "")
                  + (f", Gamma {float(st2['level_gamma_ev']) / 1e3:.0f} keV" if _isnum(st2.get("level_gamma_ev")) else "") + ")")
        return st2

    def _retest_rejected(self, c, cand, jpis, st):
        """One re-test of an add the criteria rejected for a reason that is not about the level (2026-11-24, benchmark
        diagnostics; the evaluator approved the method proposal):
          * "unphysical" only because amplitudes of the new level sit AT the theta^2 cap (structure.retest_at_cap): the same
            J^pi again with those channels closed (gamma 0 fixed) and the level's other channels named.  A reference model can
            itself hold an amplitude at the cap, and the seeded channels of an ENSDF add (structure.seed_omitted) can run there
            in one run and stop just short in another -- a verdict on the last digit.
          * "splits" with a gain >= structure.split_retest_tau x tau: again with the local release widened to hold the split
            partner (its energy free).  Still a split: a non-blocking decision for the evaluator (a large gain rejected as a
            split of a neighbouring level of the same J^pi, where the reference has both).  Small splits stay rejected."""
        out = st.get("outcome")
        if out == "unphysical" and self.structure.get("retest_at_cap"):
            th = st.get("theta2") or {}
            if isinstance(th, str):
                try:
                    th = json.loads(th)
                except ValueError:
                    th = {}
            ab = [a.strip() for a in str(st.get("at_bound") or "").split(",") if a.strip()]
            if any(not a.startswith("g[") for a in ab):
                return st                                  # a total-width floor, not a channel at the cap: no re-test
            e = float(st.get("energy_fit") or cand.energy)
            caps = [float(c.policy.cap_for(e))]
            if float(getattr(c.policy, "new_level_theta2_cap", 0.0) or 0.0) > 0:
                caps.append(float(c.policy.new_level_theta2_cap))
            cap = min(caps)
            off = sorted({k for k, v in th.items() if float(v) >= cap * (1 - 1e-3)} | set(ab))
            keep = []
            for k in th:
                m = re.match(r"g\[\S+ p(\d+) L(\d+) S([-0-9.]+)\]", k)
                if m and k not in off:
                    keep.append(dict(pair=int(m.group(1)), L=int(m.group(2)), S=float(m.group(3)), gamma=1000.0))
            if not off or not keep:
                return st
            why = "unphysical at the theta2 cap: re-tested with " + ", ".join(off) + " closed"
            self.log(f"  re-test (structure.retest_at_cap): {st.get('jpi', cand.jpi)} @ {cand.energy} was unphysical only for "
                     f"{', '.join(off)} at the theta^2 cap {cap:g}; again with those channels closed and {len(keep)} named")
            cand2 = dataclasses.replace(cand, channels=keep, note=(cand.note + f" [{why}]").strip())
            st2 = self._level_add(c, cand2, [st.get("jpi") or cand.jpi], seed_omitted=False)
            st2["retest_of"] = why
            self.note(f"re-test of {st.get('jpi', cand.jpi)} @ {cand.energy}: {why} -> {st2.get('outcome')} (delta {st2.get('delta', float('nan')):+.1f})")
            return st2
        kx = float(self.structure.get("split_retest_tau") or 0.0)
        if out == "splits" and kx > 0:
            tau, delta = float(st.get("tau") or 0.0), float(st.get("delta") or 0.0)
            if tau <= 0 or delta < kx * tau:
                return st
            sp = st.get("split") or {}
            if isinstance(sp, str):
                try:
                    sp = json.loads(sp) if sp else {}
                except ValueError:
                    sp = {}
            ep = None
            try:
                ep = float(str(sp.get("label", "")).split("@")[1])
            except (IndexError, ValueError):
                pass
            lr0 = float(self.structure.get("local_release_mev") or 0.0)
            lr = max(lr0, abs(ep - float(cand.energy)) + 0.1) if ep is not None else lr0
            st2 = None
            if lr > lr0 + 1e-6:
                self.log(f"  re-test (structure.split_retest_tau {kx:g}): {st.get('jpi', cand.jpi)} @ {cand.energy} split "
                         f"{sp.get('label')} with gain {delta:+.0f} = {delta / tau:.1f} tau; again with the local release "
                         f"widened {lr0:g} -> {lr:.3f} MeV (the partner's energy free)")
                st2 = self._level_add(c, cand, [st.get("jpi") or cand.jpi], local_release=lr)
                st2["retest_of"] = f"split of {sp.get('label')} (gain {delta:+.0f}): re-tested with local release {lr:.3f} MeV"
                if st2.get("outcome") != "splits":
                    self.note(f"re-test of {st.get('jpi', cand.jpi)} @ {cand.energy}: {st2['retest_of']} -> {st2.get('outcome')}")
                    return st2
            fin = st2 or st
            jpi = fin.get("jpi") or cand.jpi
            did = self.decisions.add(f"split-level-{jpi}-{float(cand.energy):.3f}",
                                     f"the {jpi} add at {float(fin.get('energy_fit') or cand.energy):.4f} MeV gains "
                                     f"{float(fin.get('delta') or 0):+.0f} ({float(fin.get('delta') or 0) / max(float(fin.get('tau') or 1), 1e-9):.0f} tau) "
                                     f"but takes its width from the existing {sp.get('label')} (split; structure {fin.get('structure')}). "
                                     f"Two levels of this J^pi there, or one lineshape?  The drive does not adopt it; "
                                     f"'test' = re-run the add by hand from the current incumbent.",
                                     evidence=f"ledger structure {fin.get('structure')} candidate {fin.get('candidate')}; "
                                              f"figures/leveladd_*E{float(cand.energy):.4f}*",
                                     options=("leave", "test"), default="leave")
            self.note(f"{jpi} @ {cand.energy}: a large split ({float(fin.get('delta') or 0):+.0f}) not adopted; decision {did} (non-blocking)")
            fin["retest_of"] = (fin.get("retest_of") or "large split") + f"; decision {did}"
            return fin
        return st

    def _s_prune(self):
        """Backward elimination over the levels this run adopted, and only those (in a benchmark a narrow level adopted
        before the broad level it stood in for stayed in the final model, while elimination over the whole model would also
        have removed a known level the data do not constrain).
        Campaign.run_remove(only=..., adopt=True): honest refit against a control polish, threshold max(s^2 k ln N, 0.1 %
        obj); the cheapest REMOVE is adopted and the state re-runs on the new structure; a level kept on one structure is
        not re-tested until the structure changes."""
        if not self.structure.get("prune_own", True):
            return "next", "structure.prune_own false: skipped"
        own = [a for a in self.state.get("drive_added", []) if not a.get("pruned")]
        if not own:
            return "next", "no level adopted by this run: nothing to prune"
        c = self.campaign
        key = [getattr(c, "structure_id", None), int(self.counters.get("structure_changes", 0))]
        if self.state.get("prune_checked") == key:
            return "next", f"{len(own)} own level(s) already checked on this structure"
        nfev = int(self.structure.get("prune_nfev") or self.budget["level_nfev"])
        st = c.run_remove(top=len(own), nfev=nfev, only=[dict(jpi=a["jpi"], energy=a["energy"], energy_fit=a.get("energy_fit")) for a in own],
                          adopt=True, note="rmfit drive PRUNE",
                          keep_last_of_jpi=not bool(self.structure.get("prune_sole_own", True)))
        res = st.get("results", []) or []
        desc = "; ".join(f"{r['level']} @ {float(r['energy']):.3f} cost {float(r['cost']):+.1f} vs {float(r['threshold']):.1f} -> {r['verdict']}" for r in res)
        a = st.get("adopted")
        if a:
            ea = float(a["energy"])
            hit = min(own, key=lambda o: abs(float(o.get("energy_fit") or o["energy"]) - ea) if o["jpi"] == a["jpi"] else 1e9)
            hit["pruned"] = True
            hit["pruned_cycle"] = int(self.state["cycle"])
            self.counters["structure_changes"] = int(self.counters.get("structure_changes", 0)) + 1
            self.counters["adopted_since_sign"] = 1
            self.state["broad_done"] = False
            path, data, bank = self._bank()
            if 0 <= int(hit.get("candidate", -1)) < len(bank):
                bank[int(hit["candidate"])]["pruned"] = True
                data["candidates"] = bank
                json.dump(data, open(path, "w"), indent=1)
            self.note(f"PRUNE: {a['jpi']} at {ea:.4f} MeV (adopted by this run in cycle {hit.get('cycle')}) removed: cost "
                      f"{float(a['cost']):+.1f} <= threshold {float(a['threshold']):.1f}; objective {float(a['objective']):.3f}")
            self.save()
            return "stay", f"removed {a['level']} @ {ea:.4f} MeV ({desc})"
        self.state["prune_checked"] = key
        return "next", (f"{len(own)} own level(s) kept: {desc}" if res else f"{len(own)} own level(s): none refitted")

    def _final_scan_clean(self):
        """(clean, why): a residual scan ran on the current structure (no adopt or prune since) and every candidate it
        appended has been tested."""
        so = self.state.get("scan_on")
        if not so:
            return False, "no residual scan has run"
        c = self.campaign
        if so.get("changes") != int(self.counters.get("structure_changes", 0)) or so.get("structure") != getattr(c, "structure_id", None):
            return False, "the structure changed after the last residual scan"
        tested = set(int(i) for i in self.state["tested_candidates"])
        left = [i for i in so.get("appended", []) if int(i) not in tested]
        if left:
            return False, f"{len(left)} candidate(s) of the last residual scan untested"
        return True, f"residual scan on the final structure clean ({len(so.get('appended', []))} candidate(s) appended, all tested)"

    def _s_dataset_off(self):
        """Step 5: the Botek test on the worst chi2/N sets; the result is a table and (if the extra recovery is large) a
        decision with default 'keep' -- whether a data set stays is the evaluator's."""
        c = self.campaign
        import statistics
        cid = c.incumbent()[0]
        rows = c.dataset_table(cid)
        if len(rows) < 2:
            return "next", "fewer than two data sets"
        med = statistics.median(r["per_pt"] for r in rows)
        done = set(self.state["dataset_off_tested"])
        worst = [r for r in rows if r["per_pt"] > max(3.0 * med, 3.0) and r["name"] not in done][: int(self.budget["dataset_off_max"])]
        if not worst or len(done) >= int(self.budget["dataset_off_max"]):
            return "next", f"{len(done)} sets tested this cycle; median chi2/N {med:.2f}"
        r = worst[0]
        st = c.run_dataset_off(r["name"], nfev=int(self.budget["dataset_off_nfev"]), note="rmfit drive")
        self.state["dataset_off_tested"].append(r["name"])
        pct = float(st.get("extra_pct", 0.0))
        msg = f"{r['name']} (chi2/N {r['per_pt']:.1f} vs median {med:.1f}): extra recovery {st.get('extra_recovery', 0):+.0f} ({pct:.2f} %)"
        slug = f"dataset-off-{r['name']}"
        if pct > float(self.stop["dataset_off_extra_pct"]) and any(d.get("slug") == slug for d in self.decisions.all()):
            msg += " (decision already queued in an earlier cycle)"
        elif pct > float(self.stop["dataset_off_extra_pct"]):
            self.ask(slug, f"{r['name']} distorts the rest of the fit: {msg}. Keep it, exclude it (role excluded in spec.json, "
                     f"then re-init), or change its treatment?", ("keep", "exclude", "retreat"), default="keep", evidence="readme dataset-off entry; REPORT.md")
        return "stay", msg

    def _baseline_review_flags(self):
        """HIGH flags of the init baseline (candidate 1, reviewed once into REVIEW_baseline.md): a flag the base model
        already carried is the evaluator's (e.g. a broad pole spanning several
        unfitted peaks in the evaluator's final model, with 'no extra levels' a standing decision), so the drive reports it
        but waits only on a NEW one.  Keyed as the bench does: (code, message up to the first colon)."""
        c = self.campaign
        if self.state.get("baseline_review") is None:
            from .review import review_campaign
            flags = []
            try:
                bcid = None
                try:
                    row = c.ledger.db.execute("SELECT id FROM candidates WHERE move LIKE '%baseline%' ORDER BY id LIMIT 1").fetchone()
                    bcid = int(row[0]) if row else None
                except Exception:
                    bcid = None
                rb = review_campaign(c, grid_check=False, figures=0, cid=bcid or 1, path=os.path.join(c.dir, "REVIEW_baseline.md"))
                flags = [[f.code, f.message.split(":")[0].strip()] for f in rb["findings"] if f.severity == "HIGH"]
                self.log(f"baseline review (candidate {bcid or 1}) -> REVIEW_baseline.md, {len(flags)} HIGH flag(s) inherited from the base model")
            except Exception as err:
                self.log(f"baseline review failed ({err}): every HIGH flag counts as new")
            self.state["baseline_review"] = flags
            self.save()
        return {(a, b) for a, b in self.state["baseline_review"]}

    def _s_review(self):
        c = self.campaign
        from .review import review_campaign
        kw = {} if self.budget.get("close_fraction") is None else {"close_fraction": float(self.budget["close_fraction"])}   # review.CLOSE_GAP_FRACTION otherwise
        r = review_campaign(c, grid_check=bool(self.budget.get("grid_check", True)), figures=int(self.budget.get("figures", 6)), **kw)
        highs = [f for f in r["findings"] if f.severity == "HIGH"]
        counts = r["counts"]
        note = ", ".join(f"{k} {v}" for k, v in counts.items())
        key = lambda f: (f.code, f.message.split(":")[0].strip())
        from .review import same_flag_subject
        has = lambda f, keys: any(f.code == k[0] and same_flag_subject(key(f)[1], k[1]) for k in keys)   # a level may move within its width
        if highs:
            inherited = self._baseline_review_flags()
            old = [f for f in highs if has(f, inherited)]
            if old:
                note += f"; {len(old)} HIGH inherited from the base model (the evaluator's, not waited on): " + "; ".join(
                    f"{f.code}: {key(f)[1]}" for f in old[:3])
            # a flag the evaluator already answered 'continue' is not asked again in a later cycle (a benchmark,
            # 2026-11-10: the same broad-pole flag was queued in cycles 1 and 2)
            cont = {tuple(k) for k in self.state.get("review_continued", [])}
            seen = [f for f in highs if f not in old and has(f, cont)]
            if seen:
                note += f"; {len(seen)} HIGH already answered 'continue' (not asked again): " + "; ".join(f"{f.code}: {key(f)[1]}" for f in seen[:3])
            highs = [f for f in highs if f not in old and f not in seen]
        if highs:
            ans = self.ask("review-high", f"REVIEW.md has {len(highs)} new HIGH flag(s): " + "; ".join(f"{f.code}: {f.message[:80]}" for f in highs[:3])
                           + ". Look at figures/review_*.png; 'continue' to export as is, 'stop' to intervene.", ("continue", "stop"),
                           default="wait", evidence="REVIEW.md; figures/review_*.png")
            if ans is None:
                return "stay", f"{len(highs)} new HIGH review flags -> waiting"
            if ans.lower().startswith("stop"):
                raise DriveStop("STOP", "review HIGH flags: evaluator asked to stop")
            self.state["review_continued"] = sorted({tuple(k) for k in self.state.get("review_continued", [])} | {key(f) for f in highs})
            self.save()
        return "next", note

    def _s_export(self):
        c = self.campaign
        azr, sav, sc = c.export(note="rmfit drive export")
        c.report()
        return "next", f"{os.path.basename(azr)} objective {sc.objective:.3f}"

    def _s_cycle(self):
        obj = self._incumbent_obj()
        start = float(self.state.get("cycle_start_objective") or obj)
        gain = (start - obj) / max(abs(start), 1e-300)
        cyc = int(self.state["cycle"])
        path = os.path.join(self.dir, "candidates.json")
        bank = json.load(open(path)).get("candidates", []) if os.path.exists(path) else []
        untested = len(bank) - len(set(self.state["tested_candidates"]))
        msg = f"cycle {cyc}: {start:.3f} -> {obj:.3f} ({100*gain:.3f} %); {untested} candidates untested"
        self.note(f"CYCLE {cyc} complete: objective {start:.3f} -> {obj:.3f} ({100*gain:.3f} %), {untested} candidates untested; "
                  + ("another pass" if gain >= float(self.stop["cycle_gain_rel_min"]) and cyc < int(self.budget["cycles_max"]) else "DONE"))
        if gain >= float(self.stop["cycle_gain_rel_min"]) and cyc < int(self.budget["cycles_max"]):
            self.state["cycle"] = cyc + 1
            self.state["cycle_start_objective"] = obj
            self.state["dataset_off_tested"] = []
            self.counters["level_tests"] = 0
            self.counters["marginal_in_a_row"] = 0
            self.counters["levelscan_rounds"] = 0
            self.counters["levelscan_last_added"] = 0
            self.counters["broadscan_rounds"] = 0
            self.state["broad_done"] = False
            return "TIGHTEN", msg + " -> another pass"
        if int(self.stop.get("scan_before_done", 1)):
            ok, why = self._final_scan_clean()
            nf = int(self.state.get("final_scans", 0))
            if not ok and nf < int(self.stop.get("final_scans_max", 2)):
                self.state["final_scans"] = nf + 1
                self.state["force_scan"] = True
                self.counters["level_tests"] = 0
                self.counters["marginal_in_a_row"] = 0
                self.counters["levelscan_rounds"] = 0
                self.counters["levelscan_last_added"] = 0
                self.state["broad_done"] = False
                self.note(f"CYCLE {cyc}: {why} -> residual scan {nf + 1} on the final structure before DONE (stop rule scan_before_done)")
                return "LEVELSCAN", msg + f" -> {why}: final residual scan {nf + 1} before DONE"
            msg += f"; {why}" if ok else f"; NOT clean after {nf} final scan(s): {why}"
            if not ok:
                self.note(f"CYCLE {cyc}: residual scan not clean after final_scans_max {nf} extra scan(s) ({why}); DONE on the budget")
        if (self.spec.get("uq") or {}).get("enabled"):
            return "UQ", msg + " -> UQ (spec uq.enabled)"
        return "DONE", msg + " -> DONE"

    def _s_uq(self):
        """Phase 4 (2026-11-10): rmfit.uq on the incumbent after the last cycle -- export, saturation check, Laplace, NUTS chains,
        gates, linear vs sampled bands, UQ.md.  Chains share the leg's slots; a failed gate after uq.max_attempts is a decision."""
        from . import uq as _uq
        su = dict(self.spec.get("uq") or {})
        slots = int(self.spec.get("nshards") or self.campaign.nshards or 4)
        chains = max(2, int(su.get("chains", 4)))
        nprocs = max(1, min(chains, slots))
        threads = max(1, slots // nprocs)
        ans = (self.ask("uq-gates", "", [], default="wait") if self.state.get("uq_asked") and any(d["slug"] == "uq-gates" for d in self.decisions.all())
               else None)
        if ans == "rerun":
            sp = os.path.join(self.dir, "uq", "uq_state.json")
            if os.path.exists(sp):
                us = json.load(open(sp)); us["attempt"] = int(us.get("attempt", 0)) + 1
                us["stages"].pop("SAMPLE", None); us["stages"].pop("GATES", None)
                json.dump(us, open(sp, "w"), indent=1)
            su["max_attempts"] = int(su.get("max_attempts", 2)) + 1
        elif ans == "stop":
            return "DONE", "UQ gates failed; the evaluator stopped the stage"
        st = _uq.run(campaign=self.campaign, spec_uq=su, log=self.log, nprocs=nprocs, threads=threads)
        g = st["stages"].get("GATES", {})
        ba = st["stages"].get("BANDS", {})
        summary = (f"R-hat max {g.get('rhat_max', float('nan')):.3f}, min ESS {g.get('ess_min', float('nan')):.0f}, divergent {100*g.get('divergent_frac', 0):.2f} %; "
                   f"sd ratio median {g.get('sd_ratio_median', float('nan')):.2f}; " + "; ".join(
                       f"{r['label']}: {r['best0']:.4g} +- {100*r['rel_lin0']:.1f} % linear / {100*r['rel_sampled0']:.1f} % sampled at {r['e0']:.3g} MeV"
                       for r in ba.get("grids", [])[:3]))
        if g.get("passed") or ans == "accept":
            self.note("UQ " + ("PASS" if g.get("passed") else "accepted by the evaluator with failed gates") + ": " + summary + " (UQ.md)")
            return "DONE", summary
        self.state["uq_asked"] = True
        self.save()
        a2 = self.ask("uq-gates", f"the UQ chains failed their gates after {st.get('attempt', 0) + 1} attempt(s): {'; '.join(g.get('fails', []))}"
                                  + (f" ({g['no_rerun']})" if g.get("no_rerun") else "") + ". "
                                  f"accept the result as is (UQ.md says FAIL), rerun with longer chains, or stop the stage?",
                      ["accept", "rerun", "stop"], default="wait", evidence=summary)
        if a2 is None:
            return "stay", "waiting on uq-gates: " + "; ".join(g.get("fails", []))
        return "stay", f"uq-gates answered {a2}"


PLAN_TEXT = {
    "PIN_CHECK": "imported engine vs the campaign pin / spec.engine; writes run_crc_drive",
    "AUDIT": "rmfit.audit -> AUDIT.md; HIGH -> decision audit-high (wait); then the three subagent audit prompts (audits/<kind>/PROMPT.md) -> decision audit-subagents (wait) unless pre_authorized.skip_subagent_audits",
    "REPRODUCE": "base model + .sav vs the archived chiSquared.out (plain chi2); mismatch -> decision (wait)",
    "SPEC_CHECK": "spec.json vs the model -> SPEC_CHECK.md; HIGH -> decision spec-high (wait)",
    "SCALE_ANCHOR": "spec data-set roles applied to <stem>_drive.azr (anchor fixed, free with prior, excluded off)",
    "SEED_CHANNELS": "free widths at exactly zero -> seed_frac x gamma_W, baked to <stem>_seeded.azr",
    "PAIR_COMPLETENESS": "ENSDF states of the residual nuclei open below the window top without a pair -> finding + decision (continue)",
    "LADDER": "model.ladder_Ex steps polished and carried forward (skipped without it)",
    "CANDIDATES": "candidates.json kept, or built from ENSDF <compound_nucleus> (broad first, hypothesis each)",
    "INIT": "Campaign.init --spec (baseline verified, engine pinned)",
    "RECALL": "structure.recall_levels broadest known levels removed one at a time and searched for with no J^pi (validates level-add); below recall_min_pass adds become decisions",
    "TIGHTEN": "polish --tighten rounds until gain < polish_gain_rel_min (budget polish_rounds_max); cycle 1 with structure.add_first: data norms boxed to structure.norm_range_first, then STRUCTURE_ADD over the broad queue before SIGN, then TIGHTEN again with the norms released",
    "SIGN": "sign rounds until sign_rounds_without_accept (>= 2 rounds; budget sign_rounds_max)",
    "POPULATION": "restarts_per_cycle sign-perturbed restarts polished to convergence + crossover_passes between them (basin crossing); gain < population_gain_rel_min -> off until a structure change",
    "SHIFTS_FREE": "polish --shifts-free if pre_authorized.shifts_free",
    "LEVELSCAN": "when the broad candidate queue is empty: residual-run clusters -> template screen of every J^pi -> candidates appended (structure.levelscan_per_cycle); first, once per cycle with structure.broadscan_flags, the review's HIGH broad-level-averages-peaks flags -> broad template screen -> broad candidates (top structure.broadscan_jpis J^pi, no channels, width broadscan_gamma_kev)",
    "STRUCTURE_ADD": "level add per candidates.json entry, broad first (structure.broad_first_kev), narrow alignment after the broad queue + scan; hypothesis required; adoption per pre_authorized.adopt_level; one re-test of an add unphysical only at the theta^2 cap (structure.retest_at_cap) or a large split (structure.split_retest_tau); a broad-queue add ending marginal/collapse/relocated is re-tested once as one broad level (structure.broad_retest_gamma_kev, window broad_retest_window_mev); marginal results end the broad queue from stop_rules.marginal_rule_from_cycle on; a broad-seeded candidate (structure.broad_seed_kev) is tested with the energy window and local release structure.broad_seed_window_mev and, with structure.broad_jpi_each, each of its J^pi in full on the same incumbent, the best accepted adopted",
    "PRUNE": "backward elimination over the levels this run adopted only (structure.prune_own); the cheapest REMOVE verdict adopted, repeated on the new structure",
    "SIGN_POST": "sign rounds again if a structure was adopted",
    "DATASET_OFF": "Botek test on the worst chi2/N sets (budget dataset_off_max); large extra recovery -> decision (keep)",
    "REVIEW": "rmfit review (+ grid check) -> REVIEW.md; a NEW HIGH flag (not in the base model's REVIEW_baseline.md) -> decision review-high (wait)",
    "EXPORT": "export + report",
    "CYCLE": "another pass from TIGHTEN if the cycle gained >= cycle_gain_rel_min and cycles < cycles_max, else (stop_rules.scan_before_done) a residual scan on the final structure until clean (final_scans_max), then UQ (spec uq.enabled) or DONE",
    "UQ": "rmfit.uq on the incumbent: export, saturated poles held, Laplace, NUTS chains, R-hat/ESS/divergence gates, linear vs sampled bands -> UQ.md; failed gates after uq.max_attempts -> decision uq-gates (wait)",
}


def _cand_width_kev_known(cand):
    """Width in keV when the candidate states one (width_kev, or non-zero seed channel widths), else None."""
    w = cand.get("width_kev")
    if _isnum(w) and float(w) > 0:
        return float(w)
    tot = sum(abs(float(ch.get("gamma", 0.0))) for ch in (cand.get("channels") or []) if _isnum(ch.get("gamma")))
    return tot / 1e3 if tot > 0 else None


HBAR_LN2_KEV_S = 6.582119569e-19 * 0.6931471805599453     # hbar ln 2 (keV s): Gamma = hbar ln 2 / T_1/2


def _ensdf_width_kev(lv) -> Optional[float]:
    """Total width (keV) of an ENSDF level from pyazr.fetch_levels: ``width_kev`` when set, else from the half-life.
    fetch_levels leaves width_kev None for levels whose width ENSDF quotes in the half-life field (all of 16O above
    S_alpha: 9.585 1- "420" keV) and gives half_life_sec = hbar ln 2 / Gamma; without the width the broad-first sort fell
    back to energy order and the budget cut dropped the top of the window.
    An upper limit is not a width (None): levels.ensdf_width_kev, the one rule for both."""
    from .levels import ensdf_width_kev
    return ensdf_width_kev(lv)


def _cand_width_kev(cand) -> float:
    w = cand.get("width_kev")
    if _isnum(w):
        return float(w)
    g = sum(abs(float(ch.get("gamma", 0.0))) for ch in (cand.get("channels") or []) if _isnum(ch.get("gamma", 0.0)))
    return g / 1e3 if g > 0 else -1.0


def _isnum(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _nuc(z, m):
    a = int(round(float(m)))
    if z == 0 and a == 1:
        return "n"
    sym = SYMBOLS[z] if 0 <= z < len(SYMBOLS) else f"Z{z}"
    return {(1, 1): "p", (1, 2): "d", (1, 3): "t", (2, 4): "a"}.get((z, a), f"{a}{sym}")


def _vary_shifts_with_error(mdl) -> int:
    """Set varyShift on every active ``<segmentsData>`` line whose shift uncertainty is > 0 (the fields after dataNorm:
    varyNorm, normError, shift, shiftError, varyShift; dataNorm sits two fields later for phase-shift lines).  Returns the count."""
    if PYAZR3:
        return mdl.vary_shifts_with_error()        # rmfit.azr3.Model: the shift of every data set fixed with an error
    out, inside, n = [], False, 0
    for line in mdl._suffix.splitlines():
        s = line.strip()
        if s == "<segmentsData>":
            inside = True
        elif s == "</segmentsData>":
            inside = False
        elif inside and s and not s.startswith("#"):
            t = line.split()
            try:
                i = 8 + (2 if int(t[7]) % 10 == 2 else 0)
                if t[0] == "1" and float(t[i + 4]) > 0 and t[i + 5] == "0":
                    t[i + 5] = "1"; n += 1
                    line = " ".join(t)
            except (ValueError, IndexError):
                pass
        out.append(line)
    mdl._suffix = "\n".join(out)
    return n


def write_job_script(directory, spec: FitSpec, cfg: Optional[dict], name="run_crc_drive", overwrite=False, max_minutes=600) -> str:
    """``<dir>/run_crc_drive`` from ``templates/run_crc_drive.csh``: engine guard from campaign.json (or spec.engine before init),
    one leg per job, self-resubmission on CONTINUE."""
    from . import enginepin, site
    path = os.path.join(directory, name)
    if os.path.exists(path) and not overwrite:
        return path
    sched = site.scheduler()
    slurm = sched == "slurm"
    tpl = os.path.join(os.path.dirname(os.path.abspath(__file__)), "templates",
                       {"sge": "run_crc_drive.csh", "slurm": "run_slurm_drive.sh", "shell": "run_shell_drive.sh"}[sched])
    rec = (cfg or {}).get("engine")
    if not rec:
        eng = spec.get("engine") or {}
        rec = dict(azure2_root=eng["azure2_root"], so_md5=eng["so_md5"]) if eng.get("so_md5") and eng.get("azure2_root") else None
    parent = os.path.basename(os.path.dirname(os.path.abspath(directory)))
    reaction = parent if "+" in parent else os.path.basename(os.path.abspath(directory))
    slots = int(spec.get("nshards") or (cfg or {}).get("nshards") or 8)
    from .lanes import lanes_setting
    slots *= lanes_setting(dict(lanes=(cfg or {}).get("lanes") or spec.get("lanes")))   # rmfit.lanes: nshards per lane
    text = open(tpl).read()
    if slurm:
        leg, tmin = site.drive_leg_minutes(max_minutes)
        note = "" if leg == int(max_minutes) else (f"# DRIVE_MAX_MIN {int(max_minutes)} shortened to {leg} to fit the site's slurm_time "
                                                    f"({tmin} min incl. 30 for the last state and the resubmission)")
        text = (text.replace("{slurm_header}", site.slurm_header("drive_" + reaction.replace("+", ""), slots, "drive_slurm.log",
                                                               "a", time_minutes=tmin))
                    .replace("{leg_note}", note))
        max_minutes = leg
    if sched == "shell":
        text = text.replace("{lock_lines}", site.shell_lock_lines(os.path.join(os.path.abspath(directory), site.SHELL_LOCK)))
    guard = enginepin.guard_lines_csh if sched == "sge" else enginepin.guard_lines_sh
    text = text.replace("{setup_lines}", site.setup_lines())
    text = (text
            .replace("{mail_line}", site.mail_line())
            .replace("{queue_line}", site.queue_line())
            .replace("{pe_line}", site.pe_line(slots))
            .replace("{jobname}", "drive_" + reaction.replace("+", ""))
            .replace("{campaign_dir}", os.path.abspath(directory))
            .replace("{slots}", str(slots))
            .replace("{max_minutes}", str(int(max_minutes)))
            .replace("{engine_guard}", guard(rec))
            .replace("{pythonpath}", os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    with open(path, "w") as fh:
        fh.write(text)
    os.chmod(path, 0o755)
    return path


def main_cli(a) -> int:
    """Dispatch of ``rmfit <dir> drive ...`` (called by rmfit.cli before a Campaign is opened: the build phase has none)."""
    if getattr(a, "reset", False) and os.path.exists(os.path.join(a.campaign, STATE_FILE)):
        bak = os.path.join(a.campaign, STATE_FILE + "." + time.strftime("%Y%m%d%H%M%S"))
        os.replace(os.path.join(a.campaign, STATE_FILE), bak)
        print("drive state reset; previous state kept as", bak)
    try:
        d = Driver(a.campaign, base=getattr(a, "base", None), sav=getattr(a, "sav", None), local=getattr(a, "local", False))
    except DriveStop as e:
        print(f"{e.status}: {e}")
        return 2
    if getattr(a, "state", None):
        if a.state not in STATES:
            print("unknown state", a.state, "; states:", " ".join(STATES))
            return 2
        d.state["state"] = a.state
        d.state["status"] = "CONTINUE"
        d.save()
        d.log(f"state set to {a.state} by --state")
    if getattr(a, "write_job", False):
        print("job script:", write_job_script(d.dir, d.spec, d.campaign.cfg if d.campaign is not None else None, overwrite=True,
                                              max_minutes=getattr(a, "max_minutes", 0) or 600))
        return 0
    status = d.run(max_minutes=float(getattr(a, "max_minutes", 0) or 0), dry_run=getattr(a, "dry_run", False))
    print(f"DRIVE_STATUS: {status} state {d.state['state']}")
    return 0 if status in ("CONTINUE", "DONE", "WAITING", "STOP") else 1
