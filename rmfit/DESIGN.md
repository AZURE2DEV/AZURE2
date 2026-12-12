# rmfit design

rmfit runs an evaluator's global R-matrix fit with AZURE2 as resumable, checked steps that a script executes on a cluster
node and an LLM agent (or a person) can supervise and resume from plain-text state files.  This document describes what it
is for, how it is built and what is still open.  How to use it in a session is in the `rmfit-campaign` skill
(`rmfit/.claude/skills/rmfit-campaign/SKILL.md`); the module table is in README.md.

## Principles

1. **Human input at the front and at the end.**  The evaluator declares the objective before the run (`spec.json`: data
   sets and their roles, normalizations and priors, fit window, model scope, what may be adopted without asking) and
   reviews a candidate after it.  The middle is a closed loop that does not stop to chat.
2. **Data treatment stays with the evaluator.**  Normalization scales and systematics of a data set, dropped rows, shape-only
   treatment, outliers: these are recorded in the spec with a date and an owner, never decided inside a fitting step.  A
   question the spec does not answer becomes an entry in a decision queue (`DECISIONS.md`) and the run waits.
3. **Judge per point, not by total chi-squared.**  A large chi2/N is often carried by a few isolated points; the review
   reports the fraction of points within 1 and 2 sigma, the median |r| and where the chi-squared sits.
4. **Audit inputs before fitting.**  Input errors (units, frames, error columns, normalization-error units, swapped columns)
   are found by audits, not by the fit.
5. **Autonomy is measured.**  A benchmark of degraded starts against known references scores every change to the method.
6. **One engine per campaign.**  A campaign records the engine build it was started with and refuses another unless told,
   because objectives are not comparable across builds.

## Components

rmfit is one code base on two engine interfaces: pyazr 2 (`.azr` text projects, AZURE2's development line) and pyazr 3
(project format 3, AZURE2's restructured engine).  `backend.py` reads the version of the pyazr in use; the search, the
ledger, the driver, the review criteria and the keys are shared, and only the places that touch the engine or the
project file branch.  The large contact layers have one module per backend: the worker (`_worker_p2.py`,
`_worker_p3.py`) and the file work of `model.py` (`_model_p2.py`, `_model_p3.py`); `azr3.py` is the only module that
reads or edits a format-3 project.  On pyazr 3 the objective's rows are the engine's own (data rows, the nuisances'
priors from the session's parameter rows, and the engine's model rows), shards are record edits, the engine folds
target, beam and detector effects (no convolution pieces), and `bake` writes with `Session.save_fit`.  The joint fit
of several one-nucleus projects (`mixture.py`) exists on pyazr 2 only.

| module | role |
|---|---|
| `backend.py` | the backend switch (pyazr 2 or 3) and the backend's model editor, data-set table and nucleus classes |
| `azr3.py` | pyazr 3: the format-3 project as rmfit reads and edits it (data-set table, variants, level and data-set edits) |
| `engine.py`, `model.py`, `_worker.py` | exact evaluation sharded over single-thread pyazr sessions (chi-squared is additive over segments); Jacobian-cost shard balancing |
| `local.py` | bounded trust-region polishes in reduced-width-amplitude space with the analytic Jacobian; Wigner-limit caps, energy windows, sign locks; sanity checks |
| `search.py`, `moves.py`, `mixture.py` | interference-sign rounds (single, pair, channel, group flips screened by one Gauss-Newton step) and the population stage (sign-perturbed restarts polished to convergence plus crossover between them: the step that crosses basins) |
| `structure.py`, `levelscan.py`, `windows.py` | level add / remove / relocate with a required hypothesis per candidate; residual-driven level search; energy-window variants |
| `keys.py` | sign-pattern keys and distances between solutions |
| `covariance.py` | data covariance matrices, normalization groups, shift groups, model-scaled (relative) terms with a fixed reference model |
| `spec.py`, `decisions.py` | the declared objective (with a declared field table: type, unit and range of every field, checked on load) and the decision queue |
| `claims.py` | typed claims of the outcomes a command reports, checked against their own rules |
| `levels.py` | the compound nucleus's known levels (ENSDF), and its mirror nucleus's, against the model; the level list required before the first polish |
| `lanes.py` | parallel lanes: copies of the sharded evaluator in processes of the job, for the independent polishes and screens of the sign and population stages |
| `audit.py`, `audit_subagent.py` | machine pre-flight checks (pair masses, dead channels, normalization conventions, data integrity, target energies, legacy parameter names, output paths) and templated prompts for three agent audits (input file, data, literature) |
| `review.py` | the automated "GUI eye": per-point summary, top chi-squared carriers, normalization direction and trends, residual runs, broad levels averaging narrow peaks, levels below the resolution, grid exploitation, close same-J^pi pairs |
| `drive.py` | the closed loop (state machine, below) |
| `uq.py`, `sampling.py` | posterior sampling and uncertainty bands as the last stage (`sampling.py`: the NUTS sampler for pyazr 3; on pyazr 2 the sampler of `pyazr.sampling`) |
| `campaign.py`, `ledger.py`, `cli.py` | campaign directory, SQLite ledger of every candidate, STATUS/REPORT files, command line |
| `enginepin.py` | engine fingerprint and pin |
| `bench/` | recovery benchmark: cases, scorer, results |

## The drive

`rmfit <dir> drive` is a resumable state machine; one call is one leg (one scheduler job), and a leg stops at DONE, at
WAITING (a decision is queued), at a wall-time cap (the job resubmits itself) or on request.

Build phase (a new model): engine check, audit, reproduce the starting objective, spec check, scale anchor (one
representative data set's normalization fixed), seed channels (lowest L per pair), pair completeness, energy ladder,
candidate bank.  Loop: initialize, tightening polish, sign rounds, population stage, free energy shifts if
pre-authorized, level search and structure adds (broad levels first, narrow alignment later; a recall test on known
levels before level adds are trusted on a new reaction), sign rounds after an adoption, data-set-off test on the worst
sets, review, export; another cycle while it gains, then UQ if enabled.  Every state has a budget; stop rules end a
stage on small gains.  The decision kinds that stop the drive are the evaluator's: adopting a level (unless
pre-authorized), switching a data set off, a new high-severity review flag, failed UQ gates.

Local gate of a level add (default since 2026-12-08): a level add is measured against a control fit run with the same
evaluation budget but without the level, and the data-chi2 gain is split into the part inside E_R +- 3 Gamma of the
candidate and the part outside it.  An add that passes the acceptance criteria but has less than half of its gain inside
(or gains only through the penalties) is a re-polish, not a level: it ends with outcome `nonlocal` and the base model is
unchanged.  `policy.min_local_gain_frac` sets the threshold (default 0.5; 0 turns the gate off and only reports the
split); `policy.nonlocal_to_decision` sends such an add to the evaluator as a decision instead.  Every accepted add logs a
`LOCAL GATE:` line.

Level list before the first polish: `rmfit <dir> levels` writes a table of the compound nucleus's known levels in the
fitted range against the model, and of the mirror nucleus's levels (Z and N exchanged) paired with them by J^pi and
energy (Coulomb and Thomas-Ehrman shifts reach several hundred keV for s-wave levels near threshold; a widthless entry at
a separation energy is a capture state and is dropped).  Every known level missing from the model, and every mirror level
with no partner and no model level of its J^pi nearby, needs a disposition before the first polish; the drive's candidate
bank queues them, mirror levels with their energy free.

Parallel lanes: with `lanes` L > 1 the sign rounds and the population stage run their independent tasks (the GN screen,
the control and flip polishes, restart chains, crossover patterns) on L copies of the evaluator at once; results are
taken in the serial order, so the decisions are the serial ones.  A job then asks for about nshards x L slots, and each
lane's trust-region solve gets 1/L of the BLAS threads.

## Uncertainty quantification

`rmfit uq` (also the drive's last state): export the incumbent; hold saturated poles (Park's J below a threshold: their
widths sit at the channel-radius ceiling and the data do not set them); Laplace covariance at the mode; NUTS chains with a
dense metric; automatic gates (split R-hat, effective sample size, divergences, E-BFMI); linear and sampled bands on
requested energy grids; a report.

- **Bounds.**  Particle amplitudes are sampled inside the campaign's theta^2 box (the box the polish ran in), by a tanh map
  with its Jacobian; the metric in the mapped coordinates comes from the Hessian at the mode.  Data alone need not bound a
  background pole; an unbounded posterior can run away along it.  A different prior on an amplitude is the evaluator's.
- **Gates.**  A failed gate re-runs with longer chains, except when R-hat is far off (chains in different regions do not
  merge with longer runs) or when the re-run would exceed a wall-time limit; then the stage reports FAIL with the reason and
  the drive asks the evaluator.  Error inflation (the Birge factor) is reported, never applied.
- **Basins.**  Two fits of equal quality can differ in an observable by more than either fit's band (for example through
  one background pole that is saturated in one fit and free in the other).  UQ on the incumbent alone does not see this; run
  it on the equal-quality alternatives the population stage finds.

## Benchmarks

A case names a reference fit and degraded starts (perturbed signs, jitter, removed levels, or the start before a key human
decision).  The score: data chi-squared at or below the reference's, objective within 0.5 %, no review flag the reference
lacks, zero wait decisions; node-hours and human turns are recorded.  Reference objectives are re-measured on the pinned
engine.  The shipped cases use AZURE2's own test projects, so they need no data beyond AZURE2: `13N_tier0` (`tests/13N`,
16 data sets, sign recovery) and `15N_p_a_tier0` (`tests/15N_p_a`, two interfering 1- levels: `flip3`, sign recovery;
`drop1m`, the broad 1- removed from the start, structure recovery).  `python3 -m rmfit.bench prepare <case>` copies the
case's inputs and the reference project into the case's working directory; `run` writes the job.

## Wide energy ranges: hypothesis under test

For models with many hundreds of parameters, the working hypothesis is:

1. structure search in overlapping energy windows (a level or two of overlap), levels below a window fixed with the broad
   ones free;
2. quantities the windows share declared in the spec before either runs (the normalization of a data set that crosses the
   boundary fixed or tied to one window; the J^pi of an overlap level fixed);
3. frozen snapshots, never synchronization: nothing is reconciled before the merge;
4. the merge as a drive run of its own (concatenated levels, sign rounds and the population stage across the junction,
   genuine conflicts queued as decisions);
5. the merged full-range fit as the stopping test, and UQ on the merged model and its equal-quality alternatives.

Below roughly 200 free parameters a full-range fit is the default.  The hypothesis is scored at each merge with the
benchmark yardstick, the decisions queued, the cost, and what the evaluator changed afterwards.

## Open items

- A scheduler layer: the site file (`site.py`: `~/.rmfit/site.json` or `$RMFIT_SITE`) chooses SGE, Slurm or plain-shell templates and
  holds the mail address, the SGE queue and parallel environment, Slurm partition / account / time / extra options and
  the setup lines both kinds of template run.  Still open: the Slurm templates have not yet run under a real Slurm
  scheduler (checked with bash and a simulated job environment); SGE resource requests other than the slot count
  (memory, run time) go in no setting yet.  The plain-shell kind (`"shell"`) has no queue: nothing stops a run from
  taking more cores than are free.
- Multi-compound-nucleus models in sign rounds and the level search; density, Doppler, thickness and screening kinds in
  shards.
- Channel lines and particle pairs are not added automatically; the energy ladder is unexercised.
- The level search has been validated on recall; a level no reference model had has not yet been found by it.
- Competing-resolution test for near-duplicate levels; differential-convolution shards.
- An engine build identifier compiled into pyazr, so a pin can name a commit directly.
