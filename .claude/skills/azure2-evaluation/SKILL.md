---
name: azure2-evaluation
description: The procedure of a whole AZURE2 R-matrix evaluation, from the data audit to the final tables - stages, the gate each must pass, which skill owns each step, what is recorded (provenance, decisions, held-out data), when to stop, and what the final report contains. Use to plan, run, resume or review an evaluation of a reaction (S factor, rate, resonance parameters) with AZURE2 and pyazr. A single fit is azure2-fit, errors azure2-uncertainty, a level search azure2-resonance-search, an rmfit campaign rmfit-campaign.
---

# An AZURE2 evaluation, from the data to the tables

An evaluation is a claim: these data, with this model, give these numbers (S(E), S(0), N_A⟨σv⟩(T₉), resonance
parameters) with these uncertainties, and the rest of the data agree. This skill is the order of the work, the gate
each stage must pass before the next starts, and what must be written down so that another person can rerun and
judge it. Each step is done with the skill named in it; this skill holds no recipe of its own.

## Rules before any explanation

- **Level energies are excitation energies E_x of the compound nucleus; question the frame first.** A level written
  at its E_cm, or a data file read in the wrong frame, gives a fit that almost works and an investigation of the
  wrong mechanism. When a resonance sits in the wrong place or a channel does not open where it should, compute
  E_x = E_cm + S (S the pair's separation energy) and read the frame each data column names (`E_lab[MeV]`,
  `E_cm[keV]`) before anything else (`azure2-setup`; `docs/source/user_guide/levels_channels.rst`).
- **A suspected AZURE2 bug is reproduced on a minimal input before it is reported.** Cut the case down to one data
  set and a few levels (a copy of `tests/13N` is a start), run it through the program and through pyazr, and
  compare with a calculation by hand. Real bugs exist, and so do input errors that look like them; the small input
  tells the two apart, and it is the test case of the fix.
- **A copied project keeps its absolute output and checks directories.** The second and third lines of `<config>`
  (the output and checks directories) are relative to the project file, but an absolute path written there is used
  wherever the copy runs, and the copy then writes into the original's `output/`. Before running a project outside
  its own directory, read them (`Project.config()`) and set them to `output/` and `checks/`
  (`Project.set_config(output_dir="output/", checks_dir="checks/")`, the directories created); `rmfit audit`
  reports such a path (`output-path`).
- **Audit the inputs before fitting, not after.** The input errors that recur are found by an audit or by the
  evaluator, never by the fit: an EXFOR flag column read as uncertainties; a digitised angular distribution with the
  sin θ Jacobian still in it; a scale error written as a fraction where the program reads per cent (every penalty
  100 times too tight); an unsourced fixed width; swapped columns; wrong energies in a compilation entry. Stage 1
  is done before the first fit, and each finding is checked against the files before it is acted on.
- **Data treatment is the evaluator's decision, never a fitting step.** The scale and systematic of a set, dropped
  rows, outliers, "treat as shape data", which newly found sets enter the fit at all, how far the model is
  extrapolated (not above its data): the fit reports what it sees (a norm far from its prior, a set that pulls
  the others, a point with a large pull) and the evaluator decides; the decision is recorded with date and owner.
- **Judge a fit per point, not per data set.** A large χ²/N is often carried by a few isolated points (an outlier,
  one energy off at every angle, the edge of a sharp resonance) while most of the set is described well. Report the
  fraction of points within 1σ and 2σ, the median |r|, and how many points carry most of the χ² and where
  ("15 of 75 points carry 89 % of the χ², near the 7/2⁻ resonance"), not "fits poorly" (`azure2-check`).

## The evaluation directory

One directory per evaluation, under version control, with:

- `README.md`: the question, the reaction, the energy range, the quantities to deliver, the decisions (one line
  each, dated by stage, with the evidence file), and the status of each stage.
- `data/`: the data files as fitted, each with its provenance (EXFOR entry or paper, table, digitisation, what was
  changed: frame, units, a split of the errors) and its covariance file (`azure2-uncertainty`, its
  data-covariance reference).
- `held_out/`: the data sets kept out of every fit until the last stage (chosen in stage 1, never looked at in a
  fit; see stage 6).
- `model/`: the project (`.azr`, format 3), one file per adopted stage (`stage3.azr`, ...), each a fitted project
  written by `Session.save_fit` (it carries its values: no loose `param.sav` is the fit).
- `runs/`: the outputs of each script (JSON, NPZ), named by stage; `results/`: the final tables and figures.

## Stages and gates

| Stage | What | Owner skill | Gate (all must hold before the next stage) |
|---|---|---|---|
| 1. Data audit | inventory, frames, units, error budgets, overlaps, normalisations; covariance per set; held-out choice | `azure2-setup`, `azure2-uncertainty` (covariance), user-level `data-auditor` | every set has provenance, a split of its errors (point-to-point / correlated / scale / energy scale) and a covariance file or a written reason; `write_covariance.py --check` passes on every file; every set's experimental effects are read from its publication, with the page: detector geometry (Q coefficients), target thickness and beam spread, energy-calibration uncertainty, the source of the scale uncertainty, whether the published values are already corrected ("not given in the reference" where it is not; never a silent default) |
| 2. Model | pairs, thresholds, levels from ENSDF, channels, radii, external capture, apparatus (targets, resolution), THM | `azure2-setup`, `azure2-targets`, `azure2-thm`, `azure2-calculate` | `AZURE2 --validate` clean; the model at the start reproduces a published curve or the previous evaluation's χ² where one exists; grid convergence of the target integration (`azure2-check`); the level list written (below); no open channel at width 0 without a written reason |
| 3. First fit | staged fit, nuisances with priors, multiple starts | `azure2-fit` (`lsq_fit.py`, `engine_fit.py`) | the fit converged (status, EDM); the lowest of several starts (`lsq_fit.py --starts`) and `migrad-gradient` started there agree to 1e-5 relative; the snapshot reproduces the objective when reopened |
| 4. Trust | χ² reproduction, pulls, residual structure, χ²/ν per set, Wigner limits, Park norms, norms against priors | `azure2-check` | no pull pattern unexplained; no width above its Wigner limit without a stated reason; every norm within 3σ of its prior or explained |
| 5. Structure | missing or surplus levels, background poles, interference signs, channel radius | `azure2-resonance-search` (`level_test.py`), `azure2-fit` | each change accepted on the significance rules below, on all data; the channel-radius scan (`azure2-check`) recorded: its minimum and its χ² profile |
| 6. Held-out check | refit nothing; predict the held-out sets | `azure2-check`; `level_test.py --hold-out` of `azure2-resonance-search` | held-out χ²/N within the range the fitted sets show; otherwise back to stage 4 with the finding written down |
| 7. Uncertainties | Fisher information, covariance (HESSE, LM), profiles, posterior (NUTS, emcee), bands, systematic axes, model average | `azure2-uncertainty` (`fisher.py`, `profile_scan.py`, `sample_nuts.py`, `draw_bands.py`) | covariance and posterior agree for the quantities quoted, or the posterior is quoted; R-hat < 1.01, ESS ≥ 400 for each quoted quantity; every systematic axis has a variant |
| 8. Deliverables | S(E), S(0), rates, resonance parameters, tables, figures, GNDS/ENDF | `azure2-calculate`, `azure2-plot`, `azure2-exchange` | every number in the tables traces to a run file; figures checked by eye |

Large campaigns (hundreds of parameters, many sign and level rounds on a cluster) run stages 3 and 5 with rmfit:
`rmfit-campaign`.

## The model before the first fit (stage 2)

- **The level list.** Write a table of the compound nucleus's known levels (ENSDF, `pyazr.sources.nds.fetch_levels`)
  in the fitted E_x range against the model, before the first fit: each level is in the model, or missing with a
  disposition ("added", "outside the data", "evaluator: leave out"). Many levels are not in the data's obvious
  peaks and are found only this way. Compare also the **mirror nucleus's** levels (Z and N exchanged): a mirror
  level with no known partner and no model level of its J^π nearby is a candidate, tested with its energy free; a
  mirror level next to a known level of tentative J^π is a J^π hint. Mirror energies are not level energies:
  Coulomb and Thomas-Ehrman shifts of s-wave levels near threshold reach several hundred keV. A widthless entry at
  a separation energy is usually a capture state, not a level; a self-conjugate nucleus has no mirror. `rmfit
  <dir> levels` writes this table (`LEVELS.md`).
- **ENSDF energies above a particle threshold.** Some adopted E_x of levels seen as resonances were converted from
  the lab energy with mass numbers instead of real masses (too high by a few keV at a few MeV of lab energy). Read
  how E_x was obtained in the file's comments; for resonances, recompute E_x from the lab resonance energy with
  real masses before using it as a level energy or an energy calibration.
- **No open channel fixed at zero.** List every channel that is open at its level's energy (a Wigner width Γ_W of
  10 keV or more there) and every background-pole width that is 0 or fixed at 0; free them with a small seed
  (1 eV, or 1 % of Γ_W if smaller) or write why not. A zero width of an open channel is never moved by the fitter
  and is one of the most common causes of a fit that stalls far above its floor.
- **Broad levels first, narrow alignment later.** Seed a candidate at a misfit or at an ENSDF energy at a
  physical fraction of its Wigner limit, with a wide energy window (about 1 MeV); a tiny-width seed that collapses
  is not a rejection of the level.

## Significance rules for structure changes (stage 5)

A change of the level scheme is accepted when, refitted on all the data against the incumbent refitted with the
same budget:

1. the objective falls by more than the F-test's 99 % critical value for the added parameters (`level_test.py`
   prints p; accept below 0.01), **and** BIC falls;
2. the held-out sets do not get worse (`--hold-out`);
3. the new level is physical: θ² below 1 in its channels, a Park overlap J ≥ 0.5 (`azure2-check`), and an energy
   inside or near the data;
4. the gain is where the level is: split the Δχ² into the part inside E_R ± 3Γ of the candidate and the part
   outside it. A gain that is mostly outside is a re-polish of the rest of the model, not a level (on one
   evaluation, four of five candidates that passed on the total Δχ² were of this kind).

Removal is the same test read the other way. A change that only one data set wants is recorded as provisional,
with that set named. Two levels of one J^π that exchange strength (a shared Δχ²) are one decision, not two.

**No verdict from an unconverged or unequal pair.** Any comparison (a level, a J^π, a data treatment) counts only
if both fits converged or ran the same evaluation budget, and if the difference is larger than the polish-path
noise of that model. Measure the noise once per model (remove a known level and refit, add a useless one and
refit): on models with hundreds of parameters it is typically several hundred in χ². Below it, write "not
decided". A fit reopened with the same settings reproduces its saved χ² at its start; a jump there is a bug in
the bounds or the parameter round trip and is explained before anything else is read from that fit. A test of a
constraint prints, at its end, how many parameters violate the constraint.

## Where to spend the effort (stages 3 and 5)

- **Polish budget.** After two polish rounds that each gain less than the polish-path noise, stop polishing and
  spend the time on structure tests and on several starts.
- **Put the effort where the χ² is.** Map the excess χ² (χ² − N) of the current fit by E_x window and data set
  from the per-point residuals; put the structure tests in the worst windows.
- **Window fits.** A window fit frees only the levels of one E_x window, with the objective over all the data;
  disjoint windows run in parallel and merge into one model that is re-scored. A window fit that restricts the
  data to the window is a seed search, not a model, and its χ² is labelled so wherever it is reported. Shared
  parameters (background poles, normalisations, energy shifts) are fixed in every window or fitted only with all
  the data. Join and score on all data after the second window, not at the end; a ladder that extends in energy
  keeps all data below its upper edge. Report the merged gain next to the sum of the window gains: when it is a
  small fraction of the sum, the deficiency is shared (background, a norm, a missing channel or broad level) and
  that is the next test.
- **Data conflict before model freedom.** When χ²/N stays far above 1 after the structure tests, fit each
  dominant set alone (its floor) and leave each out in turn; report conflicts between sets to the evaluator,
  instead of raising θ² caps, adding background poles or starting again.
- **Several fits in parallel, then merge**, rather than one long chain; thin the data for a structure search (the
  structure does not depend on the statistics) and re-score on the full set. Interference-sign scans are a
  targeted test after a structure change; many starts with recombination are what crosses basins.

## What is recorded

- **Provenance** of every data set (stage 1) and of every model choice (radius, background-pole energy, level
  J^π from ENSDF or from the fit), in `README.md`.
- **Decisions**: one line each, with the stage, what was decided, why, and the run file that shows it (for example
  "stage 5: 2⁻ level at 19.0006 MeV accepted, Δ = 89 359 for 3 parameters, F-test p below double precision, BIC
  lower by 89 340; `runs/stage5/scan.json`", the numbers of `level_test.py` on `tests/upgrade/T3`).
- **Held-out data**: which sets, chosen when, and the stage-6 result. A held-out set that was used to choose
  anything is no longer held out: record it.
- **The fit of each stage**: the project written by `save_fit`, the objective, the data χ², N, the free
  parameters, the fitter and its status, the build (`pyazr describe`).
- **The options** of the calculation (basis, external capture, long-wavelength) as `<config>` keys of the project,
  not as command-line switches only.

## Stop conditions

Stop and write down why, instead of going on, when:

- a stage's gate fails twice after its fix;
- the objective's minimum depends on the start (multiple starts end more than Δ = 1 apart) and no physical reason
  picks one: report both;
- a quantity to deliver depends on a model choice by more than its statistical error and no data decide the choice
  (radius, background-pole energy): report it as a systematic axis (`azure2-uncertainty`), do not pick the
  favourable variant;
- the held-out data disagree with the fit: the model or the data are wrong; this is a finding, not a tuning target;
- the posterior is not closed (a non-positive Hessian eigenvalue, chains drifting along one direction): a prior
  is needed, and choosing it is a decision for the evaluator.

## The final report

1. The question and the delivered quantities with their uncertainties (statistical, each systematic axis, total).
2. The data table: set, reaction, quantity, range, points, scale error, covariance, fitted norm, χ²/N, held out or
   not.
3. The model: pairs, radii, levels (J^π, E_x, widths or ANCs, θ²), background poles, options.
4. The fit: objective, data χ², N, free parameters, fitter, convergence; the decisions of stage 5 with their
   statistics.
5. The uncertainties: method (covariance, profile, posterior with its R-hat and ESS), systematic axes and their
   combination, what is not included.
6. The held-out check.
7. The figures (data with the fit and pulls, the S factor with its band and decomposition, the rate ratio to a
   previous evaluation).
8. Reproduction: the commands, in order, from the data to the tables.

## Pitfalls

- An evaluation that changes the data after looking at the fit (a "bad" point removed because it pulls) must say so
  and show the fit with and without it.
- Comparing two fits with different data sets, objectives, bases or builds compares nothing (`azure2-fit`).
- A quantity quoted from the covariance where the posterior is not Gaussian (a width near 0, an interference
  minimum) is wrong in the tails; compare with the posterior first (`azure2-uncertainty`).
- The previous evaluation is a model, not data: fit it only as a prior (prior covariance), never as points.
- **A fit's log has three states: improving, in the final Hessian, flat.** A MIGRAD fit at its minimum goes on to
  a numerical Hessian, about n(n+7)/2 calls for n free parameters (hours on a large model), with χ² constant by
  design; the program says so in the log. Do not stop it as "flat" if its errors are wanted. A structure test or
  a seed fit needs only the minimum: run it with `--use-lm` or with `--max-calls=N`. A plateau proves nothing
  (MIGRAD can gain again after its first Hessian), so the fits of one comparison stop by the same rule: the same
  `--max-calls`, or all to convergence. Before stopping a fit, copy its parameter file and re-score the copy.
