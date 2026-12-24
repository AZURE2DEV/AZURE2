# shared_doppler_temperature

One effective temperature for several targets: a `temperature <name>` record in `<targets>` (field `value`, the
nuisance a target's own temperature is written with) and `doppler free_gas <name>` on each target that shares it,
as a data set's `norm` names a `normalization` record (`docs/upgrade/energy_grid.md` section 16,
`docs/upgrade/project_format3.md` section 3.7). The targets naming a record have one temperature parameter,
`<name>.value`, and one prior.

## Models

`make_models.py` imports the nuclei, levels and record writers of `tests/sample_mixture_doppler/make_models.py`
(n + 238U with levels at 6.674, 20.871 and 2000 eV; n + 12C with invented levels at 11.5 and 2030 eV; formal
Reich-Moore). Four samples of different areal densities: S1 a 238U + 12C mixture with `areal_density_spread`, S2 the
mixture under a beam spread, S3 238U alone, S4 238U alone under a capture yield. Nothing is stored: the projects are
written into the work directory; the refused ones as `*.azr.in`.

## What is compared with what

The reference of every comparison is the feature that existed before: the same project with the temperature
written on each target (`doppler free_gas <T> K ...`), which `tests/doppler_fgm`, `tests/doppler_low_energy` and
`tests/sample_mixture_doppler` check against independent integrals. With `REF_AZURE2` (a build from before the
record) the record-free projects are also compared with that build, byte for byte.

| check | measured (first passing build, 2026-12-21) |
|---|---|
| (a) the record at 300 K fixed against 300 K on each of the four targets (transmission, mixture, spread, beam spread, yield) | 0 over 799 numbers of 4 output files; byte-identical |
| (a) two targets naming the record, two with their own | the same |
| (a) 150 K instead | the outputs move by up to 0.94 (the temperature is in what is compared) |
| (a) a fixed record | no parameter: `param.par` is that of the own fixed temperatures |
| (a) a record nobody names (77 K, fit) | valid without a diagnostic, as a `normalization` nobody names; outputs and `param.par` unchanged |
| (b) rows of `param.par` | `TS.value` alone (own: `S1.doppler S2.doppler S3.doppler`; mixed: `TS.value S3.doppler`) |
| (b) data chi^2 of the three data sets | 2828.41, 70.3894, 5939.77 in all three projects |
| (b) `Total-Doppler-Chi-Squared`, T = 310 K, prior 300 +- 5 K | 4 with the record, 12 with three own temperatures, 8 mixed |
| (b) a target naming the record through two folds (with and without the beam) | four data sets, one parameter, prior 4 |
| (b) d chi2/d TS.value against finite differences (`AZURE_GRAD_CHECK`, `--no-grid-replacement`) | 8.5e-9 (own temperatures: 9.2e-10) |
| (b) the same against the sum of the three own derivatives minus the two priors' (2 x 0.8) | -0.423264799246 = 1.17673520075 - 1.6 |
| (b) chi^2 with priors | 8842.57 against 8850.57: two priors (2 x 4) fewer |
| (b) a fit of 25 points on three samples made at 330 K (own fixed temperatures, 400 quadrature points), one free record from 300 K, no prior | converges to 330.004 K, chi^2 0.026 (the fit's quadrature has 100 points) |
| (c) refusals, the same from `--validate`, `--describe` and the run | `E_UNKNOWN_REFERENCE` (a name no temperature record has), `E_REFERENCE_KIND` (a beam's name), `E_UNIT_NOT_ALLOWED` (MeV), `E_OUT_OF_RANGE` (0 K; `grid_max` below the value), `E_TOO_MANY_TOKENS` (`fit` after the name), `E_NOT_A_NUMBER` (`free_gas K fixed`: a value left out is not a record named K), `E_UNKNOWN_KIND` (the record in `<data>`), `E_FOLD_CONFLICT` (an OWN fitted temperature through two folds, as before) |
| (ref) record-free projects against the build of ca18283d | 14 output files byte-identical; that build refuses the record |

`tests/pyazr/shared_temperature_test.py` (ctest `pyazr_shared_temperature`) has the Jacobian: the column of
`TS.value` equals the sum of the three own columns exactly (0), central differences of the residuals to 7e-11 with
the grids held (`Session(replace_grids=False)`; steps of 1e-4, 1e-5 and 1e-6 of T), one prior row, and the
write-back of a fitted value into the record.

## Run

    ./tests/shared_doppler_temperature/check.sh build/src/AZURE2
    REF_AZURE2=<a build from before the record> ./tests/shared_doppler_temperature/check.sh build/src/AZURE2

About 90 s with two threads.
