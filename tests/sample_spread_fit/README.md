# sample_spread_fit

The width of the distribution of a sample's areal density as a fit parameter: the field
`areal_density_spread gaussian|uniform <value> atoms/b|atoms/cm2|% [fixed|fit [prior <centre> <width>[%]]]` of a
`sample` target, parameter `<target>.areal_density_spread` of kind `thickness_spread`
(`docs/upgrade/energy_grid.md` section 17). The average itself (the closed forms, the cut at zero thickness, the
order of operations) is the subject of `tests/sample_thickness_spread`; this test is about what `fit` adds.

## Models

`make_models.py` writes everything into the work directory with the generators of two existing tests; nothing is
stored, and the refused projects are written as `*.azr.in`.

- Mixture (`tests/sample_mixture_doppler/make_models.py`: n + 238U and n + 12C, formal Reich-Moore): two
  transmissions, one under Doppler broadening and one under Doppler and a Gaussian resolution, for the derivative.
  Four combinations (A-D) put the Gaussian and the uniform width, each in `%` and in atoms/b (atoms/cm2), on both;
  `j_*` frees the two widths only, `jn_*` also both areal densities, temperatures and 12C abundances (`jn_A` every
  level width too).
- n + 12C (`tests/transmission_yield/make_models.py` on `tests/reaction_rate/models/n12C.azr`): one transmission of
  a sample of 0.6 atoms/b (n sigma up to 3.8), calculated with `gaussian 12 %` or `uniform 0.15 atoms/b`; the
  calculated values become the data of the fits (1 % errors; 5 % for the prior fits), every level parameter fixed.

## What is compared with what

| check | measured (first passing build, 2026-12-22) |
|---|---|
| (a) `gaussian 12 %` against `gaussian 12 % fixed` | output and `param.par` byte-identical; no parameter |
| (a) `REF_AZURE2` = the build before the fitted width | 6 files of the two fixed projects byte-identical; it refuses `fit` |
| (b) AZURE_GRAD_CHECK, the two widths alone (4 projects) | analytic = the program's finite differences to 1.3e-8 .. 5.2e-6 of each derivative |
| (b) with areal densities, temperatures, abundances free (4 projects, one with 10 level widths) | widths the same; all rows 2e-7 .. 4.5e-6 of the largest; the areal densities 1.7e-7 .. 2.5e-7 of each; Jacobian path 6e-14 |
| (c) recovery, MIGRAD (gradient) / LM: 5 % -> 12 % | 0.12000078 / 0.12000000000 (chi2 435 -> 1e-7 / 7e-17) |
| (c) 0.03 -> 0.072 atoms/b; 6e22 atoms/cm2 -> 0.15 atoms/b | 0.0720005 / 0.0720000000; 0.1499993 / 0.15000000001 |
| (c) two data sets on the sample | one parameter row, 0.1200007 / 0.12000000000; the run's note names both |
| (c) areal density (0.54 -> 0.6) and width (5 % -> 12 %) together | n 0.599994 / 0.6000000000, width 0.119963 / 0.11999999999 |
| (d) `fit prior 5 1`, data with 5 % errors | width 0.066016; `Total-Thickness-Spread-Chi-Squared` 2.5651 = ((0.066016 - 0.05)/0.01)^2 |
| (d) `fit prior 5 0.001` | 0.05000001 |
| (d) `fixed prior 5 1` | a parameter row at 0.05, no penalty line, the chi2 of the tight prior (17.4078) |
| (e) `calculate --parameter-file=param.sav` on the project that says 5 % | the fit's chi2 and output file byte for byte (4 fits); without the file 435, 871, 14992, 17.4 |
| (e) a fit started from `param.sav` | ends where it started (width to 1e-6) |
| (f) the sample entered a third too thick, `gaussian 20 % fit` / `gaussian 0.1 atoms/b fit` | the width ends on its limit: 0.33333333333333 / 0.26666666666667 (n/3) |
| (f) three times too thick, `uniform 50 % fit` | 0.98871 of n, below the limit 1 |
| (g) eleven refusals, each from --validate, --describe (exit 2) and the run | the same diagnostic three times |

Tolerances: 2e-5 of each derivative in (b) (the program's finite difference has a fixed relative step; its error on
the 3.2e-5 atoms/b Gaussian width is 5e-6; `tests/pyazr/spread_fit_test.py` compares the Jacobian's column with
central differences extrapolated from two steps: 4e-10), 1e-4 of the width in (c) (MIGRAD stops at its EDM goal), 1e-4
of the prior's term in (d) (`chiSquared.out` prints six digits).

A derivative twice too large (`g * c * 2 * dW` in `Tree::TransformBackward`'s `backProp`, tried on 2026-12-22 in a
scratch edit) fails (b) on all eight projects and the pyazr test's column and gradient checks.
