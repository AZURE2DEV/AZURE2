# sample_thickness_spread

The field `areal_density_spread gaussian|uniform <value> atoms/b|atoms/cm2|%` of a `sample` target: a transmission
averages exp(-n' sigma) over the distribution of the sample's areal density n' at each energy, after the Doppler
broadening of sigma and before the resolution fold (`docs/upgrade/energy_grid.md` section 15,
`experiment/include/azure2/experiment/ThicknessSpread.h`).

## Models

`make_models.py` imports the nuclei, levels and record writers of `tests/sample_mixture_doppler/make_models.py`
(n + 238U with levels at 6.674, 20.871 and 2000 eV; n + 12C with invented levels at 11.5 and 2030 eV; formal
Reich-Moore) and adds the field and this test's energies and thicknesses. Nothing is stored: the projects are
written into the work directory; the refused ones as `*.azr.in`.

## What is compared with what

No comparison uses the engine's average. The cross section comes from runs WITHOUT the field (s = -ln(T0)/n, or the
sum over one-nucleus runs), and `analyze.py` writes out the closed forms and a Gauss-Legendre quadrature of
exp(-n' s) over the distribution of n' (the Gaussian cut at n' = 0 and renormalised), and for the cases with a
resolution a Gaussian fold of that average on a fine grid.

| check | measured (first passing build, 2026-12-21) |
|---|---|
| (a) no field = `gaussian 0 %` | byte-identical |
| (b) gaussian 5.4 % against exp(-n s + (d s)^2/2), n s up to 8.6 | 5.4e-11 of T (the effect: 11.5 %) |
| (b) uniform 9 % against exp(-n s) sinh(h s)/(h s) | 2.7e-11 (effect 10.4 %) |
| (b) the same against the quadrature over n' | 5.4e-11, 2.7e-11 |
| (b) gaussian 30 % against the quadrature of the cut Gaussian | 3.9e-11; the uncut closed form is off by 30 % |
| (b) black resonance (n = 0.05, n s up to 1081), gaussian 5.4 % / uniform 50 % | 1.1e-9 / 1.7e-9 (sigma from the thin run's 11 digits); the uncut Gaussian form overflows |
| (c) uniform 60 % under a 3 eV Gaussian, n s = 19 at the peak | 3.1e-5 against the fold of the average; the average of the fold is off by 8.4e-3 |
| (c) the same after Doppler broadening | 7.6e-5; other order 1.9e-2 |
| (d) mixture, Doppler, gaussian 10 %: closed form of sum_k w_k sigma_k^D | 3.4e-11 (the product of per-nuclide averages: 1.2e-5; the 238U term alone: 0.60) |
| (d) mixture, Doppler + Gaussian, uniform 40 % | 7.0e-5; other order 1.7e-2 |
| (e) AZURE_GRAD_CHECK, 10 widths, 2 thicknesses, 2 abundances, 2 temperatures | 4.6e-6 of the largest; Jacobian path 5e-14; thickness rows 2.8e-7 |
| (f) six refusals, each from --validate, --describe (exit 2) and the run (seven until the width became fittable: `fit` is a fit now, `tests/sample_spread_fit`) | the same diagnostic three times; the yield without the field is valid |
| (g) REF_AZURE2 = the build before the field | 9 spread-free outputs byte-identical; it refuses the field |

The tolerances are 1e-9 for the closed forms (the outputs have 11 digits), 1e-7 for the black resonance, and 3e-4
for the folds (the quadrature of 400 sub-points, as in `tests/sample_mixture_doppler`); the "other order" must be
off by more than 3e-3, ten times the tolerance.

## How the test fails

- On the build before the field: every run with the field is refused (the reader does not know it), so (a)-(e) fail.
- With the average applied after the resolution fold: (c) and (d) see 0.8 to 1.9 % where 3e-4 is allowed (the
  "other order" column is that computation, done in `analyze.py`).
- With the uncut Gaussian closed form in the engine: (b) gaussian 30 % is off by 30 % and the black resonance
  overflows.
- With a spread of each nuclide's own areal density (a product of per-nuclide averages): (d), where that product
  is computed and must differ by more than 1e-6 from the engine's value, which agrees with the common spread to 3e-11.
- Derivatives, tried by hand on 2026-12-21 (the code changed, the test run, the change undone): d<T>/dn without
  the term of a relative width (r d<T>/dw) fails (e) with 9.7e-3 on the thickness rows; d<T>/ds = -n <T> (the
  derivative of the plain exponential) fails (e) with 7.4e-3 of the largest and the Jacobian path with 1.4e-6. Both
  also fail `experiment_thickness_spread`.

The function alone (against a quadrature for d/n 1e-3 .. 1/3 and n s 1e-6 .. 3e4, and its three derivatives against
five-point differences) is `experiment/tests/thickness_spread_test.cpp`; the Jacobian's columns through pyazr
`tests/pyazr/thickness_spread_test.py`.
