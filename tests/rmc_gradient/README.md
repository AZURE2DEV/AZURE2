# rmc_gradient

The analytic chi-squared gradient (MIGRAD `--use-gradient`) and the residual rows of `--use-lm` with the Reich-Moore
(R-matrix-for-capture) formalism, `use_rmc=1` / `--use-rmc`. Until 2026-12-17 every entry of the analytic path
refused the formalism (`AMatrixFunc::PointTBar`), so a fit with `use_rmc` took every column by finite differences
("analytic block BAILED" under `AZURE_GRAD_CHECK`): one evaluation per free parameter and gradient.

## What the adjoint takes

- **The level matrix.** The photon channels of a level enter its diagonal as `-i sum_g gamma_lg^2` (no off-diagonal
  term; their channel kernel is 0), so `dM_ll/dgamma_lg = -2 i gamma_lg`. The term is added on every route of the
  level-matrix adjoint: the structural one (`level_matrix_adjoint`, `rmc_photon`), the scalar pass's deferred one and
  the rank-two derivatives of the residual rows (`AMatrixFunc::BilinearAdjoint`, `LevelAdjoint`), from the diagonal
  of the level-matrix cotangent (`rmc_diagonal`, `rmc_width_cotangent`).
- **Capture.** `sigma_cap = (s/100) [sum_el 2 g (2J+1) i1i2 Im T_cc - sum_particle exits sum_(J,l,l') g (2J+1) i1i2 |sum T|^2]`
  with `T = -i u` on every exit (`GenMatrixFunc::CalculateBareCrossSection`), so its cotangents are on the T of every
  particle exit (`TMatrixCotangent::rmc`, `AMatrixFunc::RmcCaptureTBar`), then the bilinear forms as for any T.
- **Every other observable** (elastic, inelastic, total, transmission, yield) reads its own exit's T as without
  `use_rmc`; only the level matrix differs.
- Still by finite differences: a differential, A_y or screened capture point with `use_rmc`, the scattering length
  with `use_rmc` (`BilinearAdjoint` of one form), THM.

## Model (`make_models.py`, written at run time)

n + 238U, the two s-wave 1/2+ levels of `tests/rmc_total` (6.674 and 20.871 eV), every level energy and reduced width
free (2 energies, 2 neutron and 2 photon amplitudes), five data sets on 24 energies from 3 to 30 eV: sigma_total,
(n,n), (n,g), transmission and yield on a 2e-4 atoms/b sample. The data values are synthetic: the check compares
derivatives. Formal parameters (`use_rmc=1` refuses `use_brune=1`). No fold (Doppler, resolution): below 1 keV a fold
has no grid on this branch; the folds' adjoint takes the cross-section cotangents of their nodes as for any point.

## Truths

- (a) the fit starts under `AZURE_GRAD_CHECK=exit` and the analytic block is used (no "BAILED");
- (b) chi^2 at its start = that of `calculate`, 1e-9;
- (c) analytic gradient = central finite differences, 1e-6 of the largest component, for all 6 parameters; the
  Jacobian-path gradient = the adjoint gradient, 1e-10.
