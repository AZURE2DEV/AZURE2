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
  of the level-matrix cotangent (`rmc_diagonal`, `rmc_width_cotangent`). On the channel-space route (more levels
  than channels, standard matrix) the same term makes the level energies complex, `e_l = E_l - i sum_g gamma_lg^2`
  (`ChannelSpace::Update`), and `FormalBilinearAdjoint` adds it from the same diagonal.
- **Capture.** `sigma_cap = (s/100) [sum_el 2 g (2J+1) i1i2 Im T_cc - sum_particle exits sum_(J,l,l') g (2J+1) i1i2 |sum T|^2]`
  with `T = -i u` on every exit (`GenMatrixFunc::CalculateBareCrossSection`), so its cotangents are on the T of every
  particle exit (`TMatrixCotangent::rmc`, `AMatrixFunc::RmcCaptureTBar`), then the bilinear forms as for any T.
- **Every other observable** (elastic, inelastic, total, transmission, yield) reads its own exit's T as without
  `use_rmc`; only the level matrix differs.
- Still by finite differences: a differential, A_y or screened capture point with `use_rmc`, the scattering length
  with `use_rmc` (`BilinearAdjoint` of one form), THM.

## Model (`make_models.py`, written at run time)

n + 238U, the two s-wave 1/2+ levels of `tests/rmc_total` (6.674 and 20.871 eV) with every level energy and reduced
width free (2 energies, 2 neutron and 2 photon amplitudes), and the 36.68 eV level fixed, so three levels share two
channels and the solve takes the channel-space route (away from the poles). Five data sets on 24 energies from 3 to
30 eV: sigma_total, (n,n), (n,g), transmission and yield on a 2e-4 atoms/b sample; the data are a first calculation's
model times 1 + 0.04 sin(...), with 3 % errors, so chi^2 is of order N and the finite differences keep their digits.
Formal parameters (`use_rmc=1` refuses `use_brune=1`). No fold (Doppler, resolution): below 1 keV a fold has no grid
on this branch; the folds' adjoint takes the cross-section cotangents of their nodes as for any point (checked on a
185-level n+238U model with Doppler on a build with the fold branch, 2026-12-16).

## Truths

Each on the channel-space route (the profile counts channel-space solves) and on the level route
(`AZURE_LEVEL_SPACE=1`):

- (a) the fit starts under `AZURE_GRAD_CHECK=exit` and the analytic block is used (no "BAILED");
- (b) chi^2 at its start = that of `calculate`, 1e-9;
- (c) the four widths (neutron and photon) = central finite differences, 1e-6 of the largest (h = 1e-9);
- (d) the two energies: the finite differences converge to the analytic value as h^2 (the resonances are 25 meV wide
  at E_x 4.8 MeV): within 3e-3 at h = 1e-11 and at least 30x closer than at h = 1e-10;
- (e) the Jacobian-path gradient = the adjoint gradient, 1e-10.

Negative controls (2026-12-16): with the `-2 i gamma` term zeroed in `rmc_width_cotangent`, (c) failed on the level route
(8.3 of the largest; the two-level model of the first version); without the channel-space term, (c) fails on the channel route only (0.375).
