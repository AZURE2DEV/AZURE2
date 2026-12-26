# tests/sample_scattering

The single- and multiple-scattering terms of a neutron capture yield (`scattering single|multiple` on a target of
kind `sample`, SAMMY manual section III.D, infinite slab), `check.sh` (about 5 minutes; local only, see `local_only`).

## The model of the truth checks (`make_models.py`)

n + 28Si with four formal Reich-Moore levels (use_rmc=1, use_brune=0, transform=0, use_shift=0, a = 5 fm):

| J^pi | l | E_cm (keV) | Gamma_n (keV) | Gamma_gamma (keV) |
|---|---|---|---|---|
| 1/2+ | 0 | 90 | 4.0 | 0.40 |
| 3/2- | 1 | 96 | 2.5 | 0.30 |
| 5/2+ | 2 | 99 | 1.0 | 0.20 |
| 1/2- | 1 | 102 | 3.0 | 0.25 |

The capture widths are far larger than a real 29Si level's so that the scattering terms are large (Y1 and Y2 up to
0.8 and 0.9 of Y0 at n = 0.03 atoms/b), the levels overlap, and l up to 2 gives an elastic distribution far from
isotropic (B_L up to L = 4).

## The truth (`truth.py`)

Independent of the engine: its own R-function and U of each J^pi, the elastic c.m. distribution |A|^2 + |B|^2 from U
(not Legendre coefficients), the lab distribution by d(cos alpha)/d mu, the slab kernel in its printed form,
scipy's adaptive `quad` over mu on the exact cross sections at E' (breakpoints where E' is a level energy), E_3
from scipy, and the y equation of the multiple scattering by a trapezoid Nystrom scheme in E' on a 4 eV grid
with Richardson extrapolation from 8 eV, interpolated by a cubic spline.  y = 0 below alpha^3 E_low (1 - 2e-3), the
engine's (and SAMMY's) truncation.

Numbers on the build that first passed (feat/self-shielding-ms):

| check | result |
|---|---|
| sigma_c, sigma_t, sigma_el, truth vs engine | 2.5e-9, 1.0e-9, 9.0e-10 relative |
| Y0 | 2.0e-9 of Y0 |
| Y1 (single - y0) | 1.8e-5 of Y1, 5.2e-6 of Y |
| Y2 (multiple - single), F = 1 | 5.7e-5 of Y2, 6.0e-6 of Y |
| Y with F = 1.25 | 7.3e-6 of Y |
| Gaussian beam spread 0.8 keV, (Y - Y0) vs kernel average of Y1 + Y2 | 6.3e-6 of Y |
| mutation: isotropic lab distribution | off by 0.32 of Y |
| mutation: E' = E | 0.41 |
| mutation: "+" in the backward kernel | 0.75 |
| mutation: no Y2 | 0.46 |
| mutation: terms added after the beam kernel | 0.029 |

The engine takes the cross sections at E' from a table linear between nodes (bisected to 2e-5 in sigma_c,
sigma_t, B_0, B_1); the truth takes them exactly, so these numbers bound the interpolation error.

## SAMMY (`sammy_58ni.py`, `sammy_tr039.dat`)

SAMMY 2's test case tr039 (58Ni + n capture, 131.97-146.9 keV, 125 Reich-Moore levels, n = 0.0382 atoms/b,
double scattering, infinite slab), run with `do not solve bayes equations` and `print multiple scattering
corrections`.  The AZURE2 project is built from the case's parameter file (copied into `sammy_58ni.py`): lab
energies and widths to c.m. with f = M/(M + m), gamma_n^2 = f Gamma_n / 2P_l(|E_cm|) at the spin group's radius
(6.30351 fm for l = 0, 2; 4.23381 fm for l = 1, a `channel_radius` record), gamma_gamma^2 = f Gamma_gamma / 2; the two
1/2+ levels at 1 MeV (same Gamma_gamma) are one level with the sum of their gamma_n^2.

What had to be learned about SAMMY to compare:

- `broadening is not wanted` gives a constant, wrong Y0 in SAMMY 2's SAM012.DAT (4.960859e-3 at every energy);
  the 0 K column is a run at TEMP = 0 instead.
- SAMMY's infinite slab (`2il`) does not use the sample's thickness and radius: its Y2 is the same with
  XSAMP = XBEAM = THSAMP (where F = 1 + Z/R would be 2).  So F = 1 here (no thickness or radius).
- SAMMY cuts the multiple-scattering chain at alpha^3 E_min (`src/dat/mdat1.f90`, Emins); the engine does the same.
- On the case's own data grid SAMMY's auxiliary grid (2,415 points) does not resolve the narrow resonances at E'
  below the data: its Y1 is then up to 2-4 % off (an independent quadrature at 133.98, 136.50, 138.31 keV agrees with
  the engine to 1e-5 and puts SAMMY 2.3 %, 0.85 %, 1.2 % off).  `sammy_tr039.dat` is therefore SAMMY run on a refined
  grid (three points added between data points, points every 2 eV from alpha^2 E_min to E_min; 27,299 grid points),
  at the case's energies.

Agreement, |AZURE2 - SAMMY| / Y over 1,775 energies (median, 90th percentile, max):

| | 0 K | 300 K free gas |
|---|---|---|
| Y0 | 7.9e-8, 2.3e-7, 5.6e-7 | 9.8e-7, 6.4e-5, 2.9e-4 |
| Y1 | 8.9e-6, 1.9e-4, 2.7e-3 | 6.2e-6, 2.7e-4, 3.1e-3 |
| Y2 | 5.8e-6, 3.7e-5, 5.3e-4 | 2.2e-6, 1.2e-5, 1.9e-4 |
| Y | 1.8e-5, 2.4e-4, 2.7e-3 | 2.1e-5, 3.1e-4, 3.1e-3 |

The largest Y1 differences sit at 137.8-138.2 keV; there the independent quadrature agrees with the engine to
2e-5 and puts SAMMY 0.6 % off (13 resonances still have fewer than 9 points of SAMMY's grid).  At 300 K the Doppler
broadening of both codes enters too (Y0 at 300 K differs by up to 2.9e-4).
