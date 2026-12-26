# tests/sample_scattering

The single- and multiple-scattering terms of a neutron capture yield (`scattering single|multiple` on a target of
kind `sample`, SAMMY manual section III.D, infinite slab and finite disk), `check.sh` (about 20 minutes; local only,
see `local_only`).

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
2e-5 and puts SAMMY 0.6 % off (13 resonances still have fewer than 9 points of SAMMY's grid; but SAMMY's
finite-cylinder mode on the same grid has no such offset, see below, so the grid is not the whole cause).  At 300 K the Doppler
broadening of both codes enters too (Y0 at 300 K differs by up to 2.9e-4).

## The finite disk (`geometry disk`, checks (j) and (k))

A disk of thickness Z and radius R_s, face-on to a beam of radius R_b, uniform over the overlap of radius
R_0 = min(R_s, R_b).  The engine adds to the slab kernel G the edge term Q(mu) (SAMMY III D.9-D.12) as a
one-dimensional integral over the distance l to the rim, with the exact distribution of l over the beam spot (the
lens area of the beam disk and the sample disk) and the depth integral in closed form.  The truth (`truth.py`,
`edge_q`) integrates the definition over the beam spot (rho), the azimuth (phi) and the depth: the path to the
surface min(h Z/|mu|, l / sin theta) with l = -rho cos phi + sqrt(R_s^2 - rho^2 sin^2 phi) taken point by point,
Gauss-Legendre in rho and phi cut where the side stops being reached and, when the beam reaches the rim, in pieces
halving toward rho = R_0 and phi = 0; the depth in closed form.  It shares nothing with the engine's chord
distribution.  `tests/reference` checks Q itself against the same definition in mpmath (30 digits) at four points to
1e-9.

Numbers on the build that first passed (feat/self-shielding-disk), model n + 28Si above, disk 0.5 cm x 2 cm:

| check | result |
|---|---|
| Y0, beam 1.5 cm, multiple (F = 1 + 0.5/1.5) | 1.0e-9 of Y |
| Y1 (disk single - y0) | 1.7e-5 of Y1, 4.8e-6 of Y |
| Y2 (disk multiple - disk single) | 4.9e-5 of Y2, 5.8e-6 of Y |
| the disk's part of Y1 (disk single - slab single; 0.4-29 % of Y1) | 2.5e-5 of itself, 1.8e-6 of Y |
| beam = sample (the rim inside the beam; Y1c 4-34 % of Y1) | 6.9e-6 of Y (every second energy; the check takes every fourth: 4.7e-6) |
| beam 3 cm on the 2 cm sample against beam = sample | byte-identical |
| radius 1e9 cm, thickness 1e-10 cm against the slab | 4.0e-10, 8.4e-11 of Y (the difference is O(Z/R): grazing paths) |
| mutation: no edge term | off by 0.095 of Y |
| mutation: R_0 = R_s under the 1.5 cm beam | 0.029 |
| mutation: forward and backward depth weights exchanged | 0.0045 |
| mutation: F = 1 + Z/R_s instead of 1 + Z/R_0 | 0.016 |

### SAMMY's finite cylinder (`sammy_tr039_disk.dat`)

The input `t039h_1cl.inp` of SAMMY's tr039b (`single`, Card 11: THSAMP 0.58 cm, XSAMP 2.10 cm, XBEAM 1.80 cm,
NTHETA 128, NXTPT = MXTPT = 32, XTMIN/XTMAX -4.85/4.00; the reference runs use NTHETA 256, NXTPT = MXTPT = 256
and -5.00/4.50, below), its double (`2cl`, `file with edge effects already exists`
with the 1cl run's SAMMY.SSM) and the same inputs with `infinite slab` (1il, 2il), on the refined grid of the slab
comparison, at 300 K and TEMP = 0.

What SAMMY does (read from its source, and confirmed by the runs):

- XBEAM = 0 is the beam as wide as the sample (`ExperimentalParametersIO.cpp`, card 11: beam radius 0 -> sample
  radius); the area of overlap is pi min(R_s, R_b)^2 (`Area of overlap = 10.1788` = pi 1.8^2 in the LPT).
  `geometry disk` without `beam_radius` is the same.
- Edge effects only for |cos theta| < Costh1 = Z/sqrt(Z^2 + (R_s - R_0)^2); outside it the slab kernel (the engine's
  edge-free cosine is the same expression).
- In its finite modes Y2 uses the finite kernel for the scattering that leads to it and F = 1 + Z/R_0 for the
  escape (`Fffdbl = 1 + Sthick/Rd`, Rd = sqrt(Area/pi)).  `geometry disk` with `multiple` does the same.
- The double run with the case's limits stops with "Expand interpolation limits and try again" (it needs ln N sigma
  up to 4.26); the reference runs use [-5.00, 4.50].

Agreement, |AZURE2 - SAMMY| / Y over 1,775 energies (median, 90th percentile, max); Y1c and Y2c are the disk's
parts (disk - slab) of Y1 and Y2:

| | 0 K | 300 K free gas |
|---|---|---|
| Y0 | 8.1e-8, 2.3e-7, 5.6e-7 | 1.0e-6, 6.6e-5, 2.9e-4 |
| Y1 (disk) | 1.5e-6, 1.1e-5, 1.6e-3 | 8.3e-7, 8.4e-6, 9.7e-5 |
| Y2 (disk) | 1.5e-6, 1.3e-5, 4.4e-4 | 2.8e-7, 2.4e-6, 1.4e-5 |
| Y | 2.6e-6, 1.6e-5, 2.0e-3 | 5.4e-6, 6.5e-5, 2.9e-4 |
| Y1c (disk - slab) | 5.5e-6, 1.7e-4, 3.4e-3 | 4.1e-6, 3.2e-4, 4.1e-3 |
| Y2c | 4.1e-6, 2.5e-5, 2.1e-4 | 2.1e-6, 1.7e-5, 1.9e-4 |

The largest Y1 and Y2 differences are at the refined grid's lowest energy (114.8 keV, 1.6e-3) and the first data
points (132.0-132.4 keV, 1-2e-4), where E' reaches the bottom of SAMMY's auxiliary grid; elsewhere four energies
exceed 1e-4.  Y1c inherits the infinite-slab run's Y1: its largest differences (69 energies above 1e-3 of Y at
0 K, 137.8-138.2 keV) are the 0.6 % of SAMMY's slab Y1 there (above); SAMMY's finite mode on the same grid agrees
with the engine at those energies to 1e-5 of Y1, so that 0.6 % is not the auxiliary grid alone (which step of
SAMMY's infinite-slab mode makes it was not found).

SAMMY's Q table had to be refined.  With the case's own table (NTHETA 128, NXTPT = MXTPT = 32) SAMMY's disk part of
Y1 is 1.1 % larger in magnitude than the engine's (median over the energies; up to 3 % above 141 keV), its disk Y1
0.13-0.29 % below the independent quadrature at the energies below, and Y1 differs from the engine by 1.2e-3 of Y
(90th percentile).  Refining the table moves SAMMY to the engine (engine / SAMMY for the disk part of Y1 at 0 K,
median):

| NTHETA, NXTPT = MXTPT | median | 10th, 90th percentile |
|---|---|---|
| 128, 32 (the case) | 0.9886 | 0.9755, 0.9946 |
| 256, 64 | 0.9963 | 0.9878, 0.9989 |
| 512, 64 | 0.9964 | 0.9879, 0.9993 |
| 256, 128 | 0.9990 | 0.9893, 0.9998 |
| 256, 256 (`sammy_tr039_disk.dat`) | 0.9996 | 0.9894, 1.0001 |

(the 10th percentile stays at 0.989 because it is set by energies where the disk part is a few 1e-6 of Y).  The
sigma grid matters, theta hardly: SAMMY interpolates Q linearly in ln N sigma and ln N sigma'.

At five energies (`y1check_disk`, 0 K) the independent three-dimensional quadrature, the engine and SAMMY with the
refined table agree on the disk's Y1: the engine to 5e-6 of Y1, SAMMY to 7e-6 (137.79, 138.20, 144.48, 146.01 keV;
at 132.99 keV, where Y1 is 0.9 % of Y, SAMMY is 8.7e-4 of Y1 off).  SAMMY interpolates Q in ln N sigma, ln N sigma' and
theta and adds an analytic approximation for the part near the rim (its notes' Appendices D and E); the engine
integrates Q at every point.

Cost: the disk adds the edge integral at every angle node: on 58Ni (1,775 energies, 2 threads) single scattering at
0 K takes 77 s against 10.5 s for the slab, at 300 K (free gas, 200 quadrature points) 127 s against 88 s.
