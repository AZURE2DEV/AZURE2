# rmc_total

The total cross section of a neutral entrance pair by the optical theorem (`quantity sigma_total`) with the Reich-Moore
(R-matrix-for-capture) formalism, `use_rmc=1` / `--use-rmc`, and the transmission and the self-shielded capture yield
built on it. Refused until 2026-12-15 ("not with the R-matrix-for-capture formalism"); a transmission was not refused
but silently took the elastic cross section (exp(-n sigma_el), 90x off at the 20.871 eV peak of this model).

With `use_rmc` the photon channels enter the level matrix as `i gamma_g^2` (eliminated capture): U is sub-unitary over
the particle channels, and `2 Re T_cc = sum_c' |T_cc'|^2 + (1 - sum_c' |U_cc'|^2)`, so

    sigma_tot = (2 pi/k^2) g sum (1 - Re U_cc)

is the elastic plus every particle reaction plus the Reich-Moore capture, as SAMMY's total. (Without `use_rmc` photon
channels carry no width in the level matrix and the total leaves capture out, as before.)

## Models (`models/`, written by `make_models.py`)

n + 238U, the two s-wave 1/2+ levels of the 6.674 and 20.871 eV resonances (Gamma_n 1.493 and 10.26 meV, Gamma_gamma
23.0 and 22.9 meV), formal Reich-Moore (`use_rmc=1 use_brune=0 transform=0`), formal amplitudes
`gamma_n = sqrt(Gamma_n/2P(E_r))`, `gamma_g = sqrt(Gamma_g/2)`, a = 9.42848 fm (the ENDF/B-VIII start file of the
238U+n work). One extrapolation per model, 35 energies from 1 to 30 eV: `tot`, `el`, `cap`, `trans` and `yield` on a
sample 2e-4 atoms/b thick (n sigma_tot about 4.8 at the 6.674 eV peak).

## Truths

- (a) sigma_el, sigma_cap, sigma_tot against `verify.py`: the Reich-Moore R-function written out,
  `R = sum gamma^2/(E_l - E - i gamma_g^2)`, `U = e^{-2i rho}(1 + i rho R)/(1 - i rho R)` (s wave: S = B = 0, so the
  boundary convention does not enter), 2e-8 (the 11 printed digits of E_cm on a 25 meV wide resonance; elastic and
  capture of the engine before the change agree to 6.5e-9);
- (b) sigma_tot = sigma_el + sigma_cap of the engine's own runs, 1e-9;
- (c) T = exp(-n sigma_tot) and Y0 = (sigma_cap/sigma_tot)(1 - exp(-n sigma_tot)) against `verify.py`, 2e-8.

The companion check that a transmission without `use_rmc` takes the total, open reaction channels included (n + 20Ne
with an (n, alpha) channel), is (g) of `tests/transmission_yield`.

**Origin.** The 238U+n resolved-resonance work (2026-12-15): transmission is the main 238U data type, and the
principal investigator asked for AZURE2 to do what SAMMY does ("start on the gaps", 2026-12-15).

**Run.** `./tests/rmc_total/check.sh build/src/AZURE2` (a few seconds).
