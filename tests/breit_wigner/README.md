# breit_wigner

The Breit-Wigner calculation mode: `use_mlbw=1` (`--use-mlbw`) computes ENDF's multilevel Breit-Wigner cross
sections (LRF=2), `use_slbw=1` (`--use-slbw`) the single-level ones (LRF=1), from formal levels and amplitudes in
place of the level matrix (ENDF-102, 2023 edition, Appendix D.1.1-D.1.2, pp. 345-350;
`docs/source/theory/conventions.rst`, "Breit-Wigner calculation mode"). Widths at the point's energy are
Gamma_c(E) = 2 P_c(E) gamma_c^2 on particle channels and 2 gamma_c^2 on photon and fission channels (eq. D.7); the
level energy seen by the entrance channel is E' = E_lambda + gamma_c^2 [S_c(|eps|) - S_c(E)] (eq. D.9; with
`use_shift=0` E' = E_lambda, SAMMY's form); elastic is g |1 - U|^2 with the MLBW U of eqs. D.20-D.21 (or eq. D.2's
single-level form), every reaction the sum of single-level terms g Gamma_c Gamma_c' / D. Formal basis only
(`use_brune=0`, `transform=0`); neutral pairs, angle-integrated and total cross sections only
(`RefuseOutsideBreitWigner` in `src/BreitWigner.cpp`).

## What `check.sh` checks

Model (`make_models.py` writes `models/*.azr` from the resonance table of `verify.py`): n + 56Fe (I = 0) in three
(l, J) groups (1/2+, 1/2-, 3/2-), seven levels: a bound s-wave level (E_r = -2 keV, |E_r| in P and S), two levels in
each l = 1 group, a fission width on one level, competitive widths on an inelastic pair n + 56Fe* (14 keV) on two;
the phase at AP = 6.2 fm (`phase_radius`), P and S at eq. D.14's radius; 38 lab energies from 1 eV to 40 keV.

- (a) `mlbw.azr`: sigma_el, sigma_gamma, sigma_f, sigma_n' and sigma_total against `verify.py`, which writes ENDF-102
  D.2-D.21 out in lab eV from the resonance table (its own penetrabilities, shift factors and phases for l = 0, 1,
  eqs. D.11-D.13), 5e-8. Measured: 2.1e-10, 1.1e-10, 1.1e-10, 3.4e-11, 1.9e-10.
- (b) `slbw.azr` (`use_slbw=1`): sigma_el and sigma_total against the single-level form: 2.3e-10, 2.1e-10.
- (c) `mlbw_shift0.azr` (`use_shift=0`): sigma_el against the truth without the shift of eq. D.9: 2.1e-10.
- (d) `--use-mlbw` on `formal.azr` (no key) writes (a)'s files bit for bit; without the flag the same project is the
  formal R-matrix, whose files differ.
- (e) The truth with a wrong ingredient fails on (a): no E' shift (sigma_el 1.1e-2), the single-level form (0.83),
  no competitive width in Gamma (sigma_gamma 0.50), the phase at a instead of AP (sigma_total 0.45).
- (f) Refused: `use_mlbw=1` with Brune (`E_CONFIG_OPTIONS_CONTRADICT`), a differential extrapolation, the two modes
  together.

`tests/pyazr/endf_breit_wigner_test.py` compares the mode with FUDGE 6.13.0 on two ENDF/B-VIII.1 MLBW files.
