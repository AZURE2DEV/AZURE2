# capture_tensor_ap

Spin observables of radiative capture: the vector and tensor analysing powers of a polarized beam, the quantity
`spin_observable` on a photon exit (field `operator`, an operator on the beam of rank 2 at most).

The engine evaluates Seyler and Weller, Phys. Rev. C 20 (1979) 453, Eq. (11): beside `a_k` and `b_k` (Eqs. 20, 21),
the pathway table holds `c_k`, `d_k`, `e_k` (Eqs. 22-25, `physics::capture_tensor_coefficients`), with the
`(-1)^(s - s')` of AZURE2's light-first channel spin applied as to `b_k`. The record of a site keeps the five sums per
Legendre order and the beam's spin; the reader's operator weights them (`physics::CaptureSpinWeightsOf`: the operator
expanded in the Madison `tau_kq`):

    O = w_0 + [w_v sum b_k P_k^1 + w_20 sum c_k P_k + w_21 sum d_k P_k^1 + w_22 sum e_k P_k^2] / sum a_k P_k,

with `w_v = (x + 1)/(3x)` for `A_y = <S_y>/x` (Seyler and Weller's Eq. (11) is written for `p_y` times `3x/(x + 1)`;
the ratio `sum b P^1 / sum a P` is `A_y` only for spin 1/2, 3/2 `A_y` for a deuteron), `w_20 = 1`,
`w_21 = w_22 = 1/2` for `T_20`, `T_21`, `T_22`, and a Cartesian operator through the `tau_kq`
(`A_yy = -T_20/sqrt 2 - sqrt 3 T_22`, `A_xx = -T_20/sqrt 2 + sqrt 3 T_22`, `A_zz = sqrt 2 T_20`,
`A_xz = -sqrt 3 T_21`). The physics unit test `physics/tests/capture_spin_test.cpp` checks the sums and the weights
against the trace of an m-scheme amplitude for spins 1/2, 1 and 3/2 (1,904 cases, 2e-15); this suite checks the
engine end to end.

## Models (`models/`, written by a script in the session that added them; numbers in the files)

- `spin1`: a neutral spin-1 projectile (mass 2.0141) on a spin-1/2- target (15.0001), a = 4.5 fm, three levels with
  l = 1 that decay by E1 (widths of 1 meV) to a 1/2- final state: A (3/2+, E_cm 1.0 MeV, Gamma 150 keV in channel
  spin 1/2 only), B (3/2+, 1.3 MeV, -120 keV in channel spin 3/2 only), C (1/2+, 1.2 MeV, 100 keV in 3/2 only,
  photon width -0.8 meV). No level shares a particle channel, so each pathway is `gamma_s gamma_gamma / D` with the
  neutral l = 1 closed forms; nine extrapolations, one per operator, six energies, 13 angles.
- `dt_quartet`, `dt_line`: d + t (a = 5 fm) with n + alpha (3 fm) and a photon pair into the 5He 3/2- state at
  E_x = 0.05 MeV (648 keV wide in n + alpha), the 3/2+ level at 16.9355 MeV in d + t channel spin 3/2, l = 0
  (`dt_line` adds a 1/2+ level at 17.5 MeV in channel spin 1/2), E1 into the 3/2- state, no external capture; five
  operators, each narrow and with `line_window 1500 keV`.
- `spin1_fit`, `dt_line_fit`: the same levels with their energies and non-zero widths free and five data sets each
  (`models/data/`: this engine's values plus an alternating 0.01, error 0.01), for the gradient check.

## Truths

- (a) `verify.py`: the amplitude in magnetic substates, as in `tests/capture_ay_coupling/verify.py`, with the
  reduced-width amplitudes from the model's observed widths (Brune: Gamma = 2 P gamma^2 / (1 + gamma^2 S'), checked
  against parameters.out), and O = Re(c Tr(F (A x 1) F^dagger)) / Tr(F F^dagger) for each operator: no Seyler-Weller
  sum is used. The engine agrees to 3e-10 (1e-8 allowed) with |O| up to 0.17 (A_y) .. 0.63 (A_zz).
- (b) Pure 4S3/2 E1 capture to a 3/2- state: A_yy = 0.2 at every angle, A_y = 0, T_20 = -(sqrt 2/5) P_2(cos theta),
  T_22 = -(sqrt 3/10) sin^2 theta (Balbes et al., PRC 49 (1994) 912, p. 916; here from the substate code), 1e-9.
- (b), (c) The line window: without external capture every node of the final-energy quadrature has the same ratio,
  so the integrated value is the narrow one exactly; a sum of the nodes' values (rather than the ratio of the summed
  sums) would be off by the fraction of the line inside the window, and a summed layout slot (the order count, the
  beam spin) would give nonsense. 1e-12.
- (d) `AZURE_GRAD_CHECK`: on `spin1_fit` the analytic gradient (adjoint and Jacobian paths) against central
  differences, 2e-10 (1e-6 allowed); on `dt_line_fit` the gradient takes finite differences ("analytic block
  BAILED": the per-node adjoint does not give the derivative of a ratio of integrated sums), two step sizes within
  1e-4.
- (e) Refused: `t:y` and `b:y*t:y` on capture (an operator on the target), `b:T30` on the spin-1 beam (rank 3 > 2j).

## Not covered

External capture under a line window with a capture analysing power (the ratio then varies over the line): the
forward sum is the same code as checked in (b), (c), but no independent truth is built for it. A spin-3/2 beam is
checked in the physics unit test only.

## Run

`./tests/capture_tensor_ap/check.sh build/src/AZURE2` (about 25 s; python3 with numpy and sympy for (a), (b)).
