# sample_mixture_doppler

The transmission of a sample that holds several nuclei, under a sub-point effect: each nucleus's cross section
Doppler-broadened (free gas) with **its own** mass, then T = exp(−n Σ_k w_k σ_k^D), then the resolution fold over T.
Before 2026-12-21 the run refused it ("its terms do not share the base point's sub-point grid"): the terms of
different compound nuclei sit on different sub-point grids (each nucleus has its own shared mesh and its own Doppler
window), and the transform combined the terms node by node. Now each term is mapped from its own nodes to common lab
energies (`include/TermGridFold.h`).

Models (format 3, built at run time by `make_models.py`): n + ²³⁸U and n + ¹²C in one project, formal Reich-Moore.
²³⁸U has its levels at 6.674 and 20.871 eV (ENDF/B-VIII parameters, as `tests/doppler_low_energy`) and an invented
one at 2000 eV; ¹²C has two invented narrow levels at 11.5 and 2030 eV. A light nucleus next to a heavy one makes the
Doppler widths differ by √(238/12) = 4.5. The sample is 0.6 ²³⁸U + 0.4 ¹²C. `analyze.py` does the comparisons.

| check | what | measured (dev eb073633 + this change, gcc 11.5, 2 threads) |
|---|---|---|
| (a) | `--validate` and the run agree on the mixture. | both accept |
| (b) | Doppler alone: T of the mixture = the product of the transmissions of two one-nucleus projects (the path of `tests/doppler_low_energy` and `tests/transmission_yield`), 101 energies, T down to 0.09. Limits 1e-9 of T, 1e-7 of the exponent. | 3.2e-11 of T, 2.7e-9 of the exponent (the outputs have 11 digits) |
| (c) | The mass matters: T_mix/T_U around the ¹²C level against exp(−n w σ_D), σ_D the free-gas integral of the bare ¹²C cross section written out in `analyze.py`, for the ¹²C mass (limit 1e-4) and for the ²³⁸U mass (must be off by > 0.1). | 3.2e-6; 0.49 |
| (d) | A resolution on top, against a fold done in `analyze.py` of the product of one-nucleus Doppler curves on a 0.1 eV grid: Gaussian spread 3 eV (2e-4); the Gaussian without Doppler (2e-4); a 100 ns time-of-flight channel at 20 m (1e-3). | 2.6e-5; 1.1e-5; 2.9e-4 (a one-nucleus project differs from the same average by 2.9e-4 too: the table's 0.2 ns line is not in the average) |
| (e) | Limits: ¹²C abundance 0 = the ²³⁸U sample (1e-10 Doppler alone; 1e-4 under the Gaussian, whose rows are the union of both nuclei's nodes); the terms in the other order, ¹²C active (1e-10; 1e-6). | 0; 6.1e-6; 0; 0 |
| (f) | `AZURE_GRAD_CHECK` with 10 widths, 2 thicknesses, 2 abundances and 2 temperatures free on a Doppler and a Doppler + Gaussian data set: analytic vs finite differences (1e-4 of the largest), Jacobian path (1e-8). | 4.7e-6; 2.7e-14 |
| (h) | `doppler_rows N` (the broadened values at N energies per Doppler width): 4 and 8 rows against the rows at every node, falling with N; more rows asked than nodes gives the same output (several nuclei and one); under a time-of-flight channel; the gradient; refused without a `doppler` line. | 8.3e-5 at 4, 3.3e-5 at 8; 0 at 64; 4.6e-8 (channel); one nucleus 5.6e-5 at 8 |
| (g) | With `REF_AZURE2` (a build from before the change): the one-nucleus outputs are byte-identical, and that build refuses the mixture. | 5 files identical |

The level energies are fixed in (f): the difference step of `AZURE_GRAD_CHECK` is wider than an eV level, so its
quotient is wrong for these levels in a one-nucleus project too (3 of 5 energies off by > 10 % on the build before the
change). The analytic energy derivatives of χ² of the mixture were compared once by hand with a central difference of
two `calculate` runs (step 0.5 meV for the eV levels, 20 meV for the keV ones): −0.5 %, −0.6 % and −0.02 % for the
eV levels (the step is 2 % of the width), 7e-5 and 3e-6 for the keV levels, the ²³⁸U and ¹²C levels alike.

What the numbers rest on: (b) and (d) compare with the one-nucleus path of the same program, (c) with an integral
written in the test; (d) and (e) show the size of the quadrature difference between the union rows and a nucleus's own
nodes (6e-6 here).

## That the test can fail

- On the build before the change: 19 checks fail (the mixture is refused).
- The Doppler width of every nucleus computed with the ²³⁸U mass (`DopplerU` in `experiment/src/KernelDoppler.cpp`):
  (c) fails alone, 0.49 with the ¹²C mass. (b) and (d) pass, as they must: their references are one-nucleus runs of
  the same program. (c) is the check that does not rest on the program's own Doppler kernel.
- No frame map between the nuclei (every term's rows at the base term's c.m. energies, `TermGridFold.cpp`): 7 checks
  fail ((b) 0.6 of T, (c), the three of (d), both swapped cases of (e)).

## Checked once by hand, not in the test

- A fixed energy shift of 1.5 eV on the Doppler + Gaussian data set gives the T of the same data set with its
  energies moved by 1.5 eV, to every printed digit.
- A fitted shift: the program's derivative of χ² in the shift (a central difference with the kernel moved on the
  fixed nodes, step 1 eV) equals the difference of two runs with fixed shifts ±1 eV to 2e-7 (4e-8 for one nucleus
  before the change).
- pyazr: `Session.evaluate` on a ²³⁸U + ²³⁵U Doppler sample equals the command line to 4e-11; the objective's
  gradient for the level energies against central differences of the objective: 3e-7 to 4e-3 depending on the level
  and the step (not monotonic in the step: the mesh follows the level).
