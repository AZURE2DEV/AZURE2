# tests/secondary_particle

A secondary **particle** after an unobserved primary (`secondary_particle l <l> s <s> [delta <d>]`): the particle
analogue of `tests/secondary_gamma`.  The primary part (the statistical tensors of the emitter, Brune and deBoer, PRC
102, 024628 (2020), Eq. 22) is shared with the secondary gamma ray; only the radiation parameter differs,
`physics::secondary_particle_rk`:

    R_k = [(2J+1)(2l+1)(2l'+1)]^(1/2) (-1)^(J - s + l - l' + k) (l' 0 l 0 | k 0) W(l l' J J; k s),   R_0 = 1 (l = l'),

mixed as `(R_ll + 2 delta R_ll' + delta^2 R_l'l') / (1 + delta^2)` with `l' = l + 2` and `delta = a_l' / a_l`, the
ratio of the amplitudes that multiply `(l m s sigma | J M) Y_lm` (taken real: a relative Coulomb or hard-sphere phase
of the two decay amplitudes is not included).

## The models

`models/` are the single-level models of `tests/secondary_gamma` (13C + alpha in 17O, evaluated at the level energy)
with the `secondary_gamma` field replaced:

| model | primary | secondary |
|---|---|---|
| spin2_plus | 5/2+ -> n + 16O(3-), s' = 5/2, 7/2 (+20, +10 keV) | l = 3, s = 0 |
| spin2_minus | as plus, 7/2 width -10 keV | l = 3, s = 1 |
| spin2_multil | l' = 1 and 3 in both channel spins | l = 2 and 4, s = 1, delta = 0.4 |
| mixing | 5/2+ -> alpha + 13C(3/2-), l' = 1 and 3 | l = 1, s = 1/2 (as 13C* -> n + 12C) |
| grad | two free levels, n + 16O(3-) (gradient check) | l = 3, s = 0 |

The decays are formal (16O(6.13) is bound): the test is of the angular algebra, not of the nuclei.

`expected/` is written by `make_expected.py` (numpy, scipy, sympy): the populations of the emitter's substates from
`../secondary_gamma/truth.py` (brute force from the scattering amplitude), then the particle distribution summed over
substates directly, with no statistical tensors and no R_k.  The formula was also checked against substate sums for
other J, l, s and both signs of delta before it went into the engine
(R-matrix archive `AZURE2_code_audit/12-7-26_secondary_particle/rk_bruteforce.py`).

## What is not here yet

The angle is that of the secondary particle in the rest frame of its emitter, relative to the beam (c.m. data); a
laboratory angle is refused, since the emitter's velocity depends on the unobserved primary direction (stage 1b).  An
angle-integrated secondary_particle segment is the cross section to the emitting state (100 % branching), as for UPOS.
No line shape of a broad emitter and no branching ratio (stage 2).
