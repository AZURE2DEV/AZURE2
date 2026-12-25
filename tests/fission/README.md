# fission

Fission channels: a fission pair (pair type 30 in column 27 of a `<levels>` line, `kind="fission"` in pyazr, light
particle `f` in a reaction string, `238U(n,f)239U`) is written like a photon pair to the compound nucleus. Its channels
have P = 1, S - B = 0 (L = i), no hard-sphere and no Coulomb phase, no threshold and no Wigner limit; the amplitude is
a formal reduced-width amplitude, Gamma_f = 2 gamma_f^2 with the sign of gamma (ENDF-102 section D.1.3; SAMMY manual
eqs. II B1.1-B1.5). The channels enter the level matrix like any channel (`src/ChannelTables.cpp`, the row of pair
type 30), so the fission channels of one J^pi interfere with each other and with the particle channels; the channel's
l only labels the fission channels of a J^pi. sigma_f is the cross section into the fission pair; with `use_rmc=1`
capture is the unitarity deficit minus every particle AND fission exit (`GenMatrixFunc.cpp`, and the adjoint in
`AMatrixFuncTBar.cpp`). Formal basis only: `use_brune=1` and `transform=1` are refused at set-up
(`RefuseFissionOutsideFormal`), a fission entrance and every observable of a fission exit but the angle-integrated
cross section are refused by the builder (`experiment/src/BuildFission.cpp`).

## What `check.sh` checks

Model (`models/fission.azr`): one 1/2+ group of n + 238U, formal Reich-Moore (`use_rmc=1`, capture eliminated), three
levels with a neutron channel (l = 0), the eliminated photon channel and two fission channels (labels 0 and 1) of mixed
signs; 26 energies from 1 eV to 10 keV lab.

- (a) sigma_el, sigma_f and sigma_cap against `verify.py`, which builds the level matrix of the explicit channels (n,
  f0, f1 and one photon channel per level, each with P = 1, L = i) and takes capture as the sum of |U_n,gamma|^2 (no
  cancellation in 1 - sum |U|^2), 5e-8. Measured: 1.1e-8, 1.3e-8, 1.3e-8.
- (b) `use_brune=1` (`fission_brune.azr`) and `transform=1` (`fission_transform.azr`) refused with the reason.
- (c) dsigma/dOmega into the fission pair (`fission_diff.azr.in`, copied to `.azr` at test time: a project refused on reading cannot sit in `tests/` as `.azr`, physics_pathway_table loads them all) refused (`E_REACTION_NOT_ALLOWED`).
- (d) `verify.py --flip-label 1` (the sign of fission channel 1 of level 2 flipped) fails on the sigma_f of (a): the
  truth sees the interference of the two fission channels.
- (e) `verify.py --cap-without-fission` (capture as the deficit of the neutron exit alone) fails on (a).

Engine mutations (2026-12-20): the capture sum of `GenMatrixFunc.cpp` back to particle exits only (`== 0`): (a)
fails in sigma_cap (4.4; sigma_el and sigma_f unchanged). The fission row with L = 0 (as a photon row) in place of i:
(a) fails in all three (9.8, 36, 11). Before pair type 30 every model is refused (unknown pair type).
