# external_r

`external_r` (section `<externalR>`): ENDF's external R-function (ENDF-102 eq. D.77, LRF=7 KBK > 0 with LBK=2; SAMMY's
R-external, manual eq. II B1 d.1),

    R_ext(E) = R_con + R_lin E + R_q E^2 - s_lin (E_up - E_down) - (s_con + s_lin E) ln[(E_up - E)/(E - E_down)],

real, added to the diagonal R of the channels a record names (pair, l, and optionally s and J, chosen as
`channel_radius` chooses), E in the record's frame (`lab`: the light particle's non-relativistic lab energy, E_c
(m1 + m2)/m2; `cm`) and unit (eV, keV, MeV). With D = 1 - R_ext L (L = S - B + iP), (1 - R L)^-1 R with
R = R_levels + R_ext is the level-matrix collision matrix with the channel's row replaced by L/D, sqrt(P)/|D| and
exp(-i phi) D*/|D|; the engine folds R_ext into the row there (`physics/ExternalR.h`, `Site::CalcEDependentValues`) and
leaves the level-matrix code alone. Formal basis only (`use_brune=1`, `transform=1` refused), refused on photon, beta
and fission pairs, in the lab frame with `relativistic=1`, with external capture from such a channel, and on the
entrance pair of a THM data set. With s_con or s_lin nonzero, NaN outside (E_down, E_up).

## What `check.sh` checks

Models (`models/`): n + 238U formal Reich-Moore with the s-wave levels of `tests/no_shift` (a bound level and two
resonances), `includeAllJPi=1 maxOrbitalMomentum=1` (the p-wave groups have no level); record `s0` on l = 0 (lab eV,
E_down -20 keV, E_up 300 keV, all seven numbers nonzero), record `p1` on l = 1, J = 3/2 only (lab keV); 22 energies
from 1 eV to 100 keV lab.

- (a) `use_shift=0` and (b) `use_shift=1`: sigma_el and sigma_cap against `verify.py`, which adds R_ext to R and
  writes U = exp(-2i phi)[1 + 2i P R/(1 - R L)] directly (not through the fold), 5e-8. Measured: 6.5e-9 and 2.5e-9;
  1.7e-8 and 1.8e-8.
- (c) a record with every coefficient 0 gives files identical to no record.
- (d) E_up = 50 keV lab: NaN at the two energies above it, finite below.
- (e) refused: `use_brune=1`, E_up <= E_down (`E_EXTERNAL_R_RANGE`), a record on a photon pair
  (`E_EXTERNAL_R_PAIR_KIND`).
- (f) `verify.py --no-rext` and `--no-log` (without the logarithmic terms) fail on (a): the truth sees R_ext.

Engine mutations (2026-12-20): the fold's phase factor D*/|D| dropped from exp(-i phi): (a) and (b) fail in sigma_el
(6.7, 4.7; capture unchanged, as it must be). The fold's sqrt(P)/|D| left as sqrt(P): (a) and (b) fail in sigma_cap
(8.4, 3.5) and sigma_el. Before external_r every model is refused (unknown section).
