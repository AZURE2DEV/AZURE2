# phase_radius

`phase_radius` of a `channel_radius` record (`<channelRadii>`): the hard-sphere phase phi_c of the channels the record
names is taken at that radius, while the penetrability, shift function, boundary condition, Wigner limit and every
other quantity stay at the channel radius `radius`. This is how ENDF resolved-resonance files give two radii (APE for
the phase, APT -- or the formula radius 0.123 A^(1/3) + 0.08 of NAPS = 0 -- for the penetrability), and SAMMY's
effective and true radius. 18 of the 72 Reich-Moore-form ENDF/B-VIII.1 neutron evaluations need it (2026-12-19).

The phase radius enters the channel table's key (`ChannelTable::Key::phase_radius`) and only the row's exp(-i phi);
`AChannel::GetPhaseRadius` is the radius itself unless a record sets one. |U_cc| does not depend on phi_c, so every
reaction cross section is unchanged; the elastic and total move. External capture through a channel with a phase
radius is refused at set-up (`RefuseCaptureAcrossRadii`): the external wave has one phase. Not exercised here.

## What `check.sh` checks

Models (`models/`): n + 238U formal Reich-Moore with the levels of `tests/no_shift` (a bound s-wave level, two s-wave
resonances, one p-wave level), `includeAllJPi=1 maxOrbitalMomentum=1` (3/2- scatters with no level); l = 0 at
9.42848 fm with phase_radius 8.0 fm, l = 1 at 7.0 fm with phase_radius 10.0 fm; 27 energies, 1 eV to 100 keV lab.

- (a) `use_shift=0` and (b) `use_shift=1`: sigma_el and sigma_cap against `verify.py`, the one-channel formal
  R-matrix written out with P and S at the radius and phi at the phase radius (capture as 4 P Im R / |1 - L R|^2,
  free of the cancellation of 1 - |U|^2 where capture is 1e-9 of unitarity), 5e-8. Measured: 2.4e-9 and 1.8e-8.
- (c) phase_radius equal to radius: files identical to the records without it.
- (d) capture identical with and without the phase radius; the elastic moves (90 % here).
- (e) `verify.py` with the phase at the radius fails on the output of (a): the check can tell.
- (f) `phase_radius_table` on l = 0 (`table_shift0`: 8 fm at 1 eV, 9 at 10 eV, 7.5 at 1 keV, 10.5 at 50 keV):
  against `verify.py` with the radius interpolated at each energy; the truth with a constant radius fails on it.
- (g) a table of one radius (`flat_table_shift0`): files identical to the constant `phase_radius`.

Before phase_radius (pointer build 90771f27) every model is refused (unknown field): 0 of 7 pass.
