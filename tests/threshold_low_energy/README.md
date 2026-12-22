# threshold_low_energy

Cross sections of a neutral channel just above its threshold. A particle channel within
`ScatteringLength::kThresholdTolerance` (1e-10 MeV) of its threshold used to take the exact zero-energy limit
(P = 0, S = S_l(0)) whatever the pair. That limit is the scattering length's own point; at a data or extrapolation
point it made every cross section of a neutron entrance exactly 0 below E_c = 1e-10 MeV (1e-4 eV), with no message.
ENDF resolved-resonance ranges start at 1e-5 eV lab, so the lowest decade of every neutron evaluation was lost.

Now `ScatteringLength::AtThreshold` decides: a neutral channel takes the limit only within 16 units of round-off of
the total energy (the scattering length's point, where E_c is 0 up to rounding); a charged channel keeps the 1e-10 MeV
tolerance, where its penetrability is 0 to machine precision anyway.

## What `check.sh` checks

n + 30Si (ENDF/B-VIII.1 parameters of one 1/2+ level, bound 1.11 MeV below S_n; neutron and photon channel; formal
Reich-Moore, `use_rmc=1 use_brune=0`), elastic and capture on 11 energies from 1e-11 to 1e-8 MeV lab:

- (a) every value finite and > 0;
- (b) sigma_el constant, (c) sigma_cap sqrt(E) constant, (d) the 1e-11 MeV values from the 1e-8 MeV ones by these
  laws -- each to 1e-3.

The tolerance is set by round-off, not physics: the engine forms E_c as (S_n + E_c) - S_n, so E_c carries a relative
error of about eps x 6.6 MeV / E_c (1.5e-4 at 1e-11 MeV). The threshold laws themselves hold to ~1e-8 here.

Before the fix (pointer build 90771f27): (a) 8 of 22 values 0, (d) fails; (b) and (c) pass on the non-zero points.
