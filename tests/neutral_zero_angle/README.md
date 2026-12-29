# tests/neutral_zero_angle

Elastic scattering on a neutral entrance pair (16O + n, two invented levels) at exactly 0 and 180 degrees.

The Coulomb amplitude is `eta / sin^2(theta/2)` times a phase. A neutral pair has `eta = 0`, so the amplitude is 0 at
every angle; computed literally it was `0 * inf = NaN` at 0 degrees, and the point came out as `nan` with no message
(an identical neutral pair has the same at 180 degrees, in the exchange term). `Site::CoulombAmplitudesAt` now
returns zero amplitudes for `eta = 0`.

`check.sh` builds the project in a temporary directory and checks that every point is a positive number and that
the points at 0 and 180 degrees equal their neighbours 1e-4 degrees away to 1e-6. It fails on an engine before the
fix. A charged pair at 0 degrees is not covered: there the Rutherford amplitude really diverges.
