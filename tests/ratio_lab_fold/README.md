# ratio_lab_fold -- a lab-angle RATIO through a fold is a ratio of lab values, converted once

A RATIO data set given at a lab angle (`reaction A / B @ theta deg lab`, unit 1) compares the data with the ratio of the
two terms' lab cross sections (`tests/ratio_frame`).  Its rows carry no Jacobian (`FrameRule::convertValue` is false for a
dimensionless ratio), and `Segment::RatioTermFrameFactor` takes each term from the c.m. to the lab.  A term that is
folded (a detector resolution, a beam spread, target integration) is folded in the lab since decision D5
(`tests/lab_frame_fold`): its fold is already sum_n w_n sigma_cm,n / J_n, and `Unit::LabFoldFactor` -- which turns that
into the c.m. value for a plain point -- is 1 for the ratio's rows.  Up to dev b675b5f2 the ratio factor converted the
folded term a second time, so a folded lab-angle ratio was the unfolded one times the numerator's dOmega_cm/dOmega_lab
(1.74 to 1.60 here; 0.55 to 1.41 on the 2014 Notre Dame 15N(a,a) angle ratios with target integration, found on
2026-11-26 when their chi-squared rose from 3,745 to 10,296 for one detector between the engines 4f2925e8 and 651f5f4d,
while the unfolded set agreed to the digit).

`models/ratio_fold.azr`: the level scheme of `tests/lab_frame_fold` (7Li(p,n)7Be through one far 2- level), six data sets
at 30 deg lab, E_lab 2.20-2.40 MeV (`data/pts.dat`, values 1, only the model is compared):

| data set | what |
|---|---|
| `plain` | dsigma/dOmega, b/sr, unfolded |
| `plain_fold` | the same through `detector det_narrow` (rectangular, 0.1 keV) |
| `ratio` | 7Li(p,n) / 7Li(p,n) at 60 deg lab, unit 1, unfolded |
| `ratio_fold` | the same through `det_narrow` |
| `rth` | 7Li(p,p)7Li as ratio to Rutherford, unit 1, unfolded |
| `rth_fold` | the same through `det_narrow` |

`check.sh path/to/AZURE2` runs three cases; in each a 0.1 keV window changes nothing at the 1e-5 level, so every folded
data set equals its unfolded one within 1e-5:

| case | what | before the fix |
|---|---|---|
| `ratio_fold.azr` | the six data sets above | `ratio_fold` off by 0.74 to 0.60; `plain_fold` and `rth_fold` right |
| the same with `relativistic=1` | the relativistic frame map | `ratio_fold` off by 0.75 |
| capture | the levels of `tests/13N`, 12C(p,g)13N at 30 deg lab, E_lab 0.40-0.60 MeV: `plain`, `plain_fold`, `ratio` (to 90 deg lab), `ratio_fold` | `ratio_fold` off by 4.8e-3 (the photon's Jacobian) |

A ratio to Rutherford was never affected (its Coulomb reference is folded with the same rows, `CoulombReference.h`); it
is here so that the guard in `Segment::RatioTermFrameFactor` is seen to leave it alone.
