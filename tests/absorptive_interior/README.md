# absorptive_interior

Absorption and an energy-dependent real depth inside the channel radius of a partial wave with an interior background
(`docs/upgrade/potential_background.md` section 15): the `wave` keywords `absorption`, `absorption_shape`,
`absorption_radius`, `absorption_diffuseness`, `absorption_width`, `absorption_above`, `absorption_onset`,
`absorption_rise`, `depth_slope`, `depth_reference`.

- `models/absorb.azr`: `tests/potential_background/models/identity_a35.azr` (3He + 4He, Gaussian potential in both
  halves, a_c = 3.5 fm) with an absorption in the s wave, a depth slope in the p1/2 wave and an absorption with an onset
  and a rise in the d5/2 wave; extrapolations: the seven phase shifts and dsigma/dOmega at 40, 90, 140 deg c.m.
- `make_reference.py`: the same collision functions from scipy's integration of the complex potential, not the engine
  (`data/reference.csv`); with `--level`, a 1/2+ level on the s wave in Brune's parameters (`data/reference_level.csv`).
- `models/capture.azr`: 3He + 4He -> 7Be(g.s.) by E1 from the s wave alone (the 1/2+ group is the only entrance group),
  the same potential and radius; `make_capture_reference.py`: the capture cross section with the s wave's absorption,
  and through a 1/2+ level on it, divided by that of the real potential (`data/reference_capture.csv`);
  `compare_capture.py`: the comparison (section 15.5).
- `compare.py`, `edit.py`: standard-library helpers of `check.sh` (the comparison; the variants of the model).
- `check.sh path/to/AZURE2`: what is checked is listed at its top.
