# Data audit of the active data files of `$azr`

$date.  Requested by rmfit for the campaign `$campaign_dir` ($reaction).  Rules and report format at the end.

Data directory `$data_dir` (files are lab-frame energies of the projectile, see the segment table; columns are
energy, angle, value, error for differential data, energy, value, error for angle-integrated; a `.dat` may carry a
header of `#` lines).  Which rows a segment uses is set by its energy and angle window.  Read the segment table below
first.  Tools: `python3 -I` scripts in `$out_dir/`; EXFOR through `pyazr.nds` (`search_exfor`, `fetch_exfor`; how-to
`~/AZURE2/.claude/skills/nds-explorer/SKILL.md`, fallback dataexplorer REST as in
an archived campaign) with `PYTHONPATH=$pythonpath`.  Worked example of this audit:
an archived campaign and its `audit_*.py` scripts (reuse them).

## What to check (every file of an active segment)

1. **Integrity**: non-numeric rows, zero or negative values or errors, error > value, duplicated rows, the last row
   repeated (export artefact), column count.
2. **Units and scale**: ratios between overlapping sets of the same reaction, band by band (median and 16-84 %); an
   absolute anchor compared with EVERY independent measurement of the same quantity, not only the one in the fit;
   mb vs b, per sr vs integrated, S-factor vs cross section.
3. **Frames**: lab energy of the right projectile (test against the thresholds in the table); lab vs c.m. angles and
   cross sections against the segment type; the first row of a set against the reaction threshold.
4. **Uncertainties**: statistical-only where the source gives a systematic one; an advertised error floor that does
   not hold; implausibly small, constant, or integer-percent errors (an EXFOR FLAG column read as the error); a
   single row whose weight exceeds hundreds of typical points.
5. **Double counting**: the same measurement under two names, or in two overlapping windows of two segments.
6. **Energy scale**: for a set with narrow structure, note whether a shift scan has been done (readme) and whether
   the file's resonance energies agree with the level scheme (ENSDF via `pyazr.nds.fetch_levels`).
7. **Against the source**: re-fetch the EXFOR entry where one exists and compare values, units and error columns
   row by row; list files with no identifiable source.
8. **Experimental effects, from the reference itself** (the evaluator 2026-11-19: "we need to do a careful job for each data
   set that we enter to check the reference for experimental resolution, energy scale uncertainties and observable
   systematic uncertainties and then use AZURE2's experimental effects capabilities to model them").  Read the
   publication (local library and Box first: the `rclone-box-drive` skill; EXFOR alone is not enough) and record, per
   set, with the page, table or equation it comes from:
   - **detector geometry** (size, distance, angles) -> finite-geometry attenuation, Q_k coefficients;
   - **target thickness and beam energy spread** -> target integration or beam-energy convolution (`<targetInt>`);
     whether the quoted energies are beam or effective (mid-target) energies (the `azure2-target-energies` skill);
   - **beam-energy calibration uncertainty** (and separate accelerators or runs) -> an energy shift with a penalty,
     in the FORM the apparatus implies: a constant offset for a calibration quoted in keV at fixed points; dE ~ sqrt(E)
     for an analyzing-magnet field offset, dE ~ E for its calibration constant (E = kB^2) or a flight-path error;
     dE ~ E^3/2 for a time-of-flight timing offset; for target-integrated data the stopping-power and thickness
     uncertainties of the target instead.  One calibration per experiment (format 3: one `energy_scale` record named
     by all its sets);
   - **source of the absolute scale and its uncertainty** (an adopted reference cross section, a normalization to
     another measurement) -> `dataNormError` in percent (format 3: `norm 1 fit prior 1 <sigma>%`), and which sets
     share one scale; where a covariance matrix is given, its common terms replace the norm penalty (never both),
     and the energy uncertainty still needs its own shift unless the covariance includes it;
   - **whether the published values are already corrected** for each of these;
   - **for a yield file made from detector spectra**: which extraction method (forward fold / unfold / threshold
     count), which reactions the model contained, and the extraction's adequacy line (pooled and high-counts D/ndf,
     PASS/FAIL from the `spectrum-fitting` skill's `fit_adequacy.py`; the evaluator 2026-12-11: "when the fits are not good it
     is indicative of a real issue").  A missing line or a FAIL without a stated cause is a finding.
   EVERY set carries a scale uncertainty and an energy uncertainty (the evaluator 2026-12-11: "If a covariance matrix isn't
   provided, each data set has both a systematic uncertainty on both its overall cross section normalization and an
   energy uncertainty, whose form is different depending on the type of experiment ... If these are not present, then
   ask the user how they want to handle them, offering estimates from similar types of measurements").  Look in the
   EXFOR entry (ERR-SYS / ERR-S / ERR-T, EN-ERR / EN-RSL, the free text under ERR-ANALYS and MONITOR) as well as the
   paper.  Write "not given in EXFOR / the reference" where it is not, and list for each such set an estimate from a
   similar measurement (same laboratory or technique, with its source) as the offer to put to the evaluator; never a
   silent default, and the 10 % norm penalty is one such offer, not a default.  Report it as one table, a row per
   set: effect | value from the reference (citation) | how the `.azr` treats it now | what modelling it would take.
   Whether to add the effect to the fit stays the evaluator's decision.  In one archived capture fit all three
   (Q-coefficients, a 9 keV energy error in the database copy, the absolute-scale anchor) were found only after
   fitting.

## The model's segment table (from pyazr; key = `<segmentsData>` line counted from 1)

$segment_table

## Active data files

$data_files

## Already known (do not re-report)

$known

## The evaluator's framing (campaign readme, first lines)

$readme_head

$common
