# ec_integrals_atomic — intEC.dat is renamed into place, never written in place

Two runs writing into one output directory (a pyazr session opened on a fit
directory while a CLI calculate wrote there) once garbled `output/intEC.dat`
with interleaved lines (15N+a, 2026-12-07): the file was opened in place and a
second writer truncated it under the first.

AZURE2 now writes the data segments' external-capture amplitudes to a temporary
beside the file (`WorkingCopy::ECTemporaryPath`: entropy, clock and thread in the
name), appends the component segments' to a copy of it (`ECOpenAppend`), and
renames only a complete file onto `intEC.dat` (`ECReplaceFile`, a copy where a
rename is refused); `intEC.dat.sig` likewise (`ECFinishFile`). A stopped or
failed calculation removes its temporary. Concurrent writers can still each
replace the file, but every version on disk is a complete one.

`check.sh` runs `tests/13N` cut down to its gas-target capture segment, on two
grids (10 and 20 sub-points per width: files of different length), and checks
that (a) a run leaves the file, its signature and no temporary; (b) the two grids
run together in one directory, the short one on 1 thread and the long one on 4
(so the short file is written later at every line it has), leave an `intEC.dat` byte-identical to
one of the two single runs' files and no temporary; (c) a later run of that grid
reuses it without a warning and with the same chi-squared. On the unfixed engine
(b) leaves the short grid's lines followed by the long grid's tail. Identical
writers test nothing (interleaved writes of the same bytes give the same file
back), and neither do two grids written at the same rate: both versions of (b)
passed on the unfixed engine before this one.
