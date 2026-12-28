# ec_columns — capture amplitudes that do not depend on what changed are kept

The signature of an `intEC` file covers the whole calculation, so changing one
partial wave of a hybrid potential discards every external-capture amplitude.
Beside the file, `intEC.dat.columns` (`include/CaptureColumns.h`) keeps the
amplitudes a column at a time, each with a key of what that column alone
depends on; the last three versions of each are kept.

`check.sh` compares, byte for byte, the amplitudes of runs that take the
unmoved columns from an earlier run with those of runs that compute everything:
each number of the potential changed in turn (with the number of columns that
must be reused), a change up and down and back, a channel radius, a final-state
energy, the energies of the points, a damaged file, and 1 and 3 threads.

The model is `tests/absorptive_interior/models/capture.azr`, edited in place:
captures into both states of 7Be, a 3/2+ level so that the d3/2 wave has
columns, and five partial waves in the potential.

```
./tests/ec_columns/check.sh path/to/AZURE2
```
