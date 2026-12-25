# nucleus_mode: a calculation mode per compound nucleus

`check.sh` (run by `tests/run_tests.sh`) tests the `nucleus_mode` records of `<nucleusModes>`: `use_rmc`, `use_shift`,
`use_mlbw` and `use_slbw` stated for one compound nucleus of a project, the other nuclei keeping `<config>`'s values
(docs/upgrade/endf.md, "A calculation mode per compound nucleus"). What each part checks is in the script's header.

## The models (`models/`, written by `make_models.py`)

Two compound nuclei, 59Ni from n + 58Ni (pair keys 1, 2) and 61Ni from n + 60Ni (pair keys 3, 4): six formal levels
each between 30 and 120 keV (l = 0, 1, 2; one neutron channel per J^pi) with a photon pair, `use_brune=0`,
`transform=0`. The 59Ni levels are those of `tests/fixed_boundary`.

| file | `<config>` | `nucleus_mode` record | what |
|---|---|---|---|
| `a_mixed.azr` | `use_rmc=1` | 61Ni: `use_rmc 0`, `use_mlbw 1` | Reich-Moore with multilevel Breit-Wigner |
| `a_59Ni.azr`, `a_61Ni.azr` | `use_rmc=1`; `use_mlbw=1` | none | each nucleus alone in its mode |
| `b_mixed.azr` | no mode option | 61Ni: `use_shift 0` | the formal R-matrix, with and without the shift function |
| `b_59Ni.azr`, `b_61Ni.azr` | none; `use_shift=0` | none | each nucleus alone |
| `c_mixed.azr` | `use_rmc=1`, `use_shift=0` | 59Ni: `use_shift 1` | Reich-Moore, with and without the shift function |
| `c_61Ni.azr` | `use_rmc=1`, `use_shift=0` | none | 61Ni alone (59Ni alone is `a_59Ni.azr`) |
| `plain.azr` | `use_rmc=1` | none | both nuclei in one mode |
| `repeated.azr` | `use_rmc=1` | 61Ni: the four options with `<config>`'s values | must equal `plain.azr` |

A two-nucleus project computes the elastic, capture and total cross section of each nucleus (`el1`, `cap1`, `tot1`,
`el2`, `cap2`, `tot2`) and their sums on the target `natural` (58Ni 0.7, 60Ni 0.3: `s_el`, `s_cap`, `s_tot`); a
one-nucleus project its own three. The refused projects are written by `check.sh` from these (a project refused when
it is read does not sit in `tests/` as `.azr`).

`verify.py` compares one block of an output file with a weighted sum of blocks of others. The same comparisons on the
session's values (1e-12, no file in between), the session's description of the modes and the derivatives of the
objective are `tests/pyazr/nucleus_mode_test.py`.
