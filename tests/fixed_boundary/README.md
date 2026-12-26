# fixed_boundary

`boundary_condition` records (section `<boundaryConditions>`): a fixed boundary value B_c of the formal level matrix
for the particle channels a record names (pair, l, optionally s and J, chosen as by `channel_radius`),
L_c = S_c(E) - B_c + i P_c, in place of the default B_c = S_c at the lowest level of the J^pi group. The usual choice
is B_c = -l (Lane and Thomas, SAMMY, the BND field of ENDF LRF=7 files with SHF=1). Formal basis with formal
amplitudes and the shift function only: `use_brune=0`, `transform=0`, `use_shift=1`
(`CompoundSystem::ApplyBoundaryConditions`, `src/BoundaryConditions.cpp`; the value is written where the default is,
`CompoundSystem::CalcBoundaryConditions`). Theory: `docs/source/theory/conventions.rst`, "Fixed boundary values".

    <boundaryConditions>
    boundary_condition b_l1
        pair n+58Ni
        l 1
        value -1
    </boundaryConditions>

## Models (`models/`, written by `make_models.py`)

n + 58Ni (0+ target: one neutron channel per J^pi), a = 6 fm, formal amplitudes (`transform=0`). 1/2+ (l = 0): 30 and
90 keV; 1/2- (l = 1): 50 and 120 keV; 3/2- (l = 1): 80 keV; 3/2+ (l = 2): 100 keV (rho = k a from 0.2 to 0.5, where
S_1 and S_2 move by 0.01 to 0.1 between the levels). Elastic and capture at 48 energies from 5 to 200 keV.

- `rm_fixed`: Reich-Moore (`use_rmc=1`), records l = 1 -> -1, l = 1 with J = 3/2 -> -0.5, l = 2 -> -2, l = 0 -> 0;
- `rm_default`: the same levels without records (B = S at the lowest level of each group);
- `el_fixed`: the levels without photon channels and without `use_rmc` (no eliminated width), the same records;
- `s_fixed`, `s_shift0`, `s_default`: the 1/2+ group alone with a bound level at -20 keV: record l = 0 -> 0;
  `use_shift=0` without a record; neither (B = S_0(-20 keV) = -kappa a).

The refused projects are written by `check.sh` from `rm_fixed` and not committed: a project refused when it is read
cannot sit in `tests/` as `.azr` (`physics_pathway_table` loads every one).

## Truth

`verify.py` writes out the one-channel formal R-matrix of each group, `U = e^{-2i phi}(1 - L* R)/(1 - L R)`,
`R = sum gamma^2/(E_l - E - i Gamma_g/2)`, `L = S - B + iP`, with the closed forms of S, P and phi for l = 0, 1, 2.
For one level `1 - L R` is the single-level denominator `E_l - E - gamma^2 (S(E) - B) - i (gamma^2 P + Gamma_g/2)`
over `E_l - E - i Gamma_g/2`. The boundary value is the model's records (`fixed`), S at the lowest level (`lowest`),
S - B = 0 (`noshift`) or -l whatever the records say (`minus-l`).

## Checks (27)

- (a) `rm_fixed` (elastic, capture) and `el_fixed` (elastic) against the truth with the records' B: 5e-8 (measured
  4e-9, 6e-9, 4e-9; the tolerance is the 11 printed digits of E_cm on the slope of the 50 eV wide l = 2 level).
  The same outputs against the truth with B = S(lowest level), with S - B = 0, and with B = -l for every channel
  (which ignores the J = 3/2 record) all differ by 0.9 to 1.3 (> 1e-3 required): the check can tell.
- (b) `rm_default` against the truth with B = S(lowest level): 5e-8 (measured 5e-9, 1.1e-8), and not the truth with
  B = -l (1e3): the default is unchanged.
- (c) `s_fixed` equals `s_shift0` point by point (measured 0, tolerance 1e-12): for l = 0 neutrons S = 0 = -l above
  threshold, so the fixed B = 0 is S - B = 0; `s_default` differs from both (15 in elastic, 1.3 in capture), because
  its B is S_0 at the bound level.
- (d) refused: the records with `use_brune=1`, with `transform=1`, with `use_shift=0`; a record on the photon pair
  (E_BOUNDARY_CONDITION_PAIR_KIND); two records for one selection (E_BOUNDARY_CONDITION_TWICE); a record in the
  Breit-Wigner mode (`tests/breit_wigner/models/mlbw.azr`) and with external capture (`tests/13N` in the formal
  basis). Not exercised: the refusals with isospin records, a `<potentials>` record and a THM data set.

Measured on two mutated engines (2026-12-21): with the fixed value ignored (the line of `CalcBoundaryConditions`
that writes it removed, so B = S at the lowest level) 9 of the 27 checks fail: (a) at 42 (elastic) and 1.1e3
(capture) against the fixed-B truth, the three "is not the truth with B lowest" checks (5e-9 to 1e-8: it is that
truth), and (c) at 15 and 1.3. With the shift function dropped from the channel row (L = iP) 10 fail: (a) likewise,
the three "is not the truth with B noshift" checks, (b) at 0.77 and 1.4, and the two "s_default differs" checks of (c). The gradient is `tests/pyazr/fixed_boundary_gradient_test.py`; the ENDF reader's
use of the records (LRF=7, KRM=3, SHF=1) is section (i) of `tests/pyazr/endf_reich_moore_test.py`.

**Run.** `./tests/fixed_boundary/check.sh build/src/AZURE2` (a few seconds).
