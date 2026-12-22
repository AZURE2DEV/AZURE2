# no_shift

`use_shift=0` (`--no-shift`, a `<config>` key and a pyazr keyword): S_c - B_c = 0 at every energy, the convention of
SAMMY and of ENDF Reich-Moore resonance files (no shift factor). The shift function and its derivative of every
particle channel are 0 and B_c = 0 (`EngineChannelFunctions` for the levels, the Lo element at the data points,
`ChannelTables.cpp`), so L_c = i P_c in the formal level matrix and the transformations reduce to E_lambda = E_r and
Gamma = 2 P gamma^2. The default (`use_shift=1`) is unchanged: B_c = S_c at the group's lowest level.

Formal level matrix only (`use_brune=1` with `use_shift=0` is E_CONFIG_OPTIONS_CONTRADICT). Refused at set-up, because
they keep their own shift functions: external capture (the final states' normalizations), `gamma_decay` records (Brune
widths) and isospin ties (formal B_c = -l). These three refusals are not exercised here.

Why it matters: with a bound s-wave level in a group the default B_c = S_0(E_bound) = -kappa a, while SAMMY/ENDF
parameters assume S - B = 0; the same numbers give cross sections that differ by up to 65 % on this model (a factor
of 6 near 36.7 eV with the 60 levels of the 238U+n start file, which is how the difference was found, 2026-12-15).

## Models (`models/`, written by `make_models.py`)

n + 238U, formal Reich-Moore (`use_rmc=1 use_brune=0`), a = 9.42848 fm. J = 1/2+ (s wave): a bound level at -413.3 eV
(Gamma_n 0.2 eV at |E|), 6.674 and 20.871 eV (ENDF/B-VIII); J = 1/2- (p wave): a made-up level at 15 eV
(Gamma_n 5 meV), so that S_1(E) varies. Elastic and capture at 34 energies from 1 to 30 eV.

- `f_shift0`: formal amplitudes (`transform=0`), `use_shift=0`;
- `f_shift1`: the same amplitudes, no key (the default);
- `t_shift0`: observed widths in eV (`transform=1`), `use_shift=0`, without the bound level (below threshold the
  observed value of a level is an ANC);
- `brune`: `use_shift=0` with Brune (refused), written by `check.sh` from `f_shift0` and not committed: a project
  refused when it is read cannot sit in `tests/` (`physics_pathway_table` loads every `.azr` there).

## Truths

`verify.py` writes out the one-channel formal R-matrix of each group with the capture eliminated,
`U = e^{-2i phi}(1 - L* R)/(1 - L R)`, `R = sum gamma^2/(E_l - E - i gamma_g^2)`, `L = S - B + iP`, with the closed
forms of S, P and phi for l = 0, 1 (S_0 = -kappa a below threshold).

- (a) `f_shift0` against `verify.py` with S - B = 0, 5e-8;
- (b) `f_shift1` against `verify.py` with B = S(lowest level), 5e-8 (the engine before the change agrees to 1.8e-8:
  the truth holds the default convention too);
- (c) `t_shift0` against `verify.py` from the observed widths, 5e-8;
- (d) `f_shift1` with `--no-shift` gives (a);
- (e) `brune` is refused, naming use_shift.

The S - B = 0 truth also agrees with the 238U+n session's own check code (its `min_bound` reference values at
5, 6.5, 6.674, 6.8 and 8 eV) to 1e-4, the size of the difference between its constants and AZURE2's.

**Origin.** The 238U+n resolved-resonance work (2026-12-15): the principal investigator's answer to the boundary
convention question, "Yes, let's try S-B=0".

**Run.** `./tests/no_shift/check.sh build/src/AZURE2` (a few seconds).
