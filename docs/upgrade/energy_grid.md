# Phase 5: one energy grid, the apparatus as kernels, lab-frame comparison, finite layers — design

This note states what Phase 5 changes in *where* the engine computes what, measured on the code at commit 2363abac
(the head of `feature/upgrade-4-data`, data classes `DataSet` / `WorkingCopy` / `Unit`). It covers the grid of
compound-nucleus energies E_n on which the collision matrix is solved once for all reactions, the observables O_n on
that grid, the apparatus kernels K that take them to the measured quantities, the comparison of lab data with a
fitted energy shift in the frame of the data (decision M3 (b) of `data_model.md`), the yield of a target layer of
finite thickness, and the wiring of the stopping module. It ends with the gate, the branches and the decisions the
PI must take. "Measured" means run on this host with the commands of §1.6; "inferred" means read from the code and
not run.

The main result of the measurements, in one paragraph: today an evaluation solves the level matrix once per
calculation unit (a data point or a fold sub-point), 207 to 291,847 times per evaluation in the projects measured,
but the units of a project lie on far fewer distinct compound energies — **bit for bit**: 13N has 45,872 solves on
2,728 distinct energies E_x (16.8×), `thick_target_resonance` 48,239 on 2,149 (22×), `18O_p_a_thm` 14,689 on 704
(21×), `natural_neon` 291,847 on 56,703 (5.1×), T2 24,300 on 5,442 (4.5×). The sub-point grids of neighbouring points
already coincide, because `AdaptiveIntegrationGrid` anchors them to a quantized lattice. One solve per distinct
energy is therefore available **without changing any output**, before any new quadrature. A shared mesh at the node
density of today's grids would add at most another factor 2.2 (T2, `natural_neon`) and nothing for 13N, the thick
target and THM. The design below therefore does the bit-identical part first, and the new quadrature later, for
memory and deletion rather than for speed.

## 1. What is computed today, measured

### 1.1 The path of one evaluation

An evaluation (`AZURECalc::operator()`) runs the hand-over (`WorkingCopy::FillNormsFromParams`,
`FillEnergyShiftsFromParams`: new frames for shifted segments, `ReplaceSubPointGrids`, re-energised units, a new
plan), then the point pass (`WorkingCopy::CalculatePointsInParallel`, one OpenMP task per plan task), then the model
pass (`azure2::EvaluateModel`, the expression trees) and the objective. A plan task is a host unit and the units
mapped onto it (`WorkingCopy::MapData`: same entrance pair, same exit pair, same energy, `SharesCalculation`; the
components of a SUM/RATIO/total-capture segment onto their base point, `MapLeaves`). A host with a fold calculates
its sub-points inside `Unit::Calculate` (`src/PointPass.cpp`), each with its own `AMatrixFunc::FillMatrices` →
`InvertMatrices` → `CalculateTMatrix` → `CalculateCrossSection`, then folds them (`Unit::IntegrateKernelsImpl`,
`src/TargetFold.cpp`). Sub-points are never mapped across points: two points whose windows overlap solve the level
matrix twice at the same node.

The level matrix of a Jπ block depends on the compound energy E_x alone (and θ): `AMatrixFunc::FillMatrices`
takes `InEnergy(point)` = E_c.m. + S_α + E_x,α of the entrance pair (of the exit pair for a β-delayed entrance), and
every channel energy in the unit's tables is formed from that number (`Unit::ChannelKeys`,
`src/ChannelTables.cpp`). The channel functions themselves are already de-duplicated by the per-stage channel table
(Phase 1): T2 asks 190,748 rows of which 33,207 are distinct, 13N 367,264 → 13,635. The level-matrix solve is not.

### 1.2 Units, solves, distinct energies (measured)

| project | points | sub-points | units | plan tasks | level-matrix solves per evaluation | distinct E_x of the solves (bit for bit) | solves / distinct | one shared mesh, estimate | distinct (E_x, entrance, exit) |
|---|---|---|---|---|---|---|---|---|---|
| T1 | 442 | 0 | 442 | 206 | 207 | 138 | 1.5 | 137 | 198 |
| T2 | 380 | 24,248 | 24,628 | 360 | 24,300 | 5,442 | 4.5 | ≈ 2,780 | 6,195 |
| T3 | 494 | 0 | 494 | 412 | 421 | 316 | 1.3 | 313 | 412 |
| 13N | 593 | 45,565 | 46,158 | 343 | 45,872 | 2,728 | 16.8 | ≈ 2,790 | 2,731 |
| `natural_neon` (3 nuclei) | 6,271 | 289,578 | 295,849 | 5,367 | 291,847 | 56,703 | 5.1 | ≈ 25,300 | 131,199 |
| `thick_target_resonance` | 56 | 48,237 | 48,293 | 56 | 48,239 | 2,149 | 22.4 | ≈ 2,200 | 15,036 |
| `energy_shift_sqrt` | 120 | 0 | 120 | 120 | 121 | 115 | 1.05 | 114 | 114 |
| `shift_fn` | 168 | 0 | 168 | 144 | 145 | 119 | 1.2 | 118 | 118 |
| `18O_p_a_thm` (THM) | 118 | 14,688 | 14,806 | 118 | 14,689 | 704 | 20.9 | ≈ 710 | 703 |

- *Solves* count `AMatrixFunc::FillMatrices` calls (one fill and one factorisation of every Jπ block of the compound
  nucleus) in the calculation of menu 1. The fit's evaluations do the same number (AZURE_PROFILE "matrix fill": T2
  24,299, 13N 45,871, T1 206, T3 414 per evaluation).
- *One shared mesh* is the node count of one grid per compound nucleus that has, at every energy, the largest node
  density of the sub-point grids covering it (∫ max_g 1/h_g(E) dE over the union of the windows), plus 2 nodes per
  folded point for the kernel's edges, plus the exact energies of the points without a fold. It is an estimate of a
  grid at today's accuracy, not a planned grid (inferred accuracy; measured node densities).
- *Distinct (E_x, entrance, exit)* is the number of T-matrices a shared grid needs (one per energy and reaction).
  `thick_target_resonance` has 7 capture exits, `natural_neon` three nuclei and several exits.

Where the projects without folds (T1, T3, the shift projects) gain little (1.05–1.5×: elastic and capture data at
the same energies in different data sets), the folded projects gain 4.5–22× from de-duplication alone, and the
shared mesh adds a factor 2.0 for T2 and 2.2 for `natural_neon`, ≈ 1 elsewhere (13N, the thick target and THM grids
already coincide on the anchored lattice).

### 1.3 Where an evaluation's time goes (measured, 1 thread)

Per evaluation, median over the evaluations after the first of a MIGRAD run (`AZURE_PROFILE=1`, menu 2,
`--max-calls=3`; stages are nested and thread-summed, ms):

| project | evaluation | point pass | level matrix fill + solve | T-matrix | cross sections | re-energised units (hand-over) |
|---|---|---|---|---|---|---|
| T1 | 1.0 | 1.0 | 0.3 | 0.2 | 0.5 | — |
| T2 | 92.6 | 69.5 | 26.9 | 11.9 | 6.8 | 15.4 ms, 5,822 units |
| T3 | 1.1 | 0.9 | 0.4 | 0.2 | 0.1 | — |
| 13N | 259.5 | 258.0 | 77.4 | 88.5 | 66.3 | — |
| `thick_target_resonance` (no free parameter: the second evaluation) | 800.1 | 794.8 | 473.4 | 169.5 | 121.8 | — |
| `energy_shift_sqrt` | 1.2 | 1.2 | 0.1 | 0.1 | 1.0 | 0.1 ms, 48 units |
| `18O_p_a_thm` (second evaluation) | 26.0 | 22.4 | 8.7 | (THM) | (THM) | — |

By function group (perf, 1 thread; the runs include the set-up, which dominates a single calculation):

| group | 13N fit, 40 calls | T2 fit, 40 calls | thick target, menu 1 | `natural_neon`, menu 1 | `18O_p_a_thm`, menu 1 |
|---|---|---|---|---|---|
| Coulomb and Whittaker functions (set-up: channel table, EC) | 20.6 % | 3.0 % | 0.5 % | 2.0 % | 1.4 % |
| level matrix: fill and solve | 27.4 % | 27.7 % | 31.5 % | 10.2 % | 6.6 % |
| T-matrix | 16.5 % | 5.8 % | 5.8 % | 12.0 % | — |
| observables (cross sections, angular sums) | 6.4 % | 12.4 % | 3.2 % | 4.0 % | 4.0 % |
| THM | — | 4.2 % | — | — | 8.0 % |
| folds and grids | 0.5 % | 5.8 % | 0.5 % | 0.4 % | 0.3 % |
| per-unit channel tables and E-dependent values | 0.9 % | 8.1 % | 22.0 % | 38.5 % | 20.7 % |
| memory: allocation, fills, unit copies | 11.1 % | 10.0 % | 15.4 % | 16.8 % | 40.1 % |
| accessors of CNuc / JGroup / ALevel / Unit | 9.3 % | 15.0 % | 10.3 % | 11.6 % | 9.1 % |
| other (incl. external capture 1.9 % in 13N) | 7.1 % | 7.6 % | 10.5 % | 4.4 % | 9.8 % |

Three things follow. (i) In a fit evaluation the level matrix and the T-matrix take 40–80 % of the point pass, and
both are repeated per unit; (ii) the folds themselves are cheap (≤ 6 %); (iii) in a single calculation of a large
folded project the per-unit set-up (filling 480-byte units and their tables, 296,000 of them in `natural_neon`) is the
largest cost, which a grid with nodes outside the units removes.

### 1.4 What is copied per thread (from the code and `HANDOFF.md`, 2026-11-11)

A fit evaluation works on a pooled copy of the `WorkingCopy` and of `CNuc` (`AZURECalc::GetPooledData`, a pool of
max(4, cores) copies, `fit_threads.md` §1). The copy holds the unit vector (480 bytes per unit) and the per-segment
state; the `DataSet` is shared. Measured on milestone 3: one copy after `Initialize` is 11.87 MB in 95 allocations for
T2 and 142.7 MB in 508 for `natural_neon` — which is the unit count times 480 B (24,628 × 480 B = 11.8 MB; 295,849 ×
480 B = 142 MB). The sub-points are 98 % of the units of both. Each thread also keeps a `thread_local AMatrixFunc` and
`THMMatrixFunc` (buffers sized by the largest Jπ block, small). The re-placed node tables are shared between copies
through `NodeTableCache` (its mutexes are one of the two pieces of shared mutable state left in the data path).

### 1.5 What the numbers mean for the design

1. The grid E_n should first be **the set of distinct compound energies of today's units**, with one solve each.
   That is bit-identical (the same solve on the same bits), needs no tolerance and no gate beyond today's, and gives
   most of the gain (§1.2). Phase 6's "parallel over grid-energy blocks" is the same change: a task is one energy and
   all units at it.
2. A shared mesh replaces the per-point sub-point grids later; it is justified by memory (the sub-point units go:
   142.7 → about 3 MB per copy in `natural_neon`, inferred) and by deleting the per-point grid machinery
   (`ReplaceSubPointGrids`, `NodeTableCache`, sub-point units, automatic tolerance, windows), not by speed.
3. The channel functions are already on an energy table; the node table of the grid is that table.

### 1.6 Commands (scratch scripts kept in `work/p5design/`)

```bash
# environment
source ~/miniforge3/etc/profile.d/conda.sh && conda activate <the upgrade environment>   # UP: the directory that holds the worktrees and work/
export AZURE2_COULOMB_TABLE=$UP/work/coulomb_table_v2.bin
S=$UP/work/p5design; T=<worktree>/tests

# instrumented build (never committed): work/p5design/p5_dump.patch on a copy of 2363abac, build work/b-p5design
#   P5_DUMP=1 prints every unit (P5U), its sub-points (P5SUB) and every level-matrix fill (P5S) to stderr
git archive 2363abac | tar -x -C $S/tree && (cd $S/tree && patch -p1 < ../p5_dump.patch)
cmake -S $S/tree -B work/b-p5design -DCMAKE_BUILD_TYPE=Release -DBUILD_GUI=OFF -DUSE_API=OFF
cmake --build work/b-p5design --parallel 2 --target AZURE2
bash $S/runproj.sh work/b-p5design/src/AZURE2 $T/13N 13N.azr dump-13N P5_DUMP=1      # menu 1, 1 thread
python3 $S/grid_count.py $S/runs/dump-13N                                            # §1.2 columns 2-9
python3 $S/reaction_count.py $S/runs/dump-13N                                        # §1.2 last column

# stage times of fit evaluations (Release build of the same tree, work/b-trial18)
MENU=2 ENGINE_FLAGS="--max-calls=3" bash $S/runproj.sh work/b-trial18/src/AZURE2 $T/13N 13N.azr prof-13N AZURE_PROFILE=1
python3 $S/prof_summary.py $S/runs/prof-13N

# perf by function group
CALLS=40 bash $S/perfproj.sh work/b-trial18/src/AZURE2 $T/13N 13N.azr perf-13N      # MENU=1 for a calculation
python3 $S/perf_groups.py $S/runs/perf-13N
```

The projects: `tests/upgrade/T1..T3`, `tests/13N`, `tests/natural_neon`, `tests/thick_target_resonance`,
`tests/energy_shift_sqrt`, `tests/shift_fn`, `tests/18O_p_a_thm`, each copied into `work/p5design/runs/<tag>/p`.

## 2. The grid

### 2.1 What it is

E_n, n = 1 … N, are compound-nucleus excitation energies (MeV), one list per compound nucleus of the project. A
grid energy carries: the channel energies E_c = E_n − S_α − E_x,α of every particle channel of that nucleus, their
channel functions (P, S, φ, σ_l: the rows of the per-stage channel table), and nothing that depends on a data point.
The collision matrix U(E_n) is solved once per Jπ block per E_n and shared by every reaction, angle and data set.

Exact energies (decision of 2026-11-07, `ARCHITECTURE.md` §1) are kept: the grid contains, bit for bit,

1. the energy of every data point without a fold (its E_x at the present shift);
2. the nodes of every fold (§2.2);
3. for a shifted data set without a fold, its shifted energies, which move with ν (§2.5).

### 2.2 How the fold nodes are planned

First (bit-identical step): the nodes are today's — each point's sub-point grid as `WorkingCopy::SetUpTargetEffects`
and `ReplaceSubPointGrids` place it, the grid being the union of all of them with exact duplicates merged. Nothing
about the quadrature changes.

Then (the shared mesh): one mesh per compound nucleus, planned from

- the **supports** of the kernels: for point i the interval [a_i, b_i] in E_x where its kernel is non-zero (target:
  from the back of the layer minus k σ_eff to the beam energy plus k σ_b; Gaussian: E_0 ± r σ; profile, UDR, Doppler:
  their stated windows; `TargetEffect::GridExtent` today);
- the **levels**: their quantized anchors (`AdaptiveIntegrationGrid::Quantize`: Γ to the nearest power of 1.25, E_λ
  to a multiple of Γ/4) and reach (core of m widths at Γ/p per node, then a geometric tail with step = t·distance up
  to the base step h_0);
- the **narrow poles** of interfering levels (2026-11-25, `src/LevelPoles.cpp`): a level's anchor width is the sum of
  its partial widths, which is the width of its resonance only when the level is isolated. Levels of one J^π that
  share a channel and lie closer than their widths give one broad structure and one far narrower than either's
  partial widths (two levels, Γ₁ ≪ Γ₂, at ΔE ≪ Γ₂: about 4 ΔE² Γ₁ Γ₂ / (Γ₁ + Γ₂)³). `NarrowPolesOf` takes the
  eigenvalues of E_λ δ_λμ − (i/2) Σ_c a_λc a_μc (a_λc the signed root of the partial width in the open particle
  channel c) for each J^π group in which two such levels overlap, and every pole narrower than half the width of
  each level it is made of gets an anchor of its own, at its energy and width. The levels' anchors are unchanged, so
  a project without such a pole keeps its mesh. Found on ²²Ne(α,n): 1⁻ levels at E_x 11.8847 and 11.8913 MeV, 3.06
  and 93.95 keV in the n₀ channel; the cross section has a peak 33 eV wide where the mesh took 3.08 keV (61.7 eV
  between nodes at 50 per width), and a point folded with a 6.2 keV beam spread 7 keV below it was 25 % off (2 % at
  100 per width, converged at 400). With the pole's anchor the default is within 3 × 10⁻⁵ of the converged value at
  that point (χ² of the data set 823.76 → 745.37, converged 745.46). `tests/reference/level_poles_test.cpp`;
- the **numerical settings** of each data set (`quadrature` in format 3: points per width p, width multiplier m, base
  step h_0).

The local step is h(E) = min over the data sets whose supports cover E of their own step h_s(E), and the nodes are
placed on the lattice of the anchors (core nodes at E_anchor + k Γ_q/p), so two data sets with the same settings get
the same nodes, and the mesh is a function of the quantized anchors, the supports and the settings only. A point's
kernel is evaluated on the mesh nodes inside its support; the support's edges are handled by clipping the interval
that contains them (as `GridQuadrature` clips [lo, hi] today), so they add no node.

**Status, branch 7 part 2 milestone 2 (`feature/upgrade-5-shared-mesh`, 2026-11-12): wired.** `WorkingCopy::
SetUpTargetEffects` queues every folded point of an unshifted, non-THM segment with an adaptive grid as a support of
its nucleus's mesh (`src/MeshSlots.cpp`: `QueueMeshPoint`, support [a, b] in E_x = E_cm + S + E_x,pair, settings from
the point's `Unit::SubGridSpec`, a hard lower edge at the integration floor or a thick target's 1 keV), then plans each
nucleus once (`PlanMesh`, anchors `MeshAnchorsOf`: every level as each entrance pair of the nucleus's folded points
sees it, quantized in E_x, from the input widths) and gives each point the nodes of its range (`MeshSlotEnergies`, c.m.
energies descending).  The kernels integrate over the support (`KernelNodes::Low()/High()`), not over the span of the
nodes, whose two outer nodes of a soft edge lie up to one interval outside it.  (Since 2026-11-12 no folded point is
off the mesh: below, "one grid".)  Off the mesh, with grids of their own as before: shifted segments (branch 8), THM (branch 10), `useAdaptiveGrid` off, and the σ(Ē) fallback nodes and windows
(milestone 3).

**Status, milestone 3 (`feature/upgrade-5-d3-deletions`, 2026-11-12): the four mechanisms of D3 are deleted.**  The
automatic tolerance, the fold windows (explicit and `auto`), the edge blend and the σ(Ē) fallback are gone from the
engine (`TargetSetup.cpp`, `PointPass.cpp`, `Unit.h`, `TargetEffect.*`, the hand-over, the stopping scale, the Coulomb
reference, the gradient), the target kernel (`KernelTarget.cpp`), format 3 (`fold_windows` is refused with
`E_FIELD_DELETED`), the converter (an old line's ranges, blend and tolerance are dropped with a note) and the docs.
Every point of a folded data set is folded with the whole kernel.  What is left off the mesh, each with a grid of its
own and a sharing group of its own (`SlotGroup.h`): a segment with an energy shift (its sub-points move rigidly with the
shift until branch 8 folds it on fixed nodes), THM (its kinematics on the mesh are branch 10), and every folded point
under `useAdaptiveGrid` off (a uniform grid of `points` intervals, the old option).  A thin target narrower than one
mesh interval is an ordinary folded point: the rule of §2.4 clipped at its support integrates the linear interpolant of
the two enclosing nodes over [E0 − Δ, E0], i.e. the interpolated σ at the depth-averaged energy (exactly so for 1/ε
constant across the target) — the linear-interpolation case of the deleted fallback, with the nodes of the mesh, whose
interval near a level of width Γ is at most Γ/p.  A support narrower than `MeshZeroWidth()` (1 eV) is one node at its
high edge, and the fold of one node is the thin limit of the effect's kernels (`Kernel::thinLimit`, applied in
`Compose` of `Kernels.cpp`): 1 for an average, 1e-24 N for a layer yield, 1e-24 T/ε for a thick target; the beam
profile, whose support is at least 1 keV, has none (a single node would give NaN, a failed point).  Before, every kernel
returned 0 for one node.  Moved: `tests/beam_spread_ay` (the project of the tree that
used them), χ² 3838.66 → 3760.95, the beam spread now folded outside its old window (largest A_y change 0.046, 1.5 data
σ); its numbers equal the engine before the deletion run without the windows, bit for bit.

### 2.3 Fixed per stage, and what happens when a narrow level moves

Today every evaluation re-places the grids (`ReplaceSubPointGrids`) from the quantized anchors; the grid a copy
holds is a function of θ alone since the exact-comparison fix (`fit_threads.md` §2), and it is piecewise constant in
θ: it changes when a level moves by about Γ/4 or its width by 25 %. In T2's fit this re-energises 5,822 units per
evaluation (15.4 of 92.6 ms; shifts included).

The grid keeps that rule (decision D1, §9): **planned at the start of a fit stage; within the stage the nodes in the
reach of a level whose quantized anchor changed are re-placed in the hand-over**, and only those. The re-placed nodes
are a function of the anchors, so every copy at the same θ has the same mesh. Their channel functions are computed in
the hand-over into the working copy's own node table (from the Coulomb table; single-threaded or over the new nodes,
never during the pass). Kernel rows of the points whose support meets a re-placed region are rebuilt there too.
Between stages the whole mesh is re-planned.

The alternative — a mesh fixed through the stage, wide enough to cover each narrow level's motion — removes the
re-placement but makes a level that moves further than planned lose resolution silently, or forces a re-plan that is
a discontinuity of χ² inside MIGRAD. It is the PI's choice (D1); I recommend keeping today's rule.

**Status (milestone 2).** The hand-over (`WorkingCopy::ReplaceSubPointGrids`) takes the anchors of the observed
parameters of the current values; where they differ bit for bit from the copy's (`WorkingCopy::meshAnchors_`), it plans
the nucleus's mesh again and re-places the slots of the points whose support or present slots meet
`MeshChangedRegion(before, after)`, through the same overflow path as before; the others keep theirs (with
`AZURE_PLAN_CHECK=1` it checks that they would get the same bits, else it throws).  The plan itself is a whole
`PlanMesh` of the nucleus (0.6 ms on T2).

### 2.4 Quadrature rule and error bound

The rule is today's (`src/TargetFold.cpp`, `GridQuadrature`): between adjacent nodes E_j > E_{j+1} the observable is
interpolated linearly, σ_lin(E) = (1 − t) σ_j + t σ_{j+1}; the product K(E) σ_lin(E) (and 1/ε, interpolated
linearly, for a target) is integrated by two-point Gauss–Legendre on each interval, clipped to the support. The
error of one interval of width h is bounded by

```
|∫ K (σ − σ_lin) dE| ≤ (h³/12) · max|K| · max|σ″|          (linear interpolation)
|GL₂ remainder|      ≤ (h⁵/4320) · max|(K σ_lin)⁗|          (exact for cubics)
```

so for a Breit–Wigner peak of width Γ resolved with h = Γ/p the relative error of the peak region is of order 1/p²
(p = 50: 4 × 10⁻⁴), and the tails are controlled by the geometric step (`AdaptiveIntegrationGrid::TailFactor`: area
bias ≈ r² Γ/(2π core)). On the shared mesh, h(E) ≤ h_s(E) for every data set s at every E, so **the bound is never
worse than today's for any point**; the error itself differs (the nodes differ), which is what the gate classifies
(§7). Measured size of today's own quadrature error, for scale: `thick_target_resonance` has the same data at width
multiplier 5 and 20; the yields differ by 2.0 × 10⁻³ (relative) at 253.8 keV below the resonance and by 0.6–0.9 ×
10⁻⁴ on the plateau (`AZUREOut_aa=1_TOTAL_CAPTURE.out`, segments 1 and 2).

### 2.5 Shifted data on the grid

- **Without a fold** the point is an exact evaluation energy: its node moves with ν (as today,
  `Segment::UpdatePointEnergyWithShift`), its channel functions are recomputed in the hand-over, and only its own
  node. ∂m/∂ν = (dO/dE) ∂E_0/∂ν, with dO/dE from the channel-function derivatives (S′, P′) or a difference on that
  node alone.
- **With a fold** the nodes stay; the kernel moves: K_in(ν) = K(E_n; E_0(ν)). The quadrature is the same rule on
  fixed nodes and the χ² is smooth in ν (no re-placed node, no table recomputed).
- **The rule (the PI, 2026-11-12):** a shift is a calibration of the beam energy, so **the fold of a point with a shift
  is the fold of the same point without a shift at the beam energy E_n + s**, for every kernel that depends on the beam
  energy.  For the target kernel this is not a rigid translation: the layer's back edge solves ∫_{E_out}^{E_0} dE/ε = N
  from the true E_0 (the window's width changes by (d ln ε/d ln E) s/E), the infinite target reaches from E_0 to 1 keV,
  the straggling grows along that window, and the stopping at a node is the node's own ε(E_n).  Until then the engine
  translated the kernel rigidly (stopping, thickness and window as at the nominal energy): a yield on a resonance was
  off by (d ln ε/d ln E) s/E, 0.9 % on `shift_sqrt_subpoints/narrow_sqrt`.  The statement is `include/ShiftedFold.h`'s;
  the identity is `tests/shift_true_energy`.  Since 2026-11-18 (the owner's answer, `OWNER_ANSWERS.md` section 8) the
  kernels whose shape depends on the energy beyond a translation follow it too: the support of a Gaussian with
  σ(E) (5 σ of the true energy), the beam profile's reconstructed-energy window (it moves with the shift, as before)
  and its detailed-balance norm (taken at the true energy), a UDR kernel (the delay table read and the log channel
  formed at the true energy), and the window of a free-gas Doppler broadening.  Before, the norm and the UDR table
  were those of the nominal energy and the supports were translated: the identity failed by up to 4.4 × 10⁻³ (beam
  profile), 8.7 × 10⁻³ (UDR), 1.7 × 10⁻⁴ (σ ∝ E⁸) and 1.7 × 10⁻⁸ (Doppler).
- The **interpolated mode** of `ARCHITECTURE.md` §1 (observables on a fixed mesh, an unfolded shifted point as
  interpolation weights) stays opt-in, with its check against the exact mode.

**Design of the shifted fold on the fixed nodes (branch 8 `shift-kernel`, 2026-11-12, with the rule above from
`feature/upgrade-5-true-energy-stopping`; the full text is the comment of `include/ShiftedFold.h`, which owns it).**
Δ_i(ν) = E_cm,i(ν) − E_cm,i(0) is the c.m. shift of point i; the kernel is the one at the true energy E_0; for a kernel
whose shape does not depend on E_0 that is the rigid translation K_i(E − Δ_i; E_n).

1. *The planner's support.*  The unshifted support [a_i, b_i] moved by a centre c_i and widened by a reach R_i on each
   side, its low edge further by G_i, the growth of the target's window over the reach (never below the integration
   floor, a hard edge there), its high edge by H_i for a kernel whose support follows the energy (below).  At the shift Δ the low edge is a_i + Δ − dT(Δ), dT the change of the support's target
   thickness (`TargetEffect::SupportThickness`) from the set-up's; G_i is the largest dT at c_i − R_i, c_i, c_i + R_i plus
   their spread, which bounds dT over the reach (it is monotone there, and near the stopping's maximum the spread covers
   its curvature).  dT = 0 bit for bit without a target or with a constant stopping; with R_i = 0 the planned support is
   the set-up's at E + c_i.  For a kernel whose support is not a translation apart from the target
   (`TargetEffect::SupportFollowsEnergy`: σ(E), a beam profile, a UDR kernel, a Doppler window) the support at Δ is the
   set-up's at E + Δ (`SupportAtEnergy`, the same `EffectSupport` with the window, the target thickness and the UDR
   kernel at that energy); the drop of its low edge below a_i + Δ takes the place of dT, and the rise of its high edge
   above b_i + Δ gives H_i the same way (`SupportChangeAt`).  Without such a kernel H_i = 0 bit for bit.  R_i = 3 Σ_k |Δ_i(ν_0 + σ_k e_k) − Δ_i(ν_0)| over the
   varied shift parameters k (a follower: its leader's; a shift-function group: the owner's), σ_k the prior width; a
   varied parameter without a prior adds b_i − a_i; R_i = 0 when nothing of the point's shift varies (a fixed shift
   moves the support once, no node added).  From what the project already says (the priors), no new field.
2. *Leaving the reach.*  c_i = Δ_i(ν_0) + 2R_i round((Δ_i(ν) − Δ_i(ν_0))/(2R_i)) (R_i = 0: c_i = Δ_i(ν)), a function of ν
   alone, so the moved support stays inside the planned one.  A change of some c_i re-plans the nucleus in the
   hand-over with the copy's supports and re-places the groups whose nodes changed, the path of a moved narrow level
   (§2.3); deterministic at any thread count, counted in `run.log`; χ² steps by the quadrature difference there.
3. *The sites a point reads.*  Its slots are its planned range (fixed for the stage); the fold reads the tightest
   sub-range enclosing the moved support [a_i + Δ_i, b_i + Δ_i] (at least two nodes), the kernel clips there; the block
   is not rewritten (the moved support is [a_i + Δ_i − dT_i, b_i + Δ_i], or for a kernel whose support follows the
   energy the set-up's support at E_0).  What depends on ν besides the kernel's centre: the kernels at the true energy
   (`MoveKernelsToShift`, in the shift step): the point's thickness at E_0 and the edges of its moved support; a UDR
   kernel is read from the table at E_0 by the fold (`PointFold.cpp`), a beam profile's norm taken at E_0; the
   stopping at a node is the node's own ε(E_n) for every reader; and the c.m. angle of a
   lab-frame differential point (converted at its shifted energy), which its group's sites carry: their Legendre rows
   and Coulomb amplitude are recomputed by the slot's writer when it changes (the channel rows stay), and the group key
   holds the point's nominal lab energy so that every reader of a block has the same angle at every ν.
   A segment with external capture whose shift leaves the reach is re-placed like any other: its new sites take their
   capture amplitudes from the tables at their energies (`Site::GetECAmplitudeWithShift`).
4. *Writers.*  Ranges, blocks, writers, plan tasks and the energy pass's task list are those of the planned ranges, fixed
   for the stage; every site of a block is computed (the margin is the cost).
5. *Gradient.*  A shift column of a folded segment is the central difference of the fold on the fixed nodes: at ν ± h
   the points move (their target at the true energy with them) and are folded again from the node values of ν (the
   same `FoldValues`), no node recomputed, no level matrix solved; shift kinds enter through Δ_i only.  The difference
   carries the kernel's own dependence on E_0 (the window's edges, 1/ε); `tests/shift_true_energy` checks it against a
   central difference of χ².  The analytic ∂K/∂E_0 is open for every kernel (it needs the
   kernels' energy arithmetic on a dual type).  A lab-frame differential segment's column still recomputes its sites'
   observables at the moved angle (open for the observables per node, branch 9).

**Measured (branch 8, build `work/b-shift`, 1 thread unless stated).**
- *Moves* (classifier, three bases, against the engine before refined eightfold; T2's `covariance.out` is a named row
  since the director's review): every output file of T2, T2_true and
  `shift_sqrt_subpoints` (const, sqrt, shiftfn, narrow_const, narrow_sqrt) is per-file quadrature and closer to the
  refined value than before (T2 `AZUREOut`: largest 1.1e-3 against 5.4e-3, rms 1.7e-4 against 5.5e-4; T2 χ² of the
  thin-target segment 692.29 → 697.33, refined 697.67; thick target 283.21 → 286.44, refined 286.53), **except T2's
  `covariance.out`**: the correlated χ² of the two lab-frame segments, 513.884 → 513.904 against refined 513.771
  (2.6e-4 against 2.2e-4, 1.15 × the old distance; each of the two segments' own χ² is closer than before).  It is the
  same with every shift fixed (reach 0): a matter of the mesh's nodes for those segments, not of the reach.
- *Cost of the reach in nodes*: T2 3919 energy tasks (distinct nodes solved; before 5157; with every reach 0: 3767) and
  23602 slots (18172 with reach 0); `shift_sqrt_subpoints/sqrt` (fixed shift) 2057 tasks against 6738 before.
- *Step at a re-plan* (the director, `work/director/shift_review/steps.py`, 500-600 values of each of T2's three shift
  parameters): one step, at the re-plan boundary of the offset with prior 0.003 (at +9.0e-3 MeV), 1.3e-2 in a χ² of
  10,500; none inside the reach.  The engine before had steps of the same size elsewhere (1.7e-2 at 1.16e-3 MeV on the
  same parameter, 1e-3 on the sqrt shift at three places).
- *Smoothness* (`pyazr_shift_fold_smooth`): 21 shifts across 0.2 keV lab of a thin layer whose back edge lies in a
  20 eV core lattice: second differences −0.79 … −0.69, third differences 0.002 … 0.009; without the clip at the moved
  support, third differences ±700.
- *Gradient* (one gradient, `AZURE_PROFILE`): T2 158,929 → 48,526 level-matrix solves, 49,828 → 640 channel-function
  sets; `shift_sqrt_subpoints/sqrt` with a varied sqrt shift 26,952 → 8,276 solves (the remainder is the adjoint's
  forward pass), 141,582 → 84 channel-function sets, 2.5 s → 0.6 s.

### 2.6 What replaces the node-table cache

The node table of a stage — per node its channel-table rows, per (point, node) its angle rows (Legendre polynomials,
Coulomb amplitudes, attenuation) — is built once at the stage start and held as `shared_ptr<const>` by every copy,
like the `DataSet`. Nodes re-placed inside a stage (§2.3) live in the copy's own small overflow table, computed in
its hand-over. No copy publishes anything to another; `NodeTableCache` and its mutexes go, and so do the per-unit
copy-on-write tables of sub-points.

**Status, branch 7 part 1 (2026-11-11).** The node table exists beside the sub-point units (`include/NodeTable.h`,
`src/NodeTable.cpp`): one node per (nucleus, route, bits of E_x) of the units of the point pass, with its channel rows
(a holder of the rows the first unit at the node computed: no second copy), built at the end of
`WorkingCopy::Initialize`, held `shared_ptr<const>` by every copy.

**Status, branch 7 part 2 (`feature/upgrade-5-grid-readers`, 2026-11-12).** Every slot is on a table: each plan task
has one slot per unit it calculates (its point, or its sub-points), and each slot names a node of the stage table or of
the working copy's **overflow table** (`NodeOverflow`), which the hand-over places from nothing for the tasks whose
units moved (re-placed grids, `ReplaceSubPointGrids`; shifted points, `Segment::UpdatePointEnergyWithShift`) and the
tasks already on it (`WorkingCopy::PlaceOverflowNodes`, end of `FillEnergyShiftsFromParamsImpl`).  The overflow table
is a function of the vector handed over alone; its rows are let go before units are re-energised, so the
copy-on-write of a unit's rows is not triggered by it.  `AZURE_NODE_CHECK=1` checks every unit of every task at every
hand-over and every point pass: 0 off the tables, 0 on a wrong node (test `upgrade_node_check`).  The seam for the
shift-kernel branch is the comment of `NodeOverflow`: what branch 8 deletes there (the rigid move of sub-points and
their overflow entries).  First reader moved: the energy tasks are grouped by the slots' nodes (nucleus, route, E_x
from the node tables, `CalculationPlan::EnergyTasks`; `EnergyTask::node`), no longer by recomputing E_x per unit.
Not moved (the sub-point units still carry them): the observables the energy pass writes (unit records), the kernels'
gather (`PointFold.cpp`: c.m. energy and stopping per sub-point), the result records, the gradient's unit cotangents,
the external-capture amplitudes and `intEC.dat`, THM `thm_ps_`; not deleted: sub-point units, `SubPointAccess.h`,
`NodeTableCache.h`, the copy-on-write tables.  What a slot must carry for them (the c.m. energy of the entrance pair,
which is not E_x minus a constant to the last bit; the stopping, which a fitted stopping scale moves per copy; angle
rows, Coulomb amplitude, screening, EC amplitudes) is listed in `HANDOFF.md`.

**Status, branch 7 part 3 (`feature/upgrade-5-grid-readers2`, 2026-11-12).** The sub-point units are gone: a slot of a
folded point is a `Site` (`include/Site.h`: what depends on the point at one energy), held in one vector of the working
copy (`WorkingCopy::SlotAt`, each point's a range); a data point (`Unit`) is a site with its row, fold, plan task and
model record. The observables, the energy pass, the folds, the gradient's cotangents and the external capture read
sites by one index (`WorkingCopy::SiteAt`: points, then slots). `SubPointAccess.h` is deleted. Not deleted:
`NodeTableCache.h` (re-placed slots share their rows across copies through it until the shared mesh stops nodes from
moving with the levels) and the slots' copy-on-write rows (the node rows are holders of them).

**Status (milestone 2).** `NodeTableCache` is kept: the shifted folded points still have grids of their own that the
hand-over re-places from the shifted anchors at every move of a shift, and mesh slots re-placed after an anchor change
are the same nodes in every copy at the same parameters; the cache lets a copy adopt the rows another copy computed for
them (on T2 most re-placed slots take another copy's rows).  It goes with branch 8, when no node moves with a shift.

**Status, branch 8 (`feature/upgrade-5-shift-kernel`, 2026-11-12): deleted.**  `NodeTableCache.h`, its mutexes and
`SharedTable::Weak` are gone; a copy that re-places a block after an anchor change computes the rows of its new nodes
itself (only the nodes near a moved narrow level move on the shared mesh).  `NodeOverflow` and `PlaceOverflowNodes`
stay: their users are the re-placed blocks of a moved narrow level and THM's sub-points, which still move with a
shift (`Segment::MoveOwnGridSlots`, branch 10).

**Status, shared sites (`feature/upgrade-5-shared-sites`, 2026-11-12).** The folded points of a data set that need the
cross section at one mesh node with everything else equal share one `Site` there (`include/SlotGroup.h`: the key --
segment and term, c.m. angle bits, Legendre order of a coefficient row, target effect, stopping factor, frame shift,
screening -- and the audit behind it).  A group's sites are one block of `WorkingCopy::SlotAt` in node order; a point's
slots are a range of it, ranges overlap.  A slot is written by its first reader in data order
(`WorkingCopy::WritesSlot`: set-up values, energy pass, record, external capture, stopping scale, shift step), read by
all (folds, model pass, gradient; a site's cotangent is the sum of its readers' in point order).  Folds keep E1/E2,
A_y sigma and a_k A_0 in arrays (`FoldValues`), never in a slot's record.  The hand-over re-places a group at once.
No folded point is off the mesh (§2.2, last status).  Sites: natural_neon 373,449 -> 47,649, thick_target_resonance 74,634 ->
28,924, stopping_yield/models 179,438 -> 4,221.  `NodeTableCache` is still needed (re-placed blocks adopt other copies' rows).

### 2.7 Thread-count independence by construction

- The mesh and the node table are built single-threaded (or by a parallel loop that writes one node per index) from
  immutable inputs: the measurements, the quantized anchors, the settings. They are the same at every thread count.
- The evaluation's tasks are grid energies (or blocks of them). A task solves U(E_n) and writes only the observables
  O_n of that energy, into the slots the plan gives it; no task reads another's slots.
- A kernel row is applied by one task per data point, summing over its nodes in node order; the χ² is reduced in
  data order. No sum depends on which thread did a block or in which order blocks finished.
- Nothing is cached across evaluations beyond the stage table and the copy's own overflow table, both functions of
  (θ, ν) alone.

### 2.8 The planner of the shared mesh (branch 7 part 2, first milestone; 2026-11-12, `feature/upgrade-5-mesh-planner`)

`include/MeshPlanner.h`, `src/MeshPlanner.cpp`: `PlanMesh(anchors, supports, tails)`, a function of values (no engine
object): quantized anchors in E_x, one support [a_i, b_i] in E_x per folded point with its data set's settings (smooth
step, points per width p, core widths m), the tail constants of `AdaptiveIntegrationGrid`; out the nodes (ascending,
distinct) and per support the range of nodes its quadrature uses (the outer nodes of the two edge intervals: the edges
add no node). Not wired into the engine. The header's comment states the rules; in short:

- **Smooth nodes**: today's smooth step S = window / ceil(window / step) quantized down to a power of two,
  L = 2^floor(log2 S) MeV; the nodes are n·L (exact in floating point, a lattice of the nucleus with origin E_x = 0).
  The ladders are nested, so supports of different steps share nodes and every change of step is on a node of both.
- **Core nodes**: E_r ± k·Γ/p, k ≤ ceil(m p − 10⁻⁹) (today's nodes, bit for bit, when m p is an integer).
- **Tail nodes**: today's recurrence o_{k+1} = o_k + max(Γ/p, t o_k) from the core's edge, a function of the anchor and
  (p, m) alone, run while the step is below twice the class's largest ladder step.
- **Overlaps**: each lattice is a list of intervals; an interval is kept (both ends become nodes) unless one other
  lattice, active over all of it, is finer over all of it — finer than its length between two anchors' lattices or two
  ladders, finer than half its length between a ladder and an anchor's lattice. The half reproduces today's band where
  a point's grid keeps its smooth nodes beside a tail; without it the mesh never exceeded today's step either, but had
  up to 32 % fewer nodes than a point's own grid in 170 supports of `natural_neon`.

Why the step is never coarser than today's: at any E of a support, the lattice F that is finest there has its interval
around E kept (anything dominating it would be finer than F at E), and that interval is no longer than F's step at E,
which is ≤ today's step D(E) of every support covering E (L ≤ S, the same lattices). `MeshChangedRegion(before, after,
supports, tails)` returns the stretches outside which two anchor lists give the same nodes bit for bit: each changed
anchor's reach plus twice the largest ladder step.

**Tests** (`tests/upgrade/mesh_planner_test.cpp`, ctest `upgrade_mesh_planner`, 700,675 checks): against
`AdaptiveIntegrationGrid::GenerateGrid` on an isolated narrow level, two overlapping levels of different widths, a level
at a support's edge, a level outside in reach, no level, a 2-width convolution core, a zero-width support, and 200
random cases (seed fixed; one or mixed classes of settings): every mesh interval inside a support is no longer than
today's step D anywhere on it (D transcribed from `GenerateGrid`, and checked against its real grids: no real interval
exceeds 2.5 D); with one class of settings every node of today's lattices finer than the mesh's smooth step is a mesh
node, bit for bit; the range of a support is the tightest enclosing one. Shared: two overlapping data sets with the same
settings read the same nodes in the overlap; 7 identical supports plan the nodes and range of one. Order: 40 random
cases × 3 shuffles of supports, data-set numbers and anchors give the same bits; two disjoint groups planned together
and apart give the same nodes. Local: 100 random anchor changes (moved by quarter widths, two notches wider, moved
3 keV and narrower): the nodes outside `MeshChangedRegion` are the same bits. Shown failing with the smooth step one
notch too coarse on the ladder (122,979 failures).

Point by point the mesh interval can still be longer than the point's own interval today (on 1.7–3 % of a support's
length in the named cases): where today's grid interleaves its smooth lattice with a tail, its intervals are shorter
than its own step, at phases a shared lattice cannot reproduce. The bound of §2.4 is not affected (it is in terms of the
step), and the fold check below measures the error itself.

**Node counts** (`tests/upgrade/node_count --plan`, every project of the tree that sets up and has a fold; supports from
the set-up's sub-points, settings from `Unit::SubGridSpec`, anchors of the first folded point's entrance pair moved to
E_x and quantized there, taken before the widths are transformed, as the set-up saw them). Columns: units of the pass;
distinct E_x today; §1.2's estimate; planned mesh (planned nodes plus the exact energies of unfolded points); planned /
today; over-coverage (planned nodes with no node of today's grids, of any point, within the mesh's own spacing there);
nodes outside every support (outer nodes of edge intervals); cost of the ladder alone (∫ max 1/L over ∫ max 1/S on the
union of the supports); supports in which the mesh has fewer nodes than the point's own grid (inside plus the two outer
nodes); the smallest such ratio.

| project | units | distinct E_x today | estimate (§1.2) | planned | planned / today | over-coverage | outside | ladder cost | supports with fewer nodes | smallest ratio |
|---|---|---|---|---|---|---|---|---|---|---|
| `13N` | 46121 | 2727 | 2786 | 2696 | 0.99 | 2 | 2 | 1.27 | 0 | 1.00 |
| `17O` | 19560 | 2021 | 1905 | 2000 | 0.99 | 95 | 2 | 1.35 | 0 | 1.00 |
| `18O_p_a_thm` | 14688 | 703 | 714 | 657 | 0.93 | 164 | 3 | 1.74 | 0 | 1.61 |
| `6Li_d` | 3162 | 3162 | 1182 | 1221 | 0.39 | 0 | 2 | 1.15 | 0 | 1.16 |
| `7Li_p_a` | 6807 | 4761 | 3415 | 3577 | 0.75 | 738 | 3 | 1.34 | 0 | 1.03 |
| `beam_profile_kernel` | 82264 | 3086 | 3161 | 3199 | 1.04 | 190 | 7 | 1.61 | 0 | 1.00 |
| `hybrid_potential` | 111976 | 2471 | 2650 | 2472 | 1.00 | 2 | 2 | 1.62 | 0 | 1.00 |
| `layer_yield/models/fit` | 60367 | 3133 | 2175 | 2112 | 0.67 | 7 | 2 | 1.47 | 0 | 1.00 |
| `layer_yield` | 87634 | 4137 | 2762 | 2851 | 0.69 | 9 | 4 | 1.61 | 0 | 1.00 |
| `natural_neon` | 292742 | 56696 | 25313 | 21070 | 0.37 | 699 | 17 | 1.47 | 8 | 0.99 |
| `rectangular_resolution/models/fit` | 29144 | 3189 | 2280 | 2207 | 0.69 | 4 | 2 | 1.35 | 5 | 1.00 |
| `shift_sqrt_subpoints/models/const` | 36841 | 2089 | 2125 | 2059 | 0.99 | 25 | 4 | 1.23 | 0 | 1.00 |
| `shift_sqrt_subpoints/models/dense` | 56028 | 8004 | 2961 | 4576 | 0.57 | 0 | 2 | 1.57 | 0 | 1.56 |
| `shift_sqrt_subpoints/models/narrow_const` | 44212 | 2158 | 2192 | 2127 | 0.99 | 27 | 4 | 1.23 | 0 | 1.00 |
| `shift_sqrt_subpoints/models/narrow_sqrt` | 44212 | 2158 | 2192 | 2127 | 0.99 | 27 | 4 | 1.23 | 0 | 1.00 |
| `shift_sqrt_subpoints/models/noshift` | 36841 | 2089 | 2125 | 2059 | 0.99 | 25 | 4 | 1.23 | 0 | 1.00 |
| `shift_sqrt_subpoints/models/shiftfn` | 36841 | 2089 | 2125 | 2059 | 0.99 | 25 | 4 | 1.23 | 0 | 1.00 |
| `shift_sqrt_subpoints/models/sqrt` | 36841 | 2089 | 2125 | 2059 | 0.99 | 25 | 4 | 1.23 | 0 | 1.00 |
| `stopping_yield/models/fit` | 176270 | 5014 | 2331 | 2130 | 0.42 | 3 | 2 | 1.34 | 0 | 1.01 |
| `stopping_yield` | 199089 | 7295 | 2552 | 2175 | 0.30 | 3 | 2 | 1.60 | 0 | 1.01 |
| `beam_spread_ay` | 5686 | 2164 | 1191 | 541 | 0.25 | 117 | 4 | 1.34 | 0 | 1.15 |
| `thick_target_resonance` | 48237 | 2148 | 2197 | 2068 | 0.96 | 19 | 4 | 1.23 | 0 | 1.01 |
| `units_scales/models/yield_story` | 37372 | 1782 | 1830 | 1751 | 0.98 | 2 | 2 | 1.57 | 0 | 1.00 |
| `upgrade/T2/T2` | 24319 | 5442 | 2782 | 2917 | 0.54 | 513 | 3 | 1.80 | 0 | 1.36 |
| `upgrade/T2/T2_true` | 23281 | 5359 | 2792 | 2905 | 0.54 | 495 | 3 | 1.79 | 0 | 1.36 |

No project's mesh exceeds 1.2 × today's distinct energies (largest 1.04, `beam_profile_kernel`: its grids already
coincide on the anchored lattice, and the ladder adds 1.61 × the smooth nodes there). The ladder costs 1.15–1.80 × the
smooth nodes; the mesh still saves where data sets overlap (T2 0.54, `natural_neon` 0.37, the stopping and layer
projects 0.30–0.69, `beam_spread_ay` 0.25, whose fallback and window points have uniform grids today). The
supports with fewer nodes (`natural_neon` 8, `rectangular_resolution` 5) have ratio ≥ 0.99: one node, the accounting of
today's edge nodes against the mesh's outer nodes. The shift projects are planned at their unshifted anchors (the
set-up's grids of a shifted data set are offset by its shift, `GridConfig::resonanceOffset`): shifted folded points
keep their own nodes until branch 8. The over-coverage of 7Li_p_a (738), `natural_neon` (699) and T2 (513) is the
ladder's finer smooth step where the windows of today's points were coarser.

**The fold check** (`tests/upgrade/mesh_fold_check`, no engine): a Breit–Wigner (one level; or two, the second 3 widths
above, twice as wide, amplitude 0.7 e^{2i}) folded with a Gaussian (σ = 10 keV, support ±5σ, 100 sub-points, p = 50,
m = 2) and with a rectangle [E0 − σ, E0] (50 sub-points, m = 20), 13 points E0 = E_r + k max(Γ, σ)/2, by the rule of
§2.4 on (a) each point's grid today and (b) the mesh planned for the 13 points together; reference: the same rule on
the union of both, every interval cut in 64. Largest relative error over the points; nodes distinct over the points.

| kernel | levels | Γ/σ | error today | error mesh | nodes today | nodes mesh |
|---|---|---|---|---|---|---|
| Gaussian | one | 0.01 | 2.04e-04 | 1.90e-04 | 610 | 562 |
| Gaussian | one | 0.03 | 2.61e-04 | 2.29e-04 | 564 | 516 |
| Gaussian | one | 0.1 | 3.87e-04 | 3.35e-04 | 518 | 472 |
| Gaussian | one | 0.3 | 4.99e-04 | 3.75e-04 | 472 | 426 |
| Gaussian | one | 1 | 3.50e-04 | 2.67e-04 | 392 | 362 |
| Gaussian | one | 3 | 8.43e-05 | 8.08e-05 | 690 | 490 |
| Gaussian | one | 10 | 5.62e-05 | 5.36e-05 | 874 | 719 |
| Gaussian | one | 30 | 7.25e-06 | 6.91e-06 | 1313 | 1355 |
| Gaussian | one | 100 | 6.65e-07 | 6.34e-07 | 1313 | 1365 |
| Gaussian | two | 0.01 | 9.30e-05 | 7.57e-05 | 715 | 749 |
| Gaussian | two | 0.03 | 1.35e-04 | 1.11e-04 | 674 | 660 |
| Gaussian | two | 0.1 | 2.45e-04 | 2.31e-04 | 624 | 582 |
| Gaussian | two | 0.3 | 3.47e-04 | 2.55e-04 | 566 | 533 |
| Gaussian | two | 1 | 3.85e-04 | 2.78e-04 | 482 | 496 |
| Gaussian | two | 3 | 1.04e-04 | 8.84e-05 | 895 | 803 |
| Gaussian | two | 10 | 5.13e-05 | 4.89e-05 | 1308 | 1333 |
| Gaussian | two | 30 | 6.63e-06 | 6.33e-06 | 1313 | 1356 |
| Gaussian | two | 100 | 6.09e-07 | 5.81e-07 | 1313 | 1365 |
| rectangle | one | 0.01 | 3.85e-04 | 1.43e-04 | 2402 | 2543 |
| rectangle | one | 0.03 | 1.62e-04 | 6.21e-05 | 2336 | 2471 |
| rectangle | one | 0.1 | 3.51e-05 | 1.31e-05 | 2172 | 2253 |
| rectangle | one | 0.3 | 3.05e-05 | 3.06e-05 | 1174 | 1160 |
| rectangle | one | 1 | 5.62e-05 | 3.20e-05 | 816 | 956 |
| rectangle | one | 3 | 1.61e-05 | 6.00e-06 | 663 | 1091 |
| rectangle | one | 10 | 2.50e-06 | 9.31e-07 | 663 | 1089 |
| rectangle | one | 30 | 2.94e-07 | 1.10e-07 | 663 | 1089 |
| rectangle | one | 100 | 2.66e-08 | 9.93e-09 | 663 | 1079 |
| rectangle | two | 0.01 | 4.26e-04 | 1.58e-04 | 3344 | 3489 |
| rectangle | two | 0.03 | 6.42e-05 | 3.16e-05 | 3235 | 3350 |
| rectangle | two | 0.1 | 2.97e-05 | 2.64e-05 | 2714 | 2717 |
| rectangle | two | 0.3 | 3.21e-05 | 3.24e-05 | 1174 | 1160 |
| rectangle | two | 1 | 4.22e-05 | 2.40e-05 | 1356 | 1774 |
| rectangle | two | 3 | 1.37e-05 | 5.08e-06 | 663 | 1090 |
| rectangle | two | 10 | 2.16e-06 | 8.05e-07 | 663 | 1089 |
| rectangle | two | 30 | 2.65e-07 | 9.86e-08 | 663 | 1089 |
| rectangle | two | 100 | 2.43e-08 | 9.05e-09 | 663 | 1079 |

The mesh's error is not larger than today's in 34 of 36 cases. The two others (rectangle, Γ/σ = 0.3, one and two
levels: 3.06 against 3.05 × 10⁻⁵ and 3.24 against 3.21 × 10⁻⁵) come from the edges: there the core lattice covers the
whole window, so both grids have the same interior nodes, and today evaluates σ at the support's edges while the mesh
interpolates the clipped edge intervals from the outer nodes; with the edges added to the mesh (`mesh_fold_check
--with-edges`) the errors are equal to the last digit.

**What the engine will hand the planner** (milestone 2): the supports from `WorkingCopy::SetUpTargetEffects`
(`src/TargetSetup.cpp`: `azure2::experiment::EffectSupport` of the effect's kernels, c.m. of the entrance pair, moved to
E_x as `AMatrixFunc::InEnergy` moves a unit's energy, THM by its kinematics); the settings from the target effect
(`NumSubPoints`, `GetResonanceWidthMultiplier`, `GetPointsPerWidth`, times `refineQuadrature`; recorded today per point
in `Unit::SubGridSpec`, `MakeSubGridSpec`); the anchors per nucleus from `AdaptiveIntegrationGrid::Anchors` with the frame
shift −(S + E_x) of a pair of that nucleus, at set-up from the input widths and in the hand-over from the observed
parameters of the current values (as `WorkingCopy::ReplaceSubPointGrids` builds them); the tail constants. The hand-over
needs from locality: `MeshChangedRegion` of the anchors before and after, the nodes inside it re-placed into the
overflow table, the kernel rows of the points whose support meets it rebuilt.

**Open, for the director or the PI.**
- The support's edges add no node: the edge interval is interpolated from a node outside the support. For a support that
  ends at a physical floor (a thick target at 1 keV, THM data below the entrance threshold) the outer node lies beyond
  the floor; milestone 2 needs either the edge as an exact node there or a rule for that node. It also moves the error of
  edge intervals by about 1 % of itself (above).
- Anchors are quantized in E_x, not in each entrance pair's c.m. frame as today: one lattice per nucleus. Numbers move by
  the quantization (class "quadrature" of §7.1).
- The ladder of powers of two costs up to 1.8 × the smooth nodes. A finer ladder (two nested families, 2^k and 3·2^k)
  would halve that, at the price of transitions between families; not needed while the mesh stays ≤ 1.04 × today.
- `MeshChangedRegion` widens by twice the largest ladder step of the nucleus; with a thick target whose smooth step is
  tens of keV the region re-placed after an anchor change is that much wider than the anchor's own reach.

### 2.8a Nodes kept off levels too narrow for a lattice (2026-12-27)

A level whose widths are all at or below 1e-6 eV has no anchor, so no lattice, and its resonance is a spike that no
node resolves. That is right as long as no node meets it: its contribution to a fold is of the order of its width.
But the ladders' nodes are multiples of a power of two, and a level entered at a binary-round energy (13.5, 19.25 MeV)
sat exactly on one. At E = E_lambda the level's term is its peak whatever the width, and the quadrature weighed that
value with the node's whole interval: on `tests/beam_spread_ay` a 1- level of 1e-9 eV at 19.25 MeV moved chi2 from
3760.95 to 3761.14, the same level at 19.2501 MeV not at all.

`MeshAnchorsOf` now also passes these levels to the planner, as anchors without a particle width
(`AdaptiveIntegrationGrid::NarrowLevels`), and `PlanMesh` moves every node within `kMeshAvoidReach` = 1e-9 MeV of one
to that distance from it, away from the level (at 1e-9 MeV from a level 1e-12 MeV wide the term is 2.5e-7 of its
peak). Not moved: a node whose neighbour is nearer than twice the reach, the first and last node of a plan, and the
nodes a support names itself (a hard edge, the single node of a support narrower than `MeshZeroWidth()`). A level is
passed only when it lies within the reach of a multiple of 2^-24 MeV (`MeshNarrowAnchor`), the only places a ladder
of that step or coarser has nodes, so a fitted energy elsewhere leaves the anchor list and the plan as they were; a
ladder finer than 2^-24 MeV is not covered. `MeshChangedRegion` gives such an anchor twice the reach on each side.
Tests: `NarrowLevels` in `tests/upgrade/mesh_planner_test.cpp`, `tests/narrow_level_node`.

## 3. Observables on the grid and the kernels

### 3.1 The three lines, concretely

```
O_n,r,q(θ)   = observable q of reaction r = (entrance α, exit α′) at grid energy E_n
m_i(θ, ν)    = c_i(ν) + Σ_n Σ_q K_i,(n,q)(ν) · O_n,r(i),q(θ)        (affine: c_i is |f_C|² for elastic data, else 0)
data term    = (m_i/J_i(ν) − n_k y_i^lab) / (n_k δy_i^lab)           (lab data, §4; c.m. data: J_i = 1)
```

The expression nodes of Phase 4 (`Sum`, `Ratio`, `Scale`, `Weighted`, `Transform`) stay above the kernels: they
combine the folded leaves of one point and are not energy kernels.

### 3.2 Observables (one value per grid energy and reaction)

| observable O_n | formula (energies c.m., σ in b) | replaces |
|---|---|---|
| integrated σ_r | (π/k_α²) Σ_J g_J Σ_{c∈α, c′∈α′} \|T^J_{cc′}\|², T from U and, for capture, the internal and external amplitudes | `GenMatrixFunc::CalculateBareCrossSection` (integrated branch), per unit |
| Legendre coefficients B_L,r | dσ/dΩ(θ) = Σ_{L≤L_max} B_L P_L(cos θ) (+ the Coulomb terms below for elastic); B_L from the pathway table's coupling coefficients | the angular sums of `CalculateBareCrossSection` (KL groups, interferences) and the per-unit `Unit::CalcLegendreP` (P_L moves to the kernel row) |
| nuclear partial amplitudes, elastic | A_{l s J}(E_n) = (U^J − 1) e^{2iω_l} / (2ik) per (l, s, J), complex; dσ/dΩ = \|f_C\|² + 2 Re Σ f_C*(θ) A P_l + Σ B_L^NN P_L | `Unit::CalcCoulombAmplitude`, `GenMatrixFunc::BuildCoulombInterference` |
| A_y numerator N_L | A_y dσ/dΩ = Σ_L N_L P_L¹(cos θ); the fold of A_y is (K·N)/(K·σ), as today's σ-weighted fold | `GenMatrixFunc::CalculateAmplitudeMatrix`, `PolarizationFunc`, `CalculateCaptureAnalyzingPower` |
| phase shifts δ_{Jls} | from U^J (eigenphase or diagonal, as the data set states); never folded | the phase-shift branch of `CalculateBareCrossSection` |
| total σ (optical theorem) | (2π/k²) Σ_J g_J Σ (1 − Re U_cc) | the total branch |
| β-delayed spectrum | f_β(Q − E) P_c(E) \|Σ_λ …\|² at E_n of the exit pair | the PType-20 branch of `CalculateBareCrossSection` |
| external capture | unit radial amplitudes per final state and multipole at E_n (`ECTable` already tabulates per term and energy), scaled by the ANC or γ in the evaluation | `Unit::CalculateECAmplitudes`, `GetECAmplitudeWithShift`, `ECAmplitudeCache` (per unit, interpolated when shifted) |
| THM σ_HOES | `THM.md` §1 at E_n, with the vertex tables per stage | `THMMatrixFunc::CalculateTHMCrossSection` per unit |

∂O/∂θ is today's adjoint (`AMatrixFunc::PointTBar`, `TBarAdjoint`, `LevelMatrixAdjoint`), taken once per (E_n, r)
with the cotangents of all points summed first (§8, gradient branch).

### 3.3 Kernels

Each kernel is a function of the node energies, the point's parameters and its own nuisances that returns the
weights w_in over the nodes of its support (the forward pass applies the same templated integrator to the node
values, so the arithmetic is today's; the weights are what the gradient reads — `TELinearForm` and
`Unit::TargetEffectWeights` already do this). Energies E c.m. of the entrance pair unless stated; ε the stopping
cross section per active nucleus (lab MeV cm²).

| kernel | formula | support | ∂ w / ∂(own parameter), analytic | replaces (`file:function`) |
|---|---|---|---|---|
| target layer / infinite / implanted | Y(E₀) = 10⁻²⁴ ∫_{E_out}^{E₀} ⟨σ⟩_g(E)/ε(E) dE, ⟨σ⟩_g a Gaussian average of width σ_eff² = σ_b² + σ_s²(E₀ − E); ∫_{E_out}^{E₀} dE/ε = N; thin target as average: Y/(10⁻²⁴ N) | [E_out − kσ_eff, E₀ + kσ_b] | ∂Y/∂N = 10⁻²⁴ ⟨σ⟩(E_out) (the back edge moves by −ε(E_out)); stopping scale s (ε → sε): ∂Y/∂s = (−Y + 10⁻²⁴ N ⟨σ⟩(E_out))/s; ∂/∂σ_b, ∂/∂c_strag from the Gaussian | `TargetFold.cpp: Unit::IntegrateKernelsImpl` (target branch), `GridQuadrature`, `TargetFallbackImpl`; `PointPass.cpp: Unit::CalculateThinTarget`; `TargetEffect.cpp: TargetThickness, MeanEnergyLoss, StragglingSigma, BohrStragglingSigma, GridExtent`; `TargetSetup.cpp: SetUpTargetEffects, AddTargetFallbackNodes`; `HandOver.cpp: FillDensitiesFromParams` (density by differences today) |
| Gaussian resolution | ∫ G(E − E₀; σ(E₀)) σ(E) dE / ∫ G dE over the support (normalised, as today) | E₀ ± r σ | ∂/∂E₀ (shift): w·(E − E₀)/σ² minus its mean; ∂/∂σ: w·((E − E₀)²/σ³ − 1/σ) minus its mean | `TargetFold.cpp` Gaussian branch; `TargetEffect::SigmaCM, GaussianKernel` |
| beam profile | Σ_i G W D σ / Σ_i G W (skewed Gaussians G, window W by erf, detailed balance D) | `BeamProfileSupport` | ∂/∂(shift of the window) from ∂W/∂a, ∂W/∂b (Gaussians) | `TargetFold.cpp` beam-profile branch; `TargetEffect::BeamProfileWeight` |
| UDR (time of flight) | w_i = ∫ R(τ) φ_i(τ) dτ, φ_i hat functions on the delay axis, Simpson exact | the table's τ range | no fitted parameter; ∂/∂E₀ through t(E₀) | `TargetFold.cpp` UDR branch; `TargetEffect::BuildUdrKernel, LoadUdrTable` |
| Doppler (free gas) | SAMMY free-gas kernel in √E, 4-point Gauss–Legendre pieces | `TargetEffect::DopplerWindow` | ∂/∂T exists (`Unit::DopplerTemperatureDerivative`) | `TargetFold.cpp: Unit::DopplerWeights` |
| rectangular resolution (branch 6, added by the recipe) | Y = (1/w) ∫_{E₀−w/2}^{E₀+w/2} σ dE, w lab × the pair's c.m./lab factor; format 3: `detector … energy_resolution rectangular width <w>` | [E₀ − w/2, E₀ + w/2] | ∂Y/∂w = [σ(E₀+w/2) + σ(E₀−w/2)]/(2w) − Y/w (`derivative`, tested; the fit takes central differences); w is a fit parameter (`width 14 keV fit`, kind `apparatus`, `apparatus_parameters.md`) | nothing: `experiment/src/KernelRectangular.cpp` |
| triangular resolution (drill of the apparatus-parameter recipe) | Y = ∫ t σ dE / ∫ t, t = 1 − \|E − E₀\|/h, h = f w/2 (w the base width, lab); format 3: `detector … energy_resolution triangular width <w> <unit> fixed\|fit …` | [E₀ − h, E₀ + h] | ∂Y/∂w = 2(R − Y)/w, R the rectangular average over the base (`derivative`, tested); w a fit parameter as the rectangular width | nothing: `experiment/src/KernelTriangular.cpp` |
| energy shift, folded data | the point's kernel centred at E₀(ν) = E + a + b√E + f(E; p) on fixed nodes | that kernel's | ∂w/∂ν = ∂w/∂E₀ · ∂E₀/∂ν | `ShiftFrames.cpp: Segment::UpdatePointEnergyWithShift` (rigid move of sub-points); `AZURECalc.cpp: FillShiftColumns` (central differences) |
| energy shift, unfolded data | exact node at E₀(ν) (§2.5); interpolated mode: linear or cubic weights | one node (or 2–4) | dO/dE · ∂E₀/∂ν | the same, and `WorkingCopy::FillEnergyShiftsFromParamsImpl` |
| detector attenuation Q_L, angular convolution | diagonal in L: row P_L(cos θ) Q_L | — | none fitted | `UnitLegendre.cpp: Unit::CalcLegendreP` (Q coefficients, `QTransformRule`) |
| electron screening | diagonal per node: f = exp(π η U_e / E) on σ before the fold | node | ∂f/∂U_e = (π η/E) f (exists) | `Unit::ScreeningFactor`, applied in `CalcEDependentValues` |
| THM fold | c.m. Gaussian, QF-window weights, OES S-fold (`THM.md` §2) | ±5σ | ∂/∂σ as Gaussian | the THM sub-point fold of `THMMatrixFunc` / `ThmNumerics` |
| SUM, RATIO, natural target, S factor, transmission | not energy kernels: expression nodes `Sum`, `Ratio`, `Weighted` (abundance, ∂ analytic), `Scaled`, `Transform` (Phase 4) | — | as in Phase 4 | nothing; they stay |

**Status (branch 6, `feature/upgrade-5-kernels`).** The kernels of the first five rows are rows of one table,
`Kernels()` in `experiment/src/Kernels.cpp` (`experiment/include/azure2/experiment/Kernels.h`): `target`
(`KernelTarget.cpp`: thin, thick, layer yield, with beam spread and straggling; the σ(Ē) fallback and the edge blend
it had are deleted, decision D3),
`gaussian`, `beam_profile`, `udr` (one file each) and the broadening `doppler` (`KernelDoppler.cpp`), each a fold
template on V = double (value) and V = `LinearForm` (the gradient's weights) and a support function (the interval the
set-up lays the grid over). `src/TargetFold.cpp` is deleted; the engine's fold is `FoldPoint` (`src/PointFold.cpp`):
it gathers the nodes and the point and makes one indirect call per point. Nodes and quadrature are unchanged, every
output is byte-identical. The derivative columns above are not yet written as kernel functions, except the
temperature derivative of `doppler` (`broadenDT`); a table kernel may carry `derivative` (∂/∂ its own parameter).

**Status (`feature/upgrade-5-apparatus-parameters`).** A table kernel's parameter whose row says `fittable` is a fit
parameter whenever the project writes it `fit` (the nuisance grammar the density and the stopping scale use): kind 12,
`apparatus`, one parameter per record and parameter, shared by every data set naming the record; its grid is laid out
at its layout value (`KernelParameters::layoutValues`); its derivative is central differences of the whole χ².  The
stopping scale is the first row of the same kind (`apparatus_parameters.md`).  No engine file names a kernel parameter.

**Cost of the weights (measured 2026-11-26, 11B+α on the shared mesh).** The weights are the kernel evaluated on
`LinearForm` (`azure2/experiment/LinearForm.h`). A form of at most two terms (an interpolated node value) lives in the
object; a larger one is a dense run of coefficients over a range of nodes, so a running sum over a window holds one
coefficient per node and an addition is one pass over the added form's run. As a list of terms appended to at every
addition, the sum of the target kernel with a beam spread or straggling held nodes × window terms (3e7 terms, 0.5 GB
per point at 3400 nodes), and the weights cost 9-11 times the forward fold; they now cost about 3.7 times it. The
Gaussian of `FoldTarget` and `FoldGaussian` is evaluated once per Gauss point (the quadrature asks for the numerator's
and the denominator's weight). The folds of a shifted data set at ±h (`RefoldShiftedSegments`, `src/ShiftedFold.cpp`)
run in one team over the points, as the folds of the point pass do. Full case, 4 threads: one gradient 132.6 s → 56.5 s,
one evaluation 6.68 s → 5.35 s, peak memory 5.67 GB → 2.18 GB, every output identical but two values in the 11th
digit. The kernel itself stays quadratic in the nodes of the support (`FOR_THE_OWNER.md` section 9).

The roadmap lists SUM, RATIO, natural targets and the S factor as kernel builders. They are already one table of
expression nodes with `value` and `backward`, tested alone; re-implementing them as kernels would write them twice.

### 3.4 The depth integral of the target kernel with a beam spread or straggling (2026-11-27)

**What it is.** With a beam spread σ_b or straggling σ_s the target kernel is a double integral (`FoldTarget`,
`experiment/src/KernelTarget.cpp`): over the depth, E_d from E₀ down to the back E₀ − T (or E_out), of ⟨σ⟩(E_d)/ε, where
⟨σ⟩(E_d) is the Gaussian average of width σ_eff(E_d) = √(σ_b² + σ_s(E₀ − E_d)²) about E_d over every node of the
shared mesh inside E_d ± 5σ_eff (`GridQuadrature`).  The outer integral is 2-point Gauss–Legendre on panels.  Until
2026-11-27 the panels were the node intervals of the mesh, so the kernel cost (depth nodes) × (window nodes), quadratic
in the node count: a mesh refined for a narrow resonance, shared by every data set of the nucleus, multiplied the
depth steps of every thick target with a spread (11B+α: a gradient call 12–17 times the old engine's).

**The rule** (R. J. deBoer's study, `perf/fold-depth-steps` 5fb9b360, made a setting): the panels of the depth integral
are its own.  A panel starts at a, the previous panel's end (the first at min(E₀, top node)); it is σ_eff(a)/K wide,
and it never ends above the next node below a: b = min(a − σ_eff(a)/K, E_next), clipped at the back of the target and at
the last node.  The Gaussian average is smooth in E_d on the scale of σ_eff whatever the mesh resolves, so K panels per
σ suffice; where σ_eff/K is shorter than the way to the next node (near the surface under pure straggling, σ_s → 0,
and wherever the mesh is coarser than σ/K) the panels are the node intervals.  Every panel passes at least one node,
so there are never more panels than node intervals; a NaN σ gives the node interval (and the depth's value the
interpolated one, as before).  The inner average is unchanged: every node of its window.  The forward fold
(`FoldTarget<double>`) and the gradient's weights (`FoldTarget<LinearForm>`, read by `FoldWeights`, the per-call weights
of `KeepFoldWeights` and the shift columns, `src/PointFold.cpp`) are one template: the panels are the same by
construction.  No cache depends on it: the mesh, the nodes and the external-capture amplitudes at them
(`WorkingCopy::ECSignature`) do not move; only the quadrature's weights do.

**The setting.** K = `Config::foldDepthSteps`, carried to the kernel in `KernelParameters::depthStepsPerSigma`
(`TargetEffect::KernelParametersFor`): `--fold-depth-steps=K`, `AZURE_FOLD_DEPTH_STEPS` (a switch of kind numbers:
the option over the options file over the variable) and pyazr's `Session(fold_depth_steps=K)` (over the variable), a
whole number from 0 to 1000; anything else is refused (exit 2, `ValueError`).  **Default 8** (the PI, 2026-11-28,
after the tail measurements below; 4 was the first default, deBoer's proposal).  **K = 0 is the node intervals, bit for
bit the integral before.**  Not a `<config>` key (as `--refine-quadrature`; project_format3.md
§3.12 leaves open whether a number-changing switch becomes one).

**The tolerance** (the PI, 2026-11-27): at the default, any folded value within 10⁻⁵ (relative) of the node-interval
depth integral on the same mesh.  K = 4 met it on plateau values but not in far tails (below); K = 8 meets it everywhere
but at the one case the panels cannot help, a point at the 5σ cut of the beam Gaussian (below).

**Why 8 and not 4** (2026-11-28, the cases where a point moved by more than 1e-5 at K = 4; K against K = 0 on the
default mesh; "/max" the change over the data set's largest folded value; "mesh" the node-interval integral's own error
at that point, K = 0 on the default mesh against a refined mesh):

| case, worst point (its value / the set's maximum) | K = 2 | K = 4 | K = 8 | K = 16 | /max at K = 8 | mesh |
|---|---|---|---|---|---|---|
| T3's 7Li(p,n) 3 keV above its threshold, 20 keV layer, 2 keV spread (3.7e-5) | 6.1e-4 | 3.5e-4 | 4.2e-7 | 1.8e-7 | 6e-7 (worst of the file) | 3.7e-2 (refine 4) |
| same, worst at K = 8 (0.10, just above threshold) | — | ~1e-5 | 5.8e-6 | 3.0e-6 | 6.1e-7 | — |
| 11B+α project, its worst point at K = 4 (3.8e-6) | 2.5e-5 | 3.6e-6 | 3.6e-7 | 2.3e-8 | 1e-12 | 3.4e-7 (refine 2) |
| `shift_true_energy/models/fit`, 7 keV below the resonance (3.2e-3) | 6.8e-5 | 1.3e-4 | 9.9e-5 | 5.5e-5 | 3.2e-7 | 5.7e-3 (refine 4) |

At the threshold a panel σ/K wide spans the kink of the cross section (zero below, rising above): K = 2 and 4 are
erratic there, at K = 8 the panels pass it and the error drops 800 times.  For the 11B+α tail the panel error falls
as the 4th power and at K = 8 equals the mesh's own error at that point.  **The one case that does not converge in K**
is `shift_true_energy/models/fit`: its beam spread, 1.5 keV lab (1.41 keV c.m.), is cut at 5σ = 7.0 keV, and the point
lies 7.1 keV below the resonance, so as the depth changes the edge of the Gaussian's window sweeps across the
resonance and the depth integrand has a jump there; 2-point Gauss-Legendre over a jump converges slowly whatever the
panels.  It stays near 1e-4 of the point's value at every K (0.002 of its data σ), 50 times below the node-interval
integral's own error there.  It is a limit of the 5σ cut of the beam Gaussian (`kConvolutionRange`), not of the panels;
removing it would mean widening the cut or ending a panel where the window's edge meets a node, a choice left to the
PI.

The tree at K = 8 (`tools/runall.sh`, three bases): 15 files per basis move against 00b70e5c, in the projects that move
at K = 4: `shift_true_energy/models` fit 9.9e-5 (above), kernel_gauss 3.9e-7, identity, shifted, twins 1.5e-6 (at a
point 4e7 times below its maximum), `upgrade/T2` 1.3e-7, T2_true 3.5e-7, `units_scales/models/yield_story` 2.4e-8;
`ctest -LE slow` (423) and `tests/run_tests.sh` (190) pass with the default overridden to 8, and the 27 regression
chiSquared.out files are byte-identical to 00b70e5c.  Cost against K = 4 (11B+α, 4 threads): gradient call 18.8 s
against 18.6 s, evaluation 0.83 s against 0.73 s; the node intervals took 32.3 s and 3.7 s.

**Measured** (2026-11-27, `feature/upgrade-fold`, 4 threads; the largest relative difference of any folded value of
the project, K against K = 0 on the same mesh; in brackets the largest absolute difference over the largest folded
value of its file).

| case | mesh | K = 1 | K = 2 | K = 4 | K = 8 | K = 16 |
|---|---|---|---|---|---|---|
| 11B+α project (4487 points, 246 free parameters) | default | 1.3e-4 | 2.5e-5 | 3.6e-6 [9.5e-9] | 5.1e-7 | 2.6e-7 |
| same | refine 2 | — | 2.5e-5 | 3.7e-6 | 4.4e-7 | — |
| a reduced 11B+α case (87 points) | default | 1.0e-4 | 6.6e-6 | 5.6e-7 | 2.7e-7 | 1.2e-7 |
| same | refine 4 | 1.1e-4 | 1.1e-5 | 7.1e-7 | 4.5e-7 | 2.1e-7 |
| `thick_target_resonance` + 0.1 keV spread + c_s 0.8 keV^1/2, 141 points 260-330 keV | default | 1.4e-4 | 1.2e-5 | 8.6e-7 | 6.8e-8 | 3.7e-8 |
| same | refine 4 | 1.4e-4 | 1.2e-5 | 8.5e-7 | 5.6e-8 | 3.6e-9 |
| same, 2 keV spread | default | 4.3e-4 | 3.1e-5 | 2.1e-6 | 1.3e-7 | 1.8e-8 |
| same, Bohr straggling | default | 1.0e-4 | 8.7e-6 | 6.3e-7 | 6.5e-8 | 3.0e-8 |
| same, infinite target (to 1 keV) | default | 1.4e-4 | 1.2e-5 | 8.6e-7 | 6.1e-8 | 3.0e-8 |
| T3's 7Li(p,n) through its threshold, 20 keV layer, 2 keV spread | default | 7.0e-4 [2.6e-6] | 6.1e-4 [2.2e-6] | 3.5e-4 [1.1e-6] | 5.8e-6 [7.0e-7] | 3.0e-6 [3.7e-7] |
| `beam_spread_ay` A_y + a 20 keV layer, 30 keV spread | default | 1.4e-5 | 3.2e-6 | 2.1e-7 | 1.5e-8 | 5.5e-10 |

Read: the difference falls by about 14 per doubling of K on the default mesh and by 15-16 on a refined one (4th order,
the error of 2-point Gauss-Legendre on panels of a smooth integrand), until it reaches the node-interval integral's own
error (a few 1e-8 to 2.6e-7 at K = 16: K = 0 is not the limit).  **At K = 4 every plateau value is within 1e-5; the
largest relative differences above 1e-5 are on points whose folded value is 300-6000 times below the largest value of
their data set** (the onset of a thick-target yield, the first keV above a threshold): there the integrand is a far
Gaussian tail and the relative error of the panels grows; measured against the largest value of the file they are
1e-6 or less.  Of the projects of `tests/` run by `tools/runall.sh` (calculate with data, three bases, 1087 files per
basis) 17 files per basis move at K = 4: `shift_true_energy/models` (fit 1.3e-4 relative at a point 300 times below the
plateau, 4.2e-7 of the plateau; kernel_gauss 9.1e-6; identity, shifted, twins 2.8e-6), `upgrade/T2` (2.5e-7, T2_true
1.4e-6), `units_scales/models/yield_story` (5.9e-8); none of the 27 regression projects of `tests/run_tests.sh`.  With
K = 0 the 3225 files are identical to the engine before (byte for byte, run.log left out).

Smoothness at K = 4 against K = 0 (the same scans, `thick_target_resonance` with spread and straggling; third
differences over second differences of 21 values of the total χ²): the areal density as a fit parameter (±2 %)
1.07e-2 at both; the stopping scale (±2 %) 1.07e-2 at both; the energy shift of `pyazr_shift_fold_smooth`'s model
with a 0.5 keV spread and c_s 0.8 keV^1/2 added (21 shifts over 0.2 keV) 7.0e-3 at both (the test's bound is 5e-2).

Cost (11B+α, 4 threads, `AZURE_GRAD_TIMING=1`, the 3-call gradient fit of deBoer's PR): node intervals 32.3 s per
gradient call and 3.7 s per evaluation (the target-effect weights 23.1 s thread-summed per call); K = 2: 18.2 s /
0.69 s; K = 4: 18.6 s / 0.73 s (weights 0.88 s); K = 8: 18.8 s / 0.83 s; peak memory 2.15 GB at every K.  The total χ²
after the fit: 9447.57473555 at K = 0 (as before), 9447.57467154 at K = 4 (6.8e-9 relative).  What is left of the
gradient call at K = 4 is the adjoint rows (12.3 s) and the shift columns (5.9 s), not the fold.

Fits to convergence (MIGRAD, analytic gradient, the reduced 11B+α case, 123 free parameters) end at different points
whatever K: 36.945 at K = 0 (26914 calls), 37.168 at K = 2, 37.252 at K = 8 (952 calls), and a restart at K = 0 from
the K = 8 end point goes on to 37.108; at K = 4 one run stopped at a trial step whose energy shift asked the mesh planner
for 4.9e8 nodes (`kMeshNodeBudget`).  The χ² at one vector differs by 3e-8 between K = 0, 4 and 8 and the gradient
check (`AZURE_GRAD_CHECK`, 40 parameters) agrees as well at K = 4 as at K = 0: the scatter is the fit's (a flat valley,
99 of 123 first steps bounded), not the panels'; an evaluation-level comparison is the one that tells.

**The jump of `--refine-quadrature=32` on `tests/convolution_unify`** (deBoer: K = 32 differs from K = 16 by 5.6e-4 and
runs 7 times faster).  The models' levels have widths of 0.2-0.6 eV; their core lattice at 50 points per width times
32 has a pitch of 1.25e-10 MeV.  The node-interval depth loop skipped every interval with half-width below 1e-10 MeV
(a guard meant for empty intervals): at K = 32 the whole core of the 3.5 MeV resonances dropped out of the depth
integral, 20 of 1001 points of `tgt_straggle` came out 5.6e-4 low and the dense core no longer cost anything.  The
panels of K = 4 were not affected (a panel passes the core whole).  Fixed (only an empty panel is skipped); a unit case
with 2000 intervals of 1e-10 MeV in the target (`FineCore`, kernels_test.cpp) folds a constant to itself at K = 0
and 4, and fails with the old guard.  After the fix `tgt_straggle` at K = 0: refine 32 against 16 1.0e-10 (was
5.6e-4), 911 s against 224 s (quadratic again, was 33 s); refine 32 at K = 0 against K = 4 2.4e-11.  Every file of the
tree at K = 0 is unchanged by the fix.  The quadrature of
`GridQuadrature` (`KernelQuadrature.h`) keeps its own guard, half-width below 1e-12 MeV: reached at a pitch below 2e-12
MeV, which no project has (it would need 0.2 eV at 1e5 points per width); it is listed as open.

## 4. Lab data with a fitted shift: the comparison in the frame of the data (M3 (b))

### 4.1 The rule

For a measurement whose values are lab differential (or any quantity that carries a lab → c.m. factor), with
J_i(ν) = dΩ_lab/dΩ_c.m. at the shifted energy E_0,i(ν) and the c.m. angle θ_c.m.,i(ν) of the lab angle there:

```
model in the lab:   m_i^lab(θ, ν) = m_i^c.m.(θ, ν) / J_i(ν)        (m^c.m. evaluated at E_0,i(ν), θ_c.m.,i(ν))
residual:           r_i = (m_i^lab − n y_i^lab) / (n δy_i^lab)        y^lab, δy^lab as read, never changed
χ² term:            Σ r_i²  or  rᵀ M⁻¹ r with a covariance (pulls whitened, as today)
```

### 4.2 What it moves: nothing but rounding (measured on the code, an identity)

Today `experiment::ConvertRow` (`experiment/src/Frames.cpp` 303–309, 343–345) multiplies **both** the value and the
error by the same J_i(ν): y^c.m. = J y^lab, δy^c.m. = J δy^lab; the residual is
`DataResidual(model, y^c.m., δy^c.m., n)` = (m − n y^c.m.)/(n δy^c.m.) (`include/ModelPass.h` 81,
`src/ModelPass.cpp` 362). Then

```
(m − n J y^lab) / (n J δy^lab) = (m/J − n y^lab) / (n δy^lab)
```

exactly: the pull of every point is the same in both frames. The weight 1/δy^c.m.(ν) does move with ν, but the datum
moves with it in the same ratio, so the χ² is not a model choice that differs between the frames. The covariance
terms work on pulls, and the relvector model is frozen in lab units (`DataCovariance.cpp` 269: m = y^lab + δy^lab r =
m^c.m./(n J)), so they are invariant too. The analytic gradient with respect to θ is invariant (J does not depend on
θ); the shift columns are central differences of the same residual (`FillShiftColumns`). SUM leaves are brought to the
base's frame by J_base/J_k (`Scale`) and RATIO data are dimensionless: in the lab, m/J_base = Σ f_k/J_k for both.

So M3 (b) moves **no χ² and no fit beyond floating-point rounding**: the two expressions differ by a few ulp per
residual (one product and one division in another order). Fits can end at different last digits through MIGRAD's
path; a calculation's outputs differ by ≤ 10⁻¹⁴ relative (inferred bound; the branch measures it). The projects
concerned are those with an active shift (fixed non-zero, free, group, √E or function) on lab-differential data:
by a search of the tree at least `tests/data_covariance/{dense,diag,fit,plain,rel}.azr`, `tests/angle_mapping`,
`tests/upgrade/T2` (segments 2 and 3), plus any old-format project with `shift`/`sqrtshift`/`shiftfn` on isDiff 1
data; the branch lists them from `--describe`.

What M3 (b) does change: the per-ν data frame loses y^c.m. and δy^c.m. (`FrameRow::yCM, dyCM`; `Segment::CMValue,
CMError`), the residual has one form for every data set, the written c.m. data columns become a display computed
as J·y^lab, and the lab-frame fold of §4.3 becomes expressible.

### 4.2a Status (branch `feature/upgrade-5-lab-frame`, 2026-11-11): done, and measured

The frame of a row holds kinematics only (`FrameRow`: E, θ_c.m., J); y and δy stay as read in the `Measurement`.
Every comparison is `DataResidual(f, J, y, δy, n)` = (f/J − n y)/(n δy) (`include/ModelPass.h`): the objective,
the per-segment χ², the profiled norms, the least-squares rows and their norm columns, both analytic gradients (the
model cotangent carries 1/J), the covariance pulls, the shift columns and the THM profiles.  The c.m. data columns
of the writers and of the API are J y and J δy, computed where they are read (byte-identical to before).
Measured against the same tree with the c.m. comparison (the branch's first commit, itself identical to the base):
- Projects that can move: those with a row whose J ≠ 1 (a probe of every project that loads without generated
  files): 13N, angle_mapping, channel_space, hybrid_potential, spin_orbit_potential, identical_entrance_reaction
  (c12c12, dd_pt), relativistic (he5_ang, li7pn_ang, pa_ang, each with _rel, li7pn_edge), sum_lab_frame (plain_data,
  sum_data, sum_free), T1, T1_start, T2, T2_true, T3, T3_start (`tools/classify.py` `LAB_FRAME_PROJECTS`).  Every
  other project: identical in three bases.
- Calculations (all projects × 3 bases, `tools/cls.sh`): every output file identical as printed, except
  `sum_lab_frame/models/sum_data` and `sum_free`, whose χ² is 3.99 × 10⁻¹⁷ (data equal to the model: χ² is rounding
  noise) and moves by 1–2 × 10⁻⁶ of itself, 7 × 10⁻²³ absolute.
- Model values: bit-identical (the model does not depend on the frame of the comparison).
- Per-point pulls, measured against the natural rounding scale ε (|f/J| + n|y|)/(n δy) of the two forms: at most
  1.3 ε (limit of §4.4: 8 ulp).  Relative to the pull itself the change is up to 2.7 × 10⁻¹² (T1) and 1.2 × 10⁻² for
  the pulls of 10⁻⁹ of `sum_lab_frame`: a pull that is a difference of two nearly equal numbers has no relative
  precision in either form.
- χ² at the start: ≤ 2 × 10⁻¹⁵ relative, except the 3.99 × 10⁻¹⁷ of `sum_lab_frame` (1.8 × 10⁻⁶).  χ² at the end
  point of the reference fit (restart from its `param.sav`): ≤ 2.5 × 10⁻¹⁵, except `sum_lab_frame/sum_free`
  (2 × 10⁻⁹ of 4 × 10⁻¹⁷).
- Fits at their ends (1 thread, Brune; MIGRAD unless named): end points move by rounding through MIGRAD's path, up to
  9 × 10⁻⁶ relative in a parameter (angle_mapping, a width), χ² up to 4.3 × 10⁻⁹ (spin_orbit_potential); the
  `--use-lm` fit of T2 is byte-identical.

### 4.3 A real difference it makes possible (decision D5)

Today a folded lab-differential point is folded at a fixed θ_c.m. (the point's) and compared through J at the point's
energy; physically, at a fixed lab angle both θ_c.m.(E) and J(E) vary across the fold window. In the lab frame the
kernel row can carry them per node: m_i^lab = Σ_n w_in Σ_L B_L(E_n) P_L(cos θ_c.m.(E_n; θ_lab)) / J(E_n; θ_lab).
This moves numbers by an amount of order ½ (Δ_window)² |d² ln(J P)/dE²| (inferred, small for keV windows; measured
when implemented).

**Status (2026-11-12, observables branch, milestone 4): done, measured.**  A point whose data are given at a lab angle
(`experiment::AngleIsLab`: lab-frame differential data with a particle or photon exit) reads its slots through a row
set keyed by the lab angle (`include/RowSet.h`, `WorkingCopy::BuildRowSets`); the set holds θ_c.m.(E_n; θ_lab) and
J(E_n; θ_lab) per slot from `experiment::LabAngleAt` (the one conversion, `ConvertRow`, at the beam's lab energy of the
node), the contracted value of slot n is O_n(θ_c.m.,n)/J_n, and the point's model is J_i Σ_n w_n O_n/J_n
(`Unit::LabFoldFactor`), which its comparison divides by J_i.  A ratio's reference leaves (Rutherford, Mott, a table)
are folded the same way.  A shift no longer moves the angle of a folded point; readers of one lab angle at all energies
share one set (T2: 60 sets → 2).
- **Brute force** (`tests/lab_frame_fold`): 7Li(p,n) at 30° lab, a 300 keV rectangular resolution at 2.3 MeV, against
  Simpson on 301 unfolded points: 2.2 × 10⁻⁵ (the fold's quadrature, second order: 3.6 × 10⁻⁴, 2.2 × 10⁻⁵,
  1.4 × 10⁻⁶ at 50, 200, 800 points); with the angle frozen at the nominal energy 2.2 × 10⁻².
- **What moves** (whole tree, Brune, against `tab-obs3`; quick set and the lab-frame projects in three bases): T2 only
  (s02 at 90°, s03 at 150° lab, 2 keV beam spread, Δ = 5σ = 9.4 keV c.m.): model values by at most 2.56 × 10⁻⁵
  (150°, E_c.m. 0.234 MeV; the datum's error there 4.9 × 10⁻²), χ² by 1.9 × 10⁻⁵.  Elastic data (hybrid_potential,
  angle_mapping, target_density) move by rounding only: their θ_c.m.(θ_lab) and J do not depend on the energy without
  relativistic kinematics.
- **The estimate, with both terms** (the director, 2026-11-12, replacing the one-term form above).  For a symmetric
  kernel of variance s² about E_i and f(E) = W_{E_i}(θ_c.m.(E))/J(E) (W the c.m. angular distribution at the point's
  energy), the relative move of the fold is
  `s² (ln σ)′ (ln f)′ + ½ s² f″/f`: the product of the slopes of the cross section and of the angular factor across
  the window, and the curvature of the angular factor.  The first term is the larger wherever σ changes across the
  window; ½Δ²|(ln f)″| alone was exceeded tenfold at 6 of T2's 60 points.  T2 (2 keV beam spread, s = 1.9 keV c.m.,
  Δ = 5s), the points that moved by more than 10⁻⁶ or past ten times the curvature term (all 60 rows and the script:
  `work/obs4/d5_estimate_T2.txt`, `work/obs4/scripts/d5_estimate.py`):

  | θ_lab | E_c.m. (MeV) | move | datum's error | ½Δ²\|(ln f)″\| | s²\|(ln σ)′(ln f)′\| | both terms, signed |
  |---|---|---|---|---|---|---|
  | 150° | 0.2343 | −2.56 × 10⁻⁵ | 4.9 × 10⁻² | 1.2 × 10⁻⁵ | 2.6 × 10⁻⁵ | −2.55 × 10⁻⁵ |
  | 150° | 0.2698 | −2.41 × 10⁻⁵ | 4.7 × 10⁻² | 1.0 × 10⁻⁵ | 2.4 × 10⁻⁵ | −2.40 × 10⁻⁵ |
  | 150° | 0.3053 | −1.66 × 10⁻⁵ | 5.0 × 10⁻² | 8.2 × 10⁻⁶ | 1.7 × 10⁻⁵ | −1.67 × 10⁻⁵ |
  | 150° | 0.3409 | 4.49 × 10⁻⁶ | 5.1 × 10⁻² | 6.9 × 10⁻⁶ | 4.1 × 10⁻⁶ | 4.37 × 10⁻⁶ |
  | 150° | 0.9807 | 2.75 × 10⁻⁶ | 4.3 × 10⁻² | 8.6 × 10⁻⁷ | 3.2 × 10⁻⁶ | 3.20 × 10⁻⁶ |
  | 150° | 1.1228 | −9.30 × 10⁻⁶ | 4.5 × 10⁻² | 8.1 × 10⁻⁷ | 1.2 × 10⁻⁵ | −1.23 × 10⁻⁵ |
  | 150° | 1.1584 | 3.48 × 10⁻⁶ | 4.3 × 10⁻² | 6.3 × 10⁻⁷ | 3.7 × 10⁻⁶ | 3.73 × 10⁻⁶ |
  | 90° | 0.2343 | −5.2 × 10⁻⁷ | 5.2 × 10⁻² | 4.4 × 10⁻⁸ | 5.6 × 10⁻⁷ | −5.5 × 10⁻⁷ |
  | 90° | 0.9096 | 2.7 × 10⁻⁶ | 3.8 × 10⁻² | 9.0 × 10⁻⁷ | 7.8 × 10⁻⁶ | −7.8 × 10⁻⁶ |
  | 90° | 0.9451 | −2.6 × 10⁻⁶ | 3.9 × 10⁻² | 2.7 × 10⁻⁷ | 4.8 × 10⁻⁶ | 4.8 × 10⁻⁶ |
  | 90° | 1.1228 | 3.3 × 10⁻⁷ | 4.4 × 10⁻² | 4.0 × 10⁻⁹ | 6.0 × 10⁻⁹ | −5.8 × 10⁻⁹ |

  At 150° both terms together give all 30 moves to 0.65–1.12 of their size.  The expansion fails where the cross
  section is not smooth on the window: at 90° near the 0.9 MeV resonance (0.80–1.12 MeV) the signed prediction has the
  wrong sign or a factor 2–50 off, for moves of at most 2.7 × 10⁻⁶ there.  Every move is below 1/1900 of the datum's
  error.  The brute-force test above is the direct check of the fold.
- An analysing power is given at c.m. angles only (format 3 refuses a lab angle), so D5's A_y path is not reached.

**No particle, and two c.m. angles (2026-11-25).** θ_cm(E_n; θ_lab) is not always one number. For a reaction with a
threshold, with g = v_cm / v_ejectile,cm (g² = a₁₃/a₂₄ of Marion–Young): below the threshold there is no ejectile;
for g > 1, just above it, the ejectile goes into the cone sin ψ ≤ 1/g and each ψ inside is reached by cos θ = −g sin²ψ
± cos ψ √(1 − g² sin²ψ), with J = |1 + g cos θ| / (1 + g² + 2 g cos θ)^{3/2}. The lab cross section the fold needs is
Σ_i σ_cm(θ_i)/J_i, zero where there is no angle. A cross section Σ_L B_L P_L is linear in its row, so the row set holds
one row per slot as before: a zero row with J = 1 where no particle reaches the angle, and P_L(cos θ₁) + (J₁/J₂)
P_L(cos θ₂) with J = J₁ inside the cone (`Unit::RowSetOver`, `experiment::LabBranchesAt`). At the edge of the cone J → 0,
an integrable peak in energy; J is held at 10⁻⁶. Before, such a slot was NaN and a fold that read it a failed point,
so a thick-target yield at a lab angle could not be computed for a reaction with a threshold. The point's own row
where a term has no particle stays in the lab (`FrameRow::noParticle`: θ_cm = θ_lab, J = 1, a common factor of model
and datum); `WorkingCopy::RefuseUnfoldedNoParticle` refuses it when the point is not folded, with the conversion's
message, as at load before. Not covered: relativistic kinematics, elastic scattering, analysing powers (one angle, as
before). `tests/lab_angle_threshold`; `tests/lab_frame_fold` case (d) is now a finite point.

### 4.4 The gate

Stated as: "every per-point pull of a calculation agrees with the reference to 8 ulp (relative 2 × 10⁻¹⁵); every
output number to 10⁻¹⁴ relative; every fit restarted from the reference fit's `param.sav` gives the reference χ² to
10⁻¹² relative at its first evaluation". Fits are not compared at their end points (their paths diverge by rounding).
Projects without lab-differential shifted data: bit-identical.

## 5. The yield of a layer of finite thickness

### 5.1 The record (format 3; `project_format3.md` §7, `data_kinds.md` §4.6)

```
target C13A
    kind           layer                                     # layer | infinite | implanted (profile) | sample | none
    active         13C                                       # the nucleus N counts
    composition    C 1                                       # stoichiometry (atoms per formula unit)
    areal_density  1.2e18 atoms/cm2 fit prior 1.2e18 15%     # N, active nuclei per cm^2
    stopping       evaluation scale 1 fit prior 1 4%         # or: formula "..." MeV*cm2/atom, or table "file" <units>
    straggling     bohr                                      # none | bohr | chu | yang | coefficient <c> keV^1/2
    phase          solid
dataset Y1
    quantity       yield 1/particle                          # or 1/uC (needs charge_state), counts/uC (efficiency)
    reaction       13C(p,g)14N
    target         C13A
    beam           B1                                        # spread sigma_b
    file           "data/y1.dat" columns E_lab value error
```

The quantity `yield` on `kind layer` was refused ("Phase 5 kernel", `project_format3.md` §7.2); branch 4 lifted the
refusal (status below §8). Units: E_lab (MeV), N (atoms cm⁻², active nuclei), ε (MeV cm² per active nucleus, lab), σ (b), Y
reactions per incident particle; per µC: Y × 10⁻⁶ C / (q e).

### 5.2 The formula, with the stopping module

```
Y(E₀) = 10⁻²⁴ ∫_{E_out}^{E₀} dE  ⟨σ⟩(E) / ε_eff(E)                    (lab E, σ at E_c.m. = E m_A/(m_a + m_A))
∫_{E_out}^{E₀} dE / ε_eff(E) = N                                       (E_out: the energy at the back of the layer)
⟨σ⟩(E) = ∫ G(E′ − E; σ_eff(E)) σ(E′) dE′ / ∫ G,   σ_eff² = σ_b² + σ_s²(E₀, E)
ε_eff = s · ε_compound(E) / x_active                                   (Bragg; s the stopping-scale nuisance)
σ_s²(x) = S(E(x))² ∫₀ˣ (dΩ²/dx′) / S(E(x′))² dx′                      (Tschalär propagation, Bohr/Chu/Yang dΩ²)
```

with the functions of `stopping/` (brief `AD_stopping_module_1.md`; names to follow that branch): ε(E) on a
`Material` and projectile; the energy after an areal density, E_out(E₀, N), and its inverse; their derivatives with
respect to the scale; the straggling σ_s with its propagation; the evaluation's relative uncertainty. The engine does
not integrate the range itself any more (`TargetEffect::TargetThickness`'s Newton–Simpson goes).

The quadrature is the target kernel of §3.3 on the grid nodes inside [E_out − kσ_eff, E₀ + kσ_b], with 1/ε
interpolated like σ (today's rule).

### 5.3 Limits (each a test)

- **Constant σ = σ₀** (any ε, no spread): Y = 10⁻²⁴ σ₀ N exactly, because ∫ dE/ε = N defines E_out. Detects an E_out
  inconsistent with the integrand's ε, a wrong 10⁻²⁴, a c.m./lab mix-up in ε.
- **Thin layer**, εN ≪ the scale of σ: Y → 10⁻²⁴ N σ(E₀ − Δ/2), Δ = E₀ − E_out; and the existing thin-target
  quantity is Y/(10⁻²⁴ N) (today's `σ` with a `layer` target, `data_kinds.md` eq. 2), computed by the same kernel.
- **Thick layer**, N → ∞ (E_out at the lower end of the grid): Y → today's thick-target yield (`kind infinite`) on the
  same grid, to the quadrature difference of the cut-off at the lowest node.
- **Isolated narrow resonance** (Breit–Wigner, ε, λ and partial widths constant across it): `data_kinds.md` eq. (7),
  Y = (λ_r² ωγ/(2π ε_r)) [arctan((E₀ − E_r)/(Γ/2)) − arctan((E₀ − Δ − E_r)/(Γ/2))] 10⁻²⁴, plateau λ_r² ωγ/(2ε_r).
- **Derivatives**: ∂Y/∂N = 10⁻²⁴ ⟨σ⟩(E_out) and ∂Y/∂s = (−Y + 10⁻²⁴ N ⟨σ⟩(E_out))/s against central differences;
  thin limit ∂Y/∂s → 0, thick limit ∂Y/∂s → −Y/s.
- **Per charge**: a ¹²C²⁺ beam gives half the yield per µC of ¹²C⁺.

The test project (`tests/layer_yield/`, synthetic, generator with the truth) holds one data set per limit.

## 6. How the stopping module is wired

### 6.1 What the target kernel calls

| need | `stopping/` function (as the AD brief specifies) | replaces |
|---|---|---|
| ε(E) per active nucleus | stopping cross section of the `Material` for the projectile, divided by the active atoms per formula unit, × 10⁻²¹ (eV/(10¹⁵ cm⁻²) → MeV cm²) | `TargetEffect::GetStoppingPowerEq()->Evaluate` (the user formula) |
| E_out(E₀, N) and N(E₀, E) | energy after an areal density; its inverse | `TargetEffect::TargetThickness` (Newton on Simpson) |
| ∂E_out/∂s, ∂E_out/∂N | derivatives with respect to the scale and N | finite differences of the density (`FillShiftColumns`, kind `Density`) |
| σ_s(E₀, E) | Bohr, Chu, Yang–O'Connor–Wang with Tschalär propagation; beam spread in quadrature | `TargetEffect::StragglingSigma` (c√ΔE), `BohrStragglingSigma` |
| mean energy loss | from E_out and the integrand | `TargetEffect::MeanEnergyLoss` |
| prior of the scale | the evaluation's relative uncertainty | — (new) |

### 6.2 The stopping-scale nuisance

One parameter s per (material, projectile species) of the project, multiplying ε_eff wherever that material is
crossed by that projectile; prior Gaussian with centre 1 and width the evaluation's stated relative uncertainty
(or the user's `prior` on the `stopping` field); fixed at 1 by default, fitted when the record says `fit`. It enters
the objective as one more prior term (`src/Objective.cpp`, the list of terms) and the parameter layout as a new kind
(`DataParameters.cpp`, `ParamIndexMap`). Its gradient: central differences of the whole χ² in branch 5 (as the
density); analytic through the kernel (§3.3) with the kernels branch. A user formula has no scale unless the record
gives one; an evaluation or a table has one, fixed at 1 unless the record says otherwise.

**Done in branch 5** (2026-11-11, `feature/upgrade-5-stopping-wire`): §6.1 for `evaluation` and `table` (formulas
unchanged: no output of a present project moves), §6.2, ERYA removed (§6.4 step 3). Not done: §6.4 step 2 (the old
integrators on the module's integrals). What calls what: `stopping.md` §14; the test with LunaSRIM's numbers:
`tests/stopping_yield`.

### 6.3 User formulas and ERYA

- **User formula** (`stopping formula "…" MeV*cm2/atom`): kept as an override, evaluated through `Equation` as today;
  the same kernel calls it in place of the evaluation. Every present project uses it, so the wiring changes no output.
- **User table** (`stopping table "file" <units>`): the module's tabulated override, with provenance.
- **ERYA is not called by the engine.** `external/erya` (with SRIM's `SRIM2013.xml`) is built under `USE_ERYA`
  (`CMakeLists.txt` 61, 375–388) and used only by `tests/reference/compound_stopping_reference_test.cpp`; the Qt GUI
  that used it is gone. No test project names it. Its removal is the CMake option, the directory and that test. The
  module's own stopping powers are SRIM-2013's since 2026-11-11 (ported from LunaSRIM, decision of the PI;
  `stopping.md`), and its tests compare them with LunaSRIM's values (`stopping/tests/data/srim_reference.csv`), so
  ERYA's SRIM file is no longer needed as a reference.

### 6.4 Order of removal

1. The kernel calls the module for `stopping evaluation` and `table`; the formula path stays (no output moves).
2. `TargetEffect::TargetThickness`, `MeanEnergyLoss`, `StragglingSigma`, `BohrStragglingSigma` call the module for
   formulas too (the module integrates any ε(E) it is given); the old integrators go. Outputs move by the difference
   of the two range integrations (Simpson-16 inside a Newton iteration stopped at 10⁻⁷ relative, against the module's
   adaptive quadrature; size inferred to be of that order, measured by the branch; class "quadrature").
3. ERYA, `USE_ERYA`, `SRIM2013.xml`, the reference test.

## 7. The gate of Phase 5

### 7.1 Classes of difference

Every changed number found by `tools/cls.sh` is put in one class; anything else is a failure to be explained.

| class | where allowed | criterion |
|---|---|---|
| **identical** | every project at every branch marked "bit-identical" in §8; at every branch, the projects that branch does not concern | `cls.sh`: identical |
| **rounding** | lab-frame comparison; gradient per energy | per-point pull to 8 ulp; output numbers ≤ 10⁻¹⁴ relative; fits: χ² at the reference `param.sav` ≤ 10⁻¹² relative |
| **quadrature** | the shared mesh; the shifted fold on fixed nodes; the range integration of the module | for each folded point, \|m_new − m_fine\| ≤ max(\|m_ref − m_fine\|, 10⁻¹⁰ \|m_ref\|), where m_fine is today's engine with every sub-point grid refined twofold (points per width ×2, base step ÷2, tail ratio ÷2): the new value must be at least as close to the converged value as today's |
| **physics** | a decision of §9 that changes a model (lab-frame fold per node, deleted windows / automatic tolerance) | listed per project with its size and the decision |

**The per-file rule for the shared mesh (decision of the director, 2026-11-12, to be shown to the PI).** The rule
above compares number by number; a mesh whose nodes lie elsewhere than today's, with an error of the same size, fails
it for about half the numbers by chance.  For the shared mesh a file is **quadrature** when its structure is the
reference's, no number that the refinement leaves unchanged has moved, and its largest relative distance to the fine
reference over its folded numbers, max |m_new − m_fine| / |m_fine| (m_ref ≠ m_fine), is not larger than **1.2 ×** the
same maximum of today's engine, **and** the root mean square of the same relative distances over all the file's folded
numbers, sqrt(mean (m_new − m_fine)² / m_fine²), is **not larger than 1.03 × today's**.  The 3 % is the resolution
of the comparison, not a tolerance for the engine: the k = 8 reference is itself 1/64 of today's distance from the
converged value, so the ratio of two distances to it is known to about 2/64.  Both are taken over every folded number
of the file, also those the new engine left in place.  Two further clauses, each a line of the tool: a file whose
largest new distance is at most **10⁻⁷** passes (both engines are converged there; 10⁻⁷ is the size by which the
Coulomb table moves a charged-channel number), and a project in the tool's table `NAMED` passes with its own factor
and is printed and counted as **named**, never as quadrature — two rows today: `hybrid_potential` (factor 1.25), for
the reason in the table below, and T2's `covariance.out` (factor 1.2, decision of the director, 2026-11-12): the
correlated χ² of the two lab-frame segments is dominated by one point (E 1.1228 MeV, pull +15) whose error shrank; the
old total was nearer the reference only because other points' errors cancelled part of it, and those shrank too (per
point the two segments are 3-4 times closer than before: largest 2.9e-4 / 3.0e-4 → 7.5e-5 / 1.2e-4).  Measured with a mesh that drops every other
node in the lower half of each point's range (13 folded projects of the quick set, Brune, against `tab-fine8` /
`tab-fine4`): the maximum alone fails 7 projects, the rms adds `13N`, `beam_profile_kernel`, `ratio_to_reference`
`folded` and `T2` (`T2_true` χ²); `thick_target_resonance` and `T2`'s own outputs pass both (the mesh there is finer
than today's grid by more than the dropped nodes cost).  With "no factor" on the rms (the first form of the rule) the engine
without the error failed in `13N` (rms 1.002 × and χ² 1.006 × today's: inside the resolution, hence the 3 %),
`layer_yield` `aa=3` (a fold exact to 3 × 10⁻⁸: 1.18 × and 1.44 ×, hence the 10⁻⁷ clause) and `hybrid_potential`
(1.21 ×).  A file above a bound is a failure to explain; the factors are not widened without a measured reason
written here.

`hybrid_potential`, the named project (measured by the agent, two rows re-run by the director; relative distance of
its 76 folded values to today's engine at k = 64, the largest and the rms agree to 0.3 %, the error has one sign):

| k | today's engine | shared mesh | mesh / today |
|---|---|---|---|
| 1 | 5.14 × 10⁻² | 6.17 × 10⁻² | 1.20 |
| 2 | 2.00 × 10⁻² | 1.71 × 10⁻² | 0.85 |
| 4 | 5.14 × 10⁻³ | 5.13 × 10⁻³ | 1.00 |
| 8 | 1.35 × 10⁻³ | 1.35 × 10⁻³ | 1.00 |
| 16 | 3.43 × 10⁻⁴ | 3.52 × 10⁻⁴ | 1.03 |

Both engines converge at second order to the same value; at the project's own settings both are 5–6 % from it (the
step is set by the resonance tails, 0.05 |E − E_r|; `points` has no effect: 10, 20, 40, 80 give the same bits), which
is before the asymptotic regime.  The finding for the owner is the 5 %, not the factor 1.2.  `tools/classify_quadrature.py` prints both classes per
file (the per-file one decides the summary and the exit status; the strict per-number count is printed beside it as
information) with the largest and rms distances of both engines.

**Measured on the merged engine** (director, 2026-11-12; whole tree, Brune basis, the shared mesh with shared sites
against the engine before the mesh; per project the largest value over its output files of the largest and of the rms
relative distance to the fine reference; `work/director/clsq_trial31.txt`).  Summary of the classifier: 577 files, 542
identical, 33 quadrature, 2 named, 0 failures (no-brune 550 / 517 / 31 / 2 / 0; use-park 577 / 542 / 33 / 2 / 0).

| project | largest, before | largest, mesh | rms, before | rms, mesh |
|---|---|---|---|---|
| `hybrid_potential` (named) | 5 × 10⁻² | 6 × 10⁻² | 5 × 10⁻² | 6 × 10⁻² |
| `ratio_to_reference`, folded | 1.1 × 10⁻² | 3.6 × 10⁻³ | 2.8 × 10⁻³ | 9.1 × 10⁻⁴ |
| T2 | 5.4 × 10⁻³ | 5.4 × 10⁻³ | 5.6 × 10⁻⁴ | 5.5 × 10⁻⁴ |
| `T2_true` | 4.8 × 10⁻³ | 4.8 × 10⁻³ | 5.3 × 10⁻⁴ | 5.2 × 10⁻⁴ |
| `stopping_yield`, fit | 4.2 × 10⁻³ | 2.0 × 10⁻³ | 8.2 × 10⁻⁴ | 3.8 × 10⁻⁴ |
| `thick_target_resonance` | 3.2 × 10⁻³ | 4.2 × 10⁻⁴ | 1.2 × 10⁻³ | 2.0 × 10⁻⁴ |
| `layer_yield`, fit | 2.1 × 10⁻³ | 9.9 × 10⁻⁴ | 9.6 × 10⁻⁴ | 4.4 × 10⁻⁴ |
| `shift_sqrt_subpoints`, unshifted | 1.3 × 10⁻³ | 6.7 × 10⁻⁴ | 6.2 × 10⁻⁴ | 3.4 × 10⁻⁴ |
| `layer_yield` | 8.5 × 10⁻⁴ | 4.9 × 10⁻⁴ | 2.0 × 10⁻⁴ | 8.3 × 10⁻⁵ |
| `natural_neon` | 7.8 × 10⁻⁴ | 2.9 × 10⁻⁴ | 1.1 × 10⁻⁴ | 5.1 × 10⁻⁵ |
| `beam_spread_ay` | 3.7 × 10⁻⁴ | 3.1 × 10⁻⁴ | 1.1 × 10⁻⁴ | 9.2 × 10⁻⁵ |
| `stopping_yield` | 2.6 × 10⁻⁴ | 1.1 × 10⁻⁴ | 1.1 × 10⁻⁴ | 5.6 × 10⁻⁵ |
| `rectangular_resolution`, fit | 1.4 × 10⁻⁴ | 5.3 × 10⁻⁵ | 5.4 × 10⁻⁵ | 2.6 × 10⁻⁵ |
| 13N | 1.4 × 10⁻⁴ | 1.4 × 10⁻⁴ | 3.5 × 10⁻⁵ | 3.5 × 10⁻⁵ |
| `beam_profile_kernel` | 8.5 × 10⁻⁵ | 4.7 × 10⁻⁵ | 3.5 × 10⁻⁵ | 2.1 × 10⁻⁵ |

The mesh is closer to the fine reference than the engine before it, or equal, in every project but the named one.
Where it gains most, two data sets or two segments fold over the same resonance and the mesh takes the finer of
their settings for both.  Fits (eight, 1 thread): the fitted parameters move by at most 0.14 of their fitted error
(`stopping_yield`, areal density, 7 × 10⁻⁵ relative) and, checked on that fit, towards the fit of the engine before
the mesh refined eightfold.

**The fine reference** is today's engine with k-fold refined grids (`AZURE_REFINE_QUADRATURE=k`): `tab-fine8` (k = 8)
wherever it has the file, `tab-fine4` (k = 4) otherwise (`beam_profile_kernel`, whose k = 8 run is too slow); the
classifier takes them as one argument, finest first (`tab-fine8,tab-fine4`), and prints the tag each file used.  The
error is of second order in k (measured by the director: today's default is about 64 times further from the converged
value than k = 8, k = 4 about 16 times), so k = 8 bounds the distance of today's engine to about 1.6 % of itself. A
number that k = 4 leaves unchanged to its last printed digit can still be folded (`natural_neon` `aa=2` line 723: k = 4
equal to today's, k = 8 one digit away): with k = 4 alone it counted as an unfolded number that moved.

### 7.2 What the director runs (minutes)

1. `tools/runall.sh` and `tools/cls.sh` against the reference tag, as today; on a bit-identical branch that is all.
2. On a quadrature branch, once per branch: a run of the *reference* engine with the refined grids (a flag the
   shared-mesh branch adds to the old code path in its first commit, before it replaces it: `--refine-quadrature=2`)
   gives the tag `tab-fine`; a script (`tools/classify_quadrature.py`, written by that branch) reads `tab-ref`,
   `tab-fine` and `tab-new` and classifies every changed number of a folded output by the criterion above. Unfolded
   projects (T1, T3, the shift projects without folds, 13N's unfolded data sets) must be **identical**.
3. Gradients = finite differences (`AZURE_GRAD_CHECK`) on T2, 13N and the layer-yield project; χ² smooth in a shift
   (a scan of 41 values of one free shift of T2 with no step above the second difference of its neighbours).

## 8. The order of work, as branches

| # | branch (`feature/upgrade-5-…`) | what it changes | files | deletes | gate | size | can run with |
|---|---|---|---|---|---|---|---|
| 1 (done) | `energy-tasks` | the plan's task is one compound energy (nucleus, E_x bits) with every unit at it: one level-matrix fill and solve per task, one T-matrix per (entrance, exit), the cross section per unit; sub-points are calculated in the energy pass, folds after it (the automatic-tolerance and fallback decisions read values already computed, so they choose the same) | `include/CalculationPlan.h`, `src/CalculationPlan.cpp`, `src/WorkingCopy.cpp` (`MapData`, `MapLeaves`, `CalculatePointsInParallel`), `src/PointPass.cpp`, `include/Unit.h`, `tests/upgrade/plan_test.cpp` | point mapping by (pairs, E) and `SharesCalculation`; the sub-point recursion of `Unit::Calculate`; probe copies | identical; a check mode (`AZURE_PLAN_CHECK`) compares the shared solve with a per-unit solve bit for bit on the whole tree; solves per evaluation reported (§1.2) | ~600 lines, 8–12 h | 3, 4, 5 |
| 2 (done, below) | `energy-tasks-gradient` | the analytic gradient per energy: cotangents of all units at E_n summed, one level-matrix adjoint per E_n | `src/AZUREGrad.cpp`, `src/AMatrixFunc.cpp` (adjoint entry points) | the grouped gradient by host (`BuildGradItems`), `ScopedPointMappingOff` | rounding (gradient sums reordered) | ~500, 8–12 h | after the pathway branch (it edits `AMatrixFunc`'s readers); with 3, 4, 5 |
| 3 | `lab-frame` | M3 (b): residual on y^lab, δy^lab and m/J(ν); frames keep kinematics only; the writer computes c.m. data for display | `experiment/.../Frames.h`, `experiment/src/Frames.cpp`, `include/Segment.h`, `src/Segment.cpp`, `src/ModelPass.cpp`, `src/AZURECalc.cpp` (`FitBarFn`), `src/DataOutputFiles.cpp` | `FrameRow::yCM, dyCM`, `CMValue/CMError` | rounding (§4.4) | ~250, 3–5 h | 1, 4, 5; **starts now** |
| 4 | `layer-yield` (**done**, below) | `yield` on a `layer` (formula stopping), the closed-form test project | `experiment/src/Quantities.cpp`, `experiment/src/Build*.cpp`, `src/TargetFold.cpp` (per-particle normalization), `src/TargetSetup.cpp`, `tests/layer_yield/`, `docs/source/…/data_formats.rst` | the refusal | identical (new quantity only) + the six tests of §5.3 | ~350 + test, 5–8 h | 1, 3; **starts now** |
| 5 | `stopping-wire` | §6: the kernel calls `stopping/`; `stopping evaluation` and `table`; the scale nuisance and its prior; ERYA removed | `src/TargetEffect.cpp`, `include/TargetEffect.h`, `src/HandOver.cpp`, `src/DataParameters.cpp`, `src/Objective.cpp`, `experiment/src/Validate.cpp`, `CMakeLists.txt`, `external/erya` (removed), `tests/reference/compound_stopping_reference_test.cpp` (moved) | `TargetThickness`'s integrator (step 2 of §6.4), ERYA | identical for formula projects (step 1); quadrature class for step 2 (its brief must name `external/erya`, which agents may not edit otherwise) | ~600, 8–12 h | after `stopping-1` is merged; with 1, 3 (after 4 or in coordination: both touch the target set-up) |
| 6 | `kernels` | the folds leave the unit: kernel functions of `experiment/` on (node energies, node values, kernel parameters), forward by the same templated integrator, gradient weights by the same code on `TELinearForm` | new `experiment/include/azure2/experiment/Kernels.h`, `experiment/src/Kernel*.cpp`; `src/TargetFold.cpp` (emptied, deleted), `src/AZUREGrad.cpp` (`GradTargetEffectAdjoint` calls the kernels) | `TargetFold.cpp`, the fold members of `Unit` | identical | ~900 moved, ~300 new, 6–10 h | after 1 and 4; with 2, 5 |
| 7 | `grid` | the shared mesh (§2.2–2.6); sub-points stop being units; the stage node table; kernel rows on mesh nodes; re-placement by anchors in the hand-over | new `experiment/.../EnergyGrid.h`, `experiment/src/EnergyGrid.cpp` (with `AdaptiveIntegrationGrid` moved in), `src/TargetSetup.cpp`, `src/WorkingCopyUnits.cpp`, `src/HandOver.cpp`, `include/Unit.h` | `ReplaceSubPointGrids`, `NodeTableCache.h`, sub-point units, `SubPointAccess.h`, per-unit sub-point tables; per D3 the automatic tolerance, windows, blend, fallback | quadrature (§7.1), unfolded projects identical | ~1,500, 16–24 h | after 6; alone (it touches the set-up) |
| 8 | `shift-kernel` | folded shifted data: the kernel moves on fixed nodes, ∂K/∂ν analytic; unfolded: exact node, ∂m/∂ν from dO/dE | `src/ShiftFrames.cpp`, `src/HandOver.cpp`, `src/AZURECalc.cpp` (`FillShiftColumns` for folded segments goes) | the rigid move of sub-points, shift tables of sub-points | quadrature; χ² smooth in shifts | ~400, 6–8 h | after 7; with 9 |
| 9 | `observables` | O_n = Legendre coefficients, elastic amplitudes, A_y numerators per (E_n, reaction); angle rows in the kernels; amplitude filters on dσ/dΩ (M8); lab-frame per-node fold if D5 | `src/GenMatrixFunc.cpp`, `src/UnitLegendre.cpp`, `src/PolarizationFunc.cpp`, `experiment/src/Kernel*.cpp` | per-unit angular sums, per-unit Legendre and Coulomb tables | rounding for the reordered angular sums; physics for D5 | ~1,200, 16–24 h | after 7 and after the pathway branch; with 8 |
| 10 (milestones 1–3 done, below) | THM on the grid | σ_HOES at E_n, the THM kernel (`THM.md` §1–2) | `src/THMMatrixFunc.cpp`, `src/Thm*.cpp` | THM sub-point folds, THM-only mapping | quadrature | per `THM.md` | after 7 and 9 |

**Branch 9 (`feature/upgrade-5-observables`), done (2026-11-12, milestones 1–5).**
A site holds the observables of its reaction at E_n without an angle (`include/SiteObservable.h`: Legendre
coefficients, the elastic amplitudes, A_y's coefficients); the readers bring the angle in shared row sets
(`include/RowSet.h`), and the sharing key holds the reaction, not the data set, and no angle or Legendre order.  D5 is
in (section 4.3): a point given at a lab angle is folded with θ_c.m.(E_n; θ_lab) and J(E_n; θ_lab) per node; in the
tree only T2 moves (≤ 2.6 × 10⁻⁵).  A ratio observable (A_y, a normalised coefficient) is folded by one branch read
from the table.  Deleted: the per-site differential sums, the key's angle and order, `CalculateAmplitudeMatrix`,
`CalculateCaptureAnalyzingPower`, the local-record path of differential scalar sites.  THM stays keyed by angle, off
the mesh (branch 10).

**Branch 10 (`feature/upgrade-5-thm-mesh`), milestones 1–3 done (2026-11-12).**  A THM site holds σ_HOES at E_n, a
scalar without an angle (`SiteObservable::kHoes`; nothing of it reads the data point: `SiteObservable.h`), and THM
points are folded points of the shared mesh like any other (their floor E_x = 1 keV of the compound system,
`Segment::IntegrationFloor`; a shift is the shift kernel's case).  The THM fold is the kernels' table (the Gaussian or
the beam profile, 5 σ); it had no arithmetic of its own.  The plan has no THM route: a node is one energy task for every
kind, the HOES formula reads the same fill where it took the level route throughout (T2: 1,172 of 1,192 THM nodes) and
a level-space fill of its own otherwise.  The scalar gradient takes THM data through the energy tasks: the profiled
model's cotangent by the envelope theorem, one HOES adjoint per site (`ThmCotangents.h`).  Moves: the THM projects
only, per-file quadrature, every file closer to the refined run (HANDOFF, milestone 1).  Open: the deletions of
milestone 4 (the uniform grid's own path, `ComputeTHMRows`' central differences of the fold) and the proposal for
`useAdaptiveGrid` off (`ShiftedFold.h`).

**Status, one grid (`feature/upgrade-5-one-grid`, 2026-11-12): the uniform grid of a point's own is removed.**  The PI
decided that `useAdaptiveGrid` may go, provided narrow resonances are covered by the mesh.  The director's check on
`tests/shift_sqrt_subpoints/models/narrow_sqrt.azr` (14N(p,γ), a 9.7 eV level in a 3.2e19 at/cm² layer, first yield):
the mesh gave 2.18022e-6 at the default setting, 2.17984e-6 and 2.17983e-6 refined 8 and 64 times; the uniform grid
2.06e-8, 6.00e-8 and 5.09e-7.  Every folded point is now a support of the mesh of its nucleus (`SetUpTargetEffects`:
one function, `layOutTerm`, for the base segment and its components; a point whose pairs give no E_x frame is
refused); `Segment::MoveOwnGridSlots`, `Unit::CalcNodeRows`, a row set of a reader's own (`RowSet::valueOffset` −1) and
its readers' branches, the slot group of a point's own grid and `Config::useAdaptiveGrid` are gone.  The key is refused
in a format-3 file (`E_CONFIG_KEY_REMOVED`) and dropped by the converter (with a note when it was 0); the reaction rate
always takes the tabulated grid (the per-temperature quadrature is its fallback for a grid with fewer than three points
of σ > 0).  `tests/shift_sqrt_subpoints` (f) guards the narrow resonance: `narrow_sqrt` against itself refined eightfold
to 5.4e-4 (measured 1.78e-4; it fails at 0.98 with the level anchors taken out of the mesh plan).  The project
`shift_sqrt_subpoints/models/dense` (the uniform 2000-point grid) in the tables of §2.8 and §8 no longer exists.

**Branch 4, done (2026-11-11, `feature/upgrade-5-layer-yield`).** The kernel is today's target integration
(`src/TargetFold.cpp`) not divided by N for an effect with `TargetEffect::IsLayerYield` (an effect of its own per data
set kind, so a σ and a yield on one layer share only the density, through the density group); E_out solves
∫ dE/ε = N with `GridQuadrature`'s rule on the point's own sub-points (`include/LayerExit.h`), not with
`TargetThickness`'s Newton–Simpson, which differs from it by the quadrature's error (up to 8 × 10⁻⁴ on the test's
coarsest grid). The grid reaches 2 % beyond the layer at its layout density; a grid that ends inside the layer gives
NaN, and the set-up refuses that case and a stopping that is not positive (`E_LAYER_EXIT_BELOW_MODEL`,
`E_LAYER_STOPPING`, `src/TargetLayer.cpp`). ∂Y/∂N stays central differences (the apparatus route of `AZURECalc.cpp`),
tested against 10⁻²⁴ σ(E_out). Where the stopping module plugs in: ε enters only as the sub-points' stopping (set in
`TargetSetup.cpp`'s set-up loops and `ReplaceSubPointGrids`) and is read by `GridQuadrature` and `LayerExitEnergy`
alike, so the scale s multiplies it there, once. Tests: `tests/layer_yield` (README).

**Branch 5, done (2026-11-11, `feature/upgrade-5-stopping-wire`).** A target says `stopping evaluation` (SRIM-2013 of
its `composition`, `phase`, `compound_correction`, for the projectile of the data set's entrance pair) or `stopping
table "file" <units>`; `TargetStopping` (`src/TargetStopping.cpp`) is the one place the stopping is computed, per
active nucleus ε_atom/f_active, and `TargetEffect::StoppingAt` multiplies the stopping scale once, where the sub-points
get their stopping and in the range integrals. The scale is parameter kind 12 (`stopping_scale.<material>.<projectile>`,
one per material and projectile, prior the record's or SRIM's stated accuracy), differenced on the whole χ² (central
differences, as the density). Every output of the present projects is identical; `tests/stopping_yield` compares the
plateau of a thick TiN layer with LunaSRIM's ε (8.3 × 10⁻⁵, the line shape), the width of a layer's step with
LunaSRIM's energy loss (2.4 × 10⁻⁷), a table of the library's values with the evaluation (2.1 × 10⁻¹⁰), and a fit of
two layers' N and the shared scale. pyazr binds the library (`pyazr.stopping`). ERYA is removed. Not done: §6.4 step
2; the analytic derivative of the scale.

**Branch 6, done (2026-11-11, `feature/upgrade-5-kernels`).** The folds of `src/TargetFold.cpp` (502 lines, deleted)
are kernels of `experiment/` listed in `Kernels()` (`experiment/src/Kernels.cpp`): `target`, `gaussian`,
`beam_profile`, `udr`, the broadening `doppler`, one file each, with the shared quadrature in `KernelQuadrature.h`;
`LayerExit.h`, `UdrKernel.h` and the linear form (`LinearForm.h`) moved to `experiment/`. A kernel row holds its
name, format-3 keyword, parameters, fold on double and on `LinearForm`, support and (optionally) a parameter
derivative; `TargetEffect` keeps the parameters as read and chooses its kernels once (`Kernels()`,
`KernelParametersFor`). The engine's fold is `src/PointFold.cpp` (one indirect call per point; the per-node work
stays inside the kernel, except a beam-spread formula, which is called through `EnergyFunction` as `SigmaCM` was).
Unit lost its ten fold members. The set-up takes the grid's interval from `EffectSupport` (the two copies of
`GridExtent`, the beam-profile, UDR and Doppler windows in `TargetSetup.cpp` are one call each). Every output of the
tree byte-identical. The proof of extension: the rectangular resolution (§3.3, last row) was added by the recipe in
`CLAUDE.md` with no engine file edited (the layer yield of branch 4 had touched 11 engine files).

**First steps before Phase 4's last branches are merged.** `lab-frame` (3) and `layer-yield` (4) touch no file of
the pathway branch (`CNuc*`, `GenMatrixFunc`, `AMatrixFunc` readers, `UnitExternalCapture`, `ExternalCaptureSetup`)
nor of the tree conversion (tests) nor of pyazr's file class; they can start at once. `lab-frame` touches
`src/Segment.cpp`, which the "engine reads format 3 only" branch also edits (the old reading path): a textual merge,
not a design conflict. `energy-tasks` (1) can start at once too if it leaves the external-capture lines of
`PointPass.cpp` (the per-sub-point `RecalcEDependentValues`) as they are; the pathway branch moves those amplitudes.
`stopping-wire` (5) waits for `stopping-1`. Three or four agents: {1, 3, 4} now, {5} when the stopping library
merges, {2, 6} next, {7}, then {8, 9}, then {10}.

**Expected speed (inferred from §1.2–1.3, to be measured by branch 1):** with one fill+solve per distinct energy and
one T-matrix per (energy, reaction), 13N's point pass goes from 258 ms to about 100 ms (fill+solve 77 → 5 ms, T-matrix
88 → 5 ms, cross sections unchanged), `thick_target_resonance`'s from 795 to about 230 ms, T2's from 70 to about
40 ms. Branch 9 then makes the per-unit cross section a short dot product.

**Branch 1 done (2026-11-11, `feature/upgrade-5-energy-tasks`), measured.** The point pass runs the plan's energy tasks
(`CalculationPlan::EnergyTasks`, `src/EnergyPass.cpp`): one fill and factorisation per (nucleus, route, E_x bits), one
T-matrix per group (entrance, exit, source of the external-capture amplitudes), the observable of every unit; then the
folds (`Unit::FoldSubPoints`). Every output of the tree is identical in the three bases. `AZURE_PLAN_CHECK=1` solved
every unit of the tree alone and compared it with its shared solve (three bases, 3,727,625 units): 0 differ, with the
key (nucleus, E_x bits) as designed -- but the T-matrix needs one more key than the pair: points and sub-points at one
energy may hold set-up external-capture amplitudes that differ in the last bits (found on
`tests/electron_screening/grad.azr`, 1,602 of 10,125 units, not on the tree's own projects; its gradient fit moved).
Per evaluation of a fit, 1 thread, median of `AZURE_PROFILE` (load 17–22 on 24 cores, ms; base = `b-trial18`):

| project | point pass, base → new | inferred | solves | T-matrices |
|---|---|---|---|---|
| T1 | 1.0 → 0.9 | — | 206 → 137 | 206 → 198 |
| T3 | 1.6 → 1.6 | — | 414 → 315 | 412 → 412 |
| T2 | 106.4 → 44.6 | 70 → 40 | 24,299 → 5,483 | 19,267 → 5,333 |
| 13N | 316.5 → 131.9 | 258 → 100 | 45,871 → 2,727 | 45,871 → 2,731 |
| `thick_target_resonance` | 1,102 → 264 | 795 → 230 | 48,237 → 2,148 | 48,237 → 15,036 |
| `natural_neon` | 3,207 → 1,718 | — | 291,838 → 56,696 | 292,742 → 131,199 |
| `18O_p_a_thm` | 23.5 → 23.4 | — | 14,688 → 703 | (THM) |

The cross sections are unchanged (now the largest stage: 13N 88 of 132 ms, `natural_neon` 896 of 1,718). THM gains
nothing: its fill was 7 of 23.5 ms, and the half-off-shell cross section, which reads each unit's channel rows, now
finds them out of cache (perf: `Unit::GetLoElement` 12 % of the run, from the fill's unit to the cross section's).
Whole runs (`perf stat` cycles, alternated with the base): fits of 8 MIGRAD calls 13N 1.95×, T2 1.66×, thick target
1.95×, T1 1.02×, T3 1.07×; calculations (6 runs each, set-up dominated) thick target 2.0×, `natural_neon` 1.34×, T2
1.11×, T1, T3, 13N, THM and `beam_spread_ay` within their scatter (±10–20 % at this load). Peak RSS within 2 %.
A 200-call T2 fit is not faster as a whole: at 1 thread 0.96× (its gradients' forward solves are still per host:
29.0 of 53 s), at 5 threads 0.89× (17.0 s against 14.8, two runs each; not explained, see HANDOFF).

**Branch 2 done (2026-11-11, `feature/upgrade-5-energy-tasks-gradient`), measured.** The analytic gradient, the least-squares rows and the model gradients run over the energy tasks (`src/GradEnergyTasks.cpp`):
the point pass, each point's cotangent back through its expression tree and fold to its units, then per task one fill
and factorisation, the T-matrix cotangents of each T-matrix group summed, one back-propagation of the merged bilinear
terms per J-group (rows: per row, or by the task's bilinear basis). The sums are formed in an order fixed by the tasks,
so a gradient and a fit give the same bits at any thread count. The 5-thread regression of branch 1 was the serial
rebuild of the tasks (a fit that moves a shift rebuilds them at nearly every pass: 1.15 s of a 15.6 s T2 fit at 5
threads); on flat arrays with parallel keys and sort it takes 0.37 s there (0.50 s over 234 passes at 3 threads).
Calculations identical in the whole tree; fit end points move by rounding (the gradient at the same parameters agrees
with the base to <= 4e-14 of its largest component; the natural_neon and screening fits stopped at the call limit
amplify that along their unconverged paths). Times (2026-11-12, machine shared with another user's 12 threads, load
10-13; min / median of 5 alternated runs for T2, median of 3 for the others; wall s):

| fit | b-trial19 (before branch 1) | b-trial21 (branch 1) | this branch |
|---|---|---|---|
| T2, 200 calls, 1 thread | 40.7 / 41.1 | 39.4 / 39.9 | 36.9 / 37.2 |
| T2, 200 calls, 3 threads | 18.9 / 20.6 | 20.6 / 20.7 | 18.4 / 19.1 |
| 13N `--use-gradient`, 200 calls | — | 50.7 | 26.9 |
| 13N `--use-lm` | — | 19.5 | 12.8 |
| thick target `--use-gradient` / `--use-lm` (no free parameter) | — | 13.8 / 7.9 | 5.2 / 4.6 |
| natural_neon `--use-gradient`, 30 calls | — | 219.6 | 105.7 |
| natural_neon `--use-lm`, 30 calls | — | 291.1 | 139.3 |

Peak RSS within 2 % of the base. Most of a T2 gradient is its finite-difference part (shifts, THM: about 1 s of the
1.1 s at 1 thread), which this branch does not touch. The 5-thread acceptance time was not measured (budget of 3
threads that night).

**Follow-up after the merge of branches 2, 5 and 6: delete the point mapping — done (2026-11-11, branch 7 part 1, `feature/upgrade-5-grid-nodes`).** The mapping no longer
saves anything: the energy tasks share the solves, and the gradient no longer uses it. Evidence: the whole tree with
`AZURE_NO_POINT_MAPPING=1` (tag `tab-egrad-nomap`, three bases) gives every output file identical to `tab-trial21a`
except the "Coulomb table: N lookups" line of `run.log` in `angle_mapping` and `sum_lab_frame/models/plain_data` (a
work counter; the director accepts that it moves); the T2 200-call fit at 1 thread took 38.4 / 38.3 s without the
mapping against 39.2 / 37.7 s with it (peak RSS 350.8 against 338.7 MB, +3.5 %); the `natural_neon` calculation
6.44 / 6.37 s against 6.46 / 6.34 s, RSS equal. What the follow-up deletes, by file:
- `src/WorkingCopy.cpp`: `MapData` becomes "build the plan" (`plan_.Build` with no mapping, one task per point);
  `SharesCalculation`, the shift-form helpers only it uses, `MapLeaves`, the switches `AZURE_NO_POINT_MAPPING`,
  `AZURE_NO_CROSS_SEGMENT_MAPPING`, `AZURE_NO_COMPONENT_MAPPING`; the `IsMapped`/`OwnsEDependentValues` conditions of
  the two set-up loops of `CalcEDependentValues` (every point computes its own values).
- `include/Unit.h`, `src/Unit.cpp`: `EnergyMap`, `IsMapped`, `GetMap`, `SetMap`, `ClearMapping`, `OwnsEDependentValues`,
  `SetOwnsEDependentValues`, `PlanMapped`, the members `energy_map_`, `own_e_dependent_`.
- `include/CalculationPlan.h`, `src/CalculationPlan.cpp`: `CalculationTask::mapped`, `MappedPoints`, the provider rule of
  `TaskUnits` (each unit is its own provider), the mapped clauses of `Check`; `src/EnergyPass.cpp`: the mapped points
  of a fold's ranges under `AZURE_PLAN_CHECK`.
- `src/PointPass.cpp`: the mapped points of `Unit::Calculate`, `MarkFailed`, `FoldSubPoints`; the `MappedPoints`
  parameter of `FoldThinTarget` (`src/TargetFold.cpp`, or its kernel after branch 6).
- `src/TargetSetup.cpp` (`ReplaceSubPointGrids`): `mappedSegment`, the "a mapped point keeps its host's grid" branch,
  the host/mapped grid invariant after re-placement.
- `src/ChannelTables.cpp` (`shareWithMappedOf`), `src/ExternalCaptureSetup.cpp` (the two `IsMapped` conditions of the
  component amplitudes and `intEC.dat`), `src/ShiftFrames.cpp` (the mapped host of a shifted point),
  `src/HandOver.cpp` (copying a mapped point's values; re-running `MapData` after a shift), `src/AZURECalc.cpp`
  (`MappingConfined` and the partners of the local shift columns), `src/AZURECalcMCMC.cpp`, `src/ModelPass.cpp`
  (`CalculatesItself`), `src/DataCheckFiles.cpp` (the mapping column of the data check file).
- Tests and documents: `tests/component_mapping/check.sh` (a, b: with/without), `tests/angle_mapping/check.sh`
  (a, b: the data check's mapping), `tests/shift_fn_groups/check.sh`, `tests/sum_lab_frame/check.sh`,
  `tests/pyazr/composite_gradient_test.py`, `tests/pyazr/failed_point_test.py` (the switches), the mapping sections and
  switches of `docs/source/developer/edata_and_target_effects.rst`, `.claude/skills/azure2-setup/references/data-definition.md`.
Verification: the full comparison (identical but the lookup lines), `AZURE_PLAN_CHECK=1` on the tree, the quick set.
Done as listed: every point is a task of its own (`CalculationPlan` holds one `PointRef` per task, `WorkingCopy::BuildPlan`
replaces `MapData`; the plan no longer changes after a shift, the energy tasks are rebuilt from the units as before);
`Unit` lost `EnergyMap`, `IsMapped`, `GetMap`, `SetMap`, `ClearMapping`, `OwnsEDependentValues`, `PlanMapped`,
`CopyEDependentValuesFrom` and three members; `Segment` lost `ShiftHost` and `UpdatePointGroupEnergyWithShift`; the
energy tasks lost their `providers` array (each unit is its own provider). The data check file keeps its mapping
column ("Not Mapped" on every row, the file's layout unchanged). The rewritten checks test what is still true:
`component_mapping` (a SUM extrapolation equals the sum of its terms; the components add no level-matrix solve),
`angle_mapping` (the shared solves of all segments equal each unit's own under `AZURE_PLAN_CHECK=1`; fewer energy tasks
than units). Evidence: the whole tree in three bases (tag `tab-nodes-m0` against `tab-trial23g`): 778 of 780, 751 of
753 and 778 of 780 files identical, the two others in each basis the "Coulomb table: N lookups" line of `run.log` in
`angle_mapping` (1516 → 1211 lookups, Brune) and `sum_lab_frame/models/plain_data` (110 → 230), as measured before
with the switch.

**Branch 7, part 1: the measuring tools for part 2 (2026-11-11, `feature/upgrade-5-grid-nodes`).**
- `AZURE_REFINE_QUADRATURE=k` (a diagnostic environment variable rather than the flag `--refine-quadrature` named in
  §7.2: diagnostics are `AZURE_*` variables, and `src/AZURE2.cpp` may not grow): every sub-point grid gets k times its
  points per width and k times its smooth intervals; the tail's step per distance follows the points per width
  (TailFactor ∝ 1/p), so it is halved at k = 2 with the constant `tailRatio` unchanged. Fallback nodes are not
  refined. Tested in `tests/layer_yield` (check 3b).
- `tools/classify_quadrature.py CMP REF FINE NEW`: §7.1's criterion on every changed number; numbers that the
  refinement leaves unchanged (unfolded) must not move.
- The thick layer against an independent integral: `tests/layer_yield` (K'), README there.
- Node counts (`tests/upgrade/node_count`, a tool built with the tests: every project of the tree that sets up, 24
  of them with a sub-point fold; set-up grids, menu 1; "mesh" is §1.2's estimate on today's grids, computed, not
  built):

| project | points | folded | units | distinct E_x today | shared mesh estimate | mesh / today |
|---|---|---|---|---|---|---|
| 13N | 593 | 37 | 46,121 | 2,727 | 2,786 | 1.02 |
| 17O | 23 | 23 | 19,560 | 2,021 | 1,905 | 0.94 |
| 18O_p_a_thm | 118 | 118 | 14,688 | 703 | 714 | 1.02 |
| 6Li_d | 62 | 62 | 3,162 | 3,162 | 1,182 | 0.37 |
| 7Li_p_a | 66 | 66 | 6,807 | 4,761 | 3,415 | 0.72 |
| beam_profile_kernel | 40 | 40 | 82,264 | 3,086 | 3,161 | 1.02 |
| hybrid_potential | 136 | 76 | 111,976 | 2,471 | 2,650 | 1.07 |
| layer_yield/models/fit | 41 | 41 | 60,367 | 3,133 | 2,175 | 0.69 |
| layer_yield/models/layer_yield | 116 | 87 | 87,634 | 4,137 | 2,762 | 0.67 |
| natural_neon | 6,271 | 3,107 | 292,742 | 56,696 | 25,313 | 0.45 |
| shift_sqrt_subpoints/models/{const,noshift,shiftfn,sqrt} | 28 | 28 | 36,841 | 2,089 | 2,125 | 1.02 |
| shift_sqrt_subpoints/models/dense | 28 | 28 | 56,028 | 8,004 | 2,961 | 0.37 |
| shift_sqrt_subpoints/models/narrow_{const,sqrt} | 28 | 28 | 44,212 | 2,158 | 2,192 | 1.02 |
| stopping_yield/models/fit | 93 | 93 | 176,270 | 5,014 | 2,331 | 0.46 |
| stopping_yield/models/stopping_yield | 175 | 175 | 199,089 | 7,295 | 2,552 | 0.35 |
| beam_spread_ay | 72 | 44 | 5,686 | 2,164 | 1,191 | 0.55 |
| thick_target_resonance | 56 | 56 | 48,237 | 2,148 | 2,197 | 1.02 |
| units_scales/models/yield_story | 33 | 33 | 37,372 | 1,782 | 1,830 | 1.03 |
| upgrade/T2 | 380 | 309 | 24,319 | 5,442 | 2,782 | 0.51 |
| upgrade/T2_true | 380 | 309 | 23,281 | 5,359 | 2,792 | 0.52 |

  No project's mesh exceeds 1.07 times today's distinct nodes (the stop condition of the brief was 1.5); where the
  grids already coincide on the anchored lattice the mesh adds the two edge nodes per point (≈ 1.02), elsewhere it
  halves the nodes (T2, `natural_neon`, the stopping and layer projects).
- The node table beside the sub-point units (`include/NodeTable.h`, check mode `AZURE_NODE_CHECK=1`): see the
  status of part 1 in §2.6.

## 9. Decisions for the PI, and risks

**D1. The grid inside a fit stage.** (a) Today's rule: re-placed in the hand-over when a quantized level anchor
changes, a function of θ alone (cost: the new nodes' channel functions, 15 ms of 93 in T2); (b) fixed through the
stage, wide enough to cover each narrow level's motion, re-planned between stages (no hand-over cost; a level that
moves further loses resolution, or a re-plan breaks MIGRAD's continuity). Recommendation (a).

**D2. Do the shared mesh (branch 7) at all?** (a) Yes, after the bit-identical branches; (b) stop at 1 + 6, the grid
being the union of today's per-point grids. Measured gain of (a) beyond (b): 1.9–2.2× fewer solves for T2 and
`natural_neon`, ≈ 1 for 13N, the thick target and THM; but (a) removes the sub-point units (98 % of the units: 142.7
MB per copy of `natural_neon`) and the grid machinery, and it is the only way the kernels become independent of
points. Recommendation (a), for memory and deletion, not for speed.

**D3. Automatic tolerance, fold windows, edge blending, the σ(Ē) fallback.** They exist to skip per-point sub-points;
on a shared mesh a node costs the same whoever uses it. (a) Delete them in branch 7 (the projects that use them move
by at most their own tolerance: in the tree `tests/beam_spread_ay`, and external projects such as 13C+α
ND2021r); (b) keep them as options. Recommendation (a), with the moved projects listed.

**D4. M3 (b).** It is an identity for the χ² (§4.2). (a) Implement it as the simplification it is (branch 3: one
residual form, no per-ν data frame), classified as rounding; (b) leave the c.m. comparison. Recommendation (a): it
deletes state and is what makes D5 expressible.

**D5. The fold of lab-differential data at a fixed lab angle.** (a) Per node θ_c.m.(E_n) and J(E_n) (exact); (b) at
the point's energy, as today. (a) moves folded lab-differential data by the second-order term of §4.3.
Recommendation (a), in branch 9, classified "physics" with the sizes listed.

**D6. The stopping scale.** (a) One per (material, projectile), fixed by default with its prior written; (b) one per
target; (c) fitted by default. Recommendation (a): the systematic is the evaluation's, shared by every target of
that material.

**D7. ERYA.** Not used by the engine (§6.3). Recommendation: remove it in branch 5 (or at once on its own).

**D8. Gradient bits.** Summing the cotangents of all units at one energy before one adjoint (branch 2) reorders sums;
gradients and fits move by rounding. Recommendation: accept, with the rounding class of §7.1.

**Risks, and the measurement that shows each early.**

- *Bit-equal energies across entrance pairs may not give bit-equal channel tables.* `ChannelKeys` forms every channel
  energy from E_x, so they should; the first commit of branch 1 compares the shared solve with a per-unit solve for
  every unit of the tree (`AZURE_PLAN_CHECK`). If one differs, the key becomes (entrance pair, E_x) and the T2 gain
  drops (measure: distinct (nucleus, entrance, E_x)).
- *Computing every sub-point where the automatic tolerance skipped most* can make branch 1 slower on such projects.
  Measure on `tests/beam_spread_ay` and the 13C+α project before and after.
- *Branch 7's mesh near many overlapping narrow resonances* takes the densest data set's step everywhere they overlap;
  the estimate of §1.2 says ≤ today's distinct-node count, but a project with very different `quadrature` settings
  per data set may grow. Measure the mesh size against the union of today's grids on every folded project first.
- *Shifted folded data before branch 8*: in branch 7 their nodes still move rigidly, so they keep their own nodes
  (today's own-segment mapping); only branch 8 puts them on the shared mesh.
- *The elastic kernel is affine and its rows depend on the node energy* (f_C(θ, E_n)): memory per (point, node, l);
  for `natural_neon` about today's sub-point count × l_max (inferred, a few tens of MB).
- *β-delayed and THM entrances* take E_x from the exit pair or the THM kinematics (`AMatrixFunc::InEnergy`): the
  grid key must use the same function; the check of the first risk covers it.

## 10. Where this note departs from the roadmap

1. **M3 (b)** was taken as a change of the fits ("a χ² weight that moves with a nuisance is a model choice nobody
   made", `data_model.md` M3). The weight moves, but the datum moves with it in the same ratio; the pull is the same
   in both frames (§4.2). The decision is a simplification that moves no fit beyond rounding.
2. **Most of the speed is bit-identical.** The roadmap's plan puts the speed in a new grid with a quadrature
   tolerance; the measurements put 5–22× of it in de-duplicating today's nodes, with no output change. That step
   (branch 1) is the start of Phase 5, and it is what Phase 6 calls "parallel over grid-energy blocks"; Phase 6 is
   left with the pools and copies.
3. **Energy shifts as interpolation weights** (Phase 5's kernel list) contradicts the exact-energies decision. For
   folded data the kernel should move on fixed nodes (an exact quadrature, smooth in ν, analytic derivative); for
   unfolded data the node moves; interpolation only in the opt-in mode.
4. **SUM, RATIO, natural targets and the S factor are not kernels**: Phase 4 made them expression nodes with
   `value` and `backward`; the kernel builders of Phase 5 are the energy-domain folds only.
5. **The quadrature gate** is better stated against today's own refinement (`tab-fine`) than as a tolerance per test:
   "at least as close to the converged answer as today's" needs no number chosen per project.
6. **ERYA's removal** is a CMake option and a reference test, not a migration: the engine never calls it.

## 11. Not established

- The speed of branches 1 and 7 is inferred from the counts and stage times; only branch 1 can measure it.
- The shared-mesh node counts are estimates (§1.2), not planned meshes.
- The size of the D5 change and of the rounding class of M3 (b) are inferred, not run.
- `shift_fn` was counted, not profiled; `natural_neon` was not profiled as a fit (a menu-1 calculation only).
- Whether the second channel-table pass of `thick_target_resonance` and T2 (rows asked again, none computed) is the
  component leaves or the external capture was not traced.

## 12. Director's review (2026-11-11)

Checked by the director, not taken from the report: the counts of §1.2 for 13N, T2 and `thick_target_resonance`
recounted from the raw dumps (45,872 / 2,728; 24,300 / 5,442; 48,239 / 2,149 solves / distinct (nucleus, E_x) printed
with 17 digits); the identity of §4.2 read in `experiment/src/Frames.cpp` (`ParticleValue` multiplies the value and the
error by the same Jacobian); the derivatives of §5.3 re-derived (∂Y/∂N, ∂Y/∂s). Not checked: the timings of §1.3,
the mesh estimates, everything §11 lists.

Status of the decisions of §9:
- D1 (the grid follows the level anchors, as today): taken; it keeps today's behaviour.
- D4 (M3 (b)): the PI had chosen (b) before it was known to be an identity for χ²; it stays, as a simplification.
- D8 (gradient sums reordered, rounding class): accepted; fits already depend on the thread count at that level.
- D2, D3, D5, D6, D7: **taken by the PI on 2026-11-11 ("yes to all")**, as recommended in §9:
  - D2: the shared mesh is built (branch 7).
  - D3: the automatic tolerance, the fold windows, the edge blending and the σ(Ē) fallback are deleted with branch 7.
    `tests/beam_spread_ay` is rewritten on the mesh's error bound; the converter turns the old options into a
    note of the conversion report, and projects outside the tree that use them (13C+α ND2021r) are converted with it.
  - D5: lab-differential data are folded with θ_c.m. and the Jacobian per node (branch 9, physics class: every moved
    project listed with the size).
  - D6: one stopping scale per (material, projectile), fixed by default, with its prior (branch 5).
  - D7: ERYA (`external/erya`, its CMake option and `tests/reference/compound_stopping_reference_test.cpp`'s use of
    it) is removed in branch 5, after the stopping library is merged and its comparison with ERYA is on record.

Corrections for the briefs:
- §5.1: the active fraction is the stoichiometric fraction times the isotopic abundance (`isotope` lines of the
  target), not the stoichiometry alone.
- §5.3, narrow resonance: the frames must be written out. With λ_r in the c.m. frame and ε_r in the lab frame per
  active nucleus the plateau is (λ_r²/2) ωγ (m_a + m_A)/(m_A ε_r); the test derives its closed form from the
  Breit–Wigner integral itself rather than quoting it.
- Branches 1, 4 and 3 are running (2026-11-11). The order of the others as in §8.

## 13. Time-of-flight windows at low energy (dev's `a68474f0`, written here 2026-11-15)

**The defect.** A UDR kernel (SAMMY's user-defined resolution: a distribution of time-of-flight delays) has a window
that is a fixed fraction of the point's energy. Five absolute numbers written for charged particles broke it for a
neutron point below a few keV (dev's `tests/udr_low_energy`, Koehler & Graff 17O(n,α), 25 meV to 1 MeV: zeros at 17,
7 and 3 of 67 points for the three kernels of the test, and a bias of half the channel's relative width on 1/v):

| where | was | is |
|---|---|---|
| `experiment/src/KernelUdr.cpp`, `UdrSupport` | low edge ≥ 0.001 MeV | ≥ 1e-6 of the point's energy |
| `experiment/src/KernelDoppler.cpp`, `DopplerSupport` | the same floor | under a UDR kernel (`SupportPoint::udr`) 1e-6 of the point's energy; 0.001 MeV otherwise, as on dev |
| `src/TargetEffect.cpp`, `BuildUdrKernel` | the support ended at the last significant node of the table | includes the zero-valued node on each side (the kernel is piecewise linear; a one-node spike had `tauMin == tauMax`) |
| `UdrKinematics` (`UdrKernel.h`) | `1 - 1/γ²` and `γ - 1` by subtraction (six digits lost at thermal energies: 1.5 ns of a 3 ms flight time) | `β = sqrt(x (2 + x)) / (1 + x)`, `γ - 1 = β² / (s (1 + s))` |
| `KernelUdr.cpp`, `FoldUdr` | a one-node window returned 0 | returns the node's value |
| the mesh, `MeshZeroWidth()` = 1e-6 MeV | every window narrower than 1 eV was one node at its high edge | below |

**The mesh.** `MeshZeroWidth()` is shared by every kernel and is the thin limit of a target layer
(`KernelTarget.cpp`); it is **not changed**. A support carries its own threshold instead, `MeshSupport::zeroWidth`,
which is `MeshZeroWidth()` unless the point is folded with a time-of-flight kernel (`Unit::SubGridSpec::timeOfFlight`,
set in `TargetSetup.cpp`); then it is `MeshTimeOfFlightZeroWidth(high)`, 4096 spacings of the doubles at the
window's high edge in E_x. So no support of any other kernel moves, by construction, and the table of all projects
before and after that `dev_features.md` section 4 asked for is the gate's: only projects with a `udr` detector can
differ.

Why spacings of E_x and not a fraction of the point's energy: the mesh's nodes are doubles in E_x. At a thermal
point of 17O + n, E_x = 8.044 MeV and one spacing is 1.8e-15 MeV, 7e-8 of 25 meV. A 0.2 ns kernel there is three
spacings wide and cannot carry a ladder; it stays one node, within 3e-4 of the point's energy at most (4096
spacings), and `FoldUdr` returns that node's value. A ±7.6 % channel at 0.1 eV is 1.7e7 spacings and gets its
ladder. `MeshLadderStep` floors the step at one spacing (a power of two, so the ladder's nodes n·L stay exact and
distinct); a support of `MeshZeroWidth()` or more is at least nine decades above that floor, so it is untouched
(unit test `mesh_planner`, case "time of flight").

**Not done, said so:** the one node of a window below 4096 spacings is its high edge, not the point's energy
(`ShiftedFold.cpp` and the planner treat the exact node that way for every kernel); the error is at most the
window's relative width. A project with a `udr` detector and a fitted energy shift at such a point is not tested.

**Measured** (CRC, GCC 11.5; `tests/udr_low_energy`, the ratio folded / bare):

| kernel | region | worst \|ratio − 1\| here | on dev (its commit message) | bound of the test |
|---|---|---|---|---|
| 0.2 ns delta | all 67 points | 8.6e-6 | 1e-5 | 1e-4 |
| 7.55 bins per decade | E ≤ 10 eV (1/v) | 6.5e-5 | 6e-5 | 3e-3 |
| 64 ns channel, 125 ns burst | E ≤ 10 keV | 5.0e-5 | 5e-5 | 1e-3 |

## 14. A transform over terms on different meshes: a sample of several nuclei (2026-12-21)

**What it is physically.** A transmission through a sample that holds several nuclides is
T(E_lab) = exp(-n sum_k w_k sigma_k^D(E_lab)), sigma_k^D the total cross section of nuclide k after free-gas Doppler
broadening with ITS mass (u^2 = kT m/M_k), and the resolution kernel averages T. Until now the run refused it when the
sample had a sub-point effect (`WorkingCopy::CheckTransformedSegments`): the transform combined the terms node by
node on the base point's sub-point grid, with one Doppler map (the base point's) for every term, and the terms of
another compound nucleus have other nodes (section 2: one mesh per compound nucleus, in E_x) and another Doppler width.

**Where it plugs in.** Nothing changes in the set-up: every term already has folded points of its own, laid out with
its own entrance pair (its c.m./lab factor, its kernels' support with its own Doppler window, its nucleus's mesh:
`TargetSetup.cpp`, `layOutTerm`). The transform's stage (`experiment::TransformStage`) gains `leafMaps`: one sparse
map per leaf, from the leaf's own sub-point values to common rows, in place of the single `premap`. The kernel that
supplies them is `TermGridKernel` (`src/TermGridFold.cpp`, made by `MakeTermGridFold` only when some leaf is not on
the base point's grid; otherwise `BaseKernel` as before, bit for bit):

- no resolution kernel: one row, the point; leaf k's map is the Doppler weights of its own point at its own c.m.
  energy on its own nodes (what a one-nucleus project computes);
- a resolution kernel: the rows are the union of the leaves' nodes at the energies of the base point's frame
  (E_base = E_k / rho_k, rho_k the ratio of the two points' c.m. energies, both at the point's lab energy:
  c_k/c_base non-relativistically), near-coincident nodes (1e-10 relative) once, cut to the common part of the
  leaves' supports plus one outer node on each side; leaf k's map is its Doppler weights at each row, or without a
  Doppler step the linear interpolation of its node values; the base point's kernel folds the rows
  (`FoldValuesOn`: the point's kernels on given nodes, `PointKernelInput::UseNodes`).

The backward pass is the tree's (`Tree::TransformBackward`): each leaf's cotangents through its own map, the
temperature's through each leaf's dw/dT.

**What it replaces.** The refusal; and the old test of "same grid" (|dE_cm| <= 1e-9 MeV with equal node counts),
which below about 2e-5 MeV could pass two different nuclei and broaden both with the base's mass: a leaf is on the
base's grid only if its c.m./lab factor is the base's (`OnBaseGrid`).

**Alternatives not taken.** The base's rows only (an impurity's narrow resonance between two base nodes is sampled
at the base's spacing); one lab mesh for all nuclei of a sample (couples the meshes, touches the planner, the
re-placement and the shift re-planning, and still needs a map per mass); Doppler in each term's own fold and the
transform at the point (right only without a resolution kernel).

**Errors.** Doppler alone: the one-nucleus arithmetic (agreement with the product of one-nucleus transmissions
3e-11 of T, the outputs' digits). With a kernel: T linear between rows, as between a point's nodes today; against a
fold of the one-nucleus product 3e-5 (Gaussian, 400 quadrature points), and a nuclide of abundance 0 moves T by 6e-6
through the added rows. The frame map through rho_k is exact at the point; across a window the relativistic
difference between two nuclei is second order (below 1e-9 of E for a neutron window).

**Cost.** Each leaf's broadening at every row: rows ~ sum of the leaves' nodes, so the Doppler maps cost about
(number of nuclei)^2 one-nucleus maps per point; measured 4.4 s for the two-nucleus Gaussian case against 1.4 s + 2.3 s
for the two nuclei alone (33 points, 400 quadrature points, 4 threads).

**Not covered.** A kernel that reads the target's stopping at the nodes (target integration) on terms of different
grids: refused at the set-up (`TermFoldsWithBase`); a neutron sample has none. A yield on a sample of several nuclei
stays refused (`ConfigureTransform`). Test: `tests/sample_mixture_doppler`; `tests/transmission_yield` (c2).

## 15. The spread of a sample's areal density in a transmission (2026-12-21)

**What it is physically.** A transmission sample is not uniformly thick: its areal density n' (atoms/b) varies over
the beam spot (Olsen et al.'s 238U samples: 0.74 % to 5.4 % of n, ORNL/TM-5256 Table V). Every neutron crosses one
n', so at one energy the measured transmission is

    <T>(E) = int p(n') exp(-n' s(E)) dn',   s(E) = sum_k w_k sigma_k^D(E)  (b)

s the Doppler-broadened, abundance-weighted total cross section and p the distribution of n' around the sample's
areal density n. The average is over the sample at ONE energy: after the Doppler broadening of sigma, before the
resolution fold. It matters where n s is large: <T>/T - 1 ~ (d s)^2/2 for an rms d.

**Where it plugs in.** A transmission is the tree's `Transform` node (`experiment/src/Expression.cpp`): at each row
(the point; its sub-points; the Doppler-mapped rows; the common rows of a mixture, section 14) it forms s and applies
F(n, s) = exp(-n s), and the kernel then folds the rows. Every path -- one nucleus or several, Doppler or not, a
kernel or not, value, chi^2 gradient and Jacobian, CLI and pyazr -- applies F through `ApplyF` and its derivatives
through `backProp`, and there is no other exp(-n s) in the engine. The average is therefore F itself:
`node::SpreadTransmission(spread, n, s, &dTds, &dTdn)` (`experiment/src/ThicknessSpread.cpp`) in place of
`node::Transmission` when the transform's `TransformSpec::spread` is active. Nothing changes in the grids, the maps,
the kernels or the gradient's plumbing, and the order of operations is the transform's own. The spread travels as
plain data: the target's field -> `ReactionSpec::thicknessSpread` (`BuildEffects.cpp`, `SampleThickness`) ->
`TransformSpec::spread` (`Prediction.cpp`, `BuildTransform`).

**The record.** One field of a `target` of kind `sample`:

    areal_density_spread gaussian|uniform <value> atoms/b|atoms/cm2|%

`gaussian`: the rms d; `uniform`: the half-width h (n' uniform on n - h .. n + h, rms h/sqrt 3). `%` is per cent of
the areal density in use (the fitted one where it is fitted: the width then scales with n). A structured value with
keyword alternatives and a unit word, as `straggling coefficient` and `stopping table` have. A value of 0 is no spread
(the old arithmetic, bit for bit).

**The formulas, and the cut at zero thickness.**

- Uniform: <T> = exp(-n s) sinh(h s)/(h s), computed as [exp(-(n - h) s) - exp(-(n + h) s)]/(2 h s) above h s = 0.1
  (no overflow) and by its series below. Needs h <= n.
- Gaussian: the closed form of the uncut Gaussian, exp(-n s + (d s)^2/2), cannot be used as it stands. It grows
  without bound once d^2 s > n -- the contribution of the tail at negative thickness, which transmits more than the
  beam -- and passes 1 at n s = 2 (n/d)^2 (686 for d/n = 5.4 %; a thick 238U sample reaches n s of thousands in its
  low resonances). The engine uses the Gaussian cut at n' >= 0 and renormalised, exactly:

      <T> = exp(-n s + (d s)^2/2) Phi(z)/Phi(a),   a = n/d,  z = a - d s

  (Phi the normal cumulative), evaluated for z < 0 as lambda M(z), lambda = phi(a)/Phi(a), M(z) = Phi(z)/phi(z) (the
  scaled complementary error function; its asymptotic series below z = -14), so nothing overflows. It equals the
  uncut form to 1 - Phi(z) while d s << n/d, and tends to lambda/(d s) beyond (the thinnest spots of the sample).
  n and d are the parameters of the uncut Gaussian: the mean of the cut one is n + d lambda, 3.4e-5 n above n at
  d/n = 1/4 and 1.5e-3 n at 1/3, where 1.3e-3 of the area is cut off. A Gaussian with d > n/3 is refused
  (`kMaxGaussianSpread`), a uniform with h > n too (`E_OUT_OF_RANGE`), on the written values. If a fitted n moves
  under an absolute width, the Gaussian stays the exact cut one; a uniform with h > n gives NaN (a failed point).

**Derivatives** (analytic, in `SpreadTransmission`; the backward pass is the tree's, unchanged). Gaussian:
dT/ds = -d (z T + lambda); dT/dn at fixed d = -s T + (lambda/d)(1 - T); dT/dd at fixed n = d s^2 T - lambda s -
(lambda a/d)(1 - T). Uniform, with D = exp(-n s) d[sinh x/x]/dx at x = h s: dT/ds = -n T + h D, dT/dn = -s T,
dT/dh = s D. A relative width w = r n: dT/dn = dT/dn|w + r dT/dw. Level parameters, abundances and the Doppler
temperature get theirs through dT/ds, the thickness through dT/dn.

**A fit parameter since section 17.** In the first version the spread was a constant of the transform and the
grammar had no `fixed|fit` token; section 17 makes the width a parameter. Without `fit` or a prior nothing of this
section changed (bit for bit).

**Refused, never ignored.** The field on a sample used by a `neutron_yield` (`E_FIELD_NOT_APPLICABLE`; the average of
Y0 = (s/s_t)(1 - exp(-n s_t)) is (s/s_t)(1 - <T>(s_t)), but its small-n s_t branch needs its own series, and the
multiple-scattering terms a thick, uneven sample needs are not in Y0), or by any other quantity; on a target that is
not a sample (the schema's condition); `Tree::Transform` throws on a yield with a spread.

**Alternatives not taken.** The uncut closed form (wrong in black resonances). A quadrature over n' in the engine
(general, but several exponentials per row, no closed derivative, and no more accurate for these two shapes; the
tests do it, independently). The average as a kernel or a new stage of `TransformStage` (the kernels are linear maps
over energy; this is nonlinear in sigma and local in energy). A sum of transmissions of samples of different n in the
project (not expressible; a transmission is not a term of a sum). A `Nuisance`-typed field (`<value> <unit> fixed`)
was not taken in the first version because its grammar advertises `fit` and a prior; section 17 takes it.

**Tests.** `experiment/tests/thickness_spread_test.cpp` (the function against a Gauss-Legendre quadrature over n' for
d/n 1e-3 .. 1/3 and n s 1e-6 .. 3e4, 5e-14; its three derivatives against five-point differences, 3e-8; the tree's
value and backward pass). `tests/sample_thickness_spread` (the engine against closed forms and a quadrature built
from spread-free runs, 5e-11; a black resonance; the order against a fold done in the test, 3e-5 to 8e-5 where the
other order is off by 0.8 to 1.9 %; a mixture; the gradient; the refusals; byte identity without the field).
`tests/pyazr/thickness_spread_test.py` (the Jacobian's columns).

## 16. One Doppler temperature for several targets (2026-12-21)

**What was missing.** A target owns its effective temperature (`doppler free_gas <nuisance K>`, project_format3.md
§3.7). A transmission analysis has several samples -- seven here, each a target with its own areal density and
composition -- at one room temperature known as 300 +- 5 K. Written on each target, a fitted temperature is seven
parameters and seven priors; nothing ties them.

**The form.** The one format 3 already has for a number shared by records (project_format3.md §3.6, decision F6: a
data set's `norm` is the nuisance or the name of a `normalization` record):

    temperature T_room                      # in <targets>
        value 300 K fit prior 300 5         # the nuisance of a target's own temperature, grid_max included

    target S1
        ...
        doppler free_gas T_room             # where the nuisance would stand

`Schema.cpp`: the record kind `temperature` (`TemperatureKind`, one required field `value`, `Nuis("temperature")`),
and `refKinds = {"temperature"}` on the temperature part of the `doppler` form, the mechanism of `norm` (the
parser's `ParseNuisance` and the validation's `CollectRefs` already serve a part of a form). No new diagnostic code:
`E_UNKNOWN_REFERENCE`, `E_REFERENCE_KIND`, `E_TOO_MANY_TOKENS` (a mode after the name), `E_UNIT_NOT_ALLOWED`,
`E_OUT_OF_RANGE` (a value not above 0 K, a `grid_max` not above the value: `BuildEffects.cpp` `SharedTemperatures`,
once per record). One line of the parser did change: a unit of the value's dimension in the value's place
(`doppler free_gas K fixed`, the value left out) is not read as a record's name, so it stays `E_NOT_A_NUMBER`
(`tests/doppler_fgm` (e) expects it; without the line the message became `E_TOO_MANY_TOKENS` after a record "K").
A `temperature` record named `K` can therefore not be named; `norm` (dimensionless) is not touched.

**Where it plugs in.** The engine had the grouping already, one level down: one Doppler parameter per
`<targetInt>` line, shared by the copies of the line's effect (`DataSet::dopplerEffects_`, `dopplerCopies_`); the
hand-over writes the parameter into every copy (`WorkingCopy::FillDopplerFromParams`), the gradient and the Jacobian
add each point's dsigma_D/dT into the parameter of its effect (`DataSet::DopplerParamOfEffect`), the prior and the
limits are read from the first copy's effect. So a shared temperature is a wider group and nothing else:

- `experiment::TargetEffectSpec::dopplerGroup` = the record's name; `BuildEffects.cpp` `TargetInto` takes the
  record's nuisance for every target naming it (the same value, prior, grid_max in each effect);
- `TargetEffect::GetDopplerGroup`, and in `WorkingCopy::SetUpTargetEffects` (`src/TargetSetup.cpp`) an effect joins
  the parameter of the first effect with its group, else that of its line as before;
- the name: `<record>.value` (`TargetEffect::DopplerParameterName`; `src/DataParameters.cpp`), as a shared
  normalization's `<record>.value`; its write-back `parameterSources["<record>.value"] = {record, "value"}`.

No line of the evaluation, the adjoint, the priors or the fitters changed: the column of the shared temperature is
the sum of the per-target columns because every point adds into the one parameter of its effect's group. The
Doppler maps are computed per point from its effect's temperature (`TargetEffectValues::dopplerTemperature`), as
for own temperatures of equal value: nothing is cached across effects, before or after. The sub-point grids and the
Gauss-Legendre pieces are laid out per effect from the record's numbers (`ChooseLayoutBase`), the same in each.
`fixed` without a prior or a grid_max is no parameter, as on a target: bit for bit the own fixed temperature.

**What it lifts.** A target with a free temperature of its own must be used through one combination of beam,
detector and quadrature (`E_FOLD_CONFLICT`: the engine's parameter was the line's). A target naming a record may be
folded several ways: its effects are of one group. The refusal stays for an own temperature (and for screening),
with the record named in its message.

**Decided here** (the notes are silent): the record lives in `<targets>` (it is named by targets, as the shared
records of `<data>` are named by data sets), after `target` in the section's list; its one field is `value`, as a
`normalization`'s; the parameter's kind stays `Doppler` (kind 9: no new kind, row, chi^2 term or output column);
`ParameterRecord::effect` of a shared temperature is its first effect; a record nobody names is accepted without a
diagnostic and is no parameter, which is what an unused `normalization` record does (checked in the test); a
`grid_max` not above the value is refused at the build for a record (on a target the engine refuses it at set-up).

**Not done.** A shared screening potential or areal-density scale (the same mechanism would serve). Temperatures
tied by a relation other than equality. The old-format converter writes no `temperature` record (an old project has
no such group). The Qt program and the browser editor read the kind and the `or_refers_to` of the part from the
schema, as for `norm`; neither was built or run here.

**Tests.** `tests/shared_doppler_temperature` (fixed: byte-identical to own temperatures, also mixed and with an
unused record; fitted: one row, one prior (4 against 12), the gradient against finite differences 8e-9 and against
the sum of the own derivatives minus the two priors; a target through two folds; a fit recovering 330 K from 300 K;
the refusals; byte identity of record-free projects with the build before). `tests/pyazr/shared_temperature_test.py`
(the Jacobian column = the sum of the three own columns, exactly, = central differences 7e-11 with the grids held;
the prior row; save_fit's write-back). `experiment_build`, `experiment_schema` (the specs, the fixture).

## 17. The width of that distribution as a fit parameter (2026-12-22)

**What was missing.** The spread of section 15 is rarely known better than the thickness itself (a quoted "0.74 % to
5.4 %" is a range), and it acts where the areal density acts least: in the black resonances. Fixed, its uncertainty
is nowhere in the fit. The function already returned dT/dw.

**The form.** The width part of the field is the nuisance grammar of the areal density it sits under
(`areal_density <value> <unit> fixed|fit [prior <centre> <width>[%]]`), with two allowances:

    areal_density_spread gaussian|uniform <value> atoms/b|atoms/cm2|% [fixed|fit [prior <centre> <width>[%]]]

    areal_density_spread gaussian 5.4 % fit prior 5.4 1.0

- `%` stands in the unit's place (per cent of the areal density in use, as before);
- the mode may be left out, which is `fixed`: the form of section 15 keeps its meaning and its output. This is the
  one nuisance of format 3 with a default mode (`ValueSpec::percentOrModeless`, set on this part only; the schema's
  JSON says `"mode_optional": true` and lists `%` among the units).

The prior's centre and width are in the value's unit: with `%`, percentage points (`prior 5.4 1.0` is 5.4 +- 1.0 per
cent of n); `<width>%` is per cent of the centre, as for every nuisance. `fixed prior ...` is a fixed parameter
without a penalty, as for the areal density. `grid_max` is refused (`E_OUT_OF_RANGE`): the limits below are the
shape's, and no grid depends on the width.

**The parameter.** One per `sample` target whose field says `fit` or has a prior and that a loaded transmission
names: `<target>.areal_density_spread`, kind 17 `thickness_spread` (parameter_kinds.md), shared by every transmission
on the target (the field is the target's; `tests/sample_spread_fit` (c)). Its value is in the unit of
`ThicknessSpread::value`: atoms/b, or the fraction r of the areal density for a width written in `%` (0.054 for
`5.4 %`). The parameter files, `Parameter.value` and the prior's centre and sigma in pyazr are in that unit;
`save_fit` writes the fitted value back into the field in the unit it was written in (per cent, atoms/b, atoms/cm2),
mode and prior kept (`Project::parameterSources`).

**Limits and the start.** MINUIT limits [0, the shape's validity limit]: Gaussian rms n/3, uniform half-width n
(1/3 and 1 for a fraction). For a width in atoms/b the limit uses the n WRITTEN in the project: if the areal density
is fitted as well and moves below the written one, a Gaussian above n/3 is still the exact cut form, and a uniform
half-width above the fitted n is a NaN point (section 15); write the width in `%` when both are fitted. A start above
the limit is refused as before. A start of exactly 0 with `fit` or a prior is refused (`E_OUT_OF_RANGE`, with the
reason): <T> is even in the width, so dT/dw = 0 at 0 and a fit by gradient stays there; start at an estimate. During
a fit the width may reach 0: the value is then exp(-n s) and the derivative 0 (the hand-over clamps a value below 0,
which only a parameter file could hold, to 0).

**Where it plugs in.** The route of the sample thickness for the derivative, the module pattern of the angle offset
(`src/AngleScales.cpp`) for the parameter:

- the tree: `TransformSpec::spreadWidth`, a `ParamRef` of kind `ThicknessSpread` beside the thickness's; the
  transform reads the width from `Inputs::params` (`SpreadAt` in `experiment/src/Expression.cpp`) and `backProp`
  adds g c dT/dw to `Cotangents::params`. A relative width needs nothing more: dT/dn already carries r dT/dw
  (section 15), and dT/dr = n dT/dw is what `SpreadTransmission` returns for a fraction;
- `experiment::SampleSpreadSpec` (`SetupSpecs.h`; `BuildEffects.cpp` `SpreadOfSample`) -> `SampleSpreadParam`
  (`include/SampleSpreads.h`, `src/SampleSpreads.cpp`): the set-up (`WorkingCopy::SetUpSampleSpreads`), the
  parameter and its limits (`AddSampleSpreadParams`, last in the vector, after the angle offsets), the hand-over
  into `SegmentState::spread` (`WorkingCopy::FillSampleSpreadsFromParams`), the label, the index map
  (`ParamIndexMap::AppendThicknessSpread`);
- the point's inputs take the value from the segment's state (`PointInputs`, `src/ModelPass.cpp`); the adjoint and
  the Jacobian collect the cotangent as they collect the thickness's (`AddParamCotangents`,
  `GradAccum::thicknessSpread`, kind `'w'` of `GradEnergyTasks`);
- the prior: `PriorSource::kThicknessSpread` (`DiagonalPriors`), the objective's term "thickness-spread priors",
  `Total-Thickness-Spread-Chi-Squared` in `chiSquared.out`;
- the binding: the record's fields `spread_sample`, `spread_shape`, `spread_relative`, `spread_segments`.

Neither `src/AMatrixFunc.cpp` nor `src/WorkingCopy.cpp` was edited. An extrapolation on a sample with a fitted width
is calculated at the width written in the project (as at its written areal density: test segments have no
nuisance parameters); a parameter file's row applies to the data sets.

**Alternatives not taken.** A row of `ApparatusRows()` (kind 12, the recipe for a number of an apparatus record):
its derivative is a central difference of the whole chi^2, and the analytic dT/dw was there. The width as a second
number of the thickness kind (kind 10): that kind is one parameter per segment or thickness group with the
transform's n as its value; a width is one per target and has its own limits and prior. A required mode (`fixed`
written out, as every other nuisance): existing projects with the field would stop reading. An unbounded width with
the NaN of an invalid uniform as the wall: MINUIT's limits are the project's mechanism. One width shared by several
targets: not asked for (a `temperature`-like record would do it).

**Tests.** `experiment_thickness_spread` (the tree with the width as a parameter: value, backward, d/dw against
differences of the tree; 0 at 0). `tests/sample_spread_fit` (fixed = no mode, byte for byte, and byte-identical to
the build before; the gradient check on eight projects, Gaussian and uniform, `%` and absolute, alone and with the
areal densities, temperatures and abundances free, under Doppler and Doppler + a resolution; recovery of a known
width by MIGRAD and by LM, two data sets on one parameter, n and the width together; the prior's term by hand; the
round trip through `param.sav`; the limits; eleven refusals). `tests/pyazr/spread_fit_test.py` (the records and
bounds; the Jacobian's column against extrapolated central differences, 4e-10; `save_fit` verified and reopened: the
same vector and chi-squared). `inference_parameter_kinds`, `inference_parameter_index_map`,
`tests/pyazr/parameter_kinds_test.py` (the kind's row, its place, its name rebuilt from the record).

## 18. Fewer Doppler rows under a resolution: `doppler_rows` (2026-12-23)

**The cost.** Under a resolution kernel a transmission or yield needs the Doppler-broadened cross section at every
row of its transform, and a row is one Doppler integral over its window on the nodes of each term
(`FoldBroadeningRows`). The rows were the nodes: the point's own sub-points (the base kernel's premap, `ModelPass.cpp`)
or, for terms on grids of their own, the union of their nodes (`TermGridKernel`, section 14). The nodes resolve the
UNBROADENED cross section. For 238U with 235U, 234U and 236U at 30-40 eV, 300 K, under a time-of-flight resolution
that is 3,000 to 8,800 rows per data point, each reading nearly every node of the 238U term (the Doppler window is as
wide as the kernel's support): 8 to 47 million weights and about 10 CPU-seconds per point, at every evaluation. The
Doppler memo cannot help (the weights of three such points fill it) and the maps cannot be kept (36 GB for 201
points).

**What the field does.** The broadened cross section is smooth on the scale of the Doppler width, whatever the
unbroadened one does. `doppler_rows <N>` on the target replaces the rows by a uniform grid between the same first and
last row with a spacing of sigma_E/N, sigma_E the standard deviation in energy of the narrowest term's Doppler kernel
at the lowest row (`FoldDopplerSigma`: the kernel's window over twice `kConvolutionRange`, at the temperature the
windows are laid out for, so the rows do not move with a fitted temperature). The kernel then integrates the
transformed values linearly between rows, as it did between nodes (`FoldValuesOn`). When N rows per width would be
more rows than the nodes, the nodes are kept. A point whose terms share the base grid (one nucleus) gets the same
kernel when the field is given (`MakeTermGridFold`); without the field nothing changes for any project.

**The error.** Linear interpolation of a function smooth on the scale sigma_E: second order in 1/N. Measured on the
238U case above (201 points, eight threads; the largest change of a model value in units of the data error):

      N     wall     chi^2     largest change
      4     3.6 s   2418.60    0.50
      8     6.4 s   2420.80    0.13
     16    11.0 s   2421.45    0.032
     32    22.6 s   2421.62    0.008
     64    42.3 s   2421.67    0.002
    nodes  397 s    2421.69

A thick sample sharpens the transmission beyond the Doppler width (T = exp(-n sigma_D) falls from 1 to 0 over a
fraction of it on the flank of a black resonance), so N is the user's to converge, not a constant of the program.

**Checks.** `tests/sample_mixture_doppler` (h): 4 and 8 rows per width against the nodes (8e-5, 3e-5, falling), more
rows asked than nodes (identical, several nuclei and one), under a time-of-flight channel, the gradient against
finite differences with the field, the refusal without a `doppler` line.

**Not done.** No error estimate inside the run (the rows are laid out before any value exists). The rows are uniform
in energy over one point's support; a point spanning a large range of energy gets the spacing of its lowest row
throughout. Doppler alone, without a resolution, has one row per point and is not concerned.
