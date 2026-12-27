# narrow_level_node — a level too narrow for mesh nodes does not change a fold

A level whose widths are all at or below 1e-6 eV gets no nodes of its own on the shared mesh
(`AdaptiveIntegrationGrid`, "skip levels with no widths"). The mesh's smooth nodes are multiples of a power of two in
E_x (`docs/upgrade/energy_grid.md` section 2.8), so such a level at a binary-round energy (13.5, 15.0, 19.25 MeV) had a
node exactly on it. There the resonance term is its peak whatever the width, and the fold weighed that value with the
node's whole interval: a level of 1e-9 eV changed a folded data set by a finite amount that did not depend on its
width (found in a d + t level search, where candidate levels seeded at round energies with tiny widths moved chi2).

The mesh now moves a node that lies within 1e-9 MeV of such a level to 1e-9 MeV from it (`MeshPlanner.h`,
`kMeshAvoidReach`; section 2.8a of the design note).

`check.sh` runs `tests/beam_spread_ay` as it is and with one more 1- level (width 1e-9 eV in one channel) at 19.25
and 19.1875 MeV, both on nodes, and at 19.2501 MeV, on none: every model value must stay within 1e-6 of the run
without the level. Before the fix the first two moved the model A_y by 2.0e-4 and 1.8e-4 (chi2 3760.95 to 3761.14 and
3760.89); with it by 3e-10 and 1e-10. The project is built by the script from `tests/beam_spread_ay`; nothing is
stored here.
