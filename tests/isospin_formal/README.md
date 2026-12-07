# isospin_formal

Soft isospin ties on formal parameters in a Brune run: `isospin_reference ... tie_basis formal` (`include/IsospinTies.h`,
`include/IsospinFormal.h`). In the Brune basis the ties of `<isospin>` act on observed energies and Brune amplitudes;
with `tie_basis formal` the soft ties compare, at every evaluation, the formal parameters at B_c = -l_c of each tied
J-group, transformed from all of its Brune levels (background poles included), as Hale's relations are stated
(Brune, PRC 102, 034328 (2020), Sec. VII). Every isospin level must be soft; hard formal ties are the formal basis's
(`--no-brune`).

`check.sh path/to/AZURE2` uses the toy A = 4 model of `tests/isospin_levels` (`models/iso_soft.azr`, with the T=0
level made soft too, so that the 4He J-group holds two soft-tied levels that mix). Its header lists the checks, (a) to
(h): the report and the penalty recomputed from the formal values; the formal values against a `--no-brune` run; the
soft slots' start; the gradient check through the formal rows; MIGRAD against least squares; the refusals (a hard
level; a tied group with no formal parameters, named at the start); one level per group; the choice made at the
run's start when a parameter file sets it (CLI and pyazr `parameter_file=`).
