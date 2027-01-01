Output Files
============

AZURE2 produces several output files in the configured output directory. An
important distinction: while all **input** is in the laboratory frame, all
quantities in **output** files are in the **center-of-mass frame**.

Parameter Files
---------------

param.par
^^^^^^^^^

Contains the initial formal R-matrix parameters (energies, reduced width
amplitudes, etc.) derived from the Input File. Primarily a check file with
limited direct use.

param.sav
^^^^^^^^^

Contains the best-fit formal R-matrix parameters after a fit is completed. This
file can be loaded back into AZURE2 to reproduce a fit or to use as starting
parameters for subsequent calculations (extrapolation, reaction rate, etc.).
A parameter is named after the record it belongs to (:doc:`format3`). A sample's
isotopic abundances follow the level parameters as ``<sample>.isotope.<isotope>``
(:doc:`data_formats`). A target with electron screening adds its screening
potential (eV) as ``<target>.screening`` after the energy-shift parameters, a
fitted areal density ``<target>.areal_density`` (atoms/cm²) after those, and a
fitted Doppler temperature ``<target>.doppler`` (K) after the densities. A
transmission or yield data set whose sample thickness is fitted adds
``<target>.areal_density`` (atoms/barn) after the Doppler temperatures; a later
member of a thickness group is written as ``<target>.areal_density[<data set>]``
with its leader's value.

The data-set lines (``<data set>.norm``, ``<data set>.shift.offset``, ...)
belong to the data sets of the fit that wrote the file. A run without data -- an
extrapolation (**Calculate Segments Without Data**) or a reaction rate --
names its extrapolations' parameters after their own records and does not apply
the data sets' lines (the run log says so): an extrapolation's energies are the
ones its record asks for. ``pyazr``'s ``Session(file, extrapolations=True,
parameter_file=path)`` does the same.

``param.par`` and ``param.sav`` hold one row per parameter, ``name value
error``, the value with 17 significant digits (which read back to the same
double: a calculation from a fit's ``param.sav`` gives the fit's final
chi-squared to every printed digit; before 2026-11-28 the value had 8, and a fit
stopped away from its minimum moved by up to a few parts in 10^6 when
recalculated), after a first line ``#parametrization`` with the basis 0, 1 or 2
(standard, Brune, Park; :doc:`command_line`, "Brune and Park
parametrizations"), a comment line to positional readers such as
``numpy.loadtxt``. The rows are
matched **by name** when a file is read, by AZURE2 and by ``pyazr``: a name
the file lacks keeps its value from the project, and rows are appended as
parameters are added (``<data set>.shift.sqrt``, the THM ``cbkg_*``),
so read them by name in your own scripts too.

**Which level a number names.** A level's parameters carry its number over
the run's *active* levels (``energy_<n>``, ``width_<n>_<c>``), so switching a
level off or on renumbers every level after it. A second comment line,
``#levels <count> <key> <key> ...``, therefore lists which level each number
is: the key of level *n* is ``<IDs>:<J><parity>:<nucleus>``, its ID in
``<levels>`` (column 9; several joined by ``+``), J^pi and compound nucleus,
e.g. ``3:0.5+:1``. A file with the line is renumbered for the run that reads
it, which says so ("level(s) renumbered for this run's active levels"), and
the rows of a level that run does not have (switched off or removed) are not
applied ("not active in this run"); that level keeps the project's values. A
file without the line (written before 2026-12-06, or by a script) is read by
number as before, and refused when it names an ``energy_<n>`` beyond the run's
active levels, the mark of a level switched off since it was written: switch
the same levels on, or write the file again. (Before 2026-12-06 such a file
was applied with only a warning that a few names did not match, and every level
after the one switched off got its neighbour's values.) An older AZURE2 reads
``#levels`` as a name it does not know and says so once.

pyazr reads and writes the same line through the engine's own functions.
``pyazr.Session(file, parameter_file=path)``, ``Parameters.read`` and the rate
session renumber a file with the line as AZURE2 does, with a warning naming the
first level moved and the first not applied; a file without it that names an
``energy_<n>`` beyond the run's levels is read by number with a warning (AZURE2
refuses it). ``Parameters.write`` and ``param.mcmc`` carry the line, and each
level parameter's record has the key (``Parameter.level_key``) and the IDs
(``Parameter.level_ids``); ``pyazr.parameters.read_level_keys(path)`` gives a
file's keys and ``Parameters.level_keys`` a run's. (Until the same day pyazr
read a file with the line by number, as before the line.)

**Kinds of parameter.** A name is a label for people and files: AZURE2 does
not read from it what a parameter is. Each parameter carries its kind and what
it belongs to, set where the parameter is made; a name in a file is matched
whole. pyazr shows them as ``Parameter.kind`` and the owner fields
(``segment_key``, ``effect``, ``sample``, ``thm_experiment``, ...), and
``pyazr.parameters.parameter_kinds()`` lists the kinds. In the order of the
vector:

.. list-table::
   :header-rows: 1
   :widths: 14 30 18 38

   * - kind
     - name
     - unit
     - what it is
   * - ``energy``
     - ``energy_<n>``
     - MeV
     - level energy of level *n* (counted over all J groups)
   * - ``width``
     - ``width_<n>_<c>``
     - MeV\ :sup:`1/2`
     - reduced-width amplitude of level *n* in channel *c*, in the run's basis
   * - ``abundance``
     - ``<sample>.isotope.<isotope>``
     - 1
     - isotopic abundance (``<abundances>``)
   * - ``norm``
     - ``<data set>.norm``; a norm group's ``<norm record>.value``
     - 1
     - normalization of a data set
   * - ``shift``
     - ``<data set>.shift.offset``; a shift group's ``<energy_scale record>.offset``
     - MeV (lab)
     - constant energy shift of a data set
   * - ``shift_sqrt``
     - ``<data set>.shift.sqrt``
     - MeV\ :sup:`1/2`
     - coefficient of the :math:`\sqrt{E}` shift of a data set
   * - ``shift_fn``
     - ``<energy_scale record>.a<j>``
     - as the function defines
     - parameter :math:`a_j` of an energy scale's shift function
   * - ``screening``
     - ``<target>.screening``
     - eV
     - electron-screening potential of a target
   * - ``density``
     - ``<target>.areal_density``
     - atoms/cm²
     - fitted areal density of a target (or of its density group)
   * - ``doppler``
     - ``<target>.doppler``
     - K
     - fitted Doppler temperature of a target
   * - ``thickness``
     - ``<target>.areal_density``
     - atoms/barn
     - fitted sample thickness of a transmission or yield data set
   * - ``cbkg``
     - ``cbkg_<experiment>_...``
     - HOES amplitude (:math:`c_1` per MeV)
     - Re or Im of a THM coherent-background coefficient
   * - ``apparatus``
     - ``stopping_scale.<material>.<projectile>``, ``<record>.<field>.<parameter>``
     - the parameter's (1 for a stopping scale, MeV for a resolution width)
     - a number of an apparatus record a fit varies, last in the vector, one per sharing key: the stopping scale
       :math:`s` of one material and projectile (every target of that material crossed by that projectile has the
       stopping :math:`s\,\epsilon`; the target's ``stopping ... scale`` field), or a table kernel's own parameter
       written as a nuisance (``detector D`` with ``energy_resolution rectangular width 14 keV fit``:
       ``D.energy_resolution.width``, one for every data set naming ``D``).  Its prior adds
       ``Total-Stopping-Scale-Chi-Squared`` or ``Total-Kernel-Parameter-Chi-Squared`` to ``chiSquared.out``.
   * - ``radiative``
     - ``<record>.total_width``, ``<record>.branching.<final state>``, ``<record>.mixing.<final state>``
     - eV (total width), 1 (branching, mixing ratio)
     - a number of a level's ``gamma_decay`` record (:doc:`../user_guide/gamma_decay`): the total radiative width
       :math:`\Gamma_\gamma`, the branching :math:`b_f` to a final state, or its mixing ratio :math:`\delta_f`
       (Rose and Brink's sign), at the position of one of the level's photon amplitudes (one number per photon channel);
       the level's photon amplitudes are computed from them at every evaluation.  ``parameters.out`` ends with a
       block ``RADIATIVE DECAYS`` that gives every :math:`b_f` (the remainder too), :math:`\delta_f` and the
       partial widths they imply.
   * - ``isospin_shift``
     - ``<record>.shift``
     - MeV
     - the internal Coulomb energy shift of the isospin levels of one compound nucleus (an ``isospin_shift`` record,
       :doc:`../user_guide/levels_channels`); right after the level parameters.  Its prior, with the soft ties of the
       isospin levels, adds ``Total-Isospin-Chi-Squared`` to ``chiSquared.out``.
   * - ``isospin_mix``
     - ``<record>.amplitude``
     - MeV\ :sup:`1/2`
     - the amplitude of an isospin-forbidden channel of an isospin level (an ``isospin_mix`` record), which the
       channel's slot of the level follows; after the shifts.
   * - ``angle_shift``
     - ``<record>.offset``
     - deg
     - the offset :math:`d` of the detection angle of the data sets that name an ``angle_scale`` record
       (``angle_shift``, :doc:`data_formats`), one per record, after the apparatus parameters: the lab
       angle of the detected particle is :math:`\theta_\mathrm{lab} + d` (``frame lab``) or the c.m. angle
       :math:`\theta_\mathrm{cm} + d` (``frame cm``).  Its prior adds ``Total-Angle-Scale-Chi-Squared`` to
       ``chiSquared.out``.
   * - ``thickness_spread``
     - ``<target>.areal_density_spread``
     - atoms/barn, or 1 (a fraction of the areal density) when the width is written in ``%``
     - the width of the distribution of a ``sample`` target's areal density over the beam spot (the rms of the
       Gaussian or the half-width of the uniform distribution; the target's ``areal_density_spread ... fit``,
       :doc:`../user_guide/segments`), one per sample, shared by the transmissions measured on it, last in the
       vector.  Limits: 0 and the shape's (rms :math:`n/3`, half-width :math:`n`).  Its prior adds
       ``Total-Thickness-Spread-Chi-Squared`` to ``chiSquared.out``.

param.fit
^^^^^^^^^

The parameters at the point being evaluated, written during a fit every 100
evaluations, in the format of ``param.sav`` (``#parametrization`` line
included): the state of an interrupted fit, which can be read back as a
parameter file in either mode. Files written before October 2026 lack the
line, and a run under ``--use-park`` takes their amplitudes as Brune's.

parameters.out
^^^^^^^^^^^^^^

Contains the **physical** (observable) parameters resulting from the fit. If
the user wishes to use these as new starting values, they must be manually
entered into the **Levels and Channels** tab.

A partial width Γ is printed in keV, eV or meV with six decimals: the largest of
the three in which it prints as at least 1.000000 (a width of 0.9999999999 keV,
the round trip of a width entered as 1 keV, prints as ``1.000000 keV``).

relativistic.out
^^^^^^^^^^^^^^^^

Written with ``relativistic=1`` (:doc:`../user_guide/particle_pairs`). The
levels of ``parameters.out`` in the level-energy convention of the LANL code
EDA (ENDF ``KRL=1``): for each level its excitation energy :math:`E_x`, the
energy :math:`E_s = S_0 + T_0 + T_0^2/(2 m_0)` (:math:`T_0 = E_x - S_0` on the
reference pair of mass :math:`m_0`), the difference :math:`E_s - E_x` and the
factor :math:`dE_s/dE_x = 1 + T_0/m_0`; per particle channel the partial width
and reduced width amplitude, and the same times :math:`1 + T_0/m_0` and its
square root. The mapping is exact at each level energy; away from it the two
energy dependences differ at second order in :math:`T_0/m_0`.

normalizations.out
^^^^^^^^^^^^^^^^^^

One complete row per data segment whose normalization is fitted (a varied
normalization, or a member of a ``normgroup``): segment key, data file, angle
bounds and frame, energy bounds and frame, the fitted normalization and the
energy shift. It is a report only; the fitted normalizations are carried by
``param.sav`` and nothing reads this file back. (Before October 2026 every
other segment also left a row of six fields without key, file or angles.)

shifts.out
^^^^^^^^^^

Written when a segment's energy shift or :math:`\sqrt{E}` shift coefficient
is varied: one row per such segment with its key, data file, angle and energy
bounds, norm, ``shift`` (MeV) and ``sqrt_shift`` (MeV\ :sup:`1/2`).

When a data set has a shift function (an ``energy_scale`` record with a
``function``), the rows are followed by one line per function, starting with
``#``: the owning segment's key, the keys of every member, the function, the
constant shift (MeV), the parameters :math:`a_j`, the lowest and highest
original lab energies of the members' points (MeV), the total shift at those
two energies (MeV), and ``penalty``: the function's own prior penalty,
:math:`\sum_j ((a_j - a_j^0)/\sigma_j)^2` over the varied parameters
:math:`a_j` with a prior, exactly the shift-function part of the objective.
It does not contain the constant shift's prior, and a parameter whose prior
the prior covariance (``priorCovariance=<file>``) replaces is left out, as
the objective leaves it out (its term is in
``Total-Prior-Covariance-Chi-Squared`` of ``chiSquared.out``). A last line
``# Total-Shift-Chi-Squared:`` repeats the total of every energy-shift prior.
(Builds before 2026-11-16 printed the owner's shift priors minus the constant
shift's prior formed again, which subtracted that prior also when the prior
covariance had replaced it.)

thm_experiments.out
^^^^^^^^^^^^^^^^^^^

Written by a calculation with data when the ``<thm>`` block defines THM
experiments (``experiment[<name>]`` lines): per experiment its segments,
background, number of points, chi-squared, status, the shared profiled norm
and the background coefficients with their uncertainties and covariance, and,
where the experiment has them, the coherent-background values (``cbkg``
rows), the line-shape :math:`\zeta` and :math:`E_{sF}`, the spectator window
(``ps_node``, ``<T_s>`` and ``ps_table`` rows), the distortion factor
(``distortion:`` and ``distortion_point`` rows) and the DW vertex
(``vertex:`` and ``dw_vertex_point`` rows). See
:doc:`../theory/thm_implementation`, "THM experiments" and the sections of
each option.

Cross Section Output
--------------------

AZUREOut_aa=\*_R=\*.out
^^^^^^^^^^^^^^^^^^^^^^^^

Output from **Calculate With Data** and **Fit With Data** modes. The filename
encodes the entrance (``aa``) and exit (``R``) particle pair indices.

Nine columns:

.. list-table::
   :widths: 10 90
   :header-rows: 1

   * - Col.
     - Description
   * - 1
     - Center-of-mass energy (MeV)
   * - 2
     - Excitation energy (MeV): :math:`E_{c.m.} + S + E^*` of the entrance pair
       (for a beta-delayed segment, of the exit pair); before October 2026 the
       pair's :math:`E^*` was left out, so the column was low by it for an
       excited-state pair
   * - 3
     - Center-of-mass angle (degrees)
   * - 4
     - Fit center-of-mass cross section (barns or barns/sr), or the fitted
       analyzing power (dimensionless) for an analyzing-power segment
   * - 5
     - Fit center-of-mass S-factor (MeV b or MeV b/sr)
   * - 6
     - Data center-of-mass cross section (barns or barns/sr), or the measured
       analyzing power (dimensionless) for an analyzing-power segment
   * - 7
     - Data center-of-mass cross section uncertainty (barns or barns/sr)
   * - 8
     - Data center-of-mass S-factor (MeV b or MeV b/sr)
   * - 9
     - Data center-of-mass S-factor uncertainty (MeV b or MeV b/sr)

A data set with energy errors (the field ``energy_error``,
:doc:`../user_guide/x_errors`) has three more columns on its rows; the rows of
every other data set keep nine:

.. list-table::
   :widths: 10 90
   :header-rows: 1

   * - Col.
     - Description
   * - 10
     - :math:`\sigma_E` of the point, c.m. MeV (``.out`` of the lab frame: lab MeV)
   * - 11
     - the x contribution :math:`\sqrt{V_x}` in the units and frame of column 7
       (the spread of the prediction over :math:`\sigma_E`, frozen at the last refresh)
   * - 12
     - the effective error :math:`\sqrt{\sigma_y^2 + V_x}` the chi-squared divides
       by, in the units of column 7

When multiple segments share the same entrance and exit particle pairs, their
data are written to the same file in the order they appear in the **Segments**
tab, separated by a double blank line.

AZUREOut_aa=\*_R=\*.extrap
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Output from **Calculate Segments Without Data** mode. Same naming convention
as above. Five columns:

.. list-table::
   :widths: 10 90
   :header-rows: 1

   * - Col.
     - Description
   * - 1
     - Center-of-mass energy (MeV)
   * - 2
     - Excitation energy (MeV): :math:`E_{c.m.} + S + E^*` of the entrance pair
       (for a beta-delayed segment, of the exit pair); before October 2026 the
       pair's :math:`E^*` was left out, so the column was low by it for an
       excited-state pair
   * - 3
     - Center-of-mass angle (degrees)
   * - 4
     - Extrapolated center-of-mass cross section (barns or barns/sr), or the
       analyzing power (dimensionless) for an analyzing-power segment
   * - 5
     - Extrapolated center-of-mass S-factor (MeV b or MeV b/sr)

AZUREOut_sample_seg=\*.out / .extrap
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

One file per natural-target segment (``sample 1``, see
:doc:`../user_guide/segments`): the centre-of-mass energy, the weighted total
the segment is compared with, and one column per compound nucleus holding
that nucleus's abundance-weighted contribution, so the columns add up to the
total. ``.out`` for a data segment, ``.extrap`` for a test segment.

Uncertainty and Statistics
--------------------------

chiSquared.out
^^^^^^^^^^^^^^

One line per data segment, then a total::

    Segment#, Chi-Squared,  N,  Norm,  Norm-Chi-Squared
    1,823.88,17,1,0
    ...
    Total-Chi-Squared: 107456 Total-Norm-Chi-Squared: 0 Total-N: 415

``Chi-Squared`` and ``Total-Chi-Squared`` are the **data** term only;
``Norm-Chi-Squared`` is the separate penalty on a varied normalization, and
``N`` counts data points (not degrees of freedom). The ``Norm`` of a THM
segment is its profiled scale (shared by the segments of a THM experiment).
Under ``--use-park`` the total line ends with ``Total-Park-Chi-Squared``, the
:math:`J > 0` penalty. The quantity a fit actually
minimises is the sum of both — see :doc:`../user_guide/chi_squared`.
The totals line also carries the other prior terms when they apply (energy
shifts, abundances, screening, densities, Doppler temperatures, thicknesses,
scattering lengths); with a ``priorCovariance=<file>`` key in ``<config>`` it
ends with ``Total-Prior-Covariance-Chi-Squared: <value>``, the multivariate
prior :math:`(\mathbf{p}-\boldsymbol{\mu})^T C^{-1} (\mathbf{p}-\boldsymbol{\mu})`
at the run's parameters, written with 15 significant digits (the older fields
keep their 6).

This file is the quickest scalar check that a run succeeded.  After a fit,
check ``fitStatus.out`` too: ``chiSquared.out`` is written whether or not the
minimizer converged.

fitStatus.out
^^^^^^^^^^^^^

Written by every fit, whatever the fitter, with the same keys (and removed at
the start of a fit, so it never describes an earlier one)::

    minimizer      migrad
    fitter         migrad
    status         converged
    fitter_status  converged
    valid          1
    edm            6.06159e-08
    edm_goal       0.0002
    calls          489
    call_limit     none

``minimizer`` is the fitter that ran and ``fitter`` the one the switches chose
(rows of the fitter table, :doc:`../user_guide/fitting`): they differ when the
fitter that ran is the row named in the ``fallback`` column of the one chosen
(a least-squares fitter on a model without an analytic Jacobian).
``status`` is the outcome in the words every fitter shares: ``converged``,
``call_limit`` (stopped at the ``--max-calls`` limit), ``iteration_limit``
(LM's or GSL's 200 iterations), ``stopped``, ``invalid`` (MIGRAD's minimum is
not valid: EDM above its goal or no valid covariance) or ``failed``.
``fitter_status`` is the fitter's own word: MIGRAD's as ``status``; LM
``no_decrease`` (no damped step lowers the objective: a minimum within
rounding, ``valid 1``) or ``failed_jacobian``; GSL ``failed_<reason>``; NLopt
``converged_<reason>`` or ``failed_<reason>``.  ``valid`` is 1 when the fitter
reached a minimum by its own criterion.  ``edm`` and ``edm_goal`` are
MIGRAD's, ``none`` for the other fitters.  ``calls`` counts objective
evaluations (LM and GSL: residual passes).  ``call_limit`` is ``none``, the
limit with its source (``200 (--max-calls)``), or the limit followed by
``ignored`` for a fitter that does not honour one.

With a ``<scatteringLengths>`` block the totals line ends with
``Total-Scattering-Length-Chi-Squared``, the constraint term of
:doc:`../theory/scattering_length` (also part of the minimised sum); with a
``<modelData>`` section (:doc:`data_formats`) it also carries
``Total-Model-Data-Chi-Squared``, the sum over its data.  The two are the
parts of one term of the objective, "model data".
With a ``gamma_decay`` record (:doc:`../user_guide/gamma_decay`) the line
carries ``Total-Gamma-Decay-Chi-Squared``, the priors on the record's numbers
and the wall on a negative remainder; it is 0 for a record without a prior.
The same holds for ``Total-Park-Chi-Squared`` and
``Total-Abundance-Chi-Squared``; the file written through pyazr's
``write_outputs`` carries all three evaluated at the parameters it was
asked for (before October 2026 the API left them at zero or stale).

isospin.out
^^^^^^^^^^^

Written beside ``parameters.out`` when the project has ``<isospin>`` records
(:doc:`../user_guide/levels_channels`): the reference nucleus and every shift
with its threshold pair, every mix amplitude, and for every isospin level its
members, nucleus by nucleus: the fitted energy (formal, or observed in the
Brune basis), and per particle channel the boundary value (formal basis), the
factor, the fitted amplitude, whether it is free, derived, forbidden or soft,
and its isospin channel.  With soft ties the first lines give their penalty.
With ``tie_basis formal`` in a Brune run each member's line also gives its
formal energy and each amplitude its formal value at :math:`B_c = -l_c` (what
the soft ties compare), or ``formal: none`` with the reason for a J-group
that has no formal parameters there; a group kept in the Brune comparison for
the run (no formal parameters at the start) is listed in the first lines.

modelData.out
^^^^^^^^^^^^^

Written after every calculation and fit of a project with a ``<modelData>``
section (and copied to the run log): one line per datum with its name, its
quantity, the model value at the parameters of the run, the value and error
of the datum in the unit it is written in, the residual
:math:`(q - d)/e` and its :math:`\chi^2` (two lines, ``Re`` and ``Im``, for a
scattering length with an imaginary part), and the total, which equals
``Total-Model-Data-Chi-Squared``.

scatteringLengths.out
^^^^^^^^^^^^^^^^^^^^^

Written after every calculation and fit (the run log only names the file): the
s-wave scattering length of every channel spin of every particle pair at the
parameters of the run::

     Pair  Particles     J^pi           x      Re a0 (fm)      Im a0 (fm)  note
        1  p+7Be         1-        2.0438    1.706777e+01   -0.000000e+00
        1  p+7Be         2-        2.0438   -5.018396e+00   -0.000000e+00
        2  p+7Be         0-        2.0438    2.583014e+01   -0.000000e+00  no level in this channel (hard sphere)
        2  p+7Be         1-        2.0438    9.603285e+00   -2.637272e-01

``x`` is :math:`(8Z_1Z_2e^2\mu a/\hbar^2)^{1/2}` (0 for a neutral pair).  A
nonzero imaginary part means a channel with a lower threshold is open; a
channel spin in which no level has a width gets the pure Coulomb (hard-sphere)
value and the note.  A pair with a nuclear potential is not computed (``nan``,
"not computed: the pair has a potential"; an s wave with an interior background
says so): the formula takes the point-Coulomb functions at :math:`E = 0`, not the
potential's; the phase shifts with the effective-range expansion, or the
potential's own a and r (the Potential panel, ``Session.potential_scattering_length``),
are the way there.  The measured lengths of the ``<scatteringLengths>`` block
follow, each with its model value and :math:`\chi^2`, and their total.

covariance.out
^^^^^^^^^^^^^^

Written with ``chiSquared.out`` when data segments carry a ``covariance``
block (:doc:`data_formats`): one line per covariance file, with the number of
fitted rows, the rows of the file, the segments, :math:`\chi^2 = r^T M^{-1} r`
and, for comparison, :math:`\sum r_i^2` (the same points with their
correlations ignored), and the number of ``relvector`` terms.

covarianceModel.out
^^^^^^^^^^^^^^^^^^^

For covariance files with ``relvector`` terms: the model :math:`m` they were
built with, frozen at the first evaluation of the run (and appended again at
every refreeze from pyazr), one line per fitted row: the row of the
covariance file, the segment key, the lab energy and angle, the data value,
:math:`m` and the uncertainty used, all in the units of the data file. With
it the :math:`\chi^2` of the run can be reproduced.

param.errors
^^^^^^^^^^^^

Contains the reduced width amplitudes and their asymmetric uncertainties from a
MINOS error analysis.

covariance.dat
^^^^^^^^^^^^^^

Written by a fit (MIGRAD, ``--use-lm``, MINOS) when the
cross-section uncertainty band is on (``--covariance-band``), and read back by a later run's band. It is the covariance of the
fit's free parameters the band propagates: the **level energies and reduced-width amplitudes**, the THM coherent
background, and (since 2026-11-18) the **free parameters of targets, samples and apparatus** that change the model
of a point (isotopic abundances, screening potentials, areal densities, Doppler temperatures, sample thicknesses,
stopping scales and kernel parameters); normalizations and energy shifts, which scale or move the data and not the
model, are left out. Its order is the parameter vector's (``param.sav``'s order with every fixed and every other
parameter dropped), in
``param.sav``'s space (Minuit's external parameters: MeV and the reduced-width
amplitudes of the run's parametrization). MIGRAD's is HESSE's matrix, a
least-squares fit's :math:`(J^TJ + \text{priors})^{-1}`. With
``--scale-covariance`` it is multiplied by the reduced χ² when that is above 1.
The matrix is written one row per line; since 2026-11-05 it is preceded by
``#columns <name> ...`` (the column parameters' names; not written when a THM
coherent background is free) and, when scaled, ``#scaled <factor>`` -- comment
lines that ``numpy.loadtxt`` and older builds skip. The engine's reader keeps the
names: a later run with fewer band parameters (an extrapolation after a fit with a
free areal density, which the extrapolation has not) takes the matrix on its own
columns by name, which is exact because its curves do not depend on the others.
The band of each point is :math:`\sigma^2 = g^T C g`, with g the derivatives of
the point's model in the columns: the adjoint's for the level parameters, central
differences of the model (step :math:`10^{-6}(|x|+1)`) for the target and
apparatus parameters. ``pyazr.prior_from_fit`` turns it and
``param.sav`` into a prior covariance file (:doc:`../user_guide/chi_squared`).

covariance_matrix.out
^^^^^^^^^^^^^^^^^^^^^

Contains the covariance and correlation matrices from a MINOS calculation,
providing a complete description of parameter correlations.

covariance.dat
^^^^^^^^^^^^^^

The parameter covariance a fit saves for the cross-section uncertainty band
(``--covariance-band``, or the band question of the CLI): the free level
energies, reduced widths and THM ``cbkg`` values, one row per free parameter.
A later calculation without data reads it for the band of an extrapolation;
``pyazr.bands.load_covariance`` reads it too.

Other Files
-----------

intEC.dat
^^^^^^^^^

External capture integral values for data segments. This file can be reused to
speed up subsequent calculations, as long as:

- No calculation segments have been added or removed.
- No levels of a new :math:`J^\pi` have been added or removed.
- No channels have been added or removed.
- The channel radius has not changed.
- The integration grid has not changed: target thickness, energy straggling,
  convolution width and the adaptive-grid settings all move the sub-point
  energies the integrals are evaluated at.
- The hybrid potential is the same.
- Relativistic kinematics (``relativistic=1`` in ``<config>``) are on or off as
  before: the switch changes every channel's eta, rho and flux factor (it was
  missing from the signature before October 2026; a file written with it off is
  no longer read back by a run with it on).
- The Coulomb table is the same, or is off as before (``--no-coulomb-table``):
  the integrals take their Coulomb waves from it.  The table is recognised by
  what it holds (its header and a hash of its values), not by its file name or
  date, so a copy of the same table elsewhere reuses the file and a rebuilt
  table with other settings does not (before November 2026 the table was not in
  the signature at all).

Energies, widths, and ANCs of the R-matrix levels can be changed freely while
reusing this file; the energy of an external-capture final state cannot, since
it enters the integrals.

AZURE2 checks this itself.  Beside the file it writes ``intEC.dat.sig``, a
64-bit hash of every energy an integral is evaluated at and of every input the
integrals depend on.  When a saved file is offered for reuse, both its number of
amplitudes and its signature must match the calculation at hand; otherwise a
``WARNING`` says why and the integrals are recomputed.  A file with no
signature -- written by an older AZURE2, or copied without its ``.sig`` -- is
recomputed once, with a warning, and gets one.

With the external-capture energy tables (the default, see
:doc:`../developer/ec_table`) computing the integrals afresh costs seconds even
with resolution or target integration, so reusing the file saves little.  The
file stores every digit (17 significant), so a reused file gives the same
:math:`\chi^2` as the fresh calculation that wrote it.  Before 30 October 2026
it stored six, which moved segment :math:`\chi^2` values by up to about 1e-5
relative (the ``tests/13N`` total by 0.62); such files carry an older signature
and are recomputed once.

intEC.extrap
^^^^^^^^^^^^

Same as ``intEC.dat``, but for the calculation (extrapolation) segments; its
signature is ``intEC.extrap.sig``.

intEC.dat.columns, intEC.extrap.columns
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The external-capture amplitudes of the last set-ups, kept a column at a time:
one capture pathway of one data set at all its energies.  When a file of
integrals no longer matches the project, the columns that do not depend on what
changed are taken from here and only the others are computed; the run says how
many.  Changing one ``wave`` of a hybrid potential, as a fit of the potential
does at every step, then recomputes only the pathways that read that partial
wave.  The amplitudes are the same, digit for digit, as those of a full
computation.

Such a run prints ``NOTE: '<file>' was computed for different inputs`` and,
after the set-up, ``External capture: R of T columns of amplitudes ... were
taken from earlier runs``.  Without columns to take from it prints the warning
that the file was computed for a different integration grid or different
inputs and recalculates every integral.

The file is binary and is written only for a project with ``wave`` entries in a
potential, and only by runs that reuse integrals: a ``pyazr`` session, or the
command line with ``--capture-amplitudes=FILE``.  It holds the last three
versions of each column.  It can be deleted at any time; a damaged file is
ignored and replaced.

reactionrates.out
^^^^^^^^^^^^^^^^^

Contains temperatures (in GK) and calculated reaction rates
(in cm\ :sup:`3` mol\ :sup:`-1` s\ :sup:`-1`) from the **Calculate Reaction
Rate** mode. With the exit pair "Total capture" (key ``-1``) the rate is the total
radiative capture rate, summed over every capture pair of the entrance nucleus.

cross_section_grid.dat
^^^^^^^^^^^^^^^^^^^^^^

The energy grid the reaction rate integrated: centre-of-mass energy (MeV), the
angle-integrated cross section (b) and the S-factor (MeV b) at every node (48 per
decade from 0.1 eV to 50 MeV, plus a cluster around every level of the parameters
being evaluated). The rate is the integral of a spline of ln σ against ln E
through these points, so this file is the first thing to plot when a rate looks
wrong.

samples.mcmc
^^^^^^^^^^^^

The MCMC chain, as CSV, one row per walker per step::

    step,walker,logprob,loglikelihood,logprior,param0,param1,...

Every accepted state appears exactly once, including the repeated states a
rejected proposal contributes — that repetition is how a Markov chain carries
probability mass, so the file must not be deduplicated. ``logprob`` equals
``loglikelihood + logprior`` exactly. See :doc:`../user_guide/mcmc` for how to
load it and what to check before using it.

walkers.mcmc
^^^^^^^^^^^^

The position of every walker after the last step of an MCMC run, rewritten
after every step. Its purpose is resuming: a continued run picks the ensemble
up where it left off instead of re-scattering the walkers and splicing a fresh
burn-in into the middle of the chain. A continued run reads the ensemble from
the last whole step of ``samples.mcmc`` first and uses this file only if that
cannot be read (:doc:`../user_guide/mcmc`, "Resuming").
