Experimental Effects Tab
========================

.. note::

   This page describes the ``.azr`` content through the fields of the Qt setup
   program; where a tab of this version differs (records of project format 3),
   :doc:`graphical_interface` says how, and how to do the same from the command
   line and with ``pyazr``.

The **Experimental Effects** tab is used to apply corrections for experimental
effects such as beam energy loss in targets, beam energy resolution, detector
geometry, and energy straggling.

.. warning::

   The target integration and beam resolution convolution routines implemented
   in AZURE2 are basic and may not cover all experimental situations. The
   developers strongly recommend evaluating these routines on a case-by-case
   basis. Modifications to the source code may be necessary for specific
   experimental setups.

.. warning::

   There are known issues when using both the target convolution and target
   integration routines simultaneously. Exercise extreme caution if combining
   these options.

Overview
--------

The experimental effects are modeled as:

.. math::

   F(E_0) = \int_{E_0 - \Delta}^{E_0} \frac{\sigma(E')}{\epsilon(E')}
   \int_{-\infty}^{+\infty} g(E - E_0) \, dE' \, dE

where :math:`\sigma(E')` is the true cross section, :math:`g(E' - E)` is a
spreading function representing the beam energy distribution, and
:math:`\epsilon(E')` is the stopping cross section.

The spreading function is a Gaussian:

.. math::

   g(E - E_0) = \frac{1}{\sqrt{2\pi}\,\sigma_b}
   \exp\left(-\frac{(E - E_0)^2}{2\sigma_b^2}\right)

The folds of a charged entrance pair are computed on nodes that start 1 keV
(c.m.) above the entrance threshold; nothing below that energy enters such a
folded point.  A point whose target, beam or detector effect reaches no energy
above 1 keV is refused at the set-up with a message naming the point: take the
effect off that data set.  A point whose kernel only reaches below 1 keV in its
tail is averaged over the part above.  A neutral entrance pair (neutrons) has
no such floor: its kernels (beam spread, rectangular or triangular resolution,
``udr``, target layer, free-gas Doppler window) reach down to
:math:`10^{-6}` of the point's energy, so a resolution or sample fold in the
resolved-resonance range, at eV energies and at thermal points, is computed
(``tests/doppler_low_energy``, ``tests/fold_below_floor``).  One case is
refused: a beam, resolution or target kernel so wide that it reaches zero
energy (a 10 meV spread at a 25 meV point), where the fold is not accurate.  Earlier builds
refused a neutron point below 1 keV with a beam spread or a target layer, and
cut the kernel of a point just above 1 keV at that energy.

The prior of a fitted number
----------------------------

Every number of a format-3 record that a fit may vary (a norm, an energy shift's offset, sqrt and function terms, an
isotope's abundance and ``isotope_sum``, the screening potential, the areal density, the Doppler temperature, a
sample's thickness, the stopping scale, a kernel's parameter) is written ``<value> [<unit>] fixed|fit [prior <centre>
<width>[%]]``.  One rule holds for all of them: the fit **starts** at ``<value>``, and the prior adds
:math:`((p - c)/w)^2` to :math:`\chi^2` with :math:`c` the ``<centre>`` **as written** and :math:`w` the width (a
width with ``%`` is per cent of the centre).  The start does not move the prior: a fit continued from its fitted
values (the project ``pyazr``'s ``save_fit`` writes, with the fitted value and the original prior) pays the prior of
the fit it continues.  Example, an abundance started at 0.0036 under a prior 0.0037 ± 0.0002:

.. code-block:: text

   target natN
       kind           none
       isotope        15N 0.0036 fit prior 0.0037 0.0002

gives ``Total-Abundance-Chi-Squared: 0.25`` in ``chiSquared.out`` before the first step.  The grids and the limits of
a fitted density, temperature, stopping scale or kernel parameter are laid out from the prior's centre (``grid_max``
sets the upper end), so a fit continued from its fitted values gives the fit's :math:`\chi^2` and its limits; a start
outside the range laid out from the centre is laid out from the start, and a line of output says so.  A parameter
without a prior is laid out from its value, so its continued fit is laid out anew unless ``grid_max`` is written.
(Until 2026-11-13 several kinds took the start as the centre, or refused a centre away from the value; see
``docs/upgrade/parameter_kinds.md`` section 4.)

Managing Experimental Effects
-----------------------------

- Click **+** to create a new experimental effects entry.
- Select an entry and click **-** to delete it.
- Double-click to edit.

.. note::

   Experimental effects entries apply to both data segments and calculation
   segments simultaneously. Remember to enable or disable them appropriately
   depending on the calculation being performed.

Add Experimental Effect Dialog
------------------------------

Associated Segments
^^^^^^^^^^^^^^^^^^^

The **Segments List** field specifies which calculation segments (from the
**Segments** tab) this experimental effect applies to. Enter segment numbers
using:

- Comma-separated values: ``3,4,5,7,8,9``
- Ranges: ``3-9``
- Combinations: ``3,6,7-14``

The list follows the data segments when they are moved or deleted in the
**Segments** tab (see :doc:`segments`).

Integration Points
^^^^^^^^^^^^^^^^^^^

The number of points used for numerical integration when computing energy
convolution or target integration. The required number depends on how rapidly
the cross section changes with energy. Adjust using the spinner or enter a
value directly.

Where the sub-points go
^^^^^^^^^^^^^^^^^^^^^^^

Every effect that integrates over energy (beam spread, target integration, a
beam profile, a numerical resolution function) evaluates the cross section on
a grid of sub-points around each data point. The grid is adaptive: fine at the
narrow resonances inside the integration range and coarse elsewhere. Three
settings in the dialog shape it:

**Integration Points**
   The coarse step is the integration range divided by this number. It is not
   a limit on the number of sub-points: each narrow resonance adds its own.

**Resonance Width Multiplier** (column *Width Mult.*)
   How far the fine, evenly spaced core of the grid reaches on either side of
   a resonance, in widths. Beyond it the step grows geometrically, a fixed
   fraction of the distance to the resonance (0.05 at 50 points per width for
   a 2-width core, growing as the square root of the core for a wider one),
   until it reaches the coarse step, so the resonance's tails are resolved
   too. A pure Gaussian convolution (no target integration, no beam profile)
   whose ``<targetInt>`` line leaves the multiplier out uses a 2-width core;
   an explicit value, and target integration, keep 20.

**Points Per Width** (column *Pts/Width*)
   The step in the core is the resonance's particle width (the sum of its
   open particle-channel widths) divided by this number.

Each resonance's lattice (core and tails) is a fixed function of its energy
and width, never of the integration range, so overlapping ranges sample a
resonance at the same energies. The anchors are quantized -- the width to a
power of 1.25 and the energy to a quarter of that width -- so a re-placed grid
changes only when a level moves by about a quarter width or its width by about
25 %, and a finite-difference step almost never straddles a change. Where the
lattices of several resonances overlap, each energy keeps only the points of
the finest one there; the coarse step fills in where none is finer.

.. note::

   This branch (thm) keeps this grid (thm 02ae97b); AZURE2's ``dev`` branch
   fixed the same narrow-resonance tail error differently, with graded tails
   that move continuously with the resonance (dev d216517, 22 October 2026).
   Both resolve the tails; numbers differ between the two branches for
   segments with target integration or folding near narrow resonances (see
   ``MERGE_NOTES.md``, section A). Before either fix the fine part ended in a
   single coarse step whose far end was fixed by the integration range: for a
   resonance much narrower than the coarse step the integral was up to 8 %
   (a 0.8 eV level under a 10 keV target integration) to 16-38 % (THM
   resonances under a Gaussian fold) off, and as the grids are laid out again
   at every evaluation, that error changed as a fit moved the level.
   ``tests/reference/adaptive_grid_reference_test`` (dev's) checks the grid
   against the exact integral of a Lorentzian moved across a fixed window.

The resonances are found from the current level energies and widths, shifted
by the segment's energy shift. The grids are laid out again at every
evaluation, so when a fit moves a narrow level or a segment's energy shift,
the fine part of the grid moves with it. A grid whose resonances have not
moved keeps its sub-points, so this costs little: in the natural-neon example
(:doc:`../examples/natural_neon`, 29,322 grids) 0.1--0.5 s in an evaluation
of about 80 s. When many levels have moved at once, as in the first
evaluation of a session opened on a project far from its parameters, it takes
10--20 s to redo a few thousand grids.

.. note::

   Before October 2026 the grids were placed once, from the level parameters
   in the project file, and kept for the whole session. A fit that moved a
   narrow level then integrated it on a grid built for its old position, and
   the χ² of a fitted model depended on the file the session started from:
   in the natural-neon fit, 25,773.96 from the starting project and 25,776.08
   from the fitted one, at the same parameters. Both now give 25,776.08.
   Recalculated with a current version, folded segments of older fits can
   therefore move slightly. The command-line option ``--no-grid-replacement``
   (pyazr: ``replace_grids=False``) restores the old behaviour for comparison
   with older results; the GUI always lays the grids out again. Segments with
   external capture keep their first grid either way.

Gaussian Beam Spread
^^^^^^^^^^^^^^^^^^^^

Check **Gaussian convolution** to average the calculated cross section over a
Gaussian distribution of beam energies about each data point,

.. math::

   Y(E_0) = \frac{\int K(E'; E_0)\, \sigma(E')\, dE'}{\int K(E'; E_0)\, dE'},
   \qquad K \propto \exp\!\left[-\frac{(E' - E_0)^2}{2\,\sigma_b(E_0)^2}\right],

integrated over :math:`E_0 \pm 5\sigma_b` and normalised by the kernel's own
integral, so a constant cross section is reproduced exactly. (Before 26
October 2026 a direct-data segment was integrated over :math:`\pm 3\sigma_b`:
the 0.27 % of the kernel's weight beyond it was dropped and the rest rescaled,
which next to a strong resonance lost real cross section, 2-4 % within a few
:math:`\sigma_b` of it. Every kernel -- beam spread, straggling, energy
convolution -- now reaches :math:`5\sigma_b`, as the Gaussian fold of a THM
segment always did.)

**sigma [MeV, lab]**
   The standard deviation :math:`\sigma_b` of the beam energy spread (not the
   FWHM; FWHM :math:`= 2.355\,\sigma_b`), in **MeV** in the laboratory frame
   (``0.001`` for 1 keV); AZURE2 converts it to the centre of mass. Enter a
   number for a constant width, or an expression of the laboratory energy
   ``x`` (MeV) for a resolution that varies across the segment -- a
   time-of-flight measurement, for instance, where
   :math:`\sigma_E/E = 2\sigma_t/t` gives :math:`\sigma_E \propto E^{3/2}`,
   ``a0*x^1.5`` with one parameter. The parameters ``a0``, ``a1``, ... take
   their values from the table that appears for an expression. Experimental
   resolutions are quoted in the laboratory frame, so no conversion is needed.
   A number and an expression are the same kernel; in the project file a number
   is kept in the line's constant-sigma field, an expression in its equation
   field with the ``sigmalab`` keyword.

.. note::

   Projects saved before October 2026 wrote an energy-dependent width in a
   different convention: the expression was evaluated at the **centre-of-mass**
   energy and its value taken as the c.m. width. Such lines (recognisable by the
   absence of the ``sigmalab`` keyword in the ``<targetInt>`` line) still
   compute that way, and for such a line the dialog shows a frame row marked
   "c.m. (legacy)" with a button to convert the expression to the laboratory
   form, an exact rewrite
   :math:`\sigma_{\rm lab}(x) = \sigma_{\rm cm}(F x)/F` with
   :math:`F = m_t/(m_p + m_t)` of the segment's entrance pair. Before October
   2026 the constant-sigma kernel was also integrated over only
   :math:`\pm 3\sigma_b` and not normalised, so convolved segments came out
   0.27 % low (the Gaussian's weight outside :math:`\pm 3\sigma_b`); the
   kernel of today, integrated over :math:`\pm 5\sigma_b` and normalised by
   its own integral, removes that.

Target Integration
^^^^^^^^^^^^^^^^^^

Check **Include Target Integration** to account for beam energy loss in the
target. The yield is computed as

.. math::

   Y(E_0) = \frac{1}{N} \int_{E_0 - \Delta}^{E_0} \frac{\sigma(E')}{\epsilon(E')}\, dE',
   \qquad \int_{E_0 - \Delta}^{E_0} \frac{dE'}{\epsilon(E')} = N ,

where :math:`N` is the areal density entered below and :math:`\epsilon(E)` the
stopping cross section entered below. The energy loss :math:`\Delta` is the
exact range integral: the energy at which the beam has crossed the areal
density :math:`N`, so a constant cross section is reproduced exactly. (Before
October 2026 the first-order :math:`\Delta = \epsilon(E_0)\,N` was used; with
a stopping cross section that rises through the target, as it does for every
ion above the Bragg peak, that put the back edge 2-8 % too shallow for
targets of 5-20 % energy loss and gave a flat cross section a yield low by
the same fraction, a distortion that grows towards low energy.)

Target integration does not apply to a THM segment (its energies are
reconstructed x + A energies, not beam energies in a target), and AZURE2
refuses it there; use the Gaussian convolution for the THM resolution.

**Active Density** (atoms/cm\ :sup:`2`)
   The areal density of the active target material (the nuclei producing the
   reactions of interest in a mixed-material target).

   A density of **0** means an infinitely *thick* target: the yield per
   incident particle,

   .. math::

      Y(E_0) = \int_{0}^{E_0} \frac{\sigma(E')}{\epsilon(E')}\, dE' ,

   with no division by :math:`N`; every point integrates down to 1 keV, and a
   beam spread or straggling on the same line is folded in as for a thin
   target. (Before October 2026 the thick-target case was handled by
   overwriting the line's density at its first point, which left that point
   with a yield of exactly 0 whenever a beam spread or straggling was on the
   line; a thin target whose stopping cross section evaluated to zero or
   below at some energy silently became thick from that point on. The latter
   is now an error.)

**Stopping Cross Section**
   The effective stopping cross section must be entered as a continuous function
   of energy using a parameterized equation:

   - The variable ``y`` represents the stopping cross section, in
     MeV cm\ :sup:`2` per *atom* (or per whatever entity the density counts --
     see below). Tabulated values in eV per 10\ :sup:`15` atoms/cm\ :sup:`2`
     (SRIM, Ziegler) are converted by dividing by ``1e21``.
   - The variable ``x`` represents the laboratory energy in MeV.
   - Parameters are labeled ``a0``, ``a1``, ``a2``, etc.

   **Example** -- a second-order polynomial with 3 parameters::

      y = a0 + a1*x + a2*x^2

   Set the **Number of Parameters** to ``3`` and enter the values for ``a0``,
   ``a1``, and ``a2`` in the table.

   In project format 3 a target can instead say ``stopping evaluation``: the
   engine then takes SRIM-2013's stopping of the target's ``composition``
   (cite SRIM) per active atom, and ``pyazr.stopping`` gives the same numbers
   (:doc:`../reference/data_formats`).

**Compound and mixed targets: one stopping power is enough, but it must
be normalized to the same thing the density counts.**

   The stopping cross section and the areal density enter the calculation
   only through their product (the energy loss :math:`\Delta = \epsilon N`)
   and through :math:`1/(N\epsilon)` in the integrand, so any pair
   :math:`(\epsilon, N)` that refers to the *same entity* gives the same
   yield. You do not need a separate "compound" and "effective" stopping
   power; you need the one that matches your :math:`N`. For a target
   A\ :sub:`x`\ B\ :sub:`y` in which A is the reacting nucleus, Bragg's rule
   gives the stopping cross section per molecule
   :math:`\epsilon_{\rm mol} = x\,\epsilon_A + y\,\epsilon_B`, and the three
   consistent choices are

   ============================  =================================================  ==========================
   entity                        stopping cross section :math:`\epsilon`            density :math:`N`
   ============================  =================================================  ==========================
   active atom (recommended)     :math:`\epsilon_A + (y/x)\,\epsilon_B`              active atoms / cm\ :sup:`2`
   molecule                      :math:`x\,\epsilon_A + y\,\epsilon_B`               molecules / cm\ :sup:`2`
   average atom                  :math:`(x\,\epsilon_A + y\,\epsilon_B)/(x+y)`       *all* atoms / cm\ :sup:`2`
   ============================  =================================================  ==========================

   The mistakes are the mixed pairings: the pure-element :math:`\epsilon_A`
   with the active density (the energy loss is missing the
   :math:`(y/x)\,\epsilon_B` term -- for TiN or Ta\ :sub:`2`\ O\ :sub:`5` a
   large fraction of it), or a per-average-atom value with the active
   density (the loss is too small by :math:`(x+y)/x`).

   ``stopping evaluation`` does this for you: it divides the material's
   stopping per atom by the atom fraction of the active nucleus's element,
   the first row of the table, ready to pair with the active density.

   .. warning::

      Before September 2026 the GUI's compound stopping fetch returned the
      *average-atom* value (each element weighted by its stoichiometry divided
      by the *total* stoichiometry). A ``<targetInt>`` entry written by such a
      GUI for a compound target is consistent only with the areal density of
      **all** atoms; with the active density it makes the target too thin by
      :math:`(x+y)/x`: multiply its equation by that factor.

   If the experiment reports the energy loss in the target directly (for
   example "the target thickness corresponded to 1.5 keV at the resonance"),
   that number is more reliable than a stoichiometry and a nominal thickness:
   choose :math:`N` so that the energy loss reproduces the quoted value at
   the energy of interest (:math:`N \approx \Delta/\epsilon(E_0)` for a thin
   target; a few per cent more for a target of 10-20 % energy loss, since
   :math:`\epsilon` rises through it).

.. note::

   **Energy shifts under target integration.** A segment's energy shift
   (constant, :math:`\sqrt{E}` or shift function, :doc:`segments`) is a
   calibration of the measured beam energy: the folded value of a point
   measured at :math:`E` with the shift :math:`s` is the folded value of the
   same point without a shift at the beam energy :math:`E + s`.  The stopping
   power is taken at the shifted energies, so the target thickness, the back
   edge of a layer, the reach of an infinitely thick target and the straggling
   are those of the true beam energy; the beam spread and the resolution
   kernels are centred on the shifted energy, and the resonance-anchored nodes
   stay where the levels are.  The same holds for every kernel whose shape
   depends on the energy (since November 2026): a beam spread given as a
   formula :math:`\sigma(E)` reaches 5 :math:`\sigma` of the shifted energy, a
   beam profile's reconstructed-energy window moves with the shift and its
   detailed-balance weight is normalised at the shifted energy, a UDR
   kernel is read from its table (and its logarithmic channel formed) at the
   shifted energy, and a free-gas Doppler window is that of the shifted energy.
   (Before, the detailed-balance norm and the UDR table were those of the
   unshifted energy and these supports were translated: up to 0.9 % on a UDR
   point and 0.4 % on a beam-profile point for a 3 keV shift.)  (Until November 2026 the stopping and the target
   thickness stayed those of the unshifted energy, an error of
   :math:`(\mathrm{d}\ln\epsilon/\mathrm{d}\ln E)\, s/E` on a yield on a
   resonance, 0.9 % for a 10 keV shift at 270 keV.)
   (Before October 2026 each sub-point moved by the shift at its own energy,
   which for a :math:`\sqrt{E}` shift or a shift function stretched the
   integration window by :math:`1 + \mathrm{d}s/\mathrm{d}E` -- a yield factor
   of order 1 % for :math:`b = 0.02` at 0.3 MeV -- and left the fine grid off a
   narrow resonance deep in the target by :math:`s' \times` depth; a constant
   shift was never affected.)

Every Point of a Folded Data Set Is Folded
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

An experimental effect covers every point of the data sets that name it.  The
folded points of a compound nucleus read one shared energy mesh (a node costs
the same whoever uses it), so there is nothing to save by leaving points
unfolded, and the fold is never replaced by an approximation: no energy windows,
no blend at window edges, no automatic tolerance and no single "effective energy"
for a thin target.  What a data set sets for its fold is the effect itself
(``target``, ``beam``, ``detector``) and the numerical settings of the mesh,
``quadrature points <n> [width_multiplier <m>] [per_width <k>]``: the line is
required on every folded data set (``points`` has no default; ``--validate``
reports ``E_FIELD_REQUIRED`` without it), ``width_multiplier`` and ``per_width``
are optional.  For a resonance much narrower than the beam spread,
``per_width 50`` folds to a few 10⁻⁴; ``per_width 200`` (or ``--refine-quadrature=4``)
brings it to a few 10⁻⁵ (``examples/verify_fold_beam_target``: a 100 eV resonance under a
2 keV beam).  A thin target whose energy loss is smaller than one
interval of the mesh is folded like any other: the depth integral of the
linearly interpolated cross section over the target, which for such a target is
the interpolated cross section at its depth-averaged energy.  A support narrower
than 1 eV (a target losing less than 1 eV, ``MeshZeroWidth``) is a single node at
its upper edge, and the fold is the thin limit: the cross section there for a
thin target, :math:`10^{-24}\,\sigma N` for a yield on a layer (:math:`\sigma`
in b, :math:`N` in atoms/cm\ :sup:`2`), and the plain value for the averaging
kernels.  It differs from the depth average by at most
:math:`\tfrac12\Delta\,|\mathrm{d}\sigma/\mathrm{d}E|` with :math:`\Delta < 1` eV.

An old project whose ``<targetInt>`` line restricts an effect to energy ranges,
blends it at their edges or applies it with an automatic tolerance converts with
a note that names the line and what was dropped; the converted data set is folded
everywhere, and its numbers move by at most the error the dropped option allowed
(outside the windows of a Gaussian beam spread, by the spread's whole effect).
A format-3 file that still writes ``fold_windows`` is refused with
``E_FIELD_DELETED``: remove the field.

Beam-profile kernel (photodissociation in a broad γ beam)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The Gaussian convolution above is centred on each data point.  A
measurement in a broad, asymmetric photon beam whose reaction energy is
reconstructed event by event (a TPC at HIγS, for example) averages the cross
section differently: the beam profile is an *absolute* energy distribution,
and each data point is the slice of that beam that the detector reconstructed
inside an energy window :math:`[a, b]` with a Gaussian resolution
:math:`s`.  For such data the model is

.. math::

   \langle\sigma\rangle = \frac{\int G(E)\,W(E)\,D(E)\,\sigma(E)\,dE}
                                 {\int G(E)\,W(E)\,dE},
   \qquad
   W(E) = \tfrac{1}{2}\left[\operatorname{erf}\frac{b-E}{s\sqrt2}
                              - \operatorname{erf}\frac{a-E}{s\sqrt2}\right]

with :math:`G(E)` the beam profile, a weighted sum of skewed Gaussians

.. math::

   G(E\,|\,\xi,\omega,\alpha) = \frac{1}{\omega\sqrt{2\pi}}
   \exp\left[-\frac{(E-\xi)^2}{2\omega^2}\right]
   \left[1+\operatorname{erf}\frac{\alpha\,(E-\xi)}{\omega\sqrt2}\right],

and :math:`D(E)` the detailed-balance factor of the inverse reaction
relative to its value at the point's own energy (``dbFlag`` = 1).  The
measurement spreads its luminosity over :math:`G\,W` and averages the
photodissociation cross section :math:`f_{db}\,\sigma`; the datum is that
average divided by :math:`f_{db}` at the point's energy, so :math:`D` weights
the numerator only (with :math:`D = 1` everywhere when ``dbFlag`` = 0).  The
formalism follows Haverson (2026), appendix A.

The effect is written as a trailing block of the ``targetInt`` line, after
the optional straggling and energy-range tokens::

   beamprofile N  xi_1 omega_1 alpha_1 w_1  ...  xi_N omega_N alpha_N w_N  s  nCut  dbFlag

All energies are **laboratory energies of the entrance channel** in MeV,
like every other energy AZURE2 reads (a photon-beam profile has to be shifted
by the Q-value and converted first).  ``nCut`` > 0 zeroes each component
outside its mean ± ``nCut`` standard deviations (0 = full profile).  The
window :math:`[a, b]` of each point is read from optional **columns 5 and 6
of the data file** (lab MeV); a point without them is averaged over the
whole beam.  A segment energy shift moves the window with the point.  The
sub-point grid covers the beam profile, narrowed to the window plus four
resolution widths, on the adaptive grid described for the other effects.
The kernel applies to any observable of the segment, including the E1- and
E2-only capture components, and is supported by the analytic gradient.
When the beam covers a resonance much narrower than the base sub-point step,
the adaptive grid anchors a fine lattice on it; give the effect a resonance-width
multiplier of at least 20 (the tenth field before ``beamprofile`` in the line,
``resonance_width_multiplier`` in pyazr) so that the lattice also covers the
Lorentzian tails -- with 10 widths, linear interpolation of the tails biased a
slice dominated by a 0.6 keV 2\ :sup:`+` by 18 %, with 20 widths the result
agreed with a dense reference integration to 0.04 %.

In the GUI the effect is set up under **Include Beam Profile** in the
*Add/Edit Experimental Effect* dialog: a component count, a table of
``xi``/``omega``/``alpha``/weight rows, the detector resolution sigma, the
truncation, and the **Weight by detailed balance** box.  The tab reads and
writes the tokens, so a project can be loaded, edited and saved without
losing them.  In a format-3 project the resolution is a field of a ``detector``
record, added and edited from a script with ``pyazr.Project``
(``add_detector``, ``set``).

User-defined numerical resolution function (SAMMY UDR)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Time-of-flight facilities increasingly publish their resolution function
as a *numerical* distribution of flight-time delays, obtained from a
simulation of the neutron source and the beam line, rather than as an
analytic parametrization: n_TOF at CERN distributes the response of each
experimental area this way, in the format of SAMMY's **user-defined
resolution function** (UDR).  AZURE2 reads the same files.

The file holds, for each of a set of neutron energies, the probability
density :math:`R(\tau;E)` that a neutron of energy :math:`E` is detected
with a delay :math:`\tau` (microseconds) relative to its true flight time
over the nominal path.  A positive delay -- moderation in the target, a
longer path in the detector -- makes the neutron look slower than it is,
so the true energies :math:`E'` contributing to a data point at nominal
energy :math:`E_0` are those with

.. math::

   t(E') = t(E_0) - \tau, \qquad t(E) = \frac{L}{v(E)},

:math:`L` the nominal flight path and :math:`v` the (relativistic) velocity.
The fitted value of the point is the exact integral of the piecewise-linear
tabulated kernel against the cross section interpolated linearly between
the sub-points of the integration grid,

.. math::

   \langle\sigma\rangle(E_0) = \frac{\sum_i w_i\,\sigma(E_i)}{\sum_i w_i},
   \qquad
   w_i = \int R(\tau;E_0)\,\phi_i(\tau)\,d\tau ,

with :math:`\phi_i` the hat function of sub-point :math:`i` on the delay
axis -- the scheme of SAMMY's ``Udr_Resb``.  Before use the tabulated
function at the point's energy is obtained by linear interpolation between
the two bracketing tabulated energies, re-centred on its centroid (so that
the mean delay, which is part of the nominal flight path, is removed --
SAMMY does the same; it can be switched off), and convolved with a Gaussian
**burst width** and a rectangular **channel width** in time, both given in
nanoseconds.

File format (SAMMY Table III C5.1): any descriptive text, a line containing
at least five hyphens, then blocks of an energy line (eV; anything after the
number is ignored) followed by ``time  density`` pairs in microseconds and
per microsecond, blocks separated by blank lines.  The normalisation of the
tabulated density is irrelevant; the kernel is normalised numerically.  Only
the energies within a decade of the segment's range are read, so the 146 MB
n_TOF files load in a few seconds.

The effect is written as a trailing block of the ``targetInt`` line, after
the optional ranges and beam-profile tokens::

   udr "<file>"  L  burstFWHM  channel  centred

with ``L`` in metres, the widths in ns (0 = none) and ``centred`` 1 or 0.
A *negative* channel value ``-n`` stands for ``n`` bins per decade of
energy, the logarithmic binning of n_TOF data, and gives each point a
channel of :math:`t\,\ln 10/(2n)` at its own flight time (SAMMY manual
eq. III C3 a.14).
The flight path must be the one the experiment used to turn flight times
into the energies of the data file.

Two points about the n_TOF files in particular (n_TOF-PUB-2021-001).  The
proton burst is already folded into them -- the Transport Code that makes
the histogram smooths in time with the nominal 7 ns r.m.s. pulse, and the
tabulated delay distribution keeps a 6-7 ns r.m.s. width up to the highest
energies, where moderation contributes nothing -- so ``burstFWHM`` should
be 0 for them, and a separate file exists per pulse type (7 ns high
intensity, 14 ns low intensity).  Check any new file the same way: the
width of its highest-energy blocks is the burst it contains.  And the EAR2
file is specific to one experiment (flight path, sample size and alignment
change its shape), produced for that measurement with the Transport Code
and ``RF2sammy``; the n_TOF validation of EAR2 does not let SAMMY re-centre
the function but fits the flight path instead, which here is ``centred 0``
with ``L`` the length the data's time-to-energy conversion used.  The sub-point grid of each point covers
the kernel's support in true energy, on the adaptive grid described for the
other effects, so the usual advice on ``resonance_width_multiplier`` and
``points_per_width`` applies.  The kernel applies to any observable of the
segment and is supported by the analytic gradient.

In the GUI, check **Include User-Defined Resolution Function** in the
*Add/Edit Experimental Effect* dialog and give the file (``Browse...``),
the flight path, the burst and channel widths and the centring choice.
In a format-3 project the UDR is a field of a ``detector`` record, added and
edited from a script with ``pyazr.Project`` (``add_detector``, ``set``)::

   detector tof
       udr file nTOF_EAR1.dat flight_path 185 m burst 0 ns channel -20 ns centred yes

``flight_path`` takes any length unit and is used in metres.  A burst and
channel response that spans more than :math:`2^{24}` steps of the tabulated
delay grid on each side of zero (a table far finer than the resolution, or a
flight time far beyond the measurement) is refused, with the numbers, rather
than allocated.

ORELA resolution function (SAMMY's ORR) as a UDR table
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

SAMMY describes the resolution of a measurement at the Oak Ridge Electron Linear Accelerator analytically (its
``ORRES`` lines; SAMMY manual, "Oak Ridge Resolution Function (ORR)"): the convolution, in flight time, of the
square electron burst, the distribution of the neutron source (the water moderator or the tantalum target), the
detector's response (NE110 or lithium glass) and the square time-of-flight channel.  The engine has no kernel of its
own for it.  ``pyazr.resolution_orela`` computes the function from SAMMY's parameters and writes it as a UDR file,
which the ``udr`` field above folds:

.. code-block:: python

   from pyazr import Project, resolution_orela as ro

   orr = ro.OrelaResolution(
       burst=10.0,                                         # p, ns
       channel=[(1.0e5, 2.0), (1.0e6, 6.0)],               # c, ns: below 100 keV, above it
       source=ro.WaterModerator(3.614, -0.089, 0.037, m=4),  # Lambda0, Lambda1, Lambda2 in mm
       detector=ro.LithiumGlassDetector(d=5.0, f=0.39, g=1.0))
   orr.write_udr("orela.udr", orr.energies(2.0e4, 2.0e6))  # the energies of the data, in eV
   project = Project.open("fit.azr")
   project.add_detector("tof", udr=orr.udr_field("orela.udr", 201.578))  # the flight path in m
   project.set("transmission", detector="tof", quadrature="points 200")
   project.save()

``udr_field`` writes ``file orela.udr flight_path 201.578 m burst 0 ns channel 0 ns centred yes``: the burst and the
channel are in the table already, and ``centred yes`` removes the mean delay as SAMMY does (it displaces the function
by :math:`\langle t\rangle`, the sum of the components' means).  ``ro.from_sammy_cards(text)`` makes the same object
from the ``ORRES`` block of a SAMMY parameter file (uncertainties and fit flags are dropped).

.. list-table::
   :header-rows: 1
   :widths: 24 30 46

   * - component
     - parameters
     - function
   * - electron burst
     - ``burst`` (ns)
     - :math:`1/p` on :math:`0<t<p`
   * - water moderator
     - ``WaterModerator(lambda0, lambda1, lambda2, m)``: mm, :math:`m` = 1 ... 10
     - :math:`l^m e^{-l/\Lambda}/(m!\,\Lambda^{m+1})` in the path length :math:`l`,
       :math:`\Lambda=\Lambda_0+\Lambda_1\ln E+\Lambda_2\ln^2 E` (:math:`E` in eV)
   * - tantalum target
     - ``TantalumTarget(a, w, x1, x2, x3, x0, alpha)``: 1/mm, 1/mm, mm, dimensionless
     - :math:`u+v` on :math:`x_1<l<x_2`, :math:`u+w` on :math:`x_2<l<x_3`, :math:`w` beyond;
       :math:`u=e^{-a^2(l-x_0)^2}`, :math:`v=\alpha\,(l/x_2)\,e^{-w(l-x_2)}`, :math:`w=\alpha\,e^{-w(l-x_2)}`
   * - channel width
     - ``channel`` (ns): a number, or ``[(energy_max_eV, width_ns), ...]``
     - :math:`1/c` on :math:`0<t<c`; a point takes the width of the first row with :math:`E\le` its energy
   * - NE110 detector
     - ``Ne110Detector(thickness, cross_section, density)``: mm, (eV, b) points, molecules/(mm b)
     - :math:`\propto e^{-\lambda\sigma(E)\,l}` on :math:`0<l<\delta`
   * - lithium glass
     - ``LithiumGlassDetector(d, f, g)``: ns, 1/ns, dimensionless
     - :math:`D\,g` on :math:`0<t<d`, :math:`D\,e^{-f(t-d)}` beyond

A length becomes a time with :math:`l = b\,t`, :math:`b=\sqrt{2E/m_n}` at the point's nominal energy (SAMMY's
choice; ``relativistic=True`` uses the relativistic velocity).  Delays are in microseconds and densities per
microsecond in every call (``density``, ``cumulative``, ``mean``, ``table``); ``in_energy(E, flight_path_m)`` gives
the function over the true neutron energy for a figure.

What to check before a fit:

- **The energies of the table.**  The engine interpolates linearly between two neighbouring blocks, node by node,
  and uses the nearest block unchanged outside the table.  ``energies(e_min, e_max, per_decade=40)`` covers a range
  and puts a pair of energies at each boundary between two channel widths; ``interpolation_error(energies)`` gives
  what the interpolation costs (:math:`1.5\times10^{-5}` of the function's integral at 40 per decade in the
  module's test).
- **The grid in delay.**  ``points`` (default 1001) uniform delays per block, each value the average of the function
  over its cell, so the integral and the mean are exact on any grid; a component narrower than a step is smeared
  over that step.
- **Sub-points.**  As for any UDR kernel, the data set needs a ``quadrature`` line and enough sub-points over the
  function's width.

An ``Ne110Detector`` without ``cross_section`` takes SAMMY's built-in table of 17 points
(``SAMMY_NE110_CROSS_SECTION``, copied from SAMMY 8.2 under its open source license,
``pyazr/data/SAMMY-LICENSE.txt``).

Not implemented, and refused with a message instead of approximated: the old form of the ``ORRES`` lines; a fitted
resolution parameter (the table is of fixed parameters).  SAMMY's RPI/GELINA/n_TOF function is another one (its numerical form is what the UDR files of
those facilities hold).

Verified against SAMMY's own numbers for the water moderator with lithium glass (its test case ``tr021``:
:math:`6\times10^{-8}`).  **The tantalum target is not confirmed**: the function of SAMMY's manual, which this module
implements, differs from what SAMMY's program lists for the same test case by up to 9 % of the peak;
``TantalumTarget(..., u_height="sammy")`` reproduces SAMMY's listing to :math:`10^{-7}` beyond the last breakpoint
and to 0.5 % of the peak below it.  Use tantalum parameters fitted with SAMMY with that in mind
(``docs/upgrade/orela_resolution.md``, section 4).

Rectangular energy resolution
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A detector record of a format-3 project may give its energy resolution as a window of full width :math:`w` (lab):

.. code-block:: text

   detector D
       energy_resolution rectangular width 20 keV fixed

Every data set that names the detector is folded, so it also carries a ``quadrature points <n>`` line (section
`Every Point of a Folded Data Set Is Folded`_; ``--validate`` reports ``E_FIELD_REQUIRED`` without it).  The point's
value is then the average of the cross section over :math:`[E_0 - fw/2, E_0 + fw/2]` (c.m.; :math:`f` the
pair's c.m./lab energy factor).  The width is written as every fitted number of a record is (the areal density, the
Doppler temperature, the stopping scale): ``fixed``, or ``fit`` with an optional Gaussian prior (centred on the number
written after ``prior``) and an optional ``grid_max``, the largest width the sub-point grid must span (default: :math:`w_0 + 3\sigma`, at
least :math:`1.1\,w_0`, with a prior; :math:`1.5\,w_0` without):

.. code-block:: text

   detector D
       energy_resolution rectangular width 14 keV fit prior 14 2

A fitted width is one parameter ``D.energy_resolution.width`` (MeV) for every data set that names ``D``, bounded by
:math:`w_0/10` and the grid's width; its prior adds ``Total-Kernel-Parameter-Chi-Squared`` to ``chiSquared.out``.  Its
derivative is taken by central differences of the whole :math:`\chi^2`.  The window cannot yet be combined with a
target, a beam spread, a beam profile or a UDR on one data set (refused).  ``energy_resolution triangular width <w>
<unit> fixed|fit ...`` is a triangular window of base width :math:`w` (the weight :math:`1 - |E - E_0|/(fw/2)`, full
width at half maximum :math:`w/2`), written and fitted the same way.

Free-Gas Doppler Broadening
^^^^^^^^^^^^^^^^^^^^^^^^^^^

The atoms of a target are not at rest: their thermal motion spreads the
relative velocity of beam and target, and a narrow resonance looks wider and
lower than it is. AZURE2 applies SAMMY's free-gas model (SAMMY manual,
"Free-Gas Model of Doppler Broadening"), which is exact for a gas and, with
an *effective* temperature, the standard approximation for a solid:

.. math::

   \sigma_D(E) = \frac{1}{u\sqrt{\pi}\,v^2} \int_0^\infty
   \left[e^{-(v-w)^2/u^2} - e^{-(v+w)^2/u^2}\right] w^2\,\sigma(w^2)\,dw ,
   \qquad u^2 = kT\,\frac{m}{M},

with :math:`v=\sqrt{E}` and :math:`w=\sqrt{E'}` in laboratory-equivalent
energies (the centre-of-mass energy divided by the pair's c.m./lab factor),
:math:`m` and :math:`M` the beam and target masses of the entrance pair, and
:math:`T` the effective temperature. The second exponential makes the model
exact down to zero energy; well above the Doppler width it is a Gaussian of
full width :math:`\Delta_D = \sqrt{4 m E kT/M}` in energy. For n + :sup:`12`\ C
at 300 K and 0.46 MeV, :math:`\Delta_D \approx 63` eV: negligible for a
resonance tens of keV wide, a large effect on one a few hundred eV wide.

Write it as ``doppler <T>`` at the end of a ``<targetInt>`` line, :math:`T` in
kelvin. The broadening is applied **first**, to the cross section of every
sub-point, and only then come a ``transmission``/``yield`` transform of the
segment (see :doc:`segments`) and the line's resolution kernel (Gaussian, UDR,
target integration, beam profile), in SAMMY's order:

.. code-block:: text

   1 "1,2" 400 0 0 0 0 "" 0 0 0 0 "" 0 doppler 293.6           Doppler only
   1 "3,4" 1000 1 0.0001 0 0 "" 0 0 0 0 "" 0 doppler 293.6     Doppler, then a 100 eV Gaussian

A line with ``doppler`` alone evaluates :math:`\sigma_D` at each data point (and
the transform of :math:`\sigma_D` for a transmission or yield segment). The
sub-point grid of each point is widened by the Doppler window at both ends, so
every sub-point the resolution kernel reaches has its whole Doppler integral
inside the grid. Give the line enough sub-points to resolve the narrowest
structure across that wider window: in the test below, a 200 eV resonance under
a 100 eV Gaussian needs about 1000 (400 leaves an error of 4 × 10\ :sup:`-4` in
the interference dip).

Notes:

* The target mass in :math:`u` is that of the pair each term calculates. In a
  transmission of a sample with several nuclides every nuclide's cross section
  is broadened with its own mass before the sum in the exponent
  (:doc:`segments`, "Sample Transmission and Self-Shielded Yield";
  ``tests/sample_mixture_doppler``).
* A spread of the sample's thickness over the beam spot (the target's field
  ``areal_density_spread``, format 3) is averaged by a transmission after the
  Doppler step and before the resolution: Doppler, the average of
  :math:`e^{-n'\sigma_D}` over :math:`n'`, then the resolution kernel
  (:doc:`segments`, "Spread of the Sample Thickness").
* Under a resolution, a transmission or yield reads the broadened cross
  section at every node of its energy grid, and each of those rows is a
  Doppler integral over its window. Where the grid is much finer than the
  Doppler width (narrow resonances at eV energies: thousands of rows and tens
  of millions of weights per data point for 238U with impurities) the target's
  field ``doppler_rows <N>`` (format 3) computes the broadened values at
  :math:`N` equally spaced energies per Doppler width instead (the standard
  deviation of the kernel in energy, :math:`\sqrt{2 E k T m/M}`, of the
  heaviest nuclide) and takes them linearly in between. The result is no
  longer that of the full grid: the difference falls as :math:`1/N^2`, so
  choose :math:`N` by doubling it until the result stops moving (for a 238U
  sample of 0.012 atoms/b at 30-40 eV: 0.13 of a data error at most with
  :math:`N = 8`, 0.008 with 32, for 60 and 17 times less work). Left out, or
  where :math:`N` rows per width would be more than the nodes, the rows are
  the nodes (``tests/sample_mixture_doppler``, (h)).
* Any particle entrance pair (``pType`` 0) may be broadened: neutrons, and
  charged beams on a gas target. A segment whose entrance pair is a photon or
  beta-decay pair is refused with an ERROR.
* The temperature is fixed unless the line uses the fit form below. At a
  neutron point below 1 keV (c.m.) the window reaches down to
  :math:`10^{-6}` of the point's energy, with the mesh resolving it as a
  time-of-flight window (a 238U resonance at 6.7 eV is 0.05 eV wide at 300 K):
  resolved resonances at eV energies and thermal points are broadened
  (``tests/doppler_low_energy``, against SAMMY's free-gas integral), and the
  window of a point a few eV above 1 keV reaches under it. Before 2026-12-15
  such a point was refused, and the window above was cut at 1 keV (capture
  2 % low 0.2 eV above the floor next to a narrow 238U-like level). A Gaussian beam spread or a
  target layer as well is folded the same way.  The window spans :math:`\pm 5` standard deviations of the kernel in velocity
  (:math:`\pm 2.4` eV for 238U at 1 keV and 300 K); where its edge falls on a narrow strong level the left-out tail
  is a few :math:`10^{-4}` of the broadened value (3.7e-4 2.4 eV from a level 365 times the local cross section).
* The analytic gradient (``--use-gradient``) covers it, with or without a
  transform and a kernel.
* An engine older than this feature refuses the whole ``<targetInt>`` block
  ("Could not fill data object from file") rather than ignoring the keyword; a
  GUI older than it drops the keyword on save.

In the GUI, check **Include Free-Gas Doppler Broadening** in the
*Add/Edit Experimental Effect* dialog and give the temperature in kelvin.
``tests/doppler_fgm`` compares every combination with an independent
free-gas integral of a 1 eV grid of unbroadened cross sections (to 2 × 10\ :sup:`-4`).

**A fitted temperature.** The effective temperature of a solid is known only
roughly (Lamb's effective temperature is above the room temperature by an amount
that depends on the Debye temperature), and a narrow resonance measured with good
resolution constrains it. The fit form

.. code-block:: text

   doppler <T> <vary> <sigma> [<Tmax>]

makes :math:`T` the parameter ``doppler_<n>`` (kelvin; :math:`n` the line's place
among the active ``<targetInt>`` lines, as for ``screening_<n>``), started at the
line's :math:`T_0`. ``vary`` is 1 (fitted) or 0 (a fixed parameter); ``sigma`` > 0
adds the Gaussian prior :math:`((T - T_0)/\sigma)^2`, reported as
``Total-Doppler-Chi-Squared`` in ``chiSquared.out`` (0 = no prior).

.. code-block:: text

   1 "1,2" 400 0 0 0 0 "" 0 0 0 0 "" 0 doppler 300 1 0 900     T free from 300 K, no prior, grids for 900 K
   1 "3,4" 1000 1 0.0001 0 0 "" 0 0 0 0 "" 0 doppler 300 1 20  a 20 K prior, grids for 363 K

The sub-point grids, and the velocity window of every Doppler integral, are laid
out **once**, for the *layout temperature* :math:`T_{\mathrm{layout}}`: ``Tmax`` if
given, else :math:`\max(T_0 + 3\sigma,\ 1.21\,T_0)` with a prior, or
:math:`2\,T_0` without one. The Gauss-Legendre pieces of the integral are laid out
for :math:`T_0` (each at most a quarter of :math:`u(T_0)` wide). Neither moves
when :math:`T` does: only the values of the kernel change, so the broadened cross
section is smooth in :math:`T` and its analytic derivative is exact (the gradient
and the residual Jacobian take :math:`\partial\sigma_D/\partial T` through the
Doppler weights, with or without a transform and a kernel). MIGRAD keeps
:math:`T` within :math:`[T_0/4,\ T_{\mathrm{layout}}]`; a value outside it (an
MCMC step, a pyazr vector) is computed at the nearest end, with a warning printed
once -- give ``Tmax`` when the fit should be free to go higher. Below
:math:`T_0/4` the pieces would be wider than half the kernel. A plain ``doppler T``
line has :math:`T_{\mathrm{layout}} = T_0 = T` and computes exactly as before
the fit form existed.

Malformed fit forms are refused with an ERROR: ``vary`` other than 0 or 1, a
missing or negative ``sigma``, a ``Tmax`` not above :math:`T`. Like a screening
potential, the fitted :math:`T` travels in ``param.sav`` and the line's value is
the prior's centre; the MCMC takes its prior from the line. In the GUI, the
Doppler box of the dialog has **Temperature Is a Fit Parameter**, **Fit T**,
**Prior Sigma [K]** and **Grid Maximum [K]** (blank = the default, shown beside
it), and the Fitting tab lists the parameter under *Doppler Temperatures*
(:doc:`fitting`). ``pyazr``: kind ``"doppler"``, ``penalties()["doppler"]``,
the target record's ``doppler`` field, edited with ``pyazr.Project.set`` (:doc:`pyazr`). ``tests/doppler_fgm``
recovers 450 K from 300 K (MIGRAD and ``--use-lm``) and checks the gradient, the
prior and the refusals.

**One temperature for several targets.** Samples measured in one room have one
effective temperature, known once (say 300 +- 5 K), and each is a target record
of its own (its areal density, its composition). Written on every target, a
fitted temperature would be one parameter and one prior per target. In a
format-3 project a ``temperature`` record of ``<targets>`` holds it once, and a
target names the record where it would write the number, as a data set's
``norm`` names a ``normalization`` record:

.. code-block:: text

   temperature T_room
       value 300 K fit prior 300 5

   target S1
       kind sample
       active 238U
       areal_density 0.0124 atoms/b fixed
       doppler free_gas T_room

   target S2
       kind sample
       active 238U
       areal_density 0.0038 atoms/b fixed
       doppler free_gas T_room

The record's ``value`` is written as a target's own temperature is (``fixed``,
or ``fit`` with an optional ``prior`` and ``grid_max``). Every target naming it
is broadened at that temperature, and with ``fit`` (or a prior, or a
``grid_max``) the temperature is **one** parameter, ``T_room.value``, of kind
``doppler``: one row in ``param.par`` / ``param.sav``, one prior in
``Total-Doppler-Chi-Squared``, and a gradient entry and Jacobian column that
are the sums over the data sets of all its targets. A fitted value is written
back into the record (``save_fit``). With ``fixed`` the results are those of
each target carrying the number itself. A project may mix the two: targets that
name a record beside targets with their own temperature, and several records.
A target that names a record may be used by data sets folded differently (with
and without a beam spread, say), which a target with its own fitted temperature
may not (``E_FOLD_CONFLICT``). Refused: a name no ``temperature`` record has
(``E_UNKNOWN_REFERENCE``) or that of a record of another kind
(``E_REFERENCE_KIND``), a mode or a prior after the name (they are the
record's, ``E_TOO_MANY_TOKENS``), a unit that is not a temperature
(``E_UNIT_NOT_ALLOWED``), a value that is not above 0 K or a ``grid_max`` not
above the value (``E_OUT_OF_RANGE``). A unit where the value belongs
(``doppler free_gas K fixed``) is a value left out (``E_NOT_A_NUMBER``), not a
record's name. A record that no target names is
accepted and does nothing, as a ``normalization`` record no data set names.
Checks: ``tests/shared_doppler_temperature`` and ``pyazr_shared_temperature``.

Electron Screening
^^^^^^^^^^^^^^^^^^

At the low energies of direct measurements of charged-particle reactions the
atomic electrons of the target screen the Coulomb barrier, and the measured
cross section exceeds the bare (nuclear) one that the R-matrix describes. In
the usual description (Assenbaum, Langanke and Rolfs, *Z. Phys. A* **327**,
461 (1987)) the screened cross section is the bare one at an energy raised by
the screening potential :math:`U_e`, which for :math:`U_e \ll E` is

.. math::

   \sigma_{\mathrm{s}}(E) = f(E)\,\sigma_{\mathrm{b}}(E), \qquad
   f(E) = \exp\!\left(\frac{\pi\eta\,U_e}{E}\right),

with :math:`\eta` the Sommerfeld parameter of the entrance pair and
:math:`E` the centre-of-mass energy. The effect grows quickly towards low
energy: for :sup:`13`\ C(:math:`\alpha`,n) at :math:`E = 0.25` MeV it is
about 8 % for :math:`U_e = 0.94` keV.

Check **Include Electron Screening** to multiply the bare cross section of the
listed segments by :math:`f(E)`. The factor is applied at every point and at
every sub-point of the line's other effects, so it sits inside the beam-spread
convolution and the target integration: a thick-target yield integrates the
screened cross section. It acts on cross sections only; a phase shift, an
analyzing power and a ratio segment of the same entrance pair are unchanged,
and a neutral entrance pair has :math:`f = 1`. A line may carry screening and
nothing else.

- **U_e [eV]** is the screening potential. **Adiabatic Limit** fills in the
  usual upper estimate for neutral atoms, the binding the united atom gains:
  :math:`U_{\mathrm{ad}} = B(Z_1+Z_2) - B(Z_1) - B(Z_2)`, with :math:`B` the
  total electron binding energy of the neutral atom (the sum of its ionization
  energies, NIST). It is 934.7 eV for :math:`\alpha` + :sup:`13`\ C and
  442.4 eV for p + :sup:`12`\ C. Switching screening on fills it in when the
  listed segments share one charged entrance pair; any value can be typed over
  it. Measured values of :math:`U_e` are often larger than the adiabatic limit.
- **Fit U_e** makes :math:`U_e` a fit parameter, ``screening_<n>`` (eV), with
  :math:`n` the line's place among the *active* experimental-effect lines. It
  is fitted by every fitter (MIGRAD, ``--use-gradient``, ``--use-lm``) and
  sampled by MCMC; its derivative is analytic.
- **Prior Sigma [eV]** adds :math:`((U_e - U_e^{0})/\sigma)^2` to
  :math:`\chi^2`, :math:`U_e^{0}` being the value entered; 0 means no prior.
  It is reported as ``Total-Screening-Chi-Squared`` in ``chiSquared.out``.

The three settings also appear in the Fitting tab, on its **Screening**
sub-tab (:doc:`fitting`), and can be edited in either place.

The fitted :math:`U_e` is written to ``param.sav`` with the other parameters
and read back from it; the value on the ``<targetInt>`` line stays the prior's
centre. In a format-3 project :math:`U_e` is the ``screening`` field of a
``target`` record, edited from a script with ``pyazr.Project.set``.

.. note::

   Like every experimental effect, the line also acts on the extrapolation
   (``<segmentsTest>``) segments with the same keys. To extrapolate the bare
   cross section, deactivate the line in a copy of the project.

**Benchmark.** ``tests/screening_6li`` fits the screening potentials of the
6Li(p,α)3He data of Cruz *et al.*, *Phys. Lett. B* **624**, 181 (2005), taken
on a Li₂WO₄ insulator, Li metal and a PdLi alloy, against a 7Be R-matrix
evaluation fitted only to data above :math:`E_p = 100` keV and held fixed.
With one screening line per target and the normalizations free it finds
:math:`U_e` = 323 ± 98, 1211 ± 65 and 3433 ± 231 eV, against the published
320 ± 110, 1320 ± 70 and 3760 ± 260 eV.

Fitted Target Density
^^^^^^^^^^^^^^^^^^^^^

The areal density :math:`N` of a thin target (target integration with a density
above 0) can be a fit parameter, so that a resonance profile measured with the
target constrains its thickness. Add to the ``<targetInt>`` line

.. code-block:: text

   densityfit <vary> <sigma> [<max>]
   densitygroup <label>

``densityfit`` makes :math:`N` the parameter ``density_<n>`` (atoms/cm²; :math:`n`
the line's place among the *active* experimental-effect lines), free when
``vary`` is 1. ``sigma`` > 0 adds the prior :math:`((N - N_0)/\sigma)^2` about the
line's density :math:`N_0`, reported as ``Total-Density-Chi-Squared`` in
``chiSquared.out``; it is given in atoms/cm² or as a percentage of :math:`N_0`
(``2.3%``). ``densitygroup`` shares one parameter between lines: the same target
seen by several detectors is one line per detector, and every line of a group
follows the parameter of its first line, which must carry the ``densityfit``
block. A member's own density is replaced by the group's (the run says so).

:math:`N` sets the energy loss :math:`\Delta E` through
:math:`\int_{E-\Delta E}^{E} dE'/\epsilon(E') = N` and nothing else: the window of
the depth integral and the straggling with depth move, but the yield is that
integral divided by the same :math:`N`, so the result is the depth average of the
(beam-spread, straggled) cross section and carries no factor of :math:`N`.

The sub-point grids are laid out once, for the largest density the fit is
expected to reach, and the depth integral is cut at :math:`E_0 - \Delta E(N)`, so
the yield moves smoothly with :math:`N` and no grid is rebuilt during a fit. That
largest density is ``max`` when given, otherwise :math:`N_0 + 3\sigma` (at least
:math:`1.1\,N_0`), or :math:`1.5\,N_0` without a prior. MIGRAD has it as the
parameter's upper limit; a density asked for beyond it (pyazr, rmfit) is computed
at ``max``, with a warning printed once, so give a larger ``max`` if a fit
presses against it. Every fitter (MIGRAD, ``--use-gradient``, ``--use-lm``)
moves the density, and MCMC samples it with the prior above;
its derivative is taken by finite differences. ``densityfit`` is refused on a
line without target integration, on a thick target (density 0) and beside a
beam profile or a UDR kernel.

In the GUI, the *Add/Edit Experimental Effect* dialog shows a **Fitted Target
Density** box when **Include Target Integration** is checked:

- **Density Is a Fit Parameter** writes the ``densityfit`` block, with the
  **Active Density** as :math:`N_0`; **Fit Density** frees it (unchecked, the
  parameter stays fixed).
- **Prior Sigma** is the prior width in atoms/cm² or as a percentage
  (``2.3%``); 0 means no prior.
- **Grid Maximum** is ``max``; left blank, the engine's default is used and shown
  beside the field.
- **Density Group** is the ``densitygroup`` label. Give every line of the target
  the same label and check **Density Is a Fit Parameter** on its first line
  only.

The dialog refuses a fitted or grouped density on a thick target (density 0), next to a
beam profile or a UDR kernel, a prior it cannot read and a maximum below the
density. The table's summary column names the fitted density and its group. The
Fitting tab lists each parameter on its **Target Densities** sub-tab
(:doc:`fitting`).

The fitted :math:`N` is written to ``param.sav`` and read back from it, like a
normalization; the density on the line stays the prior's centre.
In a format-3 project the density is the ``areal_density`` field of a ``target``
record (``... fit prior ...``), shared by every data set that names the target,
and edited from a script with ``pyazr.Project.set``.

Straggling
^^^^^^^^^^

Check **Include Straggling** to account for energy straggling of beam particles
in the target. At each depth the cross section is averaged over a Gaussian
whose width grows with the energy already lost,

.. math::

   \sigma_\text{straggling} = c_s \sqrt{\Delta E_\text{c.m.}\,[\text{keV}]}
   \quad\text{keV},

combined in quadrature with the beam spread. **The coefficient** :math:`c_s`
(keV\ :sup:`1/2`) **is a centre-of-mass quantity**: the energy loss it
multiplies and the width it gives are both c.m., with no frame factor (every
other number on the line, the beam sigma and the stopping cross section, is
laboratory). A coefficient that describes the beam in the laboratory,
:math:`\sigma_\text{lab} = c_\text{lab}\sqrt{\Delta E_\text{lab}}`, is entered
as :math:`c_s = c_\text{lab}\sqrt{m_2/(m_1+m_2)}` (0.96 for p + ¹²C, 0.85 for
α + ¹¹B).

**A coefficient of 0** (the default) means Bohr straggling, computed from the
charges of the entrance pair and the stopping cross section instead of a
coefficient,

.. math::

   \sigma_\text{straggling} = \frac{m_2}{m_1+m_2}
   \sqrt{4\pi Z_1^2 e^4 Z_2\, N x}, \qquad
   N x = \int_{E_d}^{E_0} \frac{dE}{\epsilon(E)},

with :math:`N x` the areal density of target atoms the beam has crossed.
Bohr's value, :math:`c_s \approx \sqrt{(m_2/(m_1+m_2))\,4\pi Z_1^2 Z_2 e^4 /
\epsilon}`, is 0.3-0.5 keV\ :sup:`1/2` for light ions in light targets at a
few MeV (p + ¹⁴N at 270 keV: 0.31); it is the high-velocity limit and an
underestimate below about 1 MeV/u, where Lindhard-Scharff straggling is
smaller than Bohr. :math:`Z_2` is the charge of the target nucleus of the
entrance pair, so for a **compound target** (a stopping cross section per
molecule or per active atom, see above) the electrons of the other
constituents are not counted: enter the coefficient yourself,
:math:`c_s = \sqrt{(m_2/(m_1+m_2))\,4\pi Z_1^2 e^4 Z_\text{entity}/\epsilon}`
with :math:`Z_\text{entity}` the electrons per entity the density counts and
:math:`\epsilon` in MeV cm², :math:`e^2 = 1.44\times10^{-13}` MeV cm. Before
October 2026 the default was a fixed 0.04 keV\ :sup:`1/2`, several times below
Bohr: a line that kept it had essentially no straggling. Lines in existing
files keep whatever coefficient is written in them.

.. _depth-integral:

The depth integral
^^^^^^^^^^^^^^^^^^

With a beam spread or straggling the yield of a target is a double integral: over
the depth (the energy :math:`E_d` the beam has at each depth, from :math:`E_0`
down to the back of the target) of the cross section averaged over a Gaussian of
width :math:`\sigma(E_d) = \sqrt{\sigma_\text{beam}^2 + \sigma_\text{straggling}^2}`
about :math:`E_d`.  The average at each depth reads every node of the shared
energy mesh inside :math:`E_d \pm 5\sigma`.  The depth integral is taken by
two-point Gauss-Legendre on *panels*: each panel is :math:`\sigma/K` wide
(:math:`\sigma` at the panel's top, c.m.) and never ends above the next node of
the mesh, so where :math:`\sigma/K` is shorter than the way to the next node
(near the surface under pure straggling, where :math:`\sigma \to 0`) the panels
are the node intervals.  The average is smooth in the depth on the scale of
:math:`\sigma`, whatever the mesh resolves, so a few panels per :math:`\sigma`
suffice; a mesh refined for a narrow resonance no longer multiplies the depth
steps.

:math:`K` is ``--fold-depth-steps=K`` (``AZURE_FOLD_DEPTH_STEPS``; pyazr:
``Session(..., fold_depth_steps=K)``), a whole number from 0 to 1000.  **The
default is 8.**  Against the depth integral on the node intervals a folded value
moves by a few :math:`10^{-7}` (relative) or less at :math:`K = 8` (the 11B+α
project of 4487 points: :math:`5 \times 10^{-7}`), which is at or below the error
of the node-interval integral itself on the default mesh.  At :math:`K = 4`
(:math:`4 \times 10^{-6}` there) a point within a few keV of a reaction threshold
moved by up to :math:`3.5 \times 10^{-4}` of its own value, because a panel
spanned the threshold's kink; at :math:`K = 8` it moves by
:math:`4 \times 10^{-7}`.  One case does not get better with :math:`K`: a point
whose beam Gaussian, cut at 5 :math:`\sigma`, has its cut sweep across a narrow
resonance as the depth changes (a point about 5 :math:`\sigma` below the
resonance) moves by about :math:`10^{-4}` of its own value at every :math:`K`.
That is a limit of the 5 :math:`\sigma` cut, not of the panels, and it is 50 times
smaller than the node-interval integral's own error at that point.  The measured
tables are in ``docs/upgrade/energy_grid.md`` section 3.4.
**K = 0 gives the depth integral on the node intervals**, the only rule before
2026-11-27, bit for bit.  A target without a beam spread or straggling, and every
other kernel, are not affected.

Attenuation Coefficients (Q-Coefficients)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Attenuation coefficients correct for the finite solid angle of detectors in
close geometry, following the method of M. E. Rose, *Physical Review* **91**,
610 (1953).

The angular distribution is corrected as:

.. math::

   W(\theta) = \sum_{i=0}^{\infty} a_i \, Q_i \, P_i(\cos\theta)

where :math:`Q_i` are the attenuation coefficients.  They are a property of
the detector, so they act on the angular distribution in the **laboratory**
frame, where the detector sits.  Orders not given are taken as
:math:`Q_i = 1`.

How AZURE2 applies them depends on the exit pair:

- **Photon exits** (capture), **secondary gamma rays** (UPOS segments),
  **analyzing powers**, and **charged-particle elastic scattering**: each
  c.m. Legendre term is multiplied by :math:`Q_i` as entered.  For capture
  and UPOS data the frame difference is of order the c.m. velocity
  (:math:`\beta \approx 1\%`) times :math:`1 - Q_i`, and is neglected.  For charged-particle
  elastic scattering it is an approximation: the Coulomb amplitude is not a
  finite Legendre series, so the frame transform below cannot be used.
- **Particle exits otherwise** (reactions such as (α,n) or (p,α), and
  neutron elastic scattering): the lab distribution
  :math:`W_\mathrm{lab} = W^* \, d\Omega^*/d\Omega_\mathrm{lab}` is
  expanded in lab Legendre polynomials, :math:`Q_K` multiplies its
  coefficients :math:`b_K`, and the result is taken back to the point's
  c.m. angle:

  .. math::

     W_Q(\theta^*) = W^*(\theta^*) + \frac{d\Omega_\mathrm{lab}}{d\Omega^*}
     \sum_K (Q_K - 1)\, b_K\, P_K(\cos\theta_\mathrm{lab}),
     \qquad
     b_K = \frac{2K+1}{2} \int_{-1}^{1} P_K(\cos\theta_\mathrm{lab}(x^*))\,
     W^*(x^*)\, dx^*.

  This is exact for the coefficients given.  The lab angle follows from
  :math:`g = v_\mathrm{cm}/v_3^*`, the c.m. velocity over the detected
  particle's c.m. speed, which also makes it energy dependent; with
  ``relativistic=1`` the relativistic boost is used.  Where
  :math:`g \ge 1` the lab angle has two c.m. solutions, and the
  coefficients are applied as entered.

The lab distribution of a particle exit contains Legendre orders above the
highest c.m. order, of size about :math:`g^{K}`.  For a detector with a
large opening angle, or a large :math:`g` (near threshold, light targets),
give coefficients beyond the highest c.m. order.  The default for the orders
not given is 1, which is "no attenuation" for those orders.

.. note::

   Before 2026-10-25 a particle exit multiplied each c.m. term by
   :math:`\sum_{L'} U_{LL'}(\gamma) Q_{L'}` instead.  This was a truncated
   frame-transform matrix evaluated at about :math:`g^2` rather than
   :math:`g`, and it changed the result even with every :math:`Q_i = 1`.
   It was off by a few per cent for archive cases such as
   :sup:`13`\ C(α,n) and :sup:`15`\ N(p,α).  In addition, a non-particle
   entrance pair set every term to zero, and more than 20 coefficients read
   past the end of an array.  Fits with coefficients on particle-exit data
   made before then should be re-evaluated (``tests/q_attenuation``).

Set the number of coefficients using the spinner and enter the :math:`Q_i`
values in the table (default value is 1.0 for each).
