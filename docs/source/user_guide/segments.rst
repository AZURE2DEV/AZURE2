Segments Tab
============

.. note::

   This page describes the ``.azr`` content through the fields of the Qt setup
   program; where a tab of this version differs (records of project format 3),
   :doc:`graphical_interface` says how, and how to do the same from the command
   line and with ``pyazr``.

The **Segments** tab defines the energies and angles at which cross sections are
calculated. It is divided into two halves:

- **Segments From Data** (upper) -- for calculations that reference experimental
  data files, and measured scattering lengths (listed after the data segments).
- **Segments Without Data** (lower) -- for pure calculations and extrapolations.

Each segment is automatically assigned a numerical key that is referenced in the
**Experimental Effects** tab.

A line added with **+** is refused ("Duplicate Line") only when its table already
holds an identical line: every field, the components of a composite segment and
the keyword blocks at the end of the line included. Opening a project keeps
every line of the file as written, so the keys are the file's. (Before
2026-10-31 the check ignored the components and keyword blocks and also ran when
a file was opened: a natural-target sum and its single-isotope term, for
example, were taken for duplicates, the second line was dropped behind a message
box and every later key moved by one.)

Segments From Data
------------------

These segments are used with the **Calculate Segments From Data** and **Fit
Segments From Data** calculation modes. Cross sections are computed only at the
energies and angles present in the experimental data file.

Creating a Data Segment
^^^^^^^^^^^^^^^^^^^^^^^

Click the **+** button in the lower-left corner of the upper frame. A dialog
appears with the following fields:

**Entrance and Exit Pairs**
   Select the entrance and exit particle pairs from the drop-down lists. Each
   item starts with the pair's key (as assigned in the **Particle Pairs** tab);
   exit items read as the reaction with the chosen entrance pair. When the
   project has at least one gamma (capture) pair, the exit list ends with
   **Total capture (all γ pairs)**: the angle-integrated capture cross section
   summed over every gamma pair (see **Data Type** below).

**Energy Range**
   The **Low Energy** and **High Energy** fields select a range of data from the
   data file. To include all data, set the range to cover the entire file. Energies
   are in the laboratory frame, in MeV.

**Angle Range**
   For differential cross sections and analyzing powers, specify the **Low
   Angle** and **High Angle** (in degrees, in the frame of the data) to select a
   subset of the data. The box title names the frame: **C.M. Angle** for a
   C.M. differential cross section and an analyzing power, **Lab Angle**
   otherwise. For angle-integrated or phase-shift data types, these fields are
   disabled.

**Data Type**
   Select the observable from the drop-down menu. Two of them have a second
   drop-down next to them:

   .. list-table::
      :widths: 30 70

      * - **Angle Integrated**
        - Angle-integrated cross section data. With a gamma (capture) exit
          pair, a **Multipolarity** drop-down appears: **All** (default),
          **E1 only** or **E2 only**. The E1/E2 choices compare the data with
          only that multipolarity's part of the calculated capture cross
          section. With **Total capture (all γ pairs)** as the exit pair, the
          segment is the angle-integrated total capture cross section, summed
          over all gamma-ray transitions; each significant gamma-ray cascade
          transition must be defined as a separate particle pair. Total capture
          has no E1/E2 variant, so the multipolarity drop-down is hidden for it.
      * - **Differential**
        - Differential cross section data at specific angles. A **Frame**
          drop-down chooses **Lab** (default) or **C.M.**: the frame in which
          the data file gives its angles and cross sections. Both work for
          particle and capture exit pairs. Lab-frame capture data are converted
          to the c.m. frame with the photon aberration and solid-angle Jacobian
          (:doc:`../reference/data_formats`, "Frame"): a few percent and angle
          dependent for :sup:`12`\ C(:math:`\alpha,\gamma`) at a few MeV.
          Most low-energy capture measurements publish lab values.
      * - **Phase Shift**
        - Phase shift data. Requires specifying the total angular momentum (*J*)
          and orbital angular momentum (*l*), and, when the target has spin so
          that several channel spins *s* share that (*J*, *l*), the channel
          spin (the **s** field, written as ``spin <s>`` on the line): a phase
          shift belongs to one (*J*, *l*, *s*) partial wave, and an ambiguous
          segment is refused with the spins listed. The convention is
          :math:`-90° < \theta_\text{lab} < 90°`.
      * - **Analyzing Power**
        - Vector analyzing power :math:`A_y` for a spin-1/2 projectile (any
          other projectile spin is refused), in the Madison convention, for a
          **particle or a capture** exit channel.
          Angles are centre-of-mass, as for a C.M. differential cross section,
          and the data file carries ``E_lab  theta_cm  A_y  dA_y``. Because
          :math:`A_y` is a ratio, **Vary Norm?** is disabled for it -- a
          normalization factor has no meaning for a quantity that is already
          normalized. See :doc:`../theory/polarization_theory`.
      * - **Angular Coefficients**
        - Legendre coefficients of a reaction's centre-of-mass angular
          distribution, :math:`d\sigma/d\Omega_\text{cm} = A_0\,[1 + \sum_k
          a_k P_k(\cos\theta_\text{cm})]`, as data: the file carries
          ``E_lab  k  a_k  da_k`` with the Legendre order :math:`k` in the
          angle column, and the fit value of each point is the model's
          coefficient of that order -- the same coefficients a test segment of
          type **Angular Distribution** computes. Legendre orders are computed
          up to 20, so a particle channel with :math:`l > 10` truncates every
          differential cross section it enters (the run log warns for each
          such channel; angle-integrated values are complete). The trailing keyword
          ``absolute 1`` makes the data the absolute :math:`A_k` in b/sr
          (:math:`A_0 = \sigma/4\pi`). Target integration and resolution
          folding act on the absolute :math:`A_k`, which are linear in the
          cross section, and the ratio is formed afterwards. A normalised
          coefficient has no scale, so **Vary Norm?** is refused for it; an
          elastic pair (the expansion leaves the Coulomb amplitude out), total
          capture, composites and UPOS segments are refused. Energy shifts and
          the analytic gradient work as for any segment. Since October 2026
          (for the 11B(α,p)14C coefficients of Wang 1991 and Dayras 1976).

   While **Total capture (all γ pairs)** is the exit pair, only **Angle
   Integrated** can be chosen; the other observables are greyed out until a
   single exit pair is selected again.

   The choices map onto the observable code (``isDiff``) of the segment line in
   the ``.azr`` file, which is unchanged:

   .. list-table::
      :header-rows: 1
      :widths: 55 15 30

      * - Dialog choice
        - Code
        - Exit pair key written
      * - Angle Integrated (Multipolarity All, or a particle exit pair)
        - 0
        - the exit pair
      * - Differential, Frame Lab
        - 1
        - the exit pair
      * - Phase Shift
        - 2
        - the exit pair
      * - Angle Integrated, exit **Total capture (all γ pairs)**
        - 3
        - ``-1``
      * - Differential, Frame C.M.
        - 4
        - the exit pair
      * - Angle Integrated, gamma exit, Multipolarity E1 only
        - 5
        - the exit pair
      * - Angle Integrated, gamma exit, Multipolarity E2 only
        - 6
        - the exit pair
      * - Analyzing Power
        - 7
        - the exit pair
      * - Angular Coefficients
        - 9
        - the exit pair
      * - Analyzing Power
        - 7
        - the exit pair

   Editing a segment restores these controls from its code.

.. note::

   A measured **outgoing polarization** :math:`P` of :math:`A(a,b)B` is, by
   time reversal, the analyzing power of the inverse reaction
   :math:`B(b,a)A`, so it is entered as an **Analyzing Power** segment on the
   inverse channel (entrance :math:`b+B`, exit :math:`a+A`). Data published
   as the product :math:`P\,d\sigma/d\Omega` must be divided by the
   differential cross section first. The former observable code 8
   (Polarization x Cross Section), and 18 on a THM segment, are refused at
   startup with this advice.

**THM (modified R-matrix)**
   Shown when **Use Trojan Horse Method (THM)** is ticked in
   :doc:`configure_menu`, Runtime Options. Ticked, the segment is a Trojan
   Horse (half-off-shell) measurement (observable code + 10); see "THM
   Workspace" there. Not offered for phase shifts and angular-distribution
   coefficients.

**Data Normalization**
   A normalization factor applied to the data yield. Default is ``1.0``.

**Normalization Error (%)**
   The relative systematic uncertainty of the data set, entered as a percentage.
   This is included in the chi-squared calculation using the D'Agostini method.

**Vary Norm?**
   Check this box to allow the normalization factor to be varied as a free
   parameter during fitting.

   **Shared normalization (normalization groups).** Segments
   that come from one measurement often share one absolute scale -- an
   excitation function and the angular distributions it was integrated from,
   or one data set split into per-angle segments. Ending their lines with the
   keyword block ``normgroup <label>`` makes all segments with the same label
   use the normalization of the **first** of them in file order -- its value,
   vary flag, uncertainty and penalty -- and the other members' own
   normalization, uncertainty and vary flag are ignored, e.g.::

      1 1 3 0 2.3 0 180 0 1 1 10 0.016 0.01 1 data/Dayras_ap.dat 0 0 normgroup Dayras
      1 1 3 1.572 1.572 0 180 4 1 1 0 0.030 0.01 1 data/Dayras_ang.dat 0 0 normgroup Dayras
      1 1 3 2.032 2.032 0 180 4 1 1 0 0.081 0.05 1 data/Dayras_ang.dat 0 0 normgroup Dayras

   fits one normalization for the three segments with one 10 % penalty.
   A member whose own line varies its normalization keeps its
   ``<norm record>.value[<data set>]`` entry in ``param.sav`` (fixed, written
   with the shared value), so parameter files and parameter numbering do not depend
   on the groups. ``chiSquared.out`` lists every member's (shared)
   normalization and the penalty on the first member only. The run log notes
   each group and its members. The keyword may be combined with
   ``shiftgroup``; writers put it before a ``sample`` block. Only active
   segments are members: the first *active* segment with the label carries
   the group's value. In the GUI the label is the **Normalization** field of
   **Groups** in the data segment dialog (below); the table's **Groups**
   column lists each line's groups, a member's own (unused) normalization is
   shown in grey, and the Fitting tab shows the member's normalization as
   tied to the first segment rather than as a parameter of its own
   (:doc:`fitting`).

   **Correlated uncertainties (covariance matrices).** A
   line ending with the keyword block ``covariance <file>`` attaches its
   points to the data covariance matrix in ``<file>``; all segments naming
   the same file share it, and their points enter :math:`\chi^2` as
   :math:`r^T M^{-1} r` (:doc:`chi_squared`; file format in
   :doc:`../reference/data_formats`), e.g.::

      1 1 3 0 8 14.5 15.5 1 1 0 0 0 0 0 data/n0.dat 0 0 normgroup ALL covariance cov_n.txt
      1 1 3 0 8 29.5 30.5 1 1 0 0 0 0 0 data/n0.dat 0 0 normgroup ALL covariance cov_n.txt

   Rows of the matrix are the data rows of the files it lists, so one file
   may be split into several segments (here by angle window) and the energy
   and angle limits may change without a new matrix. The block may be
   combined with ``normgroup``, ``shiftgroup`` and the energy-shift blocks,
   and only data segments take it. In the GUI it is the **Covariance File**
   field of the data segment dialog (below).

**Covariance File**
   Optional. A data covariance file (the ``covariance <file>`` block above):
   every data segment that names the same file shares one covariance matrix.
   Type the path or use **Choose...**; the path is resolved like the data
   file's. Leave the field empty for uncorrelated errors (no block is
   written). Editing a segment shows the file of its line, and clearing the
   field removes the block.

**Energy Shift**
   An energy calibration shift applied to the data (in MeV).

**Vary Energy Shift?**
   Check this box to allow the energy shift to be varied during fitting.

**Groups** (Normalization, Energy Shift, Shift Function)
   Ties this segment's normalization, constant energy shift or energy-shift
   function to other segments: the ``normgroup <label>``,
   ``shiftgroup <label>`` and ``shiftfngroup <label>`` blocks described
   under **Vary Norm?** above and the shift entries below. Each field is a
   drop-down listing the labels the project already uses; pick one, type a
   new label, or leave the field empty for no group. Every active segment
   with the same label uses the value of the group's **first active segment
   in file order** (for a shift-function group: its function, while each
   segment keeps its own constant shift), so set the shared value, vary flag
   and uncertainty on that segment. A label is a single word: blanks and
   double quotes are refused as they are typed. **Energy Shift** and **Shift
   Function** exclude each other (the engine refuses a segment in both), so
   while one holds a label the other is disabled. Editing a segment shows the
   labels of its line; changing or clearing a field rewrites or removes that
   block only, and every other block at the end of the line (``sqrtshift``,
   ``shiftfn``, ``covariance``, ``sample``, ...) is written back as read. The
   **Groups** column of the table lists each line's groups (e.g.
   ``norm: D, shift: A``); its tooltip names the segment whose value a
   member uses, or the members that use the first segment's.

**sqrt(E) energy shift** (input file only)
   A second, optional shift term that grows with the beam energy. With it a
   segment's energies are shifted as

   .. math::

      E' = E + \Delta E + b\,\sqrt{E/\mathrm{MeV}}

   where :math:`\Delta E` is the constant **Energy Shift** above and :math:`b`
   (in MeV\ :sup:`1/2`) is the new coefficient. An additive offset in the
   field reading of an analyzing magnet (:math:`E = kB^2`) produces exactly
   this :math:`\sqrt{E}` dependence, whereas the constant term describes a
   fixed offset; a calibration that is right at low energy and drifts at high
   energy needs the second form. The two terms are independent: each has its
   own value, uncertainty and vary flag, and a segment may use either, both
   or neither.

   The term is written at the very end of the segment's ``<segmentsData>``
   line, after the data file and any composite/UPOS fields, as the keyword
   block ``sqrtshift <b> <bError> <vary>`` (``vary`` 1 or 0), e.g.::

      1 2 3 0 10 0 0 4 1 1 10 0 0.02 1 data/yield_0deg.dat 0 0 sqrtshift 0 0.01 1

   frees :math:`b` from 0 with a penalty width of 0.01 MeV\ :sup:`1/2`
   (:doc:`chi_squared`). A line without the block behaves exactly as before.
   The fit parameter is named ``<data set>.shift.sqrt`` in
   ``param.sav``, and ``shifts.out`` reports it in its last column. The GUI
   preserves the block when it loads and saves a file but does not edit it.

   **Shared shift (shift groups).** A data set split into several segments
   (one per angle, say) usually has one beam-energy calibration, so its
   segments should share one shift rather than each fitting its own. Ending
   the lines with the keyword block ``shiftgroup <label>`` does that: all
   segments with the same label use the constant shift of the **first** of
   them in file order -- its value, uncertainty, vary flag and penalty -- and
   the other members' own shift value, uncertainty and vary flag are ignored,
   e.g.::

      1 2 1 0 3.567 157 161 4 1 1 10 0 0.02 1 data/pa0.dat 0 0 shiftgroup Frawley_pa0
      1 2 1 0 3.567 148 153 4 1 1 10 0 0.02 1 data/pa0.dat 0 0 shiftgroup Frawley_pa0

   fits one shift for both, with one 20 keV penalty. Each member keeps its
   ``<energy_scale record>.offset[<data set>]`` entry in ``param.sav`` (fixed,
   written with the shared value), so parameter files stay compatible. The
   :math:`\sqrt{E}` term is not shared (use a shift function for that, below).
   The run log notes each group and its members. In the GUI the label is the
   **Energy Shift** field of **Groups** in the data segment dialog (below),
   and the Fitting tab shows a member's shift as tied to the first segment.

**Energy-shift function** (input file only)
   Different calibration errors shift the energy scale in different ways: an
   offset in an analyzing magnet's field reading as :math:`\sqrt{E}`, an error
   in its calibration constant or in a time-of-flight path length as
   :math:`E`, a time-of-flight time-zero offset as :math:`E^{3/2}`. Instead of
   a fixed keyword per form, a segment may carry a general function,

   .. math::

      E' = E + \Delta E + f(x;\,a_0, a_1, \ldots),

   with :math:`x` the point's original laboratory energy in MeV and every
   :math:`a_j` a fit parameter with its own value, uncertainty and vary flag.
   The keyword block, at the end of the line like the others, is::

      shiftfn "<f(x)>" N v0 s0 vary0  v1 s1 vary1 ...

   with the expression in double quotes (blanks inside are ignored), ``N``
   the number of parameters and one value, uncertainty (penalty width) and
   vary flag per parameter. The expression is read like the ``<targetInt>``
   equations (:doc:`experimental_effects`): ``x``, parameters ``a0``, ``a1``,
   ..., numbers, ``+ - * / ^`` and ``sqrt``, ``exp``, ``ln``, ``log``,
   ``sin``, ``cos``, ``tan``, ``asin``, ``acos``, ``atan``.

   On a shift group the block goes on the group's **first** segment and the
   function applies to every member with one set of parameters -- one
   calibration for one experiment. Four Henderson :sup:`14`\ C(p,p) angles
   sharing one magnet-offset calibration::

      1 3 3 0 10  90  90 4 1 1 0 -0.0047 0.01 1 data/pp.dat 0 0 shiftgroup H shiftfn "a0*(sqrt(x)-sqrt(1.7))" 1 0 0.02 1
      1 3 3 0 10 125 125 4 1 1 0  0      0    0 data/pp.dat 0 0 shiftgroup H
      1 3 3 0 10 141 141 4 1 1 0  0      0    0 data/pp.dat 0 0 shiftgroup H
      1 3 3 0 10 165 165 4 1 1 0  0      0    0 data/pp.dat 0 0 shiftgroup H

   fit two parameters for the four segments: the shared constant shift
   (10 keV penalty) and the :math:`\sqrt{E}` coefficient (0.02
   MeV\ :sup:`1/2`).

   When the segments of one experiment need their own constant shifts (each
   angle digitized from a separate figure carries its own offset) but share
   one energy-dependent calibration, use ``shiftfngroup <label>`` instead of
   ``shiftgroup``: every segment with the label applies the function declared
   on the first of them, with that segment's parameters, and keeps its own
   constant :math:`\Delta E`, value, uncertainty and vary flag::

      1 3 3 0 10  90  90 4 1 1 0 -0.0047 0.01 1 data/pp.dat 0 0 shiftfngroup H shiftfn "a0*(sqrt(x)-sqrt(1.5))" 1 0 0.02 1
      1 3 3 0 10 125 125 4 1 1 0 -0.0009 0.01 1 data/pp.dat 0 0 shiftfngroup H
      1 3 3 0 10 141 141 4 1 1 0 -0.0117 0.01 1 data/pp.dat 0 0 shiftfngroup H
      1 3 3 0 10 165 165 4 1 1 0 -0.0183 0.01 1 data/pp.dat 0 0 shiftfngroup H

   fits four constants and one :math:`\sqrt{E}` coefficient; each
   constant is then that segment's shift at :math:`E_0` = 1.5 MeV. A segment
   may be in a ``shiftgroup`` or a ``shiftfngroup``, not both, and only the
   first member declares the ``shiftfn``. In the GUI the label is the
   **Shift Function** field of **Groups** in the data segment dialog (below);
   the ``shiftfn`` block itself is written in the input file (the GUI keeps
   it as read). Members that are single-energy
   angular distributions add nothing to the coefficient: their own constants
   absorb it.

   *Centre the function inside the data.* The constant :math:`\Delta E` and
   its penalty refer to the energy where :math:`f` vanishes. Written as
   ``a0*sqrt(x)``, that is :math:`E = 0`, far below the data, and the 10 keV
   penalty then constrains the shift at zero energy rather than any shift the
   data see; written as ``a0*(sqrt(x)-sqrt(1.7))`` it is the shift at
   1.7 MeV, inside the data. (The ``sqrtshift`` block cannot be centred; use a
   function where this matters.) Forms by mechanism, with :math:`E_0` a number
   you choose inside the data:

   .. list-table::
      :header-rows: 1

      * - Calibration error
        - Form
        - ``shiftfn``
      * - Analyzing-magnet field offset (:math:`E = kB^2`)
        - :math:`\propto \sqrt{E}`
        - ``"a0*(sqrt(x)-sqrt(E0))"``
      * - Magnet calibration constant :math:`k`
        - :math:`\propto E`
        - ``"a0*(x-E0)"`` (:math:`a_0 = \Delta k/k`)
      * - Time-of-flight path length :math:`L`
        - :math:`\propto E`
        - ``"a0*(x-E0)"`` (:math:`a_0 = 2\Delta L/L`)
      * - Time-of-flight time zero
        - :math:`\propto E^{3/2}`
        - ``"a0*(x^1.5-E0^1.5)"``

   Choose the form from the apparatus, not from :math:`\chi^2`.

   The parameters are named ``<energy_scale record>.a<j>`` in
   ``param.sav`` (the energy scale of the data set declaring the function) and come after
   every other parameter, so files without a function keep their parameters
   exactly. Each free :math:`a_j` with a nonzero uncertainty adds a penalty
   :math:`(a_j/\delta a_j)^2`, measured from zero; the value on the line is
   only the starting value (:doc:`chi_squared`). The function is evaluated at every point and every
   target-integration or convolution sub-point at its own original energy;
   the target thickness and stopping powers stay those of the unshifted
   energy, as for every shift (:doc:`experimental_effects`).

   AZURE2 stops at start-up for a follower that declares a function (put it
   on the group's first segment), for a function together with ``sqrtshift``
   on any member (two descriptions of one calibration; write the
   :math:`\sqrt{E}` term into the function), and for an expression that uses
   an undeclared parameter, leaves a declared one unused, or has a free term
   with no effect at the group's energies. It warns when the free terms --
   :math:`\Delta E` if varied, and each varied :math:`a_j` -- cannot be told
   apart over the group's energies (for example a :math:`\sqrt{x}` term on a
   single-energy angular distribution, where it only duplicates
   :math:`\Delta E`). The run log has one line per function with its
   members, parameters and that condition number, and ``shifts.out`` one
   ``#`` line per function with the shift at the group's lowest and highest
   energies and its penalty. The GUI preserves the block but does not edit
   it.

   A ``param.sav`` value sets an energy-shift parameter (constant,
   :math:`\sqrt{E}` or function) but never frees or fixes it: shifts follow
   the vary flag of their segment line, because their penalties do.

**Data File**
   Path to the experimental data file. Use the **Choose...** button to browse,
   or enter the path directly. Paths can be absolute or relative to the Input
   file directory.

**Advanced Mode**
   When checked, enables advanced operations for combining multiple reaction
   channels:

   - **Sum** -- sum cross sections from multiple entrance/exit pair combinations.
   - **Ratio** -- compute the ratio of cross sections from different channels.

   Frames: a lab-frame differential **Sum** (Data Type "Differential", lab
   angles) is the sum of the terms' *lab* cross sections. Each term is
   evaluated in the c.m. frame of its own pair, so a component to another exit
   pair (a different Q value, or another compound nucleus of a natural target)
   carries its own lab-to-c.m. Jacobian; the engine applies the ratio of the
   base pair's Jacobian to the term's when it adds the term (since October
   2026; before, the c.m. values were added as they were, which for
   :math:`^{13}`\ C(α,n\ :sub:`1`\ +n\ :sub:`2`) at 6 MeV was −3 % at 0° and
   +6 % at 150°). A c.m. **Sum**, an angle-integrated one, a component of the
   same pair, or gamma terms of one entrance pair are unaffected. A target
   effect on a composite integrates each term at that term's own c.m. angle
   (its sub-points follow the component's conversion; before October 2026 a
   component to another pair, or a fixed-angle **Ratio** denominator, was
   integrated at the base pair's angle).

   A lab-frame differential **Ratio** is the ratio of the two terms' *lab*
   cross sections: each term is taken to the lab with the Jacobian of its own
   pair and exit type (photon or particle), so a denominator to another exit
   pair, at a fixed angle, or of the other kind (a capture yield over an
   elastic one) is compared in the right frame. Before October 2026 the
   denominator's Jacobian was computed with the base segment's pairs: right
   for a denominator of the same pair and for another particle pair at a
   general angle without ``relativistic=1``, but 3 % off for another exit pair
   with ``relativistic=1`` or at 0° / 180°, and 30 % off for a capture over an
   elastic ratio. A c.m. or angle-integrated **Ratio** carries no frame factor.
   The lab output (``kinflag.dat`` = 1) of a **Ratio** test segment prints the
   ratio itself.  Where the denominator's cross section is exactly zero (e.g.
   its exit channel is closed at that energy) no ratio exists: the point is NaN
   and a warning naming the segment and energy is printed once.  Before
   November 2026 it was 0, which a fit compared with the datum as if it had
   been calculated.

   A **Sum** component can carry a **Scaling** factor, which multiplies that
   term.  It is written to the project file with all its digits (before
   November 2026 the GUI kept six significant digits and the engine read the
   factor with six decimals, so 1.5e-7 became 0 and 0.00012345678 became
   0.000123), and a factor that is not a number now stops the project from
   loading with an error naming the segment and component (it was taken as 1).

   Project files written by old GUI versions list each component as its
   entrance and exit keys only, without an angle.  Since November 2026 the
   engine reads them as the GUI does; older engines took the next component's
   entrance key for an angle and dropped the last component without a word
   (e.g. the 2025 11B+α and 13C+α neutron totals, whose sum lost its last term).
   A component count with too few numbers after it gives a warning, and the
   line is read as a plain segment.

**Unobserved Primary, Observed Secondary (UPOS)**
   For a particle exit pair :math:`b+B` whose residual nucleus :math:`B` is
   left in an excited state, the segment describes the **secondary gamma ray**
   of :math:`B \to C + \gamma` rather than the particle :math:`b`, which is not
   detected (Brune and deBoer, Phys. Rev. C **102**, 024628 (2020)). The angle
   is that of the gamma ray relative to the beam; the calculated quantity is
   :math:`d\sigma/d\Omega_\gamma` of Eq. (20) of that paper (100 % branching to
   :math:`C`; scale the data or the normalization for any other branching), and
   an angle-integrated UPOS segment is the cross section to :math:`B`.
   **Secondary Decay L** is the multipolarity :math:`L` of the gamma ray,
   **Final State J (Ic)** the spin of :math:`C`, and **Mixing Ratio (δ)**
   :math:`\delta = g_{L+1}/g_L` of an :math:`L`/:math:`L+1` mixture (0 for a
   pure multipole), in the convention of Eqs. (4)-(7) of the paper, which is
   Rose and Brink's (Rev. Mod. Phys. 39, 306 (1967)): the opposite sign of
   Krane and Steffen's, :math:`\delta_{\mathrm{RB}} = -\delta_{\mathrm{KS}}`
   (Krane, At. Data Nucl. Data Tables 16, 383 (1975), Eq. (22)). A published or
   ENSDF value carries the convention of the paper it comes from: check the
   source before entering its sign (``via_delta`` likewise). The
   mixed radiation parameter :math:`(R_k^{LL} + 2\delta R_k^{LL'} + \delta^2
   R_k^{L'L'})/(1+\delta^2)` is applied at every order :math:`k` (before
   October 2026 it was skipped at an order where :math:`R_k^{L'L'}` happened
   to vanish, such as :math:`k = 2` of a :math:`3/2 \to 3/2` M1/E2 decay,
   which dropped the interference term and the normalization there). In the
   file the four fields follow the data file (and any composite fields) as
   ``isUPOS L Ic delta``, e.g. ``... data/n2g.dat 0 1 3 0 0`` for the E3 decay
   of :math:`^{16}`\ O(6.13, :math:`3^-`) to its :math:`0^+` ground state.

   The multipolarity must be able to connect the two spins: :math:`|J_B -
   I_c| \le L \le J_B + I_c`, and :math:`L + 1` as well when :math:`\delta`
   is not 0. A data set whose :math:`L` cannot is refused when the run is set
   up (``ERROR: segment #n (secondary_gamma, exit pair k): L = ... does not
   couple ...``); every term of a sum or ratio is checked with its own exit
   pair. Before December 2026 such a data set was computed as 0 at every
   angle, and a :math:`\delta` whose :math:`L + 1` cannot couple divided the
   result by :math:`1 + \delta^2`, both without a message.

   **A sum of gamma-ray lines.** Two lines measured as one peak are a sum
   ``reaction A + B`` whose terms need their own :math:`L`, :math:`I_c` and
   :math:`\delta`. ``secondary_gamma`` may be written once for each term,
   with ``term <n>`` (1 = the first term of the reaction), next to or in
   place of the line without ``term``, which every other term takes::

      dataset lines_3684_3854
          reaction        10B(a,p)13C[3.68451] + 10B(a,p)13C[3.85381]
          quantity        dsigma_domega
          secondary_gamma term 1 L 1 Ic 1/2 delta -0.094
          secondary_gamma term 2 L 2 Ic 1/2 delta 0
          ...

   A term left without a secondary gamma ray, two lines for one term and a
   term the reaction has not are refused; ``AZURE2 --print-predictions``
   shows what each term computes.

   **A line fed from a higher state.** When the residual state :math:`B`
   of a term does not emit the observed gamma ray itself but feeds, through
   an unobserved gamma ray, the lower state that does, add ``via_J`` (the
   spin of that lower state) and ``via_L`` (the multipolarity of the
   unobserved gamma ray; ``via_delta`` for its :math:`L + 1` admixture) to
   the line; :math:`L`, :math:`I_c` and :math:`\delta` are then those of the
   observed transition out of the lower state. The orientation of :math:`B`
   is carried down by the deorientation coefficient :math:`U_k(J_B, J,
   L)`, so the radiation parameter is :math:`U_k R_k(J \to I_c)`. The
   branching of the feeding transition is the factor of the term. A line
   populated directly and through a state above it is a sum::

      reaction        10B(a,p)13C[3.68451] + 0.363 * 10B(a,p)13C[3.85381]
      secondary_gamma term 1 L 1 Ic 1/2 delta -0.094
      secondary_gamma term 2 L 1 Ic 1/2 delta -0.094 via_J 3/2 via_L 1

   Here term 2 is the 3.85 MeV state (:math:`5/2^+`) feeding the 3.68 MeV
   state (:math:`3/2^-`) by an E1 gamma ray; the factor and the mixing
   ratios are the evaluator's numbers, fixed in the file. One unobserved
   gamma ray is supported; the first term of a reaction takes no factor.

   When the exit pair has more than one channel spin (both :math:`b` and
   :math:`B` with nonzero spin), the gamma-ray angular distribution contains
   interference terms between the channel spins, so it depends on the
   relative signs of their reduced-width amplitudes; those signs are defined
   with the channel spin coupled light particle first,
   :math:`(I_b I_B m_b m_B | s'\nu')`, as for the analyzing powers. Eq. (22)
   of the paper as printed corresponds to the opposite order, which changes
   the sign of these terms only. Engines before the 2026-10 fix of the
   channel-spin pairing computed these interference terms incorrectly (see
   ``tests/secondary_gamma``).

   **Capture cascades.** With a *capture* pair as the exit pair, a UPOS data
   set is the secondary gamma ray of the capture final state :math:`B` after
   an **unobserved primary capture photon**: :math:`A(a,\gamma_1)B`,
   :math:`B \to C + \gamma_2`, with :math:`\gamma_2` detected. This is the
   extension named in the conclusions of the paper: a photon summed over its
   direction and both helicities leaves no interference between multipoles
   (:math:`L`, electric or magnetic), and it orients :math:`B` exactly as a
   spin-0 particle of orbital angular momentum :math:`L` would, so Eq. (22)
   applies with :math:`l' = L` and :math:`s' = J_B`. Internal (resonant) and
   external capture amplitudes of one multipole interfere as they do in the
   capture cross section. The three fields describe :math:`\gamma_2` as above;
   the calculated quantity is :math:`d\sigma/d\Omega_{\gamma_2}` for **direct
   feeding** of :math:`B` only, with 100 % branching to :math:`C`: feeding of
   :math:`B` through higher states (a multi-step cascade) is not included, and
   an angle-integrated cascade data set is the capture cross section into
   :math:`B`. A secondary gamma ray from a state of spin 0 or 1/2 is isotropic
   whatever feeds it. Laboratory angles are converted as for any capture gamma
   ray (the recoil from the primary photon is neglected). Not available with
   the ``--use-rmc`` formalism (``tests/capture_cascade``).

   Give UPOS data in the centre-of-mass frame (data type differential c.m.):
   the gamma-ray angle in the rest frame of :math:`B` differs from the
   laboratory angle only by the aberration of order :math:`v_B/c`, while a
   laboratory-frame segment converts its angles with the kinematics of the
   particle :math:`b`, which does not apply to a gamma ray. An extrapolation
   (Segments Without Data) cannot be UPOS; to draw a UPOS curve, give a data
   segment a grid of pseudo-data.

**Secondary particle** (``secondary_particle l <l> s <s> [delta <d>]``, format 3)
   The same unobserved primary with a **particle** as the observed secondary:
   :math:`B \to c + D`, with :math:`c` detected, e.g. the neutron of
   :math:`^{13}`\ C\ :sup:`*` :math:`\to n +` :math:`^{12}`\ C after
   :math:`^{10}`\ B(:math:`\alpha,p`). :math:`l` is the orbital angular
   momentum of the decay and :math:`s` its channel spin (the spins of
   :math:`c` and :math:`D` coupled; 1/2 for a nucleon and a spin-0 daughter);
   ``delta`` mixes in :math:`l + 2` at the same :math:`s`, as the ratio
   :math:`a_{l+2}/a_l` of the amplitudes multiplying
   :math:`(l\,m\,s\,\sigma|J\,M)\,Y_{lm}`, taken real (a relative Coulomb or
   hard-sphere phase of the two decay amplitudes is not included). The
   statistical tensors of :math:`B` are those of the secondary gamma ray; the
   radiation parameter is the particle one,
   :math:`R_k = [(2J+1)(2l+1)(2l'+1)]^{1/2} (-1)^{J-s+l-l'+k}
   (l'0\,l0|k0)\,W(l\,l'\,J\,J;k\,s)` (:math:`R_0 = 1`). Parity is not
   checked (the daughter's parity is not given): choose :math:`l` accordingly.
   The angle is that of :math:`c` in the rest frame of :math:`B`, relative to
   the beam: give it as ``theta_cm``. A laboratory angle is refused, because
   the velocity of :math:`B` depends on the unobserved primary direction and
   the two-step conversion is not built yet. An angle-integrated
   ``secondary_particle`` data set is the cross section to :math:`B` (100 %
   branching to :math:`c + D`). The line shape of a broad :math:`B` is not
   included. ``secondary_gamma`` and ``secondary_particle`` together are
   refused, and so are :math:`l, s` that do not couple to the spin :math:`J`
   of :math:`B` (``tests/secondary_particle``). The channel spins are those of
   the engine, light particle first; the interference of two exit channel spins
   (:math:`n +` :math:`^{16}`\ O(3\ :sup:`-`), channel spins 5/2 and 7/2)
   depends on that order, and an independent substate calculation in it
   agrees with the engine to :math:`4\times 10^{-11}`.

   The primary direction, which this data kind integrates over, is kept by
   ``Session.secondary_correlation(entrance, exit, e_x, theta)`` of pyazr: at
   each primary c.m. angle it returns :math:`d\sigma/d\Omega_b` and the
   statistical tensors :math:`t_{kq}` (and density matrix) of :math:`B`, so that
   :math:`d^2\sigma/d\Omega_b\,d\Omega_c = d\sigma/d\Omega_b\;
   W(\Omega_c)/4\pi` with
   :math:`W = \sum_{kq} t_{kq} R_k \sqrt{4\pi/(2k+1)}\,Y_{kq}(\Omega_c)`, the
   :math:`R_k` above (z along the beam, the primary in the xz plane). A Monte
   Carlo of a detector setup weights its events with it; integrated over the
   primary it is this data kind (``tests/pyazr/secondary_correlation_test.py``).

   **Doppler-broadened profiles.** The gamma ray of the recoiling
   :math:`B^*` is shifted by the component of the recoil's velocity along the
   detector's direction, so the shape of the line in a germanium detector is
   the particle-gamma correlation written as a spectrum (the 4.44 MeV line of
   :math:`^{12}`\ C in :math:`^{12}`\ C(:math:`\alpha,\alpha'\gamma`) and
   :math:`^{15}`\ N(:math:`p,\alpha_1\gamma`): Cloud and Ophel, Nucl. Phys.
   A136 (1969) 592; Ophel *et al.*, Nucl. Phys. A173 (1971) 609).
   ``pyazr.doppler_profile.doppler_profile(session, entrance, exit, e_x,
   e_gamma, multipole, final_spin, detector_angle=..., resolution=...)``
   computes it from ``Session.secondary_correlation``:
   :math:`d^2\sigma/d\Omega_\gamma\,dE_\gamma` over the gamma-ray energy at a
   detector angle, with a Gaussian resolution, and at 0 or 180 degrees also
   the correlation over the primary's angle and its Legendre coefficients.
   It assumes that :math:`B^*` emits before it slows in the target and a point
   detector (``tests/pyazr/doppler_profile_test.py``).

   A measured profile is **fitted with the other data** as a data set of the
   quantity ``gamma_profile``, one row per gamma-ray energy::

      dataset line_0deg
          reaction       12C(a,a)12C[4.43982]
          quantity       gamma_profile
          unit           arbitrary
          gamma_line     L 2 Ic 0 energy 4.43982 MeV detector 0 deg resolution 6 keV
          file           data/line_0deg.dat
          columns        E_lab[MeV] E_gamma[keV] value error
          norm           1 fit

   ``gamma_line`` gives the multipolarity ``L``, the spin ``Ic`` of the level
   the gamma ray feeds, its transition energy, the detector's angle to the beam
   and its Gaussian FWHM at that energy (and, if ``L + 1`` mixes in, ``delta``).
   The unit is ``b/sr/MeV`` (or ``mb/sr/keV``, ...), or ``arbitrary`` with a
   free norm for a spectrum in counts: its shape alone then constrains the
   levels' spins, partial waves and interference. A ``layer`` target folds the
   profile over the beam's energy loss. The data file holds the line alone:
   subtract the background first, and correct the energy scale (an offset of
   the detector's calibration is not a parameter of the fit). The recoil's
   slowing before emission, the detector's opening angle and any other line in
   the window are not in the model. Values and derivatives:
   ``tests/pyazr/gamma_profile_data_test.py``.

Editing and Managing Data Segments
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- **Double-click** a segment to edit it.
- Select a segment and click **-** to delete it.
- Use the **arrow buttons** on the right to reorder segments.
- Use **Check All** / **Uncheck All** to quickly enable or disable all segments.
- Use the **entrance** and **exit pair filter** dropdowns to show only segments
  for specific particle pairs.

A segment is referred to elsewhere in the project: by its data set's name in
the rows of the fitting settings that name its parameters (``<data set>.norm``,
``<data set>.shift.offset``: limits, nuisance flag), and by its line number in
the segment lists of the experimental
effects, and the THM experiments and ``weight[k]`` of the ``<thm>`` block.
When a data segment is moved or deleted, these follow it. The rows of a
deleted segment are dropped; an experimental effect or a THM experiment left
without segments is removed, and the status bar says so. Moving a test
segment renumbers ``weightTest[k]``; the experimental effect lists follow the
data segments.

.. tip::

   Data from different experiments should be placed in separate files. Multiple
   segments can reference the same data file with different energy or angle
   ranges to create separate excitation curves or angular distributions.

.. important::

   When including systematic uncertainties, carefully consider the segmentation
   scheme to avoid double-counting uncertainties across segments that share the
   same data.

Natural and Enriched Targets (Sample Segments)
----------------------------------------------

When the particle pairs form more than one compound nucleus
(:doc:`particle_pairs`), both segment dialogs offer a **Sample**
drop-down: *No*, the default sample, or any named sample of the Pairs tab.
A sample segment is the abundance-weighted sum: its own term, and each
component of a **Sum** composite, is multiplied by the isotopic abundance of
the compound nucleus its *entrance pair* forms in the chosen sample, as
entered in the Pairs tab's abundance table (or fitted, when the abundance is
a fit parameter). The row's reaction label is prefixed with the sample in brackets, *[default sample]* or
*[name]*. Data sets taken on different targets simply name different
samples.

For natural neon under a neutron beam, the total cross section is one Sum
composite with the components n+\ :sup:`20`\ Ne, n+\ :sup:`22`\ Ne and
n+\ :sup:`21`\ Ne (elastic exit pairs, one per nucleus) and the box ticked;
the engine then computes
:math:`0.9048\,\sigma(\mathrm{n}+{}^{20}\mathrm{Ne}) + 0.0925\,\sigma(\mathrm{n}+{}^{22}\mathrm{Ne}) + 0.0027\,\sigma(\mathrm{n}+{}^{21}\mathrm{Ne})`.
A plain (non-composite) sample segment is just its own cross section times
its nucleus's abundance, which is what an isotopically enriched target with a
known enrichment needs.

The box is only available for additive observables: angle-integrated cross
sections (including total capture and the E1/E2-only forms) and differential
cross sections in either frame, for data and test segments alike. It is cleared and disabled for a **Ratio**
composite, a phase shift, an analyzing power and a test segment of
angular-distribution coefficients. The entrance and exit pair of every term
must form the same compound nucleus. In the file the flag is the keyword
``sample 1`` (default sample) or ``sample <name>`` at the end of the
segment line (after a ``sqrtshift`` block, if any), and the engine refuses it
in a project without an ``<abundances>`` block or with a sample name the
block does not define. Each sample segment also gets an output file
``AZUREOut_sample_seg=<key>.out`` (``.extrap`` for a test segment) with the
total and one column per nucleus (:doc:`../reference/output_files`).

Neutron Total Cross Sections (``total 1``)
-------------------------------------------

A neutron total cross section can be given as a **Sum** composite of the
elastic channel and every reaction channel of the compound nucleus, but it is
cheaper, and cannot miss a channel, to take it from the optical theorem: the
keyword ``total 1`` at the end of the segment line makes the segment's term the
total cross section of its entrance pair,

.. math::

   \sigma_\mathrm{tot} = \frac{\pi}{k^2}\,\frac{1}{(2i_1+1)(2i_2+1)}
   \sum_J (2J+1) \sum_{c} 2\,\mathrm{Re}\,T_{cc}
   = \frac{2\pi}{k^2}\, g \sum_J (2J+1) \sum_c (1 - \mathrm{Re}\,U_{cc}),

summed over the entrance channels :math:`c`. Every channel of a
:math:`J^\pi` group is in its level matrix, so :math:`U` is unitary and
:math:`\sum_{c'} |T_{cc'}|^2 = 2\,\mathrm{Re}\,T_{cc}` over all exit
channels: the result equals the sum over every particle exit pair of the
compound nucleus (to :math:`10^{-11}` on the 13C+alpha neutron data), from one
T-matrix per point instead of one per exit pair. Photon channels have no width
in the level matrix and external capture is outside it, so capture is not
included; where it matters, keep the capture pair as a **Sum** component (a
component whose exit pair differs from its entrance pair stays what it is).
With the R-matrix-for-capture (Reich-Moore) formalism (``use_rmc``,
``--use-rmc``) the photon channels enter the level matrix as
:math:`i\gamma^2`: :math:`U` is then sub-unitary over the particle channels,
and :math:`2\,\mathrm{Re}\,T_{cc}` is the sum of :math:`|T_{cc'}|^2` over
them plus the eliminated loss, so the total *includes* the Reich-Moore capture
(as SAMMY's does) and the capture pair must not be added again.

The segment must be angle-integrated (data type 0), its exit pair its entrance
pair, and the pair neutral (the total cross section of charged particles
diverges) and not of identical particles. In a **Sum** composite every term whose exit pair is its entrance
pair is a total, so a natural-target total is one line, e.g.::

   1 2 2 0 2.33 0 180 0 1 0 5 0 0 0 data/ntot.dat 1 0 2 4 4 -999 6 6 -999 0 sample 1 total 1

for :math:`\sigma_\mathrm{tot}(\mathrm{n}+{}^{20}\mathrm{Ne})`,
:math:`\sigma_\mathrm{tot}(\mathrm{n}+{}^{22}\mathrm{Ne})` and
:math:`\sigma_\mathrm{tot}(\mathrm{n}+{}^{21}\mathrm{Ne})` weighted by the
abundances. The keyword applies to test segments (Segments Without Data) as
well. The GUI keeps it through a load and save but has no control for it yet.

.. warning::

   An engine older than October 2026 does not know the keyword and ignores
   it silently: it computes the elastic cross section alone.

Since October 2026 the terms of a **Sum**, **Ratio** or total-capture segment
also share one level-matrix solution per energy (each term still gets its own
T-matrix), in the calculation and in the analytic gradient; the results are
unchanged.

Sample Transmission and Self-Shielded Yield (``transmission``, ``yield``)
-------------------------------------------------------------------------

A neutron time-of-flight measurement does not measure a cross section. A
transmission experiment measures the fraction of the beam that crosses a sample
of :math:`n` atoms/barn,

.. math::

   T = e^{-n\,\sigma_\mathrm{tot}},

and a capture (or reaction) experiment measures a yield that the sample itself
attenuates (self-shielding),

.. math::

   Y_0 = \frac{\sigma}{\sigma_\mathrm{tot}}\left(1 - e^{-n\,\sigma_\mathrm{tot}}\right),

the first term of SAMMY's capture yield (SAMMY manual, Sec. III.D.1;
:math:`Y_0 \to n\sigma` for a thin sample). The keywords
``transmission <n>`` and ``yield <n>`` at the end of a segment line, with
:math:`n` in atoms/barn, make the segment that observable, and the data in its
file are then transmissions or yields (dimensionless):

.. code-block:: text

   1 1 1 0.29 0.66 0 180 0 1 0 0 0 0 0 data/trans.dat 0 0 total 1 transmission 0.15
   1 1 2 0.29 0.66 0 180 0 1 0 0 0 0 0 data/capt.dat 0 0 yield 0.15

The order with resolution matters. A transmission or yield segment under a
sub-point target effect (Gaussian beam spread, a user-defined resolution
function, ...) is transformed at every sub-point *before* the kernel, as SAMMY
does: what the detector averages is :math:`T(E)`, not :math:`\sigma(E)`, and
:math:`\langle e^{-n\sigma}\rangle \neq e^{-n\langle\sigma\rangle}`.
Exponentiating a broadened cross section fills in the dips: on the test model
(an s-wave resonance with :math:`\Gamma_n = 34` keV, :math:`n\sigma \approx 1`
at the peak, a 15 keV beam spread) the two differ by 6 % at the resonance.
Fitting transmission data rather than a total cross section reduced from them
avoids the problem altogether. Free-gas Doppler broadening (``doppler T`` on the
``<targetInt>`` line, :doc:`experimental_effects`) acts on the cross section
itself, so it comes first: Doppler, then the transform, then the resolution
kernel.

``transmission``
   The segment's value -- its own term, a **Sum** of terms, or an
   abundance-weighted **sample** sum -- is :math:`\sigma` in
   :math:`e^{-n\sigma}`; every term whose exit pair is its entrance pair is the
   total cross section by the optical theorem (Neutron Total Cross Sections,
   above), so write ``total 1`` (format 3: ``quantity transmission`` of the
   elastic reaction, which is always the total; builds before 2026-12-15 took
   the elastic there, leaving every open reaction channel out). A natural sample is
   one line, the sample sum of the nuclides' totals,
   :math:`T = e^{-n \sum_i w_i \sigma_{\mathrm{tot},i}}`.
``yield``
   The segment is a reaction of its entrance pair (a capture pair, another
   particle pair, a total capture with exit key ``-1``, or a **Sum** of such
   exits of the same entrance pair); :math:`\sigma_\mathrm{tot}` is the total
   cross section of the entrance pair by the optical theorem, computed from the
   same level-matrix solution.

Both need a neutral entrance pair and an angle-integrated cross section (data
type 0, or 3 for total capture); neither is allowed on a **Ratio**, and a line
cannot carry both. Not implemented yet, and refused with an error rather than
computed wrongly: ``yield`` on a sample segment (the total of a mixture).
The optical-theorem total leaves capture
out (photon channels have no width in the level matrix), which matters only
where capture is not small against the total; for a transmission add the
capture pairs as **Sum** components if it does -- except with the
Reich-Moore formalism (``use_rmc``), whose total includes the capture. The
scattering terms of a capture yield (SAMMY's :math:`Y_1`, :math:`Y_2`) are the
format-3 field ``scattering`` of the sample (Single and Multiple Scattering,
below); without it the yield is :math:`Y_0` alone.

A sample of several nuclides under a sub-point effect (free-gas Doppler
broadening, a beam spread, a time-of-flight or energy resolution) is computed
nuclide by nuclide (since 2026-12-21; refused before). Each nuclide's cross
section is taken on the sub-point grid of its own compound nucleus and
Doppler-broadened with its own mass (the Doppler width is
:math:`\propto 1/\sqrt{M}`: 4.5 times wider for carbon than for uranium at
one temperature and energy); the transform is applied to the sum at common
laboratory energies,

.. math::

   T(E) = \exp\Bigl(-n \sum_i w_i\, \sigma^{D}_{\mathrm{tot},i}(E)\Bigr),

and the resolution kernel then averages :math:`T`. With a resolution kernel the
common energies are the union of the nuclides' sub-points inside the kernel's
window, so a narrow resonance of an impurity is resolved as on its own grid;
between sub-points every cross section is linear, as for one nuclide. Without a
resolution kernel the value equals the product of the transmissions of
one-nuclide samples :math:`n w_i` thick to the printed digits; with one, it
agrees with a fold of that product to the quadrature of the grid
(``tests/sample_mixture_doppler``: 3e-5 under a Gaussian with 400 quadrature
points; a nuclide of abundance 0 changes :math:`T` by 6e-6 through the added
sub-points). The cost grows with the number of nuclides squared (each
nuclide's broadening is evaluated at every common energy): the two-nuclide test
takes 1.2 times the two one-nuclide runs together. Nuclides that share an
entrance pair's grid are computed as before, bit for bit.

Spread of the Sample Thickness (``areal_density_spread``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A real sample is not uniformly thick. Every neutron crosses one areal density
:math:`n'`, so what a transmission measurement sees at one energy is the
average of :math:`e^{-n'\sigma}` over the distribution :math:`p(n')` of the
areal density across the beam spot,

.. math::

   \langle T\rangle(E) = \int p(n')\, e^{-n'\sigma(E)}\, dn' ,

taken at each energy: after the Doppler broadening of :math:`\sigma`, before
the resolution. It raises the transmission where :math:`n\sigma` is large, by
about :math:`(d\,\sigma)^2/2` for an rms :math:`d` of :math:`n'` (1.1 % at
:math:`n\sigma = 3` for :math:`d/n = 5` %, 10 % at :math:`n\sigma = 9`). A
project of format 3 gives it on the sample target (format 3 only; the old
``transmission <n>`` keyword has no such form):

.. code-block:: text

   target S
       kind sample
       active 238U
       areal_density 0.0124 atoms/b fixed
       areal_density_spread gaussian 5.4 %

``gaussian <d> <unit>``
   A Gaussian of rms :math:`d`, cut at zero thickness and renormalised:

   .. math::

      \langle T\rangle = e^{-n\sigma + (d\sigma)^2/2}\;
          \frac{\Phi(n/d - d\sigma)}{\Phi(n/d)} ,

   :math:`\Phi` the normal cumulative distribution. The cut is not a detail:
   the first factor alone, the average over a Gaussian that reaches negative
   thickness, grows without bound once :math:`d^2\sigma > n` and exceeds 1 at
   :math:`n\sigma = 2(n/d)^2`, inside a black resonance of a thick sample
   (:math:`n\sigma = 686` for :math:`d/n = 5.4` %). Where
   :math:`d\sigma \ll n/d` the two agree to all digits. :math:`n` and
   :math:`d` are the parameters of the uncut Gaussian; its mean after the cut
   is higher by :math:`3\times10^{-5}\,n` at :math:`d/n = 1/4` and by
   :math:`1.5\times10^{-3}\,n` at :math:`1/3`. An rms above :math:`n/3` is
   refused: such a sample has holes, and a Gaussian does not describe it.
``uniform <h> <unit>``
   :math:`n'` uniform between :math:`n - h` and :math:`n + h` (rms
   :math:`h/\sqrt{3}`), :math:`\langle T\rangle = e^{-n\sigma}\,
   \sinh(h\sigma)/(h\sigma)`. :math:`h` may not exceed :math:`n`.

The unit is ``atoms/b``, ``atoms/cm2`` or ``%``, per cent of the target's areal
density (of the fitted value where the areal density is fitted). A value of 0
is no spread. For a sample of several nuclides :math:`\sigma` is the
abundance-weighted sum :math:`\sum_i w_i \sigma^D_{\mathrm{tot},i}`: the
spread is that of the sample's :math:`n`, common to all nuclides.

Written as above the width is a constant. It becomes a fit parameter with
the words the areal density takes, after the unit:

.. code-block:: text

       areal_density_spread gaussian 5.4 % fit prior 5.4 1.0

``fixed`` (the same as no word) or ``fit``, then an optional Gaussian prior
``prior <centre> <width>`` in the value's unit: with ``%`` in percentage
points, so the line above says 5.4 ± 1.0 per cent of :math:`n`
(``<width>%`` is per cent of the centre). The parameter is called
``<target>.areal_density_spread`` (kind ``thickness_spread``,
:doc:`../reference/output_files`); there is one per sample, shared by all the
transmissions measured on it. In the parameter files and in pyazr its value
is in atoms/b, or the fraction of :math:`n` (0.054) for a width written in
``%``; ``save_fit`` writes the fitted value back into the field in the unit it
was written in. A prior adds ``Total-Thickness-Spread-Chi-Squared``, the sum
of :math:`((d - d_0)/\sigma)^2`, to ``chiSquared.out``.

The fit keeps the width between 0 and the limit of its shape (rms
:math:`n/3`, half-width :math:`n`). For a width in ``atoms/b`` the limit is
taken from the areal density written in the project, so write the width in
``%`` when the areal density is fitted as well. The start value must be above
0: the transmission is even in the width, so its derivative vanishes at 0 and
a fit would not leave it (``gaussian 0 % fit`` is refused with that reason).
The effect grows as :math:`(d\sigma)^2`: only data with
:math:`n\sigma \gtrsim 1` constrain it, and with the areal density free the
two are correlated, which is what the prior is for. An extrapolation on the
sample uses the width written in the project.

The derivatives of the fit with respect to the level parameters, the
thickness, the abundances, the Doppler temperature and the width itself are
analytic. The field is refused, not ignored, on the sample of a
``neutron_yield`` (the average of the self-shielded yield is not implemented)
and on a target that is not a sample. ``AZURE2 --describe`` lists it among the
data set's effects. Checks: ``tests/sample_thickness_spread`` (against the
closed forms and a numerical average over :math:`n'` computed from runs
without the field, :math:`5\times10^{-11}`; under a Gaussian resolution
against a fold done in the test, :math:`3\times10^{-5}`, where averaging
after the fold instead would be off by 0.8 %) and
``tests/sample_spread_fit`` (the fitted width: its derivative against finite
differences, fits that recover a known width, the prior, the limits).

The keywords apply to test segments as well (a calculated transmission or
yield curve), work in pyazr, and have an analytic gradient. A sample
segment's decomposition file (``AZUREOut_sample_seg=<key>.out``) notes that
its total column is the transmission while the nucleus columns stay cross
sections.

Single and Multiple Scattering (``scattering``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A neutron scattered elastically in the sample can still be captured there.
The ``scattering`` field of a ``kind sample`` target adds these terms to a
``neutron_yield`` on it, after SAMMY's analytic method for an infinite slab
or a disk (SAMMY manual, Sec. III.D.2-3; the Fortran ``src/ssm``):

.. code-block:: text

   target S
       kind sample
       active 58Ni
       areal_density 0.0382 atoms/b fixed
       doppler free_gas 300 K fixed
       scattering multiple
       thickness 0.58 cm
       radius 2.1 cm

``scattering none`` (the default) is :math:`Y_0` alone, the yield of the
section above, unchanged; ``single`` is :math:`Y_0 + Y_1`; ``multiple`` is
:math:`Y_0 + Y_1 + Y_2`. A neutron of lab energy :math:`E` scattered into lab
cosine :math:`\mu` by a nucleus of mass ratio :math:`A = M/m` has the energy
(Eq. III D.5)

.. math::

   E' = E\,\varepsilon(\mu), \qquad
   \varepsilon(\mu) = \left[\frac{\mu + \sqrt{A^2 - 1 + \mu^2}}{1 + A}\right]^2,

and the elastic angular distribution is the model's own: the c.m. Legendre
coefficients :math:`B_L(E)` of the entrance pair's elastic scattering, taken
to the lab as SAMMY's ``Xsect`` does,

.. math::

   \frac{d\sigma}{d\Omega}_\mathrm{lab}(E, \mu) = \sum_L B_L(E)\,P_L(\cos\alpha)
   \frac{d\cos\alpha}{d\mu}, \qquad
   \cos\alpha = \frac{\mu\sqrt{A^2 - \sin^2\theta} - \sin^2\theta}{A}.

One scattering, then the reaction (Eqs. III D.7, III D.8; :math:`s = \sigma_t(E)`,
:math:`s' = \sigma_t(E')`, :math:`\sigma_c` the yield's reaction cross
section, :math:`n` the areal density):

.. math::

   Y_1(E) = 2\pi\int_{-1}^{1} d\mu\, \frac{d\sigma}{d\Omega}_\mathrm{lab}(E, \mu)\,
   \frac{\sigma_c(E')}{\sigma_t(E')}\, G(\mu),

.. math::

   G(\mu) = \frac{1 - e^{-ns}}{s} + \frac{e^{-ns} - e^{-ns'/\mu}}{s - s'/\mu} \quad (\mu > 0), \qquad
   G(\mu) = \frac{1 - e^{-ns}}{s} - \frac{1 - e^{-n(s - s'/\mu)}}{s - s'/\mu} \quad (\mu < 0).

(The manual prints a "+" in the backward form; the depth integral
:math:`\int_0^n e^{-su}(1 - e^{s'u/\mu})\,du` gives the "-".) Two or more
scatterings (Eqs. III D.13-III D.16): the probability that a neutron of energy
:math:`E'` interacts again before it leaves the sample is
:math:`b = 1 - p_\mathrm{esc}`,

.. math::

   p_\mathrm{esc} = \frac{1/2 - E_3(n\sigma_t)}{n\sigma_t}\,
   \frac{1/2 + n\sigma_t}{1/2 + n\sigma_t/F}, \qquad F = 1 + Z/R,

with :math:`Z` the ``thickness`` and :math:`R` the ``radius`` of the sample
(both or neither; without them :math:`F = 1`, an infinite slab; with
``geometry disk``, :math:`R = R_0`, the smaller of the sample's and the beam's
radius, as in SAMMY's finite-sample modes; SAMMY's infinite slab uses
:math:`F = 1` whatever the sample's size), and the yield
of a neutron after its first scattering solves

.. math::

   y(E) = 2\pi\int_{-1}^{1} d\mu\, \frac{d\sigma}{d\Omega}_\mathrm{lab}(E, \mu)\,
   b(E')\,\frac{\sigma_c(E') + y(E')}{\sigma_t(E')};

:math:`Y_2` is :math:`Y_1` with :math:`\sigma_c(E')` replaced by :math:`y(E')`.
As in SAMMY, :math:`y = 0` below :math:`\alpha^3 E_\mathrm{min}`,
:math:`\alpha = ((A - 1)/(A + 1))^2`, :math:`E_\mathrm{min}` the lowest
energy of the data set (its points and sub-points): the chain is cut after
the third scattering.

The cross sections at :math:`E'` are the model's, from a table built for every
evaluation of the parameters: one level-matrix solution per node, nodes
bisected until :math:`\sigma_c`, :math:`\sigma_t`, :math:`B_0` and
:math:`B_1` are linear between them to :math:`2\times10^{-5}`, then
interpolated linearly. The order is SAMMY's: cross section, free-gas Doppler
(the table holds the broadened values), the self-shielding and scattering
terms at every sub-point, the resolution or beam kernel, the normalization.
On the test model (``tests/sample_scattering``: four levels of n + 28Si,
:math:`Y_1` and :math:`Y_2` up to 0.8 :math:`Y_0`) the yield equals an
independent quadrature on the exact cross sections to :math:`10^{-5}` of
:math:`Y`, and on SAMMY's test case tr039 (58Ni, 125 levels, 0 K and 300 K)
SAMMY's :math:`Y_0`, :math:`Y_1` and :math:`Y_2` to a few :math:`10^{-4}` of
:math:`Y` (90 % of the energies) once SAMMY's own grid is refined; on the
case's grid SAMMY's :math:`Y_1` is up to a few per cent off where narrow
resonances below the data are not resolved (README of that test).

**A finite disk** (``geometry disk``; the default ``geometry slab`` is the
infinite slab above). A disk of thickness :math:`Z` and radius :math:`R_s`
face-on to a beam of radius :math:`R_b`, uniform over the overlap of radius
:math:`R_0 = \min(R_s, R_b)`: a neutron scattered at depth :math:`tZ` and
radius :math:`\rho` toward the side leaves through the curved surface before
it reaches a face, and so has less path in which to be captured. This is
SAMMY's finite-size term (Eqs. III D.9-III D.12, :math:`Y_1 = Y_{1\infty f} +
Y_{1\infty b} + Y_{1cf} + Y_{1cb}`): :math:`G` becomes :math:`G + Q`,

.. math::

   Q(\mu) = \frac{n}{\pi R_0^2}\int_{\rho < R_0} dS \int_0^1 dt\, e^{-nst}
   \frac{1}{\pi}\int_0^\pi d\phi\, \left[e^{-ns'h/|\mu|} - e^{-ns'\min(h/|\mu|,\, \ell/(Z\sin\theta))}\right],

with :math:`h = 1 - t` forward and :math:`t` backward (the distance to the
exit face in units of :math:`Z`), :math:`\ell = -\rho\cos\phi +
\sqrt{R_s^2 - \rho^2\sin^2\phi}` the horizontal distance to the rim. The
engine takes the depth integral in closed form and the rest as one integral
over the chord :math:`\ell`, whose distribution over the beam spot is exact
(the area of the lens where the circle of radius :math:`\ell` about a beam
point reaches outside the sample, :math:`P(\ell) = 1 - A_\mathrm{lens}(R_0,
R_s, \ell)/\pi R_0^2`): with :math:`c = |\mu|/(Z\sin\theta)`,
:math:`\kappa = ns'/(Z\sin\theta)`, :math:`\lambda = \kappa` forward and
:math:`\kappa + nsc` backward, :math:`\varphi(x) = (e^x - 1)/x`,

.. math::

   Q(\mu) = -n\kappa\int_{R_s - R_0}^{1/c} d\ell\, P(\ell)\,
   e^{-\lambda\ell}\,(1 - c\ell)\,\varphi\big(-ns(1 - c\ell)\big),

by 12-point Gauss-Legendre panels of growing width (to :math:`10^{-9}` of
:math:`G`). Cosines with :math:`|\mu| \ge Z/\sqrt{Z^2 + (R_s - R_0)^2}` reach
no side from the beam spot and keep the slab's :math:`G` (SAMMY's
``Costh1``). :math:`Y_2` uses the same :math:`G + Q` for the scattering that
leads to it and :math:`F = 1 + Z/R_0` for the escape. Like ``transmission``,
the input is

.. code-block:: text

       scattering single        # or multiple
       geometry disk
       thickness 0.58 cm
       radius 2.1 cm
       beam_radius 1.8 cm       # optional: the sample's radius

A beam wider than the sample is the sample's radius (:math:`R_0 = R_s`), and
without ``beam_radius`` the beam is as wide as the sample (SAMMY's
``XBEAM = 0``). SAMMY tabulates the edge term on a grid of
:math:`\ln n\sigma`, :math:`\ln n\sigma'` and :math:`\theta` (its SSM file)
and adds an analytic approximation for the part near the rim (Appendices D
and E of its multiple-scattering notes); the engine integrates it at every
point instead. On the test model a disk of 0.5 cm by 2 cm under a 1.5 cm beam
lowers :math:`Y_1` by 0.4-29 %, and the engine's :math:`Y_1` equals an
independent three-dimensional quadrature of the definition above to
:math:`10^{-5}` of :math:`Y`; a radius of :math:`10^9` cm or a thickness of
:math:`10^{-10}` cm gives back the slab's :math:`Y_1`. On SAMMY's
cylindrical test case (tr039 1cl and 2cl: 58Ni, 0.58 cm by 2.1 cm, beam
1.8 cm) the disk's :math:`Y_1` and :math:`Y_2` equal SAMMY's to
:math:`2\times10^{-5}` of :math:`Y` (90 % of the energies, 0 K and 300 K) once
SAMMY's :math:`Q` table is refined (256 angles, 256 by 256 cross sections);
with the case's own table (128; 32 by 32) SAMMY's edge term is about 1 %
larger (README of ``tests/sample_scattering``). The edge integral costs time:
single scattering on that case takes 7 times the slab's at 0 K, 1.5 times
with free-gas Doppler.

Refused with an error: ``scattering`` on any target but a sample, on a
transmission (use a second sample record for the yield), on a quantity other
than ``neutron_yield``, with an entrance pair that is not a neutron on a
nucleus, ``thickness`` or ``radius`` without each other, with
``scattering single`` on a slab (where nothing would use them), or missing
with ``geometry disk``, and ``beam_radius`` on a slab. A natural (mixture)
sample is refused for any yield (above). Not implemented: other sample shapes
(SAMMY's rectangular sample is not done in SAMMY either), a sample tilted
against the beam, a beam that is not uniform over its radius. A fit with
scattering terms takes its derivatives by finite differences (the analytic
gradient bails for these data sets), and the table is rebuilt at every
changed parameter.

Fitted Sample Thickness
^^^^^^^^^^^^^^^^^^^^^^^

The thickness can be a fit parameter. The fit form of the block adds a vary
flag and a prior width to it:

.. code-block:: text

   transmission <n> <vary> <sigma>
   yield <n> <vary> <sigma>

``vary`` is 0 or 1 and ``sigma`` is the width, in atoms/barn, of a Gaussian
prior about the line's :math:`n` (0 = no prior). The line then has the
parameter ``<target>.areal_density`` (atoms/barn; ``<target>`` the data set's
target, as in ``param.sav``). It is fixed for ``vary 0``. Its lower
limit is 0, where :math:`T = 1` and :math:`Y_0 = 0`. With a prior the fit adds
:math:`\left((n - n_0)/\sigma\right)^2`. chiSquared.out reports the sum of
these terms as ``Total-Thickness-Chi-Squared``. A plain ``transmission <n>``
has no parameter and gives exactly the output it gave before the fit form
existed.

.. code-block:: text

   1 1 1 0.29 0.66 0 180 0 1 0 0 0 0 0 data/trans.dat 0 0 total 1 transmission 0.15 1 0.01

A transmission and a capture yield measured on the same sample share one
thickness through a **thickness group**, ``thicknessgroup <label>``. It works as
``normgroup`` does for normalizations: every active segment with the label
uses the thickness of the group's *first* active segment in file order, that
is its :math:`n`, vary flag and prior. A later member keeps no free parameter
of its own. If its line has the fit form, its ``<target>.areal_density[<data set>]`` is
fixed at the leader's value, and param.sav records it so. Each member needs
its own ``transmission`` or ``yield`` block; a ``thicknessgroup`` on a line
without one is refused with an error.

.. code-block:: text

   1 1 1 0.29 0.66 0 180 0 1 0 0 0 0 0 data/trans.dat 0 0 total 1 transmission 0.15 1 0 thicknessgroup s
   1 1 2 0.29 0.66 0 180 0 1 0 0 0 0 0 data/capt.dat 0 0 yield 0.15 thicknessgroup s

The derivative of the observable with respect to :math:`n` is analytic,
:math:`\partial T/\partial n = -\sigma e^{-n\sigma}` and
:math:`\partial Y_0/\partial n = \sigma\, e^{-n\sigma_\mathrm{tot}}`. It is
taken through the resolution kernel and the Doppler step exactly as the cross
sections' derivatives are, so ``--use-gradient`` and the least-squares drivers
(``--use-lm``) handle it like any other parameter, and an MCMC run takes the
line's prior as the parameter's prior. Malformed fit forms are refused with an
error naming the segment: ``vary`` not 0 or 1, ``sigma`` missing or negative,
:math:`n \le 0`, or a ``thicknessgroup`` without a label.

On a test segment (``extrapolate``) the fit form is read but has no effect: a test
segment has no fit parameters, uses its own :math:`n`, and prints a note. A
``thicknessgroup`` there is skipped the same way. To extrapolate with a fitted
thickness, copy the fitted value into the test line.

In the GUI, the **Sample** row of the segment dialog sets the block. It holds
a choice of None, Transmission or Self-shielded yield, the thickness in
atoms/b, **Fit**, the prior sigma and the thickness group. The Segments table
shows the observable and :math:`n` in the data-type column and the group in
the Groups column. The Fitting tab lists the parameters under **Sample
Thicknesses**, and a thickness-group follower is shown tied to its leader.

.. warning::

   An engine older than November 2026 does not know the keywords and ignores
   them silently: it compares the cross section itself with the
   transmission or yield data. The engines of early November 2026 that know
   ``transmission <n>`` but not its fit form (up to and including the one with
   the fitted Doppler temperature) read :math:`n` and silently ignore the fit
   form and ``thicknessgroup``: their keyword loop stops at the first token it
   does not know, so the thickness stays at :math:`n` and is not fitted.

Segments Without Data
---------------------

These segments define energy and angle ranges for pure calculations (no
experimental data), and are used with the **Calculate Segments Without Data**
mode. Typical uses include:

- Interpolating a cross section with finer energy steps than the data provides.
- Extrapolating to astrophysically relevant energies.
- Calculating a total cross section from a differential fit, or vice versa.
- Computing the cross section for the inverse reaction.
- Extracting angular distribution coefficients.

Creating a Test Segment
^^^^^^^^^^^^^^^^^^^^^^^

Click the **+** button in the lower half. The dialog is similar to the data
segment dialog but includes:

**Energy Range with Step Size**
   Specify **Low Energy**, **High Energy**, and **Energy Step** (all in MeV).
   For a single energy point, set low and high to the same value and step to zero.

**Angle Range with Step Size**
   Same as energy: specify **Low Angle**, **High Angle**, and **Angle Step**
   (in degrees).

**Data Types**
   The observable list and the **Total capture (all γ pairs)** exit item work
   as for data segments, with two differences: there is no **Multipolarity**
   drop-down (test segments have no E1/E2-only codes), and the list adds
   **Angular Distribution Coefficients**. In full:

   - **Angle Integrated** -- code 0; with the **Total capture (all γ pairs)**
     exit item, the total capture cross section, code 4 (exit key ``-1``).
   - **Differential** -- with **Frame** **Lab** (code 1) or **C.M.** (code 5).
   - **Phase Shift** -- code 2.
   - **Angular Distribution Coefficients** -- output Legendre polynomial
     coefficients, code 3. Requires specifying the polynomial order.
   - **Analyzing Power** -- the vector analyzing power on the chosen energy and
     angle grid, in the centre-of-mass frame, code 7.

.. warning::

   Errors may occur if you specify an energy or angular range that is not
   kinematically allowed, or if the energy is too low and the penetrability
   becomes vanishingly small.

Kinematic limits of the lab frame
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The lab-to-c.m. conversion of a differential segment (data or test, code 1)
covers the forward branch only, and the lab angle is always that of the light
ejectile (particle 1 of the exit pair):

- Where two c.m. angles reach the same lab angle (a reaction near the
  threshold of an endothermic exit, e.g. 7Li(p,n)7Be below about 2 MeV,
  or elastic scattering with a projectile heavier than the target), AZURE2
  models the forward c.m. angle. A lab angle beyond the kinematic maximum
  of that point's energy is refused: ``ERROR: ... beyond the kinematic
  maximum``. Before October 2026 such a point became NaN silently (one line
  in the log for a reaction, none for elastic scattering) and the run went
  on with ``nan`` in ``chiSquared.out`` and the extrapolation files.
  A lab-differential point below the threshold of its exit pair is refused
  for the same reason (no ejectile, nothing to convert).
  Elastic scattering with a projectile as heavy as the target reaches lab
  angles up to 90° only (:math:`\theta_{c.m.} = 2\,\theta_{lab}`), and with a
  heavier projectile no backward angle: a lab angle above 90° is refused in
  both cases. Builds before 2026-11-17 let it pass and computed such a point
  at 180° c.m. for equal masses, with a meaningless value.
- Recoil detection is not an option: data taken on the heavy recoil must be
  converted by hand (elastic scattering: :math:`\theta_{c.m.} = 180^\circ -
  2\theta_{recoil}`) and given as c.m. (code 5 / 4).
- Analyzing-power angles (code 7) are c.m.; lab-angle :math:`A_y` data need
  converting first (the value needs no Jacobian, the angle does).
- A UPOS secondary-gamma segment given as lab differential is converted with
  the kinematics of particle b (see UPOS below); the run says so with a
  warning.

.. note::

   An analyzing power measured on a **thin** target should be given a segment
   with no target integration. :math:`A_y` averaged over a thick target is
   weighted by the cross section, and since Rutherford scattering diverges at
   low energy where :math:`A_y` is essentially zero, a thick target drives the
   average towards zero. This is physical, and it is explained in
   :doc:`../theory/polarization_implementation`.

   When an analyzing-power segment is plotted, the Plot tab switches the
   y-axis to a linear scale and to *Cross Section* automatically: a
   logarithmic axis cannot display a quantity that goes negative, and it drops
   such points silently rather than complaining, so the curve would look
   merely sparse.

Measured Scattering Lengths
---------------------------

AZURE2 computes the s-wave scattering length :math:`a_0` of every particle pair
at the pair's threshold after each calculation or fit and writes it to
``output/scatteringLengths.out``. Measured values enter the fit as the data
type **Scattering Length** of **Segments From Data**: each active one adds
:math:`((a_0 - \text{value})/\sigma)^2` to :math:`\chi^2`, so a scattering
length counts like one more data point. The definition and how the R-matrix
parameters determine :math:`a_0` are in :doc:`../theory/scattering_length`.

Click **+** under **Segments From Data** and choose the Data Type **Scattering
Length**. The dialog then shows **Pair** (the particle pair; gamma and beta pairs
have no channel spins), **Channel Spin**, the channel spin :math:`s`, which for
:math:`l = 0` is the :math:`J^\pi` of the channel, chosen from the values the
pair allows (:math:`|j_1 - j_2|` to :math:`j_1 + j_2`, only even ones for a pair
of identical particles), or **coherent**, the spin-weighted combination
:math:`\sum_s (2s+1)\,a_s / ((2j_1+1)(2j_2+1))` that a neutron measurement on
an unpolarized target usually gives (not defined for identical particles);
**Re a0** and its uncertainty in fm; and, optionally, **Im a0** and its
uncertainty for a pair with open reaction channels at its threshold. An
uncertainty of 0 leaves that part unconstrained; blank imaginary fields mean no
imaginary part. The other fields of a data segment (energies, angles, data file,
normalization, shifts) do not apply and are hidden.

The scattering lengths are rows of the **Segments From Data** table, after the
last data segment and numbered on from it: the reaction column names the pair
(**a**\ :math:`_0` of ...), the energy column reads *threshold*, the angle column
the channel spin, the data-type column *Scattering Length* and the data-file
column the measured value. The check box, **Check All**, **Uncheck All** and the
pair filters act on them as on the segments; select one and click **-** to remove
it, or double-click it to edit it (its type cannot be changed to a segment, nor a
segment's to a scattering length; the arrow buttons do not move it among the
segments). In the file they are not segments but the ``<scatteringLengths>``
block, written after all the segments: their row numbers are display only, and
adding or removing one never renumbers the segments that **Experimental
Effects** and the parameter names refer to (adding a segment moves the
scattering lengths down by one). Before October 2026 they had a table of their
own, at the bottom of the tab and then under the segment table.

A row refers to its pair by the pair's key, the row number on the **Particle
Pairs** tab. When a pair is deleted or edited, rows whose pair no longer exists,
is no longer a particle pair, or no longer allows the row's channel spin are
not removed: they turn red, and the tooltip says why. They are saved as they
are, and the calculation stops with an error naming the line until they are
corrected. They are saved as a ``<scatteringLengths>`` block after
``</segmentsTest>``, and only when there is at least one; comments in a block
written by hand are not kept when the GUI saves the file.
