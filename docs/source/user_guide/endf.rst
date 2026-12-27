ENDF-6 evaluations
==================

``pyazr.endf`` reads an evaluated file in the ENDF-6 format, says what it holds, gives its cross sections and
angular distributions at the points of a data set of your project, and checks the file's format. It is written
for evaluators: the words are those of the formats manual, ENDF-102 (2023 edition, BNL), and every rule the module
applies is cited by the manual's printed page in its source and in its messages. Each call has a command of
``python -m pyazr`` beside it (:doc:`pyazr_command_line`); ``--json`` gives the same answer as data.

``pyazr/examples/endf_evaluation.py`` does the four things below on a hand-written p + 12C file and the project T1
of the tests, or on a file and a project you name; ``pyazr/examples/endf_start_model.py`` starts a project from the
ENDF/B-VIII.1 3He + 4He extract and writes T1 as an evaluation.

Read a file and see what it holds
---------------------------------

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Python
     - command line
   * - ``m = pyazr.endf.read("h-002_He_004.endf")``
     - ``python -m pyazr endf summary h-002_He_004.endf``
   * - ``print(m.summary())``
     -

The summary names the material (MAT), the target and the projectile (from NSUB), the library line, the lab, the
evaluation date and the authors, LRP in words, and every section: its file and reaction (``(z,p0)``, ``(z,a1)``,
...), its lines, and what it holds -- for MF=3 the number of energies, their range and QM, QI; for MF=6 the frame
(LCT) and each product's law, with LANG or LTP and the incident energies; for MF=2 the format of each range and,
for R-Matrix Limited (LRF=7), KRM, IFG, KRL and the numbers of pairs and spin groups. The descriptive text of
MF=1/MT=451 follows. A file that holds several materials needs ``mat=`` (``--mat``).

``m.cross_section(600)`` is MF=3/MT=600: ``xs(energies_eV)`` gives barns at lab energies, with the section's own
interpolation laws (INT 1-6, the charged-particle law INT=6 included); ``xs.qm``, ``xs.qi`` (eV) and ``xs.table``
(the TAB1 record). ``m.distribution(2)`` is MF=6/MT=2 with its products. A value outside a table is NaN, never zero
and never extrapolated.

Draw an evaluation over your data
---------------------------------

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Python
     - command line
   * - ``c = m.curves(s.evaluate(x).data[i], session=s)``
     - ``python -m pyazr endf curves FILE PROJECT --record NAME``

``c.values`` are the file's values at the data set's points (``c.energies``: MeV, c.m.; ``c.angles``: deg, c.m.),
in the data set's quantity and the engine's unit (b, b/sr, MeV b, or a ratio); ``c.coverage`` is False where the
file has no value (below its first energy, for example); ``c.source`` names the sections used; ``c.notes`` what to
know. ``print(c)`` prints the points. Without a session, a ``pyazr.endf.CurveRequest`` gives the quantity,
the points and the two pairs by hand.

Which section gives which quantity:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - the data set
     - the file
   * - elastic ``dsigma_domega``
     - MF=6/MT=2 LAW=5 (LTP 1, 2, 12, 14, 15; identical particles too)
   * - elastic ``ratio_to_rutherford``, ``ratio_to_mott``
     - the same, divided by the engine's Rutherford or Mott cross section
   * - ``sigma``, ``sfactor`` of a particle exit
     - MF=3/MT of the exit particle's family (600+k protons, 800+k alphas, ...), k from the file's
       QM - QI = the residual's excitation
   * - ``dsigma_domega`` of a particle exit
     - MF=3 x MF=6 LAW=2 (Legendre or tabulated): sigma y p / 2 pi
   * - ``sigma`` of capture to every final state
     - MF=3/MT=102
   * - ``sigma``, ``sfactor``, ``dsigma_domega`` of capture to one final state
     - MF=3/MT=102 x the yield of its primary photon in MF=6/MT=102 (found by its energy, QI minus the final
       state's excitation), and its LAW=2 distribution for ``dsigma_domega``

Anything else (an analyzing power, a phase shift, an excited light particle) is
refused with what was asked, what is allowed and what to do (``pyazr.FormatRefused``), never drawn as zero.

The conversions are the engine's, not a second copy in Python: the lab energy of the projectile is the engine's
lab energy of each point (or its ``cm_to_lab_energy`` when the file's projectile is the pair's second particle);
the Coulomb terms of LAW=5 (eta, the Rutherford and Mott cross sections, eqs. 6.9-6.12 of the manual) are the rows
of :doc:`physics_functions` on the file's masses (AWI, AWR). Between the incident energies of MF=6 the module
interpolates the value at fixed angle by the section's law. For LAW=5 with a tabulated distribution (LTP=12, 14,
15) it reads the file as the manual says (p. 146): sigma_NI(E) of MF=3 times P_NI(mu, E) of MF=6, each
interpolated under its own law, plus the Coulomb part at the energy asked. ``m.curves(data, session=s,
elastic_reading="product")`` interpolates sigma_NI(E_i) P_NI(mu, E_i) of the tabulated energies instead; where
the two readings differ by more than 1e-3 the curve's notes say so (it happens between two energies where
sigma_NI changes sign). For LTP=1 and 2 the nuclear and interference part sigma - sigma_c is interpolated.

Check a file's format
---------------------

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Python
     - command line
   * - ``print(pyazr.endf.check_format(path))``
     - ``python -m pyazr endf check FILE`` (its first part)

The module's own check needs no outside program. It reads every line and the records of MF=1/MT=451, MF=2/MT=151
(LRF=7), MF=3 and MF=6, and reports each finding with its line, its section and the manual's page:

- **errors**: a control number that is not a number; a line without MAT, MF, MT; MAT, MF, MT out of order; a
  section without SEND, a file without FEND, a material without MEND, no TEND; a count (NPL, NR, NP, NZ) larger than
  the lines of the record, or lines left after the last record; the directory of MF=1/MT=451 listing a section that
  is not there, missing one that is, or giving another number of lines; an interpolation law outside 1-6 in MF=3;
  energies that decrease; characters outside ASCII 32-126.
- **warnings**: characters beyond column 80 (undefined, p. 30); wrong sequence numbers; non-zero fields in an end
  record; fields after a record's last value that are neither blank nor zero (a count smaller than what was
  written: the reader cannot see it otherwise); the HEAD's ZA, AWR different from MF=1; LRP=2 (for derived files
  only, p. 42); counts above the limits of Appendix G (p. 391, strict for primary evaluations).
- **notes**: a file without sequence numbers (optional, declared obsolete in 2013).

Run the ENDF checking codes
---------------------------

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Python
     - command line
   * - ``pyazr.endf.checkers()``
     - (listed in the answer of ``endf check``)
   * - ``r = pyazr.endf.check(path)``; ``print(r)``
     - ``python -m pyazr endf check FILE [--program checkr]``
   * - ``c = pyazr.endf.standardize(path)``; ``print(c.summary())``
     - ``python -m pyazr endf standardize FILE``
   * - ``c.accept(to="new.endf")``
     - ``python -m pyazr endf standardize FILE --write new.endf``

pyazr installs none of the checking codes; it finds them. ``checkers()`` looks in the directories of
``$AZURE2_ENDF_UTILITIES`` (CHECKR, FIZCON, PSYCHE, INTER, STANEF of the ENDF utility codes, NNDC and IAEA) and
``$AZURE2_PREPRO`` (PREPRO's FIXUP, DICTIN, ENDF2C, LINEAR, RECENT, D.E. Cullen), then on ``PATH``. Do not put
PREPRO's directory on ``PATH``: it holds a program named ``activate``.

``check(path)`` runs the module's own format check first (``r.own``, named as its own), then CHECKR, FIZCON and
PSYCHE, each in a fresh directory of its own, on a copy of the file, with its input deck (the input file, the message
file, ``Y`` for the whole file, ``DONE``) and a time limit. Each report is read into findings: MAT, MF, MT, the
code's record or sequence number, the code's own text, and for messages pyazr knows what they mean for an evaluator
(``finding.meaning``). The raw report and the terminal text are kept (``r.reports[i].report``). A crash, a time-out
or a report that ends early is a finding of the run. The exit status of the codes says nothing about findings: they
exit 0 with errors in the report.

What the codes say about charged-particle files, and what it means:

- *LRP=2 ONLY ALLOWED IN DERIVED FILES* (CHECKR): the rule of p. 42 of the manual. The ENDF/B-VIII.1
  charged-particle files with R-matrix parameters use LRP=2 for a full MF=3 beside MF=2.
- *NE = 400 OUT OF RANGE 1 - 200* followed by *SECTION CANNOT BE CHECKED* (CHECKR): CHECKR's own limit of 200
  incident energies; the manual allows 2000 in MF=6 (Appendix G). The section is not checked, not wrong.
- *AP NOT IN RANGE* in MF=2 (PSYCHE): PSYCHE reads the record after the energy range as the spin and radius of the
  older formats; in R-Matrix Limited that record holds IFG, KRM, NJS, KRL. Not a finding about the file.
- *INVALID ANGULAR REPRESENTATION LTP=15* (CHECKR 8.24): the 2023 manual defines LTP=15 (p. 147); CHECKR does not
  know it yet.
- *AWI SHOULD BE SET TO ...* (FIZCON): AWI is the projectile's nuclear mass in neutron masses (p. 24), not its atomic
  mass.
- *CHECK NORMALIZATION* (FIZCON): a tabulated distribution whose integral over the cosine is not 1.

What "correct" does and does not do
-----------------------------------

``standardize(path)`` runs a code that rewrites a file -- STANEF (tape label, directory, sequence numbers, numbers
in the classic form), or PREPRO's FIXUP, DICTIN, ENDF2C -- on a copy, and returns a candidate. Nothing replaces the
original: ``c.diff()`` lists per section what changed (bookkeeping, numbers written another way with every value
equal, numbers changed: how many, the largest relative change and how many digits a number lost), and
``c.accept(to=...)`` writes the candidate where you say (by default beside the original as
``<name>.<program>.endf``; over an existing file only with ``overwrite=True``).

Read the difference before keeping a candidate. STANEF writes every number in the classic form of 7 significant
digits, MF=2 included: on a file written with 9-10 digits (as FUDGE writes them) it rounds the resonance
parameters, which moves an R-matrix fit's chi-squared (about one unit in 10 000 on the projects measured in the
design note). The built STANEF 8.10 also rewrote a number written without a decimal point (``35070343``, an
energy in eV of the ENDF/B-VIII.1 3He + 4He file) as ``3.507034+3``, 10 000 times smaller: the difference shows it
as a relative change of 1. No program changes a parameter to make a check pass, and pyazr runs no program you did not
ask for.

Trying the codes on your machine::

   export AZURE2_ENDF_UTILITIES=/path/to/endf-utility-codes/bin AZURE2_PREPRO=/path/to/prepro/bin
   python -m pyazr endf check h-002_He_004.endf
   python -m pyazr endf standardize h-002_He_004.endf

Start a project from an evaluation
----------------------------------

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Python
     - command line
   * - ``r = pyazr.endf.read(path).resonances(isotope=0, energy_range=0)``
     - ``python -m pyazr endf summary FILE`` (what MF=2 holds)
   * - ``project, report = pyazr.endf.to_project(r, "new.azr", material=m)``
     - ``python -m pyazr endf to-project FILE NEW.azr [--separation-energy S] [--json]``
   * - ``project, reports = pyazr.endf.to_project_element(files, "new.azr")``
     - (several files, one compound nucleus each: `Several isotopes in one project`_)

``Material.resonances()`` reads MF=2/MT=151 in the R-Matrix Limited format (LRF=7, KRM=4 or KRM=3) or the
Reich-Moore format (LRF=3; see `Reich-Moore files`_ below) into a record in the file's own units and frame (ER in eV, the laboratory energy of the incident particle; GAM in eV^1/2; masses in neutron masses;
radii in 1e-12 cm); ``print(r)`` lists the pairs, spin groups, channels and levels. ``to_project`` makes a new
format-3 project of it (never an existing file), every level and width fixed; a KRM=4 file in the Brune basis:

- the incident pair is the one with MT=2 (p. 71); its separation energy from the compound nucleus comes from
  AME2020 (the file holds no mass of the compound nucleus), or ``separation_energy=`` in MeV; every other pair takes
  the file's Q value, and the residual's excitation from MF=3's QM - QI of its MT (p. 105) when the file has that
  section. Masses are the file's; the report compares each with AME2020 (the 3He + 4He file of ENDF/B-VIII.1 gives
  6Li 21.7 keV below AME2020, and the engine warns that separation energies and masses disagree);
- ER and GAM go to E_x and the c.m. scale with E_lab / E_cm = (m_A + m_B)/m_B of the incident pair (pp. 66,
  355-356); the file's boundary conditions BND are kept: the engine turns the formal levels with those B_c into
  Brune energies, widths (eV) and ANCs (fm^-1/2), the observed form a project holds;
- a spin group without levels is not written (AZURE2 computes the hard-sphere phases itself); a level above EH is
  marked as background in the report.

On the 3He + 4He extract of the tests the project reproduces the file's own MF=3/MT=600 (4He(3He,p)6Li) to 1.1e-6
above 7.2 MeV (median 7e-8); the two points just above the p + 6Li threshold do not follow from the file's MF=2.

A file with IFG=0 holds widths at the level energy instead of amplitudes: ``to_project`` converts them as the
manual says (p. 73, eq. D.45), gamma = sign(GAM) sqrt(abs(GAM) / 2P), with P the engine's penetrability of the
channel at the level, at abs(ER) for a negative ER (the channel's c.m. energy abs(ER) m_B/(m_A + m_B) + Q,
eq. D.82); a width on a channel closed there cannot be converted and is refused.

Refused, each with what, what is allowed and how to fix it: a range that is not LRF=7, 3, 2 or 1 (LRF=1 and 2 are
read for the Breit-Wigner mode, below) or has NRO=1 (energy-dependent radius; read for LRF=1 and 2 with NAPS=0, below), KRM other than 3 and 4, KRL=1 (no equations in
the manual), KPS > 0 (tabulated phases), a background R-matrix other than LBK=2 (LBK=1 tabulated, LBK=3 with SAMMY's
imaginary term) or on a channel of another pair than the incident one, a fission pair with KRM=4 or with PNT=1;
with KRM=4 also a photon pair (its channels would enter the level matrix; AZURE2 keeps radiative widths out
of the total width), APE different from APT or two radii in one pair, SHF=0 or PNT=-1 on a particle channel; with
KRM=3 a first pair that is not gamma + compound nucleus, a second photon pair, PNT=-1 on a particle channel, and
SHF=0 on one particle pair with SHF=1 on another. The manual does not say in which order the
channel spin couples the two spins; the module reads
SCH as AZURE2's (light particle first). No cross section or angular distribution an ENDF-6 file holds depends on
that order: exchanging the two spins changes each channel by a sign, and unpolarized cross sections sum over the
channel spins incoherently (measured on the ENDF/B-VIII.1 3He + 4He file: every amplitude of one channel spin of p +
6Li flipped, sigma and dsigma/dOmega of 4He(3He,p)6Li unchanged to the last bit). Analysing powers do depend on it:
a project made from an evaluation and fitted to analysing-power data rests on AZURE2's order, which the conversion
report says when a pair has two non-zero spins.

Reich-Moore files
~~~~~~~~~~~~~~~~~

LRF=3 (Reich-Moore, pp. 67-68) and LRF=7 with KRM=3 (the first pair gamma + compound nucleus, its width eliminated,
pp. 73-74, D.1.7) are converted to a project in the formal basis with AZURE2's Reich-Moore option: ``use_rmc=1``,
``use_brune=0``, ``use_shift=0``, ``transform=0`` (S - B = 0 on every particle channel, as the files' SHF=0 means).
An LRF=7 file with SHF=1 on its particle pairs (the shift function computed; ENDF/B-VIII.1 63Cu) is written with
``use_shift=1`` and the boundary condition BND of each channel as a ``boundary_condition`` record (:math:`L_c = S_c
- B_c + iP_c`; :doc:`../theory/conventions`, "Fixed boundary values"); the report says where BND is not -l.

- Level energies: E_x = S + ER m_B/(m_A + m_B) (real masses, AWRI times the neutron mass; non-relativistic).
- A file whose AWRI rounds to another mass number than its ZA names (ENDF/B-VIII.1 154Sm) is converted with a warning:
  the kinematics follow the file's mass, the separation energy from AME2020 is that of the ZA nuclide, and the
  project labels the target by its mass.
- The eliminated capture width is the channel of one photon pair to the compound nucleus with P = 1:
  gamma^2 = Gamma_gamma/2 on the c.m. scale (only the sum over a level's photon channels enters).
- An LRF=3 subsection becomes one neutron channel per (l, J, s), as FUDGE's translation makes it: the channel spin
  from the sign of AJ (AJ < 0 the lower, AJ > 0 the higher of I -/+ 1/2; AJ = 0 means s = l); a J the sign cannot
  reach is taken with s = I - 1/2 (older files write every AJ positive), and for each l a spin group without levels
  is added for every (J, s) the file does not list (their hard-sphere scattering, p. 100). Different AWRI in the
  l-lists: the last is taken, as FUDGE.
- SAMMY's reading or FUDGE's: ``resonances(convention="sammy")`` (the default) or ``convention="fudge"`` sets the
  four readings of an LRF=3 file in which the two codes differ, so that either code can be reproduced:

  - the target mass: the HEAD record's AWR (SAMMY) or the AWRI of the last l-list (FUDGE). They differ by 9.4e-4
    in 40Ar of ENDF/B-VIII.1 (up to 9e-4 in its elastic cross section) and by 3e-5 or less in every other file;
  - the penetrability radius of a NAPS=1 file with APL different from AP: APL (SAMMY) or AP (FUDGE);
  - partial waves the file does not list: SAMMY gives every l up to NLSC inclusive (the header's count of l
    values for the angular distributions) spin groups without levels, hard-sphere scattering at AP, which adds to
    the elastic and total cross sections only (up to 2e-3 for 53Cr and 3e-2 for 240Pu of ENDF/B-VIII.1); none
    where the file writes AP = 0 and gives the radii per l (197Au), since their phase radius is AP as written.
    FUDGE has the listed l only;
  - the channel spin in a file without a negative AJ: the lower spin for every level where it reaches J (SAMMY) or
    the higher for AJ > 0 (FUDGE). No angle-integrated cross section depends on it.

  The notes of the conversion say which reading was taken wherever the file makes them differ.
- Radii: the phase radius APE is APL of the channel's l (AP where APL = 0). The penetrability radius APT is that
  same radius for NAPS=1: a nonzero APL is the channel radius of its l in penetrability, shift and phase, one radius
  per l, as SAMMY and OpenMC read the file (FUDGE keeps AP in the penetrability and takes APL in the phase only;
  the conversion did the same until 2026-12-21). For NAPS=0 APT is the radius of eq. D.14 for every l,
  a = 0.123 A^(1/3) + 0.08 (1e-12 cm), and AP or APL enters the phase only. FUDGE's reconstruction and
  SAMMY take A as the target's mass in u (AWRI times the neutron mass), the manual writes AWRI: the default
  ``formula_mass="u"`` reproduces FUDGE (86Kr of ENDF/B-VIII.1 to 4e-8), ``resonances(formula_mass="awri")`` follows
  the manual's text (1.7e-3 from FUDGE on 86Kr). The pair's radius is the most common APT; ``channel_radius``
  records (with ``phase_radius`` where APE differs: NAPS=0 files) hold the others.
- IFG=0 widths become amplitudes with the penetrability at abs(ER m_B/(m_A + m_B) + Q), the signed level energy:
  the rule of SAMMY, which made these files (FUDGE reconstructs the same way). ENDF-102's literal rule, P at
  abs(ER) m_B/(m_A + m_B) + Q, differs where a level lies below the threshold of a pair with Q != 0: on the first
  (n,alpha) level of 40Ca (ER = -458.7 keV, Q = 1.748 MeV, l = 2) SAMMY's amplitude is 782 times the manual's.
  The report says how many widths the rule changed (5 in 40Ca, 1 in 35Cl, none in a file with neutron channels
  only).
- A spin group without levels gets one zero-width level at 10 x EH (its channels' hard-sphere scattering);
  ``includeAllJPi`` is not used, because it adds J^pi the file does not list.
- Two levels of one J^pi at the same ER in two spin groups (another l or s; 207Pb, 52Cr) are kept apart by moving
  the second by 1e-6 eV: AZURE2 reads level lines at the identical energy as one level.
- Fission: LRF=3's GFA and GFB, and LRF=7's pairs with MT=18 (PNT=-1 or 0: P = 1), become channels of one fission
  pair (pair type 30, ``kind="fission"``, reaction ``(n,f)``; :doc:`../theory/conventions`, "Fission channels"),
  gamma = sign(GF) sqrt(abs(GF)/2); two fission channels of one J^pi carry the labels l = 0, 1, ... (an LRF=3 file's
  GFA and GFB of each spin group: two signed channels that interfere). A spin group without levels gets none.
- A background R-matrix with LBK=2 (KBK > 0, ENDF-102 eq. D.77, the SAMMY parametrization) on a channel of the incident
  pair becomes an ``external_r`` record on that channel (pair, l, s, J; frame lab, unit eV, the file's seven
  numbers): :doc:`../theory/conventions`, "External R-function".
- A spin group whose parity label contradicts its incident channel's l (103Rh of ENDF/B-VIII.1: AJ = 0, PJ = +1 for
  l = 0 on a 1/2- target, channel spins -1) takes the parity of l and abs(SCH); the report says so.

Against FUDGE 6.13.0's 0 K reconstruction of ENDF/B-VIII.1, at E >= 1 eV (up to about 400 points of FUDGE's grid
per file): 63 of the library's 72 Reich-Moore-form neutron files convert, and 61 agree in total, elastic and capture
to 1e-4 (48 to 1e-5, 29 to 1e-6); these counts were measured with FUDGE's reading of APL (AP in the penetrability
of a NAPS=1 file), before 2026-12-21. With APL in the penetrability, six of the files (NAPS=1, APL != AP for an
l > 0) are no longer FUDGE's reconstruction but SAMMY's: against SAMMY's 0 K cross sections from the ENDF file
(E >= 1 eV, 532 to 2659 points; largest relative difference in total, elastic or capture, with FUDGE's reading in
brackets) 27Al 1e-6 (2e-2), 56Fe 4e-5 (1e-2), 58Ni 1.6e-4 (6e-2), 60Ni 1.2e-4 (8e-2), 52Cr 4.8e-4 (3e-3), 53Cr
1.8e-3 (1e-2; the remaining difference is not explained). A file whose APL differs from AP for l = 0 only
(207Pb, 208Pb, 235U) gives the same cross sections with either reading: P_0 is proportional to the radius, which
cancels between the width's conversion and the calculation. 140Ce differs by 1.3e-4 in capture at 133 keV; 207Pb by 4.5e-2 in elastic, because FUDGE's translation of that file drops APL (its MF=32
l-dependent radius uncertainty resets the channels' radii to AP; with AP in the phase the conversion agrees to
1e-6); 40Ca agrees in total, elastic and capture (2e-5), and its (n,alpha) and (n,p) differ by 1-2 % below 1e-5 b,
where FUDGE's Coulomb penetrability is not reliable; 35Cl's (n,p) agrees to 3e-7. 63Cu (SHF=1 on a KRM=3
neutron channel: FUDGE 6.13 ignores SHF in its R-Matrix Limited reconstruction, so it is no reference for that file)
was refused until 2026-12-21; with its boundary conditions as ``boundary_condition`` records it agrees with SAMMY's
0 K cross sections from the ENDF file to 4.3e-7 in total, elastic and capture (2069 energies from 1 eV to 100 keV).
The fission files and 88Sr (LBK=2 backgrounds) were refused until 2026-12-20. Measured since: total, elastic,
capture and fission agree with FUDGE to 3e-7 (231Pa, 241Pu, 400 points), 5e-6 (240Pu, 400 points) and 2e-6 (239Pu,
40 points; LRF=7), 88Sr's total, elastic and capture to 2e-7 (400 points); the table is in ``docs/upgrade/endf.md``
section 13.17. 238U, 235U and 233U (3194 to 6122 levels) were not measured: a file of thousands of levels is slow to
set up, because the conversion validates the project after every level and the engine's set-up solves a symmetric
eigenproblem of the size of each J^pi group.

Breit-Wigner files
~~~~~~~~~~~~~~~~~~

LRF=2 (multilevel Breit-Wigner) and LRF=1 (single-level, pp. 66-67; ENDF/B-VIII.1 has 386 LRF=2 neutron files and
no LRF=1) are read by ``resonances()`` into the same record as LRF=3 (KRM=3, IFG=0, ``lrf`` 1 or 2;
``pyazr.endf.breit_wigner.read_lrf12``), and ``to_project`` writes them in AZURE2's Breit-Wigner mode
(:doc:`../theory/conventions`, "Breit-Wigner calculation mode"): ``use_mlbw=1`` or ``use_slbw=1``, ``use_brune=0``,
``transform=0``, ``use_shift`` at its default 1 (the level shift E' of eq. D.9). The project computes ENDF's own
equations (D.2-D.21), not the R-matrix the parameters would make.

- Pairs: the photon pair (GG, constant width 2 gamma^2), the neutron, one fission pair where a level has GF != 0
  (constant width), and with LRX=1 a competitive pair (MT=51, Q = QX, the target's spin and parity, the neutron's l
  and radii; GX = GT - (GN + GG + GF), eq. D.8, its penetrability at E + QX and 0 below that threshold, p. 349).
- One neutron channel per (l, J): MLBW sums the levels of one l and J in one amplitude whatever their channel spin
  (FUDGE keeps none for LRF=1 and 2); the channel spin written is the lowest of I -/+ 1/2 that reaches J. For each
  l = 0 ... the largest l a spin group without levels is added for every (J, s) without one (hard-sphere scattering).
- Widths to amplitudes: gamma^2 = GN / 2P(abs(ER)) (eq. D.7), the photon and fission amplitudes sqrt(GG/2),
  sign(GF) sqrt(abs(GF)/2), all on the c.m. scale; level energies and radii as for LRF=3 (NAPS=0: P and S at the
  radius of eq. D.14, the phase at AP).
- With LRX=0 the file's GT is not read (Gamma = GN + GG + GF, p. 67): the report counts the levels where GT differs.

- NRO=1 with NAPS=0 (an energy-dependent scattering radius AP(E), p. 63; every ENDF/B-VIII.1 file with NRO=1 is
  of this kind): P and S stay at the radius of eq. D.14 and the phase is taken at AP(E).  The table becomes the
  ``phase_radius_table`` of the neutron channels' ``channel_radius`` records: pairs of channel energy (c.m., MeV)
  and radius (fm), linear between two points as the file's (interpolation law 2; another law is refused).

Refused: NRO=1 with NAPS=1 or 2, NAPS=2 with NRO=0, a negative AJ (it has no meaning in LRF=1 and 2; FUDGE refuses it too), a J no channel
spin of l reaches, LRX=1 with GT < GN + GG + GF, two QX in one file. Such a record is not written back as LRF=7.
Against FUDGE 6.13.0's 0 K reconstruction of ENDF/B-VIII.1 at E >= 1 eV (up to 400 points of FUDGE's grid), total,
elastic, capture and fission agree to 6e-6 (13 of 15 files to 1e-6; light to heavy, NAPS=0 and 1, bound
levels, fissile 232U, 236U, 237Np, 241Am) on the files of ``docs/upgrade/endf.md`` section 13.18. FUDGE
ignores QX and GT: no ENDF/B-VIII.1 file has LRX=1, so the competitive width is tested by ``tests/breit_wigner``
only.

Several isotopes in one project
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An ENDF-6 file holds one nuclide; a sample holds several. ``pyazr.endf.to_project_element`` converts several
evaluations into ONE project with a compound nucleus per file, so that a ``target`` record can give the isotopes
their abundances and a reaction can sum them::

    files = ["n-014_Si_028.endf", "n-014_Si_029.endf", "n-014_Si_030.endf"]
    project, reports = pyazr.endf.to_project_element(files, "si.azr")
    for report in reports:                      # one Conversion per file, in the order given
        print(report)                           # its pairs with their keys in the project, levels, notes
    project.add("target", "natural", kind="sample", active="28Si", areal_density="0.1 atoms/b fixed",
                isotope=["28Si 0.92223 fixed", "29Si 0.04685 fixed", "30Si 0.03092 fixed"], isotope_sum="none")
    project.add("extrapolation", "T", reaction="28Si(n,n)28Si + 29Si(n,n)29Si + 30Si(n,n)30Si",
                quantity="transmission", unit="1", target="natural", energies="list 0.05 0.1 0.2 MeV lab")
    project.save()

``to_project_element(evaluations, path, *, separation_energy="ame2020", overwrite=False)`` returns ``(Project,
conversions)``. Each item of ``evaluations`` is the path of an ENDF-6 file, a ``Material``, or a record of
``Material.resonances()`` (the way to choose an isotope, an energy range, ``formula_mass`` or ``convention``; a
path or a Material also gives the conversion the file's MF=3 for the residual excitations). ``separation_energy``
is ``"ame2020"`` or one entry per evaluation. The nuclides need not be of one element (a compound's nuclides
convert the same way).

Each evaluation is converted exactly as ``to_project`` converts it alone, into the same project: its pairs take
the next free keys (two files of two pairs each: keys 1, 2 and 3, 4; ``Conversion.pairs`` lists them), its levels
the next free level IDs, and its ``channel_radius`` and ``boundary_condition`` records carry its pair keys in their
names, its ``external_r`` records the next free number. A note of each report lists the records its evaluation
added. The function writes no target and no abundance: those are the sample's, added afterwards as above.

Isotopes evaluated in different formalisms are one project too. The calculation mode (``use_rmc``, ``use_shift``,
``use_mlbw``, ``use_slbw``) can be stated for one compound nucleus with a ``nucleus_mode`` record
(:doc:`../reference/format3`); the function writes the options most evaluations need in ``<config>`` (the first
evaluation's at a tie) and a record ``mode_<compound nuclide>`` for every isotope that needs others, and says so
in that isotope's report. Natural nickel of ENDF/B-VIII.1 (58Ni and 60Ni are Reich-Moore, LRF=3; 61Ni, 62Ni and
64Ni multilevel Breit-Wigner, LRF=2) becomes::

    <config>
    ...
    use_mlbw=1
    use_brune=0
    transform=0
    </config>
    ...
    <nucleusModes>
    nucleus_mode mode_59Ni
        nucleus        59Ni
        use_rmc        1
        use_shift      0
        use_mlbw       0

    nucleus_mode mode_61Ni
        nucleus        61Ni
        use_rmc        1
        use_shift      0
        use_mlbw       0
    </nucleusModes>

and natural copper (63Cu has SHF=1, 65Cu SHF=0) a Reich-Moore project with ``use_shift=1`` and one record,
``mode_66Cu`` with ``use_shift 0``. ``AZURE2 --describe`` and ``session.describe()["nucleus_modes"]`` list the modes. What a
project with different modes does not compute is refused when it is run, with the reason: external capture,
``gamma_decay`` records, isospin records, model data, THM data and the reaction rate; a ``boundary_condition``
record or a differential cross section is refused only for the nucleus whose mode has none (use_shift 0, a
Breit-Wigner mode). Derivatives are finite differences for the whole project when one nucleus is Breit-Wigner.

Refused (``pyazr.FormatRefused``, both files named, nothing written):

- evaluations that need a different level basis or form of the input (``use_brune``, ``transform``): the Brune
  basis of an LRF=7 KRM=4 file cannot share a project with a Reich-Moore or Breit-Wigner file, the two being the
  project's and not a compound nucleus's; convert such evaluations into projects of their own;
- a target nuclide or a compound nucleus given twice (the levels of two evaluations would share one R-matrix);
- a file that exists, unless ``overwrite=True``; a record, pair or level the engine refuses because an earlier
  evaluation holds it; a compound nucleus whose level count in the project is not its conversion's.

Checked in ``tests/pyazr/endf_element_test.py``: every cross section of every nuclide in the merged project equals
the one of the same evaluation converted alone (29Si + 30Si; 30Si + 73As + 86Kr; 29Si + 88Sr with its seven
``external_r`` records; the Breit-Wigner files 20Ne + 232U; two Brune-basis records, 3He + 4He and p + 12C) at 20
energies each: the largest relative difference is 0 (the limit is 1e-9), and FUDGE's reconstruction is reproduced
as by the one-nucleus projects (1.4e-7 at worst). The transmission of a two-isotope sample equals
exp(-n sum w sigma_total) of the one-isotope projects. On the whole ENDF/B-VIII.1 files: natural silicon (28Si,
29Si, 30Si; 118 levels, 0.7 s) and chlorine (35Cl with its (n,p) pair, 37Cl; 429 levels, 12 s against 6.5 s for
the two alone) agree the same way. The conversion validates the project after every level, so its time grows with
the square of the number of levels in the project: an element takes longer than its isotopes one by one.

Write an evaluation
-------------------

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Python
     - command line
   * - ``record, losses = pyazr.endf.from_session(s, x)``
     - (the MF=2 that would be written, and what it cannot carry)
   * - ``w = pyazr.endf.write(s, "new.endf", x, header={"MAT": 625, "AUTH": "..."})``
     - ``python -m pyazr endf write PROJECT NEW.endf [--header h.json] [--low E --high E] [--json]``

``write`` writes the session's model at the fit vector ``x``:

- **MF=1/MT=451** (pp. 38-42): LRP=2, the projectile's AWI (its nuclear mass in neutron masses, p. 24), EMAX, NSUB;
  the three standard text lines and HSUB from ``header`` (MAT, NLIB, NVER, LREL, NMOD, ALAB, EDATE, AUTH, REF, DDATE,
  RDATE, LIBRARY, TEXT: the evaluator's fields; MAT defaults to 9999); a text that says what wrote the file, that
  MF=3 holds the engine's cross sections and that MF=2 reproduces them, the photon widths of the levels, and every
  loss; the directory.
- **MF=2/MT=151**: the particle channels in the formal basis (LRF=7, KRM=4, IFG=1), with the engine's boundary
  values B_c = S_c(E_1) of each spin group written as BND, ER and GAM on the laboratory scale of the incident pair.
  Photon channels are not in MF=2 (the PI's decision): capture is MF=3/MT=102.
- **MF=3** of every particle exit (MT 600 + k, 650 + k, ..., 800 + k) and of the total capture (MT=102, internal
  and external capture), on one grid of laboratory energies made by ``pyazr.refine_grid``, the engine's refinement
  of an adaptive extrapolation grid: an interval is split while its midpoint differs from linear interpolation by
  more than ``tolerance`` (default 1e-3) times the value, or times 1e-3 of the largest value where the cross section
  is smaller than that. The refinement starts from 41 even points, every threshold of an exit and every level energy
  of the project with the two energies half its width away (so a level narrower than the spacing is found), and
  the quarter points of every interval are checked by the same rule afterwards (a midpoint can lie on the chord of
  a steep flank). INT=2. On T1, T2 and 13N linear interpolation in the written file gives the engine's value on
  20001 points per section to 1.0e-3 by that rule.
- Before the file is written, MF=2 is read back into a project and its particle reactions computed on the grid: they
  must equal MF=3 to 1e-5 (T2: 8e-8), else the write is refused.
- **MF=6** (pp. 133-147), in the c.m. (LCT=2), on the energy grid of MF=3 (the grid's rule also covers the
  distributions): each particle exit as LAW=2 (the engine's Legendre coefficients, normalised as eq. 6.8) with the
  residual as LAW=4; capture to each final state as its primary photon (LAW=2, its energy at zero incident energy in
  AWP, the yield sigma_f/sigma) and the recoil (LAW=4). The cascade below the final states is not given (AZURE2 does
  not hold it). No MF=6 section has more than 200 energies and no LAW=5 panel more than 201 cosines (the limits of
  CHECKR, which other codes share; the PI's choice): where the tolerance would need more, the section is thinned to
  the limit by the same rule and MF=1, ``w.accuracy`` and the end of ``w.losses`` say the tolerance it reaches.
  ``mf6_limits="manual"`` writes to the format's own limits instead (2,000 energies, Appendix G of the manual).
- **Charged-particle elastic scattering** (MF=6/MT=2 LAW=5, pp. 145-147), in one of two forms
  (``elastic_form``; the default is ``pyazr.endf.writer.ELASTIC_FORM``):

  - ``"amplitudes"`` (the default): the nuclear amplitude expansion, LTP=1, with 1.0 in MF=3/MT=2 (p. 145). At
    each energy the file holds the engine's coefficients b_l and a_l of eqs. 6.13 (distinguishable particles) and
    6.14 (identical particles), from which the manual's formula gives the engine's elastic cross section at every
    angle (measured to 1e-11 on T1, T2, 13N, p + p and d + d). The coefficients come from the collision matrix
    of the engine's evaluation (the point output ``nuclear_amplitudes`` of an elastic data set). Between two
    energies a reader interpolates sigma_e - sigma_c at a fixed angle; the energies are chosen by the grid's rule
    on the cross section that interpolation gives at 17 angles. Measured within CHECKR's limits: T1 200 energies,
    tolerance stated 6.4e-3, largest deviation 4.3e-3 between the written energies (median 9e-5); T2 117 energies,
    1.1e-3 stated, 1.8e-4 measured; 13N 200 energies, 6.0e-3 stated, 3.4e-3 measured. With
    ``mf6_limits="manual"`` T1 and 13N take 491 and 465 energies and reach 1.1e-3.
  - ``"tabulated"``: LTP=12, P_NI tabulated in mu (each energy on the cosines it needs) and sigma_NI in MF=3/MT=2
    (p. 150), from mu = -1 (0 for identical particles) to ``elastic_max_cosine`` (0.98; at smaller angles the file
    gives the Coulomb term alone). Elastic scattering has energies of its own, chosen so that a code reading the
    file as the manual says (sigma_NI of MF=3 times P_NI of MF=6, each interpolated) gets the cross section to the
    tolerance: wherever sigma_NI changes sign, the two written energies around the change are at most 1e-5 x E
    apart, and between them that reading is wrong by up to the nuclear part of the cross section. MF=1 and the
    answer (``w.elastic``) list these brackets, the number of energies and the tolerance reached. Within CHECKR's
    limits the 200 energies cannot follow sigma_NI near its zeros: on T1 and 13N the section, read as the manual
    says, is not usable there (tolerance stated 5.5 and 1.3; median error 1e-3), on T2 it holds 0.12.

  On T1, T2 and 13N the file's dsigma/dOmega equals the engine's at the data's points and between the tabulated
  energies and angles to 3e-3 (LAW=2 and photons) and 5e-3 (elastic scattering) of the cross section, or to the
  tolerance the file states where CHECKR's limits thinned a section.

- **MF=32** (pp. 253-259), when asked: the covariance of MF=2's parameters (ER and GAM as MF=2 lists them, eV and
  eV^1/2) in the general form LCOMP=1, one block. It is the fit's covariance C of the session's free parameters, in
  the fit's own basis and with its own fixed parameters, carried through the transformation to MF=2's parameters:
  C_32 = J C J^T, with J_ak the derivative of MF=2's parameter p_a (ER or GAM) in the fit's free parameter
  theta_k at the written boundary values. ``covariance="hesse"`` takes C from HESSE (iminuit, errordef 1) of the
  fit's objective at ``x``; ``covariance=fit.covariance`` (an ``EngineFitResult``'s matrix, the session's free
  parameters in their order) takes the engine fit's own. J holds the boundary values B_c the file writes (BND),
  because a reader varies ER and GAM with BND fixed: per J^pi group it is the inverse of the Jacobian of the
  formal-to-Brune conversion at MF=2's levels and B_c (times that of the Brune parameters in a Park session's), by
  central differences. Taken back to the Brune basis, C_32 is the fit's covariance of its level parameters (on T1 to
  1.2e-6 sigma_i sigma_j). Norms, shifts, target parameters and the photon widths are marginalised (zero columns of
  J). The conversion mixes the levels of a group, so a resonance is listed when any parameter of its group was free
  in the fit; a parameter that does not move (the formal energy of a group's lowest level when its Brune energy is
  fixed) has a zero row, which MF=1 names. Until 2026-11-18 MF=32 was HESSE in a formal-basis session, which holds
  the project's fixed parameters fixed in the formal basis; on T1 the two differ by up to 3.9 sigma_i sigma_j, with
  14 parameters listed instead of 10 (``docs/upgrade/endf.md`` 13.13). ``Material.covariance()`` reads MF=32 back:
  names ``"<J^pi>#<k>.ER"`` and ``"<J^pi>#<k>.GAM<c>"``, values, matrix, ``sigma``, ``correlation``.

Listed in MF=1 and in the answer (``w.losses``, ``w.not_written``), each only when the project has it: every
section a reaction of the project needs and the file does not hold, with the reason; the photon channels (their
widths are listed in the text); the data sets with their records; the Trojan-horse experiments; beta-decay pairs;
an excited light particle. Refused: a session in the formal basis, Reich-Moore
(``use_rmc``), relativistic kinematics, a nuclear potential, several compound nuclei, an exit pair outside ENDF's
reaction families, a session without an exit. A cross section far below 1e-3 of its largest value in the energy
range is good to the absolute tolerance only: give a lower range (``energy_range_MeV``) for sub-barrier capture.

Checking an evaluation's resonance parameters
---------------------------------------------

``pyazr.endf.check_resonances(m)`` (or ``pyazr.endf.check(path, resonances=True)``, ``pyazr endf check FILE
--resonances``) does for a file with MF=2 in LRF=7 what the checking codes do not (they count the records of
LRF=7): MF=2 read into a project and the engine's cross section of every particle exit at the energies of its MF=3
section, against MF=3 (per section the largest and median relative difference and the points off by more than
1e-4, and points where MF=3 lies orders of magnitude above what MF=2 gives); each nuclide's mass against AME2020,
each pair's Q against AME2020's and against the Q the file's own masses give; every flag the MF=1 text names
(LRF, KRM, IFG, LTP, LRP) against the record that holds it. Each finding has a severity, the section and the
manual's page, as the format check's. On the ENDF/B-VIII.1 3He + 4He file it finds the first point of MF=3/MT=600
37 orders of magnitude above its own MF=2, the 6Li mass 21.7 keV below AME2020 while the Q value agrees with
AME2020 (the two from different tables), and a text that says LTP=2 where the record holds LTP=1.

What the checking codes say about a written file
------------------------------------------------

Measured with CHECKR 8.24, FIZCON 8.19 and PSYCHE 8.11 on the files written from T1, T2 and 13N:

- *LRP=2 ONLY ALLOWED IN DERIVED FILES* (CHECKR): expected, the PI's decision (the library's charged-particle LRF=7
  files have the same).
- *MATERIAL NUMBER SHOULD BE 625* (CHECKR, warning, for p + 12C): the default MAT 9999; the MAT is the evaluator's (``header``).
- *NE = ... OUT OF RANGE 1 - 200* in MF=6, then *SECTION CANNOT BE CHECKED* and *OUT OF SEQUENCE* in the next
  section (CHECKR), and *NL = ... OUT OF RANGE 1 - 201* for a LAW=5 panel: CHECKR applies File 5's limit of 200
  incident energies and File 4's 201 angular points to MF=6; the manual's limit for MF=6 is 2,000 energies
  (Appendix G, p. 391). A file written with the default limits has neither; one written with
  ``mf6_limits="manual"`` may. The library's files have the first.
- *DISCRETE 2-BODY LAW NOT PERMITTED FOR MT= 102* (FIZCON): the manual allows LAW=2 for the primary photons of
  MT=102 (p. 143); FIZCON's list of reactions omits it.
- *CHECK NORMALIZATION= 0.998889* (FIZCON, a LAW=5 LTP=12 panel where sigma_NI is close to zero and P_NI large; 81
  of the 200 panels of T1 within CHECKR's limits): FIZCON sums in single precision, and where sigma_NI is near zero
  its sign and size are decided by the cosines a panel keeps. The amplitude form has no such panel.
- *AP NOT IN RANGE* and *SPIN OF ISOTOPE ... DISAGREES WITH ...* (PSYCHE): PSYCHE's reading of LRF=7 (above).
- *THE CALCULATED Q 6.67452E+06 DISSAGREES WITH THE GIVEN Q 1.94349E+06* for MT=102 (PSYCHE, note): PSYCHE's Q
  comes from its own mass formula (its function ``AMASS``: a liquid-drop formula with shell terms; a table only for
  n, p, d, t, 3He and alpha), which gives 6.67 MeV for 12C + p -> 13N; the file's QM = QI = 1.94349 MeV is the
  AME2020 proton separation energy of 13N. PSYCHE's number, not the file.
- *THERMAL SIGMA* (negative) and *RESONANCE INTEGRAL* (PSYCHE, notes): PSYCHE's neutron quantities, computed
  below the first energy of the table (0.12 MeV), where the file has no value.

On the page
-----------

The web interface's **ENDF** tab (:doc:`web_interface`) makes the same calls: the files of the project folder and
what each holds (``summary()``), every data set with the files' values, the data and the model and the ratios
(``curves(data, session=s)``), the codes found (``checkers()``), **Check** (``check(path, codes=..., resonances=True)``) and
**Correct** (``standardize(path, program=...)``, then ``accept(to=...)`` or, after a second question,
``accept(overwrite=True)``) as jobs.  **New project from a file** shows ``read(path).resonances(isotope=,
energy_range=)`` (or its refusal) before anything is written, runs ``to_project(record, path,
separation_energy=..., material=m)`` as a job into a directory of its own and shows the report (``print(conversion)``
in Python), then writes the project as a new file of the folder; the page serves one project, so **Open … here**
replaces the open one (``pyazr ui new.azr`` opens a page of its own).  **Export this project** shows
``from_session(s, x)[1]`` (the losses and the photon widths) before the run and runs ``write(s, path, x,
header={...}, energy_range_MeV=..., tolerance=..., number_form=...)`` as a job; the file then appears among the tab's
files, ready for **Check**.  The model is drawn on the grid of ``Session.model_curve`` and each file's values on the
same grid (``curves(curve, session=s)``: a curve is taken as a data set is).

What reading refuses and what it reports
----------------------------------------

``pyazr.endf.read`` refuses (``pyazr.FormatError``, with file:line:columns, what was found, what is allowed and
the page) what makes a record unreadable: a control number that is not an integer, a line too short to hold MAT,
MF, MT, a number it cannot read (``1.0D+3``: the letter D is not allowed, p. 31), a count larger than the record's
lines, lines left after the last record of a section it is asked for. It reads, and leaves to the check, what a
reader can live with: columns beyond 80, wrong or missing sequence numbers, a directory that does not match.
