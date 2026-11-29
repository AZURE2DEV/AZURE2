Examples
========

The projects in ``examples/`` are Trojan Horse (THM) evaluations, each with
the direct data it is fitted with, and verification projects (``verify_*``, below) whose data are an independent
calculation. A project folder holds ``<name>.azr`` (the
best fit), ``data/`` (every file names its source and what its points are in
``#`` header lines) and empty ``checks/`` and ``output/`` directories. Run
the ``.azr`` from the command line or with ``pyazr``. The THM options are described in
:doc:`../theory/thm_implementation`. The Python scripts of ``pyazr/examples/``, one task each, are listed in
:doc:`../user_guide/pyazr_examples`.

In the Qt program (``AZURESetup``) the start page lists the examples from the manifest ``examples/index.json``: one
line per reaction, grouped (tutorials first, then the R-matrix examples, the verification projects, Trojan Horse evaluations, on-shell THM points, direct measurements), each with
its source and a short phrase on what it shows, and the variants of a reaction indented under it (the two 18O(p,α)15N
projects, the two 17O(n,α)14C projects, the start or true parameters of the tutorials). The tutorials are the
synthetic test projects ``tests/upgrade/T1``–``T3``, whose data were made from known parameters (each folder's
``README.md``). A new example is one entry of the manifest; ``gui_casual`` checks that every entry exists, opens with no
dialog and no warning, and validates. An installed program finds the manifest in ``share/azure2/examples`` (the
``examples`` and ``gui`` install components).

"File alone" is the CLI calculation of the file as stored,

.. code-block:: bash

   cd examples/<name>
   AZURE2 calculate <name>.azr

(the data sets at the project's parameters; the external-capture integrals
are computed). The number given is
the ``Total Chi-Squared`` line, data plus norm priors; the data part
(``Total-Chi-Squared`` of ``output/chiSquared.out``) and the priors are in
brackets where they differ. Every direct normalization with a quoted error
holds its fitted value in the norm column and an explicit ``prior_centre 1``
row (:ref:`nominal-norm`), so the file alone reproduces the fit and a refit
is pulled to 1. Reproduced with the ``thm`` branch in October 2026 (one run
of each: 11 s for 19F, 25 s for 12C+12C, the others a few seconds); re-measured on 2026-11-29: since then the one
fold grid for every folded point (the key ``useAdaptiveGrid`` removed, the PI's decision of 2026-11-12) moved the THM
data of ``c12c12_tumino2018``, which had the key at 0, from 61.02 to 66.90, and a fixed parameter pays no prior
(decision D5 of the objective, accepted by the PI), so the fixed direct norms of ``f19_pag_thm`` and
``c12c12_tumino2018`` add nothing (1.768 and 0.425 before). The other projects are as before within 1e-4.

Verification projects
---------------------

Each ``examples/verify_*`` project holds data that were computed without AZURE2 (mpmath, an m-scheme sum, a
golden-rule integral, brute-force quadrature or a closed formula; the folder's ``README.md`` says which, with its
references). A calculation of the file alone reproduces them: the χ² is that agreement, with errors of 10⁻³ of each
value (1 % and 0.01 for the spin projects). ``tests/verification_examples/check.sh`` runs them all, with the
``rmatrix_*`` projects (one point each a student should see: a single level against the Breit–Wigner formula, the sign
of two interfering levels, Coulomb and hard-sphere scattering, the thick-target yield step, formal against observed
parameters, the Gamow window, a scattering length) and
``thm_f19pa0_indelicato2017`` (a published THM level scheme). Each has a short entry with a figure in
:doc:`../examples/gallery`.

.. list-table::
   :header-rows: 1
   :widths: 24 46 30

   * - Project
     - What is checked, against what
     - Agreement
   * - ``verify_alpha12c_brune``
     - α + ¹²C, two interfering 1⁻ levels with two α channels and a 2⁺ level: σ(α,α₁), the inverse reaction
       (detailed balance), elastic dσ/dΩ with Coulomb interference; an mpmath Brune R-matrix
     - 10⁻⁹
   * - ``verify_pp_identical``
     - p + p with resonances (identical fermions, ³P₂–³F₂ mixing): dσ/dΩ and A_y; an m-scheme amplitude
     - 10⁻¹¹
   * - ``verify_p3he_spin``
     - p + ³He, channel spins 0 and 1, l- and s-mixing: dσ/dΩ and A_y; an m-scheme amplitude
     - 10⁻⁹
   * - ``verify_ec_e1_p16o``
     - E1 external capture into ¹⁷F(0.495) with its ANC; the golden rule (``tests/ec_m1_exact/truth.py``)
     - 2 × 10⁻⁷
   * - ``verify_thm_hoes``
     - THM half-off-shell cross section of two interfering levels; the formula of Tumino et al. (2021)
     - 4 × 10⁻⁸ (shape)
   * - ``verify_fold_beam_target``
     - Gaussian beam, target layer and both over a 100 eV resonance; brute-force quadrature
     - 6 × 10⁻⁵
   * - ``verify_rate_narrow``
     - the reaction rate of a narrow resonance; the narrow-resonance formula (``AZURE2 rate``, see its README)
     - 1.2 × 10⁻⁴

Energy uncertainties of the data (synthetic)
--------------------------------------------

``x_errors_synthetic`` holds synthetic 12C(p,γ)13N data made from test project T1's parameters at beam energies
scattered by σ\ :sub:`E` = 2 keV, with the energy uncertainty in a fifth column: ``x_errors_synthetic.azr`` reads it
(``energy_error column``), ``x_errors_off.azr`` does not (χ²/N 0.64 against 3.38 at the stored parameters).  The
folder's ``README.md`` and :doc:`../user_guide/x_errors`.

THM (HOES) fits
---------------

.. list-table::
   :header-rows: 1
   :widths: 18 27 33 22

   * - example
     - reaction and data
     - what it shows
     - file alone / N
   * - ``o18_lacognata2008``
     - 18O(p,α)15N; THM only: La Cognata et al., PRL 101 (2008) 152501,
       Fig. 2, with their fitted linear background subtracted
     - the three narrow levels below 0.2 MeV in a HOES spectrum; the
       starting point for strengths from peak areas against an anchor
     - 35.877 / 30
   * - ``o18_lacognata2010``
     - 18O(p,α)15N from 2H(18O,α15N)n at 54 MeV; THM: La Cognata,
       Spitaleri & Mukhamedzhanov, ApJ 723 (2010) 1512, Fig. 4, the
       authors' background subtracted; direct: Mak 1978, Amsel 1967
       (differential)
     - the interfering 1/2\ :sup:`+` doublet; the 3/2\ :sup:`−` 597.6 keV
       level at the LUNA widths, held fixed; an experiment line with a
       profiled linear background and the distorted-wave vertex with global
       optical potentials (``ancai06``, ``kd03:extrapolate``)
     - 330.065 (329.703 + 0.362) / 161; THM 247.15 / 39
   * - ``o17_guardo2017_fit``
     - 17O(n,α)14C from 2H(17O,α14C)p; Guardo et al., PRC 95 (2017) 025807
     - genuine HOES yields: points below the neutron threshold, the f-wave
       5\ :sup:`−` peak next to the p-wave 3\ :sup:`−`; a neutron entrance
       channel with a charged spectator
     - 12.996 / 23
   * - ``f19_pag_thm``
     - 19F(p,αγ)16O from 2H(19F,α16O)n at 55 MeV; THM: Su et al., PRL 135
       (2025) 182701, Fig. 1, :math:`E \le 0.45` MeV; direct: JUNA (Zhang
       et al., PRC 106 (2022) 055803, Table I), Spyrou et al. (2000)
     - HOES and direct data together; ``kinematics=triple``; a profiled
       linear background; a fixed THM energy shift of −9.17 keV (lab); the
       driver example of "Model averaging"
     - 77.635 / 59; THM 54.16 / 28; direct norms stored fixed (a fixed
       norm pays no prior)
   * - ``c12c12_tumino2018``
     - 12C(12C,α)20Ne and 12C(12C,p)23Na (α\ :sub:`0,1`, p\ :sub:`0,1`)
       from 12C(14N,α20Ne / p23Na)d at 30 MeV; THM: Tumino et al., Nature
       557 (2018) 687, Fig. 1; direct: Spillane 2007 (γ-ray production), Tan 2024,
       Nippert 2025, Jiang 2018
     - four exit channels as one experiment with one profiled norm
       (``experiment[E1]`` with the three-body kinematics, named by the four THM data sets, so
       the line shape, :math:`R(E)` and the DW vertex can be switched on);
       an identical-boson entrance pair
     - 117.516 / 247; THM 66.90 / 192; direct norms stored fixed (a fixed
       norm pays no prior)
   * - ``o17_guardo``
     - 17O(n,α)14C, the Guardo et al. 2017 points as first added to the
       repository
     - the original input: channel widths entered as reduced-width
       amplitudes (field 33) and no ``<thm>`` block (all defaults)
     - 67.597 / 23

On-shell-equivalent THM data
----------------------------

These papers publish THM points that are already corrected for the
penetrability and normalized to direct data. They are fitted as ordinary
on-shell cross sections with a free norm, so no THM option acts on them
(:doc:`../theory/thm_implementation`, "HOES yields or on-shell-equivalent
points?").

.. list-table::
   :header-rows: 1
   :widths: 18 37 23 22

   * - example
     - reaction and data
     - what it shows
     - file alone / N
   * - ``n15_lacognata2007``
     - 15N(p,α\ :sub:`0`)12C; THM: La Cognata et al., PRC 76 (2007) 065804,
       Table 3 (an on-shell S factor); direct: Redder 1982, Schardt 1952
     - an S-factor table converted to a cross section; direct norms with
       their quoted errors
     - 224.425 (223.414 + 1.012) / 208
   * - ``li7_tumino2006``
     - 7Li(p,α)4He; THM: Tumino et al., EPJA 27 s01 (2006) 243, at
       :math:`\theta_\mathrm{cm}` = 60°; direct: Rolfs & Kavanagh 1986,
       Cruz 2005/2008, Cassagnou 1962, Mani 1964
     - an identical exit pair (data that count both α halved); a free norm
       with no prior (Cassagnou)
     - 448.620 (439.149 + 9.471) / 294
   * - ``li6_pizzone2011``
     - 6Li(d,α)4He; THM: Pizzone et al., PRC 83 (2011) 045801; direct:
       Engstler 1992, Elwyn 1977, McClenahan 1975, Jeronymo 1962
     - the same reading for a second Li reaction
     - 158.967 (157.041 + 1.927) / 132

``examples/run_mcmc.sh`` starts an MCMC script in the Docker image of ``packaging/docker`` (README.md,
"Containers").
