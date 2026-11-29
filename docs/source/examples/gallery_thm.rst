Gallery: Trojan Horse evaluations
=================================

Trojan Horse (THM) evaluations with the direct data they are fitted with, and one published THM level scheme. HOES data have no absolute scale (profiled norm). Points are the data (times the data set's norm, with their errors), lines the model at the parameters stored in the project, the small panels the pulls (model − data)/error. The model line, the table of χ² and the model summary come from one pyazr session of the project as stored (``tools/make_example_figures.py``). The citations are those of the data files' headers; THM options are described in :doc:`../theory/thm_implementation`.

o18_lacognata2008
^^^^^^^^^^^^^^^^^

¹⁸O(p,α)¹⁵N, THM only: the HOES spectrum of La Cognata et al., Phys. Rev. Lett. 101, 152501 (2008), doi:10.1103/PhysRevLett.101.152501, Fig. 2 (digitised, their fitted linear background subtracted): the three narrow levels below 0.2 MeV.

.. include:: gallery/o18_lacognata2008_table.rst

.. figure:: gallery/o18_lacognata2008.png
   :width: 95%

o18_lacognata2010
^^^^^^^^^^^^^^^^^

¹⁸O(p,α)¹⁵N from ²H(¹⁸O,α¹⁵N)n at 54 MeV: THM of La Cognata, Spitaleri and Mukhamedzhanov, Astrophys. J. 723, 1512 (2010), doi:10.1088/0004-637X/723/2/1512, Fig. 4 (digitised, the authors' background subtracted), with the direct data of Mak et al. 1978 (EXFOR C1917002) and Amsel 1967 (EXFOR D0104002, differential): the interfering ½⁺ doublet; a profiled background and the distorted-wave vertex.

.. include:: gallery/o18_lacognata2010_table.rst

.. figure:: gallery/o18_lacognata2010.png
   :width: 95%

o17_guardo2017_fit
^^^^^^^^^^^^^^^^^^

¹⁷O(n,α)¹⁴C from the quasi-free ²H(¹⁷O,α¹⁴C)p (Trojan horse d = n + p, spectator p): the angle-integrated HOES yields of Guardo et al., Phys. Rev. C 95, 025807 (2017), doi:10.1103/PhysRevC.95.025807 (not in EXFOR), points below the neutron threshold included; the f-wave 5⁻ peak next to the p-wave 3⁻. The repository's ¹⁷O THM projects use these data; the "Oliva" ¹⁷O + n level scheme named elsewhere in the repository (``tests/udr_low_energy``) is a thesis's and is not an example.

.. include:: gallery/o17_guardo2017_fit_table.rst

.. figure:: gallery/o17_guardo2017_fit.png
   :width: 95%

o17_guardo
^^^^^^^^^^

The same Guardo et al. (2017) points as first added to the repository: widths entered as reduced-width amplitudes, no ``<thm>`` block (all defaults); compare χ² with ``o17_guardo2017_fit``.

.. include:: gallery/o17_guardo_table.rst

.. figure:: gallery/o17_guardo.png
   :width: 95%

f19_pag_thm
^^^^^^^^^^^

¹⁹F(p,αγ)¹⁶O from ²H(¹⁹F,α¹⁶O)n at 55 MeV: THM of Su et al., Phys. Rev. Lett. 135, 182701 (2025), Fig. 1 (vector-extracted), with JUNA (Zhang et al., Phys. Rev. C 106, 055803 (2022), doi:10.1103/PhysRevC.106.055803, Table I) and Spyrou et al., Eur. Phys. J. A 7, 79 (2000), doi:10.1007/s100500050014 (EXFOR A0089004); ``kinematics=triple``, a profiled background.

.. include:: gallery/f19_pag_thm_table.rst

.. figure:: gallery/f19_pag_thm.png
   :width: 95%

c12c12_tumino2018
^^^^^^^^^^^^^^^^^

¹²C(¹²C,α)²⁰Ne and ¹²C(¹²C,p)²³Na (α₀,₁, p₀,₁) from ¹²C(¹⁴N,α²⁰Ne/p²³Na)d at 30 MeV: THM of Tumino et al., Nature 557, 687–690 (2018), doi:10.1038/s41586-018-0149-4, Fig. 1 (digitised), with Spillane et al., Phys. Rev. Lett. 98, 122501 (2007), doi:10.1103/PhysRevLett.98.122501 (EXFOR O1712002/3), Tan et al., Phys. Rev. C 110, 035808 (2024), doi:10.1103/PhysRevC.110.035808 (EXFOR C3048002/3), Nippert et al. 2025 and Jiang et al., Phys. Rev. C 97, 012801 (2018), doi:10.1103/PhysRevC.97.012801 (EXFOR C2288004). The data χ² is 117.516 with this build: the one fold grid of 2026-11-12 (the project had ``useAdaptiveGrid=0``) moved the THM data from 61.02 to 66.90 (:doc:`../getting_started/examples`).

.. include:: gallery/c12c12_tumino2018_table.rst

.. figure:: gallery/c12c12_tumino2018.png
   :width: 95%

thm_f19pa0_indelicato2017
^^^^^^^^^^^^^^^^^^^^^^^^^

The seven ²⁰Ne levels of Table 2 of Indelicato et al., Astrophys. J. **845**, 19 (2017), doi:10.3847/1538-4357/aa7de7,
with the THM cross section of its Fig. 11 **digitised** from the paper's raster image (folded with its 40 keV FWHM).
**The α channel radius 5.76 fm is our choice, made to match Table 2's widths**: with it the seven Γ_α0 come out of the
table's γ_α0 (keV, paper/AZURE2: 38/37.8, 10/10.0, 164/162.9, 54/53.7, 70/68.3, 14/14.2, 19/19.0). Assumed: a_p = 5 fm,
s = 1, amplitudes as observed. Table 2 as published gives χ² 141/24 against the digitised data (AZURE2 lets the five 2⁺ levels interfere; the
paper's HOES formula is one level per resonance), so the project keeps Table 2's energies and α₀ amplitudes and fits
only the entrance amplitudes γ_p (the THM strengths), 13.642 MeV level fixed, relative signs of the 2⁺ levels scanned:

.. list-table::
   :header-rows: 1
   :widths: 16 10 24 26 24

   * - E_x (MeV)
     - J^π
     - γ_p Table 2 (MeV^½)
     - γ_p fitted (MeV^½)
     - Γ_α0 after (keV)
   * - 12.957
     - 2⁺
     - 0.110
     - 0.151 ± 0.031
     - 37.7
   * - 13.048
     - 4⁺
     - 0.690
     - 1.38 ± 0.36
     - 8.4
   * - 13.095
     - 2⁺
     - 0.140
     - 0.152 ± 0.033
     - 162.8
   * - 13.226
     - 3⁻
     - 0.150
     - 0.135 ± 0.067
     - 53.8
   * - 13.529
     - 2⁺
     - 0.0983
     - −0.080 ± 0.018
     - 68.4
   * - 13.586
     - 2⁺
     - 0.0289
     - −0.105 ± 0.024
     - 14.1
   * - 13.642
     - 2⁺
     - 0.051
     - 0.051 (fixed)
     - 19.0

.. include:: gallery/thm_f19pa0_indelicato2017_table.rst

.. figure:: gallery/thm_f19pa0_indelicato2017.png
   :width: 60%

.. figure:: gallery/thm_f19pa0_indelicato2017_curves.png
   :width: 60%

   The model's HOES excitation function and on-shell S factor (no folding).
