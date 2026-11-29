Gallery: R-matrix by example
============================

Small synthetic projects, each making one point, each checked against a closed form or an mpmath calculation (the points; lines AZURE2; lower panel (AZURE2 − truth)/error of the data).

rmatrix_single_level
^^^^^^^^^^^^^^^^^^^^

One level is a Breit–Wigner resonance with energy-dependent widths Γ_c(E) = 2P_c(E)γ_c² and a level shift Δ(E); with
the widths frozen at the peak the formula fails in the wings (dashed).

.. list-table::
   :widths: 30 70

   * - model
     - α + ¹²C 1⁻ at E_x = 16.0 MeV, Γ_α0 = 200 keV, Γ_α1 = 2 keV, a = 5 fm
   * - against
     - the energy-dependent Breit–Wigner (LT section XII), mpmath
   * - agreement
     - 2.6 × 10⁻¹⁰

.. figure:: gallery/rmatrix_single_level.png
   :width: 60%

rmatrix_interference_sign
^^^^^^^^^^^^^^^^^^^^^^^^^

Two levels of one J^π: the peaks depend on the magnitudes of the amplitudes, the valley between them on the relative sign of the products
γ_λα0 γ_λα1. Flipping one sign changes the cross section there by up to a factor 500.

.. list-table::
   :widths: 30 70

   * - model
     - the 1⁻ levels of ``verify_alpha12c_brune`` with the second Γ_α1 = −20 keV
   * - against
     - the mpmath R-matrix
   * - agreement
     - 1.2 × 10⁻⁹

.. figure:: gallery/rmatrix_interference_sign.png
   :width: 60%

rmatrix_coulomb_hard_sphere
^^^^^^^^^^^^^^^^^^^^^^^^^^^

No resonance at all: hard-sphere scattering in the Coulomb field. Rutherford at forward angles; at backward angles
the nuclear amplitude and its interference raise σ to 1.6, 4.7 and 10 times Rutherford.

.. list-table::
   :widths: 30 70

   * - model
     - p + ¹²C, every width zero, l ≤ 4, a = 5 fm
   * - against
     - the partial-wave sum with mpmath Coulomb functions
   * - agreement
     - 5 × 10⁻¹⁰ (93 points)

.. figure:: gallery/rmatrix_coulomb_hard_sphere.png
   :width: 60%

rmatrix_thick_target_step
^^^^^^^^^^^^^^^^^^^^^^^^^

The thick-target yield of a narrow resonance rises in a step of width Γ to Y_max = (λ²/2)(ωγ/ε)(M+m)/M, the area rule
used to measure strengths.

.. list-table::
   :widths: 30 70

   * - model
     - ¹⁶O(p,γ) ½⁻ at 1 MeV, ωγ = 0.1 eV; infinite ¹⁶O target, ε = 10⁻²⁰ MeV cm² per nucleus
   * - against
     - the integral of the one-level formula with energy-dependent widths, mpmath
   * - agreement
     - 1 × 10⁻⁵ on the plateau

.. figure:: gallery/rmatrix_thick_target_step.png
   :width: 60%

rmatrix_formal_vs_brune
^^^^^^^^^^^^^^^^^^^^^^^

The levels of ``rmatrix_interference_sign`` written as formal (Lane–Thomas) parameters (``use_brune=0``,
``transform=0``, B_c = S_c at the lowest level): the same cross section from different numbers.

.. list-table::
   :widths: 30 70

   * - observed → formal
     - E₂: 16.4000 → 16.575585 MeV; γ₂,α0: −0.123566 → −0.1818333; γ₂,α1: −0.606626 → −0.80656921 MeV^½; level 1
       unchanged (B_c is taken there)
   * - against
     - the mpmath cross section of the observed parameters
   * - agreement
     - 1 × 10⁻⁵ (the eight digits of the formal parameters)

.. figure:: gallery/rmatrix_formal_vs_brune.png
   :width: 60%

rmatrix_gamow_window
^^^^^^^^^^^^^^^^^^^^

The cross section of ¹⁶O(p,γ)¹⁷F(0.495) E1 capture falls by six orders between 0.1 and 3 MeV, almost all of it the
penetrability; the S factor varies by a factor 4. The Gamow window e^{−E/kT−2πη} at T₉ = 0.5 and 2 shows where the rate
samples it.

.. list-table::
   :widths: 30 70

   * - against
     - S = Eσe^{2πη} of the golden-rule capture (``tests/ec_m1_exact/truth.py``), η computed independently
   * - agreement
     - 1.7 × 10⁻⁷

.. figure:: gallery/rmatrix_gamow_window.png
   :width: 60%

rmatrix_scattering_length
^^^^^^^^^^^^^^^^^^^^^^^^^

A level built to carry the Coulomb-free ¹S₀ p–p scattering length a = −18.17 fm and effective range r₀ = 2.80 fm of
Tumino et al., Commun. Phys. **6**, 106 (2023), doi:10.1038/s42005-023-01221-0 (from the quasi-free p + d → p + p + n
THM reaction): AZURE2's scattering length and the phase shift, which leaves the effective-range expansion above about
2 MeV.

.. list-table::
   :widths: 30 70

   * - model
     - neutral nucleon pair of the proton's mass, a = 4 fm, one formal 0⁺ level: E_λ = 0.786069 MeV, γ = 2.087292 MeV^½
   * - against
     - the l = 0 R-matrix phase in mpmath; the paper's a and r₀ are the targets of the level, not a fit of its data
   * - agreement
     - phase shifts to ten digits; a₀ = −18.1700 fm (``scatteringLengths.out``)

.. figure:: gallery/rmatrix_scattering_length.png
   :width: 60%

rmatrix_wigner_limit
^^^^^^^^^^^^^^^^^^^^

θ² = γ²/γ_W², γ_W² = 3ħ²/(2μa²) = 0.8355 MeV for α + ¹²C at 5 fm. A 1⁻ level asks for Γ_α0 = 200 keV and Γ_α1 = 20 keV
1.2 MeV above the α₁ threshold: no reduced width reproduces the pair (1 − ΣΓS′/2P = −0.983). AZURE2 flags it
(``W_WIDTHS_OUT_OF_REACH``) and computes with the absolute value of γ²: widths 67.4 and 6.74 keV, θ²(α₁) = 3.1 (red). Not on the start
page: the window's start page offers only projects that open without a warning.

.. list-table::
   :widths: 30 70

   * - against
     - γ_W² in closed form; the warning from ``--validate``
   * - result
     - θ² above 1 for the out-of-reach channel only; the warning names that level only

.. figure:: gallery/rmatrix_wigner_limit.png
   :width: 60%
