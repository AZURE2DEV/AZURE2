Example gallery
===============

Short entries for the verification projects, the R-matrix examples and the published THM level schemes of
``examples/`` (:doc:`../getting_started/examples`). Each project's data are an independent calculation (mpmath, an
m-scheme sum, a closed formula or brute-force quadrature), so the χ² of a plain ``AZURE2 calculate`` is the agreement.
The figures are made by ``tools/make_example_figures.py`` from the projects' own runs: points are the independent
values, lines AZURE2, and the lower panel is (AZURE2 − independent)/error of the data. ``tests/verification_examples``
runs every project. Each folder's ``README.md`` gives the details and how to run it from the window, the CLI and pyazr.

References used below: Lane and Thomas, Rev. Mod. Phys. **30**, 257 (1958), doi:10.1103/RevModPhys.30.257 (LT);
Brune, Phys. Rev. C **66**, 044611 (2002) (the observed-width parametrisation); Tumino et al., Annu. Rev. Nucl.
Part. Sci. **71**, 345 (2021), doi:10.1146/annurev-nucl-102419-033642 (THM); Iliadis, *Nuclear Physics of Stars*
(Wiley-VCH, Weinheim, 2007).

Verification
------------

verify_alpha12c_brune
^^^^^^^^^^^^^^^^^^^^^

Two interfering 1⁻ levels of α + ¹²C with two α channels and a 2⁺ level, Coulomb included: the reaction, its inverse
(detailed balance) and elastic scattering with Coulomb–nuclear interference against an mpmath R-matrix written from
LT and Brune.

.. list-table::
   :widths: 30 70

   * - model
     - 1⁻ at E_x = 16.0, 16.4 MeV (Γ_α0 = 200, −100 keV; Γ_α1 = 2, 20 keV); 2⁺ at 15.5 MeV (80 keV); a = 5 fm
   * - observables
     - σ(α,α₁), σ(α₁,α), dσ/dΩ at 60°, 90°, 150°; 105 points
   * - agreement
     - 5 × 10⁻¹⁰ relative (χ² ≈ 4 × 10⁻¹²)

.. figure:: gallery/verify_alpha12c_brune.png
   :width: 60%

verify_pp_identical
^^^^^^^^^^^^^^^^^^^

p + p with a resonance in each allowed channel below l = 4 (identical fermions, ³P₂–³F₂ mixing) against an m-scheme
spin amplitude, antisymmetrised, with its own R-matrix.

.. list-table::
   :widths: 30 70

   * - model
     - ¹S₀, ³P₀, ³P₁, ³P₂ + ³F₂, ¹D₂ levels at E_cm = 1.0–2.5 MeV, a = 3 fm
   * - observables
     - dσ/dΩ at 40°, 90°, 140°; A_y at 60°, 120°; 70 points
   * - agreement
     - 10⁻¹¹ relative; the amplitude carries no factor i^{l−l′} (:doc:`../theory/conventions`)

.. figure:: gallery/verify_pp_identical.png
   :width: 60%

verify_p3he_spin
^^^^^^^^^^^^^^^^

p + ³He, channel spins 0 and 1, l- and s-mixing and hard-sphere waves to l = 3, against the same m-scheme sum.

.. list-table::
   :widths: 30 70

   * - model
     - 2⁻ (l = 1, 3), 0⁻, 1⁻ (s = 0, 1), 0⁺, 1⁺ (l = 0, 2), 2⁺ (s = 0, 1); a = 4.9 fm
   * - observables
     - dσ/dΩ and A_y at 30°, 90°, 150°, E_lab = 2–10 MeV; 30 points
   * - agreement
     - 10⁻⁹

.. figure:: gallery/verify_p3he_spin.png
   :width: 60%

verify_ec_e1_p16o
^^^^^^^^^^^^^^^^^

E1 external capture ¹⁶O(p,γ)¹⁷F(0.495 MeV) against Fermi's golden rule with an energy-normalised scattering wave and
a brute-force radial integral (``tests/ec_m1_exact/truth.py``).

.. list-table::
   :widths: 30 70

   * - model
     - s-wave final state bound by 104 keV, ANC 84 fm⁻¹ᐟ², a = 5 fm, no resonance
   * - checks
     - energy tables, direct integrals, 10 table nodes; σ ∝ ANC²; a narrow resonance on top has the Breit–Wigner
       strength (the input Γ_γ includes the external part)
   * - agreement
     - 1.7 × 10⁻⁷ (tables), 2.3 × 10⁻⁶ (direct); ANC² to 4 × 10⁻¹⁰; strength to 7 × 10⁻⁴

.. figure:: gallery/verify_ec_e1_p16o.png
   :width: 60%

verify_thm_hoes
^^^^^^^^^^^^^^^

The THM half-off-energy-shell cross section of two interfering ½⁺ levels of ¹⁹F against the formula
:math:`\sigma_{\rm HOES} \propto \sum (2J+1)\, K\, 2P_f \left|\sum \gamma_{\lambda f} A_{\lambda\mu} \gamma_{\mu c} M_l(p)\right|^2` (Tumino et al. 2021, eqs. 50–51).

.. list-table::
   :widths: 30 70

   * - model
     - ¹⁸O(p,α)¹⁵N, ½⁺ at E_x = 8.6026, 8.8058 MeV; d = p + n, B_xs = 2.224566 MeV; default ``<thm>`` options
   * - observable
     - σ_HOES at 41 energies, profiled norm
   * - agreement
     - shape 4 × 10⁻⁸; the profiled norm is the data's scale exactly

.. figure:: gallery/verify_thm_hoes.png
   :width: 60%

verify_fold_beam_target
^^^^^^^^^^^^^^^^^^^^^^^

A 100 eV resonance folded with a 2 keV Gaussian beam, a 10 keV target layer, and both, against brute-force
quadrature of the bare cross section.

.. list-table::
   :widths: 30 70

   * - model
     - ¹⁶O(p,γ) ½⁻ at E_cm = 1 MeV, Γ_p = 100 eV, Γ_γ = 0.1 eV, on external capture
   * - settings
     - ``quadrature points 20 width_multiplier 5 per_width 200``; ``--fold-depth-steps`` 0, 8, 200
   * - agreement
     - 6 × 10⁻⁵ (3 × 10⁻⁴ with ``per_width 50``)

.. figure:: gallery/verify_fold_beam_target.png
   :width: 60%

verify_rate_narrow
^^^^^^^^^^^^^^^^^^

The reaction rate of one narrow resonance against N_A⟨σv⟩ = N_A (2πħ²/μkT)^{3/2} (ωγ/ħ) e^{−E_R/kT} (Iliadis 2007).

.. list-table::
   :widths: 30 70

   * - model
     - ½⁻ at E_R = 1.000 MeV, ωγ = 0.1 eV, no external capture
   * - agreement
     - 1 × 10⁻⁴ at T₉ = 2–5 (the printed six digits)

.. figure:: gallery/verify_rate_narrow.png
   :width: 60%

R-matrix by example
-------------------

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

Published THM level schemes
---------------------------

thm_f19pa0_indelicato2017
^^^^^^^^^^^^^^^^^^^^^^^^^

The seven ²⁰Ne levels of Table 2 of Indelicato et al., Astrophys. J. **845**, 19 (2017), doi:10.3847/1538-4357/aa7de7,
as an AZURE2 project: the HOES excitation function and the on-shell S factor. No data; the paper's numbers checked
are the α₀ widths of its Table 2.

.. list-table::
   :widths: 30 70

   * - model
     - γ_p, γ_α0 of Table 2 as amplitudes; a_α = 5.76 fm (the radius that reproduces Table 2's Γ_α0; the paper gives
       none), a_p = 5.0 fm and s = 1 (assumed)
   * - paper vs AZURE2
     - Γ_α0 (keV): 38/37.8, 10/10.0, 164/162.9, 54/53.7, 70/68.3, 14/14.2, 19/19.0
   * - not reproduced
     - the S factor and rate of Tables 3–4 (they add a NACRE non-resonant part and the direct data above 0.6 MeV)

.. figure:: gallery/thm_f19pa0_indelicato2017.png
   :width: 60%
