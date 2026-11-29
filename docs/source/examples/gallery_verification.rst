Gallery: verification
=====================

Each project's data are an independent calculation (mpmath, an m-scheme sum, a golden-rule integral, brute-force quadrature or a closed formula), so the χ² of a plain ``AZURE2 calculate`` is the agreement (points the independent values, lines AZURE2, lower panel (AZURE2 − independent)/error).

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
