Gallery: direct measurements
============================

Projects of direct measurements: a published evaluation with its data, and the AZURE paper's ¹²C(p,γ) parameters.

natural_neon
^^^^^^^^^^^^

Neutrons on natural neon: one project with three compound nuclei (n + ²⁰Ne → ²¹Ne, n + ²²Ne → ²³Ne, n + ²¹Ne → ²²Ne)
fitted to the eleven measured neon neutron total cross sections below 2.5 MeV, on natural and enriched samples
(6,328 points). The full entry, its references and how its
figures are made are on its own page, :doc:`natural_neon`.

.. figure:: natural_neon_fit.png
   :width: 95%

classic_12c_pg_azuma2010
^^^^^^^^^^^^^^^^^^^^^^^^

¹²C(p,γ)¹³N with the parameters of Table I of Azuma et al., Phys. Rev. C **81**, 045805 (2010),
doi:10.1103/PhysRevC.81.045805 (a_c = 3.4 fm): the ground state as a subthreshold level entered by its ANC, the ½⁺,
3/2⁻ and 5/2⁺ resonances, E1 external capture. No data (the EXFOR service refused this machine's requests, HTTP 403).
The same ground state entered as the closed-form amplitude γ² = X/(1 − X dS/dE) (mpmath) gives the same S(E).

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - quantity
     - Azuma et al. (2010)
     - AZURE2
   * - S(25 keV) (keV b)
     - 1.61 ± 0.29
     - 1.561
   * - γ_p ground state (MeV^½)
     - 1.84 ± 0.24
     - 1.840
   * - γ_p ½⁺ (MeV^½)
     - 2.83 ± 0.12
     - 2.773
   * - γ_p 3/2⁻ (MeV^½)
     - 0.570 ± 0.008
     - 0.570
   * - γ_p 5/2⁺ (MeV^½)
     - 2.38 ± 0.08
     - 2.374

.. figure:: gallery/classic_12c_pg_azuma2010.png
   :width: 60%
