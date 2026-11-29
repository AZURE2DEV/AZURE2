# rmatrix_thick_target_step — the thick-target yield of a narrow resonance (synthetic)

**What it shows.** ¹⁶O(p,γ)¹⁷F(0.495) through one narrow ½⁻ resonance (E_R = 1.000 MeV c.m., Γ_p = 100 eV,
Γ_γ = 0.1 eV, ωγ = 0.1 eV, no external capture) on an infinitely thick ¹⁶O target with constant stopping
ε = 10⁻²⁰ MeV cm² per ¹⁶O nucleus. The yield per proton rises in a step of about Γ and levels off at
Y_max = (λ²/2)(ωγ/ε)(M+m)/M = 4.62 × 10⁻¹¹: the area rule, from which resonance strengths are measured.

**Truth.** `truth.py`: Y(E₀) = 10⁻²⁴/ε ∫^{E₀} σ dE with σ the one-level formula with energy-dependent widths (Lane and
Thomas 1958) and the Brune amplitudes of the observed widths, by mpmath quadrature; 13 beam energies from 1 keV below
to 5 keV above the resonance, errors 10⁻³ (of Y_max/10 below the step).

**Agreement.** 1 × 10⁻⁵ on the plateau, 2 × 10⁻⁴ of a value 1 keV below the step. `tests/verification_examples/check.sh` (m).
(The Brune factor 1/(1 − Γ_p S′/2P) belongs on the photon amplitude too: without it the truth is 5.8 × 10⁻⁴ low.)

**Run it.** Window: open `rmatrix_thick_target_step.azr` (start page, R-matrix by example), Calculate. CLI:
`AZURE2 calculate rmatrix_thick_target_step.azr`. pyazr: `pyazr.Session("rmatrix_thick_target_step.azr").write_outputs()`.

**References.** C. Iliadis, *Nuclear Physics of Stars* (Wiley-VCH, Weinheim, 2007), ISBN 978-3-527-40602-9;
A. M. Lane and R. G. Thomas, Rev. Mod. Phys. **30**, 257–353 (1958), doi:10.1103/RevModPhys.30.257.
