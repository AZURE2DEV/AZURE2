# rmatrix_single_level — one level is a Breit–Wigner resonance (synthetic)

**What it shows.** α + ¹²C, one 1⁻ level (E_x = 16.0 MeV) with Γ_α0 = 200 keV and Γ_α1 = 2 keV (to ¹²C(0⁺, 7.654)),
l = 1, a = 5 fm. The one-level R-matrix *is* the Breit–Wigner formula with energy-dependent widths
Γ_c(E) = 2P_c(E)γ_c² and level shift Δ(E) = −Σγ_c²[S_c(E) − S_c(E_λ)]. With the widths frozen at E_λ and no shift the
formula is good near the peak only; in the wings it is off by orders of magnitude (the dashed curve of the figure,
`data/bw_constant.dat`).

**Truth.** `truth.py`: the energy-dependent Breit–Wigner (Lane and Thomas 1958, section XII) with mpmath Coulomb
functions and the Brune amplitudes of the observed widths. Data: σ(α,α₁) at 41 energies, errors 10⁻³.

**Agreement.** 2.6 × 10⁻¹⁰ (χ² ≈ 4 × 10⁻¹³ for 41 points). `tests/verification_examples/check.sh` (j).

**A trap.** With Γ_α1 = 20 keV instead of 2 keV the observed widths have no R-matrix equivalent
(1 − Σ Γ_c S′_c/2P_c < 0): AZURE2 warns "Denominator less than zero while transforming" and its cross section is then
a factor 2–15 below the Breit–Wigner of the input widths. Read that warning as "these widths are not physical".

**Run it.** Window: open `rmatrix_single_level.azr` (start page, R-matrix by example), Calculate; Extrapolate draws
the curve. CLI: `AZURE2 calculate rmatrix_single_level.azr`. pyazr:
`pyazr.Session("rmatrix_single_level.azr").write_outputs()`.

**References.** A. M. Lane and R. G. Thomas, Rev. Mod. Phys. **30**, 257–353 (1958), doi:10.1103/RevModPhys.30.257;
C. R. Brune, Phys. Rev. C **66**, 044611 (2002).
