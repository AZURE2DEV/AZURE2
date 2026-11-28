# verify_pp_identical — identical fermions with resonances against an m-scheme calculation

**What it shows.** p + p elastic scattering with a resonance in each channel the symmetry allows below l = 4 (¹S₀,
³P₀, ³P₁, ³P₂ mixed with ³F₂, ¹D₂; the levels of `tests/identical_pp_res`): the differential cross section at 40°,
90° and 140° (c.m.) and the beam analysing power A_y at 60° and 120°, E_lab = 0.4–5.6 MeV.

**Truth.** `tests/verification_examples/truth_elastic.py` builds its own Brune R-matrix (mpmath Coulomb functions), the
spin amplitude in the m₁m₂ basis with the Coulomb amplitude, antisymmetrised for identical fermions,
F = f(θ) − P₁₂ f(π − θ), and forms dσ/dΩ = Tr MM†/4 and A_y = Tr Mσ_yM†/Tr MM† (Madison convention). No AZURE2 code
and no Blatt–Biedenharn coefficients. Errors: 1 % of dσ/dΩ, 0.01 absolute for A_y.

**Agreement.** χ² ≈ 4 × 10⁻¹⁸ for 70 points (relative agreement about 10⁻¹¹).
`tests/verification_examples/check.sh` (b) requires every |model − data|/error ≤ 10⁻⁴.

**Convention found.** The engine's observables equal the partial-wave amplitude
f = f_C + (√π/ik) Σ √(2l+1) ⟨s ν l 0|J ν⟩⟨s′ ν′ l′ m|J ν⟩ (U − δ e^{2iω}) Y_l′^m with no factor i^{l−l′}: the sign
of an l-mixing amplitude (here ³P₂–³F₂) is that of channel functions carrying i^l. With the factor the cross
section at 3.4 MeV, 90° differs by 0.9 %.

**Run it.** Window: open `verify_pp_identical.azr` (start page, Verification), Calculate. CLI:
`AZURE2 calculate verify_pp_identical.azr`. pyazr: `pyazr.Session("verify_pp_identical.azr").write_outputs()`.
Regenerate one data file: `python3 ../../tests/verification_examples/truth_elastic.py verify_pp_identical.azr 2.0 90`
prints E_lab, θ_cm, dσ/dΩ, A_y (needs mpmath).

**References.**
- A. M. Lane and R. G. Thomas, Rev. Mod. Phys. **30**, 257–353 (1958), doi:10.1103/RevModPhys.30.257.
- C. R. Brune, Phys. Rev. C **66**, 044611 (2002), doi:10.1103/PhysRevC.66.044611.
- P. Descouvemont and D. Baye, *The R-matrix theory*, Rep. Prog. Phys. **73**, 036301 (2010),
  doi:10.1088/0034-4885/73/3/036301.
