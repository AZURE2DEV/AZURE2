# rmatrix_wigner_limit — the Wigner limit, θ², and widths no R-matrix reproduces (synthetic)

**What it shows.** α + ¹²C levels whose observed widths are compared with the Wigner limit
γ_W² = 3ħ²/(2μa²) = 0.8355 MeV (a = 5 fm): θ² = γ²/γ_W². Three levels are ordinary (θ² from 0.01 to 0.4). The 1⁻ level at
E_x = 16.0 MeV asks for Γ_α0 = 200 keV and Γ_α1 = 20 keV to ¹²C(7.654) only 1.2 MeV above that threshold: no reduced
width reproduces this pair (1 − Σ Γ_c S′_c/2P_c = −0.983 < 0). AZURE2 says so (`W_WIDTHS_OUT_OF_REACH`, from
`--validate` and at the end of a run) and computes with |γ²|: the widths it then uses are 67.4 and 6.74 keV
(`output/parameters.out`), with θ²(α₁) = 3.1, above the limit. Read the warning as "these widths are not physical
for this radius".

| level | channel | input Γ (keV) | γ (MeV^½, AZURE2) | θ² = γ²/γ_W² |
|---|---|---|---|---|
| 1⁻ 16.0 | α₀ | 200 | 0.155 | 0.029 |
| 1⁻ 16.0 | α₁ | 20 (used: 6.74) | 1.605 | **3.08** |
| 2⁺ 15.5 | α₀ | 80 | 0.106 | 0.013 |
| 3⁻ 16.6 | α₀ | 400 | 0.243 | 0.070 |
| 0⁺ 16.3 | α₀ | 200 | 0.168 | 0.034 |
| 0⁺ 16.3 | α₁ | 20 | 0.526 | 0.331 |

**Checks.** `tests/verification_examples/check.sh` (t): `--validate` names the 1⁻ level and no other; θ² from the
amplitudes of `parameters.out` with γ_W² in closed form is above 1 for that channel only.

**Run it.** Window: open `rmatrix_wigner_limit.azr` (start page, R-matrix by example): the notes bar shows the warning;
Calculate. CLI: `AZURE2 --validate rmatrix_wigner_limit.azr`, `AZURE2 calculate rmatrix_wigner_limit.azr`.

**References.** A. M. Lane and R. G. Thomas, Rev. Mod. Phys. **30**, 257–353 (1958), doi:10.1103/RevModPhys.30.257;
C. R. Brune, Phys. Rev. C **66**, 044611 (2002), doi:10.1103/PhysRevC.66.044611.
