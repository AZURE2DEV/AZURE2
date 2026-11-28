# verify_alpha12c_brune — the R-matrix against an independent calculation

**What it shows.** α + ¹²C with two interfering 1⁻ levels (E_x = 16.0 and 16.4 MeV) that decay to ¹²C(g.s.) and to
¹²C(0⁺, 7.654 MeV), and one 2⁺ level, Coulomb included, Brune parameters (observed widths in eV). Five data sets:

| data set | quantity |
|---|---|
| `a0a1` | σ of ¹²C(α,α₁)¹²C(7.654), b, against E_cm of α + ¹²C(g.s.) |
| `a1a0` | σ of the inverse reaction, b, against E_cm of α + ¹²C(7.654): detailed balance |
| `el_60`, `el_90`, `el_150` | elastic dσ/dΩ (Rutherford, nuclear and their interference), b/sr, c.m. |

**Truth.** The data are not measurements: `truth.py` computes them with mpmath, without AZURE2 code: Coulomb functions
and their derivatives give P, S and φ; the Brune amplitudes come from the observed widths; the level matrix, the
collision matrix and the cross sections follow the published formulas. The inverse reaction is computed from its own
collision-matrix element and wave number, not from detailed balance. The errors are 10⁻³ of each value.

**Agreement.** χ² ≈ 4 × 10⁻¹² for 105 points: every value agrees to better than 10⁻⁹ relative.
`tests/verification_examples/check.sh` (a) requires every |model − data|/error ≤ 10⁻⁴.

**Run it.** Window: open `verify_alpha12c_brune.azr` from the start page (Verification) and run Calculate.
CLI: `AZURE2 calculate verify_alpha12c_brune.azr`. pyazr:
`pyazr.Session("verify_alpha12c_brune.azr").write_outputs()`. Regenerate the data: `python3 truth.py` (about a
minute; needs mpmath).

**References.**
- A. M. Lane and R. G. Thomas, *R-Matrix Theory of Nuclear Reactions*, Rev. Mod. Phys. **30**, 257–353 (1958),
  doi:10.1103/RevModPhys.30.257.
- C. R. Brune, *Alternative parametrization of R-matrix theory*, Phys. Rev. C **66**, 044611 (2002),
  doi:10.1103/PhysRevC.66.044611.
- R. E. Azuma et al., *AZURE: An R-matrix code for nuclear astrophysics*, Phys. Rev. C **81**, 045805 (2010),
  doi:10.1103/PhysRevC.81.045805.
