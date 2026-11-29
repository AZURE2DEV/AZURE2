# rmatrix_formal_vs_brune — formal and observed parameters of the same physics (synthetic)

**What it shows.** The two interfering 1⁻ levels of `rmatrix_interference_sign`, written as **formal** (Lane–Thomas)
parameters: `use_brune=0` and `transform=0` in `<config>`, energies E_λ and reduced-width amplitudes γ_λc (MeV^½,
the 33rd field of each line = 1) used as they stand, with the boundary condition B_c = S_c at the lowest level.
The cross section is the same as that of the observed (Brune) parameters, but the numbers are not:

| | observed (Brune), `rmatrix_interference_sign` | formal, this project |
|---|---|---|
| E₂ (MeV) | 16.4000 | 16.575585 |
| γ₂,α0 (MeV^½) | −0.123566 | −0.1818333 |
| γ₂,α1 (MeV^½) | −0.606626 | −0.80656921 |
| level 1 | 16.0000; 0.171815; 0.562250 | the same (B_c is taken at it) |

The formal values are those `AZURE2 calculate --no-brune` writes to `output/param.par` for the observed project
(Brune, Phys. Rev. C 66, 044611 (2002): the generalized eigenproblem N a = E M a). Only the level at which B_c is taken
keeps its numbers; the other level moves by 176 keV and its amplitudes by 33–47 %. Quoting formal parameters without
their boundary condition therefore does not define a cross section.

**Truth.** The data are the mpmath cross section of the *observed* parameters (`rmatrix_interference_sign/truth.py`),
errors 10⁻³.

**Agreement.** 1 × 10⁻⁵ relative (pull 0.01): the limit of the eight digits of the formal parameters.
`tests/verification_examples/check.sh` (o).

**Run it.** Window: open `rmatrix_formal_vs_brune.azr` (start page, R-matrix by example), Calculate. CLI:
`AZURE2 calculate rmatrix_formal_vs_brune.azr`. pyazr: `pyazr.Session("rmatrix_formal_vs_brune.azr").write_outputs()`.

**References.** A. M. Lane and R. G. Thomas, Rev. Mod. Phys. **30**, 257–353 (1958), doi:10.1103/RevModPhys.30.257;
C. R. Brune, Phys. Rev. C **66**, 044611 (2002).
