# rmatrix_interference_sign — the sign of two interfering levels (synthetic)

**What it shows.** Two 1⁻ levels of α + ¹²C (E_x = 16.0 and 16.4 MeV) feed ¹²C(α,α₁). The peaks depend on |γ| only;
between them the two amplitudes add or cancel according to the relative sign of γ_λα0 γ_λα1 of the two levels. Here
the second level's Γ_α1 is −20 keV (same sign of the products); `examples/verify_alpha12c_brune` has +20 keV.
Between the resonances (E ≈ 9.0–9.1 MeV) the two cross sections differ by up to a factor 500, at the peaks by
less than a factor 3. A fit to data there fixes the relative signs; the overall sign of a level never matters.

**Truth.** `truth.py`: the mpmath Brune R-matrix of `verify_alpha12c_brune/truth.py` with the sign flipped; data
σ(α,α₁) at 41 energies, errors 10⁻³; `data/a0a1_other.dat` holds the other sign for the figure.

**Agreement.** 1.2 × 10⁻⁹. `tests/verification_examples/check.sh` (k).

**Run it.** Window: open `rmatrix_interference_sign.azr` (start page, R-matrix by example), Calculate. CLI:
`AZURE2 calculate rmatrix_interference_sign.azr`. pyazr: `pyazr.Session("rmatrix_interference_sign.azr").write_outputs()`.

**References.** A. M. Lane and R. G. Thomas, Rev. Mod. Phys. **30**, 257–353 (1958), doi:10.1103/RevModPhys.30.257;
C. R. Brune, Phys. Rev. C **66**, 044611 (2002).
