# rmatrix_coulomb_hard_sphere — potential scattering with no resonance (synthetic)

**What it shows.** p + ¹²C elastic scattering with every level width zero: each partial wave l ≤ 4 is hard-sphere
scattering at a = 5 fm in the Coulomb field, U_l = e^{2i(ω_l − φ_l)}. At forward angles the cross section is
Rutherford; at backward angles the nuclear (hard-sphere) amplitude and its interference with the Coulomb amplitude
raise it to 1.6, 4.7 and 10 times Rutherford at E_lab = 1, 2 and 3 MeV. The sign of the interference is physical: the
opposite sign changes the cross section by 7–74 % (`tests/coulomb_nuclear_sign`).

**Truth.** `truth.py`: the textbook partial-wave sum f = f_C + (1/2ik)Σ(2l+1)e^{2iω_l}(e^{−2iφ_l} − 1)P_l with mpmath
Coulomb functions (`tests/coulomb_nuclear_sign/truth.py`). Data at E_lab = 1, 2, 3 MeV, θ_cm = 20°–170°, errors 10⁻³.

**Agreement.** 5 × 10⁻¹⁰ (93 points). `tests/verification_examples/check.sh` (l).

**Run it.** Window: open `rmatrix_coulomb_hard_sphere.azr` (start page, R-matrix by example), Calculate. CLI:
`AZURE2 calculate rmatrix_coulomb_hard_sphere.azr`. pyazr: `pyazr.Session("rmatrix_coulomb_hard_sphere.azr").write_outputs()`.

**References.** A. M. Lane and R. G. Thomas, Rev. Mod. Phys. **30**, 257–353 (1958), doi:10.1103/RevModPhys.30.257.
