# verify_p3he_spin — channel spins 0 and 1 against an m-scheme calculation

**What it shows.** p + ³He elastic scattering (spin ½ on spin ½, channel spins 0 and 1, not identical) with l-mixing
(2⁻: l = 1, 3; 1⁺: l = 0, 2) and singlet–triplet mixing (1⁻, 2⁺), and hard-sphere scattering in every other partial
wave up to l = 3 (`includeAllJPi`; the levels of `tests/spin_observables_p3He`): dσ/dΩ and the beam analysing power
A_y at 30°, 90°, 150° (c.m.), E_lab = 2–10 MeV.

**Truth.** `tests/verification_examples/truth_elastic.py`: its own Brune R-matrix with mpmath Coulomb functions, the
spin amplitude in the m₁m₂ basis, dσ/dΩ = Tr MM†/4, A_y = Tr Mσ_yM†/Tr MM†. No AZURE2 code. It also reproduces the
independent values in `tests/spin_observables_p3He/data` (to about 10⁻⁸). Errors: 1 % of dσ/dΩ, 0.01 for A_y.

**Agreement.** χ² ≈ 2 × 10⁻¹⁴ for 30 points (about 10⁻⁹). `tests/verification_examples/check.sh` (c) requires every
|model − data|/error ≤ 10⁻⁴. As for p + p, the engine's amplitude carries no i^{l−l′}.

**Run it.** Window: open `verify_p3he_spin.azr` (start page, Verification), Calculate. CLI:
`AZURE2 calculate verify_p3he_spin.azr`. pyazr: `pyazr.Session("verify_p3he_spin.azr").write_outputs()`.

**References.**
- A. M. Lane and R. G. Thomas, Rev. Mod. Phys. **30**, 257–353 (1958), doi:10.1103/RevModPhys.30.257.
- C. R. Brune, Phys. Rev. C **66**, 044611 (2002), doi:10.1103/PhysRevC.66.044611.
