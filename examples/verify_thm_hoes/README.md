# verify_thm_hoes — the Trojan-horse (HOES) cross section against its formula

**What it shows.** ¹⁸O(p,α)¹⁵N through two interfering ½⁺ levels of ¹⁹F (E_x = 8.6026 and 8.8058 MeV, observed widths
in eV, Brune), seen as half-off-energy-shell (HOES) data of a THM experiment with a deuteron as Trojan horse
(B_xs = 2.224566 MeV, the 32nd field of the entrance lines, followed by the 33rd). The default `<thm>` options:
incoherent entrance l, vertex `constant`, kinematics `lacognata`. Energies: E_cm of p + ¹⁸O.

**Truth.** `truth.py` evaluates σ_HOES ∝ Σ_J (2J+1) K 2P_f Σ_{s,l} |Σ γ_λf A_λμ γ_μc M_l(p)|² with
M_l = (B_c − 1) j_l(pa) − pa j_l′(pa), p = √(2μ_xA(E + B_xs))/ħ, K = k_f/μ_f, B_c = S_c at the lowest level, and its
own Brune level matrix (mpmath; no AZURE2 code). HOES data have no absolute scale: the norm is profiled, and the data
are the truth × 10³ with errors 10⁻³ of the value.

**Agreement.** χ² ≈ 2 × 10⁻⁸ for 41 points (shape to 4 × 10⁻⁸); the profiled norm comes out 10⁻³, i.e. the engine's
absolute HOES value equals the formula's with the same constants. `tests/verification_examples/check.sh` (g).

**Run it.** Window: open `verify_thm_hoes.azr` (start page, Verification), Calculate. CLI:
`AZURE2 calculate verify_thm_hoes.azr`. pyazr: `pyazr.Session("verify_thm_hoes.azr").write_outputs()`.
Regenerate the data: `python3 truth.py`.

**References.**
- A. Tumino, C. A. Bertulani, M. La Cognata, L. Lamia et al., *The Trojan Horse Method: A Nuclear Physics Tool for
  Astrophysics*, Annu. Rev. Nucl. Part. Sci. **71**, 345–376 (2021), doi:10.1146/annurev-nucl-102419-033642
  (eqs. 50–51).
- C. R. Brune, Phys. Rev. C **66**, 044611 (2002), doi:10.1103/PhysRevC.66.044611.
