# verify_ec_e1_p16o — external capture against the golden rule

**What it shows.** ¹⁶O(p,γ)¹⁷F(0.495 MeV, ½⁺): E1 hard-sphere external capture alone into an s-wave proton state bound
by 104 keV, ANC 84 fm⁻¹ᐟ², channel radius 5 fm (the model of `tests/ec_m1_exact`). One data set of σ (b) at
E_cm = 0.1–3 MeV and an S-factor curve (`AZURE2 extrapolate`).

**Truth.** `tests/ec_m1_exact/truth.py` (about 20 minutes; its values are `tests/ec_m1_exact/expected/sigma.dat`,
column 2): Fermi's golden rule with an energy-normalised Coulomb + hard-sphere scattering wave (mpmath), the bound
state u_f = C W(2κr), a brute-force radial integral from the channel radius to infinity and the textbook one-body E1
operator in (l s)J coupling. No AZURE2 code. Errors: 10⁻³ of the value.

**Agreement.** 1.7 × 10⁻⁷ relative with the energy tables (default), 2.3 × 10⁻⁶ with `--no-ec-table` (direct
integrals at every point), 6.4 × 10⁻⁷ with `--ec-table-nodes=10`. `tests/verification_examples/check.sh` also checks:
(e) halving the ANC divides every cross section by 4 (3.6 × 10⁻¹⁰); (f) a narrow ½⁻ resonance added (Γ_p = 100 eV,
Γ_γ = 0.1 eV at E_cm = 1 MeV) has the Breit–Wigner strength 2π²/k² g Γ_pΓ_γ/Γ to 7 × 10⁻⁴ with ANC 84, 2 × 10⁻⁴ with
ANC 42 and 3 × 10⁻⁵ with Γ_γ < 0 (the residue is the interference with external capture): the input Γ_γ is the
observed radiative width with the external part included (Azuma et al. 2010, section II).

**Run it.** Window: open `verify_ec_e1_p16o.azr` (start page, Verification), Calculate (Extrapolate for the S-factor
curve). CLI: `AZURE2 calculate verify_ec_e1_p16o.azr`. pyazr: `pyazr.Session("verify_ec_e1_p16o.azr").write_outputs()`.

**References.**
- R. E. Azuma et al., Phys. Rev. C **81**, 045805 (2010), doi:10.1103/PhysRevC.81.045805.
- A. M. Lane and R. G. Thomas, Rev. Mod. Phys. **30**, 257–353 (1958), doi:10.1103/RevModPhys.30.257.
