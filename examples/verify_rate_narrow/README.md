# verify_rate_narrow — the reaction rate of a narrow resonance

**What it shows.** The ¹⁶O(p,γ)¹⁷F(0.495) model of `verify_fold_beam_target` without external capture (every
`ecMultMask` 0): one narrow ½⁻ resonance at E_R = 1.000 MeV (c.m.), Γ_p = 100 eV, Γ_γ = 0.1 eV, so ωγ = 0.1 eV. The rate
at T₉ = 2, 3, 5, where the resonance is near the Gamow peak.

**Truth.** The narrow-resonance formula
N_A⟨σv⟩ = N_A (2πħ²/(μkT))^{3/2} (ωγ/ħ) exp(−E_R/kT) (Iliadis 2007), valid for Γ ≪ kT; no AZURE2 code.

**Agreement.** 1.0 × 10⁻⁴, 3.8 × 10⁻⁵, 1.2 × 10⁻⁴ at T₉ = 2, 3, 5 (`reactionrates.out` prints six digits).
`tests/verification_examples/check.sh` (i) requires 5 × 10⁻⁴.

**Run it.** Window: open `verify_rate_narrow.azr` (start page, Verification); in the Run tab choose the rate with
entrance pair 1, exit pair 3 and the file `temperatures.dat`. CLI:
`AZURE2 rate --rate-entrance=1 --rate-exit=3 --temperature-file=temperatures.dat verify_rate_narrow.azr`.
pyazr: `pyazr.rate.reaction_rate("verify_rate_narrow.azr", 1, 3, temperatures=[2, 3, 5]).rate`.

**References.**
- C. Iliadis, *Nuclear Physics of Stars* (Wiley-VCH, Weinheim, 2007), ISBN 978-3-527-40602-9.
- R. E. Azuma et al., Phys. Rev. C **81**, 045805 (2010), doi:10.1103/PhysRevC.81.045805.
