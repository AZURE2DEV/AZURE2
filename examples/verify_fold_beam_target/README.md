# verify_fold_beam_target — beam spread and target thickness against brute-force quadrature

**What it shows.** ¹⁶O(p,γ)¹⁷F(0.495) through a narrow ½⁻ resonance (E_cm = 1.000 MeV, Γ_p = 100 eV, Γ_γ = 0.1 eV)
on E1 external capture, folded three ways at 31 beam energies E_lab = 1.055–1.085 MeV:

| data set | effect |
|---|---|
| `beam_only` | Gaussian beam spread σ_b = 2 keV (lab) |
| `layer_only` | a ¹⁶O layer, constant stopping 10⁻²⁰ MeV cm²/atom, 10¹⁸ atoms/cm²: ΔE = 10 keV (lab) |
| `beam_layer` | both |

**Truth.** `truth.py` reads the bare cross section from the extrapolation `bare` (1 eV steps; `AZURE2 extrapolate`)
and folds it by quadrature on those nodes, with the kernel weights in closed form: the Gaussian (cut at 5σ_b, as the
engine), the uniform depth average over [E₀ − ΔE, E₀] (constant stopping), and their convolution
(1/ΔE)[Φ((E₀−E)/σ_b) − Φ((E₀−E−ΔE)/σ_b)]. The fold integrals use no AZURE2 code; the bare σ is the engine's.
Errors: 10⁻³ of the value.

**Agreement.** 6 × 10⁻⁵ at worst (93 points), with `--fold-depth-steps` 0, 8 (default) and 200 alike.
`tests/verification_examples/check.sh` (h) requires |model − data|/error ≤ 0.2. The `quadrature` setting matters for
a resonance this narrow: with `per_width 50` (instead of 200) the beam fold is off by up to 3 × 10⁻⁴; `per_width 200`
or `--refine-quadrature=4` gives 3 × 10⁻⁵. A resonance at exactly 5σ_b from a point is cut by the beam window
(1.3 × 10⁻⁴ here against an uncut Gaussian).

**Run it.** Window: open `verify_fold_beam_target.azr` (start page, Verification), Calculate. CLI:
`AZURE2 calculate verify_fold_beam_target.azr`. pyazr: `pyazr.Session("verify_fold_beam_target.azr").write_outputs()`.
Regenerate the data: `AZURE2 extrapolate verify_fold_beam_target.azr && python3 truth.py`.

**References.**
- R. E. Azuma et al., Phys. Rev. C **81**, 045805 (2010), doi:10.1103/PhysRevC.81.045805.
