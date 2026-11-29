# classic_12c_pg_azuma2010 — ¹²C(p,γ)¹³N with the parameters of the AZURE paper

**What it shows.** The 12C + p fit of Azuma et al. (2010), Table I (channel radius 3.4 fm, physical parameters):
the ¹³N ground state as a subthreshold level entered by its ANC (C = 1.87 fm^−½), the ½⁺ resonance at E_p = 461 keV
(Γ_p = 34.1 keV, internal γ amplitude 0.500 MeV^½), the 3/2⁻ and 5/2⁺ states (Γ_p = 57.9 and 48.3 keV), and E1 external
capture into the ground state. AZURE2 calculates the S factor; the paper's numbers are compared below. No data: the
EXFOR service refused this machine's requests (HTTP 403) when the example was made, so the figure shows the model and
the paper's S(25 keV).

**Paper value against AZURE2.**

| quantity | Azuma et al. (2010) | AZURE2 |
|---|---|---|
| S(25 keV) (keV b) | 1.61 ± 0.29 (section III A 2) | 1.561 |
| γ_p ground state (MeV^½) | 1.84 ± 0.24 (Table I) | 1.840 |
| γ_p ½⁺ (MeV^½) | 2.83 ± 0.12 | 2.773 |
| γ_p 3/2⁻ (MeV^½) | 0.570 ± 0.008 | 0.570 |
| γ_p 5/2⁺ (MeV^½) | 2.38 ± 0.08 | 2.374 |

The amplitudes are AZURE2's formal parameters (`--no-brune`, `output/param.par`) made from the table's physical widths
and ANC, so the comparison tests the conversion and the boundary condition (shift at each level). The internal γ
amplitude 0.500 MeV^½ is reached with Γ_γ = −0.4762 eV as the input (AZURE2 reads a photon width as the total, internal
plus external; `output/parameters.out` prints g_int = 0.500): the paper gives no sign, and the other sign gives
S(25 keV) = 0.004 keV b (destructive interference with the external capture).

**The ANC and the reduced width** (`anc_as_amplitude.azr`). The same ground state entered as the amplitude
γ = 1.8397427155 MeV^½ of the closed form γ² = X/(1 − X dS/dE), X = ħ²C²W²(2κa)/(2μa) (`truth.py`, mpmath Whittaker
function) gives the same S factor to the printed digits; without the factor 1/(1 − X dS/dE) the amplitude would be
1.489 MeV^½ and S(E) 15 % lower.

**Checks.** `tests/verification_examples/check.sh` (r), (s).

**Run it.** Window: open `classic_12c_pg_azuma2010.azr` (start page, Direct measurements), Extrapolate. CLI:
`AZURE2 extrapolate classic_12c_pg_azuma2010.azr`; the formal amplitudes: `AZURE2 calculate --no-brune ...`. pyazr:
`pyazr.Session("classic_12c_pg_azuma2010.azr", extrapolations=True).evaluate()`.

**References.** R. E. Azuma, E. Uberseder, E. C. Simpson, C. R. Brune et al., *AZURE: An R-matrix code for nuclear
astrophysics*, Phys. Rev. C **81**, 045805 (2010), doi:10.1103/PhysRevC.81.045805 (Table I, section III A);
C. R. Brune, *Alternative parametrization of R-matrix theory*, Phys. Rev. C **66**, 044611 (2002),
doi:10.1103/PhysRevC.66.044611.
