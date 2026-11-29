# thm_f19pa0_indelicato2017 — the ²⁰Ne levels of a THM ¹⁹F(p,α₀)¹⁶O analysis

**What it shows.** The seven levels of Table 2 of Indelicato et al. (2017), from their R-matrix fit of the THM
²H(¹⁹F,α¹⁶O)n data, as an AZURE2 project: p + ¹⁹F (THM entrance, d = p + n, B_xs = 2.224566 MeV) and α₀ + ¹⁶O, the
reduced-width amplitudes γ_p and γ_α0 (MeV^½) entered as amplitudes. Extrapolations: the HOES excitation function and
the on-shell S factor. Data: the THM cross section of the paper's Fig. 11, **digitised** from the embedded raster image
(`digitise_fig11.py`; 24 points, digitisation uncertainty about 2 keV and 0.006 in the value), folded with the paper's
40 keV FWHM resolution, profiled norm.

**Paper value against AZURE2.** Table 2 also lists Γ_α0. The paper gives no channel radius (it refers to La Cognata et
al. 2011, not in our library). **The α radius a_α = 5.76 fm is our choice, made so that Table 2's Γ_α0 come out of
its γ_α0**: with it all seven agree within the rounding of the table; AZURE2's observed widths at that radius (`output/parameters.out`):

| E_x (MeV) | J^π | γ_α0 (MeV^½) | Γ_α0 paper (keV) | Γ_α0 AZURE2 (keV) |
|---|---|---|---|---|
| 12.957 | 2⁺ | 0.068 | 38 | 37.83 |
| 13.048 | 4⁺ | 0.0446 | 10 | 10.04 |
| 13.095 | 2⁺ | 0.140 | 164 | 162.90 |
| 13.226 | 3⁻ | 0.086 | 54 | 53.71 |
| 13.529 | 2⁺ | 0.088 | 70 | 68.30 |
| 13.586 | 2⁺ | 0.0399 | 14 | 14.18 |
| 13.642 | 2⁺ | 0.0460 | 19 | 18.97 |

So Table 2 is self-consistent with Γ = 2Pγ² at a ≈ 5.8 fm. What the paper does not give, and this project therefore
assumes: the proton channel radius (5.0 fm), the channel spin of each proton width (s = 1), the basis of the
amplitudes (taken as observed, Brune). Its S factor and rate (Tables 3, 4) contain a non-resonant part from NACRE and
the direct data above 0.6 MeV, so they are not reproduced from Table 2 alone.

**The fit to the THM data.** With Table 2 as published (`table2.azr`) the digitised Fig. 11 gives χ² = 141.4 for 24
points: AZURE2 adds the five 2⁺ levels coherently in one level matrix, while the paper's HOES formula (its Eq. 4) is
one level per resonance. The main project therefore keeps every energy and α₀ amplitude of Table 2 and fits only what
the THM data fix, the entrance amplitudes γ_p (the strength of each resonance in the HOES spectrum; the 13.642 MeV
level's γ_p fixed as the reference, the scale profiled), with the 40 keV fold; the relative signs of the 2⁺ levels
were scanned (16 combinations, the best kept):

| E_x (MeV) | J^π | γ_p Table 2 (MeV^½) | γ_p fitted (MeV^½) | Γ_α0 AZURE2 after the fit (keV) |
|---|---|---|---|---|
| 12.957 | 2⁺ | 0.110 | 0.151 ± 0.031 | 37.7 |
| 13.048 | 4⁺ | 0.690 | 1.38 ± 0.36 | 8.4 |
| 13.095 | 2⁺ | 0.140 | 0.152 ± 0.033 | 162.8 |
| 13.226 | 3⁻ | 0.150 | 0.135 ± 0.067 | 53.8 |
| 13.529 | 2⁺ | 0.0983 | −0.080 ± 0.018 | 68.4 |
| 13.586 | 2⁺ | 0.0289 | −0.105 ± 0.024 | 14.1 |
| 13.642 | 2⁺ | 0.051 | 0.051 (fixed) | 19.0 |

χ² = 22.48 for 24 points (MIGRAD, valid minimum; errors MIGRAD's). The α₀ amplitudes stay as Table 2 gives them;
the observed Γ_α0 of the 4⁺ level drops from 10.0 to 8.4 keV because its large γ_p enters the Brune normalisation
of the level (observed widths of one level are coupled); the others move by less than 1 %.

**Run it.** Window: open `thm_f19pa0_indelicato2017.azr` (start page, Trojan Horse evaluations), Extrapolate. CLI:
`AZURE2 extrapolate thm_f19pa0_indelicato2017.azr`. pyazr: `pyazr.Session("thm_f19pa0_indelicato2017.azr")`.
`tests/verification_examples/check.sh` (n) checks the table.

**Reference.** I. Indelicato, M. La Cognata, C. Spitaleri, V. Burjan, S. Cherubini et al.,
*New Improved Indirect Measurement of the ¹⁹F(p,α)¹⁶O Reaction at Energies of Astrophysical Relevance*, Astrophys. J.
**845**, 19 (2017), doi:10.3847/1538-4357/aa7de7 (Table 2).
