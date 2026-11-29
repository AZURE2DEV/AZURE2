# rmatrix_gamow_window — S factor, penetrability and the Gamow window (synthetic)

**What it shows.** ¹⁶O(p,γ)¹⁷F(0.495) E1 external capture, the model of `verify_ec_e1_p16o`. Between 0.1 and 3 MeV the
cross section falls by six orders of magnitude, almost all of it the Coulomb penetrability e^{−2πη}; the astrophysical
S factor S(E) = Eσ(E)e^{2πη} varies by a factor 4 and is what one extrapolates. The rate integrand is S(E) times the
Gamow window e^{−E/kT−2πη}: at T₉ = 0.5 it peaks near 0.3 MeV, at T₉ = 2 near 0.8 MeV (figure).

**Truth.** `truth.py`: S from the golden-rule cross section of `tests/ec_m1_exact/truth.py` and an η of its own
(Iliadis 2007); data S in keV b at the seven energies, errors 10⁻³.

**Agreement.** 1.7 × 10⁻⁷ (the external-capture accuracy). `tests/verification_examples/check.sh` (p).

**Run it.** Window: open `rmatrix_gamow_window.azr` (start page, R-matrix by example), Calculate; Extrapolate for the
curve. CLI: `AZURE2 calculate rmatrix_gamow_window.azr`. pyazr: `pyazr.Session("rmatrix_gamow_window.azr").write_outputs()`.

**References.** C. Iliadis, *Nuclear Physics of Stars* (Wiley-VCH, Weinheim, 2007), ISBN 978-3-527-40602-9;
R. E. Azuma et al., Phys. Rev. C **81**, 045805 (2010), doi:10.1103/PhysRevC.81.045805.
