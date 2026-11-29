# rmatrix_scattering_length — a level that carries a scattering length (Coulomb-free p + p)

**What it shows.** Tumino et al. (2023) extract from the quasi-free p + d → p + p + n reaction (THM) the Coulomb-free ¹S₀
p–p scattering length a_pp = −18.17 fm and effective range r₀ = 2.80 fm. A neutral pair of two nucleons of the proton's
mass ("Coulomb-free": Z = 0, so the pair is written `1n(n,n)1n`), channel radius 4 fm, and one formal 0⁺ level with
E_λ = 0.786069 MeV and γ = 2.087292 MeV^½ (`use_brune=0`, `transform=0`; B = 0) have exactly these two numbers: the
level was solved for them (`truth.py`). AZURE2 then gives a₀ = −18.170 fm in `output/scatteringLengths.out` (Paneru et
al. 2019, Eq. 7) and the ¹S₀ phase shift, which leaves the effective-range expansion above about 2 MeV (figure).

**Truth.** `truth.py`: the l = 0 R-matrix phase tan(δ + ka) = ka γ²/(E_λ − E) in mpmath; data δ at 40 energies, errors
0.01°; `data/ere.dat` the expansion −1/a₀ + r₀k²/2 alone.

**Agreement.** Phase shifts to the printed ten digits; a₀ = −18.1700 fm. `tests/verification_examples/check.sh` (q).
The paper's own numbers here are the two targets, not a fit of its data: the example shows how a₀ and r₀ fix a level.

**Run it.** Window: open `rmatrix_scattering_length.azr` (start page, R-matrix by example), Calculate. CLI:
`AZURE2 calculate rmatrix_scattering_length.azr`. pyazr: `pyazr.Session("rmatrix_scattering_length.azr").write_outputs()`.

**References.** A. Tumino, G. G. Rapisarda, M. La Cognata, A. Oliva, A. Kievsky et al., *Coulomb-free ¹S₀ p−p
scattering length from the quasi-free p + d → p + p + n reaction and its relation to universality*, Commun. Phys.
**6**, 106 (2023), doi:10.1038/s42005-023-01221-0; R. J. Paneru et al., Phys. Rev. C **99**, 045807 (2019) (as the
engine cites it); A. M. Lane and R. G. Thomas, Rev. Mod. Phys. **30**, 257 (1958).
