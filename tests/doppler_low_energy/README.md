# doppler_low_energy

Free-gas Doppler broadening (`doppler free_gas T` on a target) of a neutron cross section below 1 keV: resolved
resonances at eV energies and thermal points. The grids of folded points start 1 keV above the entrance threshold,
and a point whose kernel lay wholly under that floor was refused (dev 8688104a, "the fold has no node to average").
A time-of-flight (UDR) window was already exempt (`tests/udr_low_energy`, energy_grid.md section 13); a free-gas
window at a neutron point below the floor now is too, with nothing else changed:

- `DopplerSupport` (`experiment/src/KernelDoppler.cpp`) takes the floor 1e-6 of the point's energy when
  `SupportPoint::belowFloorNeutral` is set (as under a UDR kernel);
- `EffectSupport` (`experiment/src/Kernels.cpp`) sets it for a neutral, non-THM point whose effect has Doppler alone
  or Doppler with any resolution kernel (a neutral point's kernels all take the relative floor), at the set-up and
  under an energy shift alike, and for such a point with Doppler alone does not first lift the point's energy to the
  floor (the window is taken around the point, not around 1 keV);
- `TargetSetup.cpp` gives a point whose support then ends below the floor the fine zero width of a time-of-flight
  window (`MeshTimeOfFlightZeroWidth`: the default 1 eV `MeshZeroWidth()` would make a 0.05 eV Doppler window one
  node, unbroadened).

Only points refused before, and points within a Doppler window above the floor (cut there before, (e)), change. The kernel is the
exact free gas (both exponentials, from E' = 0), valid at thermal energies.

## Models (`models/`, written by `make_models.py`)

n + 238U, the 6.674 and 20.871 eV s-wave resonances (ENDF/B-VIII parameters) in formal Reich-Moore (`use_rmc=1
use_brune=0 transform=0`), 44 energies from 25 meV to 30 eV, `quadrature points 400`: `cap` and `el` with free-gas
Doppler at 300 K, `cap_bare` without it, `spread` with a 10 meV Gaussian beam spread as well; `trans`, the transmission through a `kind sample` target
(1e-4 atoms/b) with the Doppler, the levels' Gamma_gamma set to 0 so that sigma_tot = sigma_el; `step`, capture from
E_lab 995 to 1015 eV with a third level at E_cm 1000.3 eV, 0.3 eV above the floor.

## Truths

- (a) capture and elastic against `verify.py`: SAMMY's free-gas integral (manual III.B.1),
  `sigma_D(E) = 1/(u sqrt(pi) v^2) int [exp(-(v-w)^2/u^2) - exp(-(v+w)^2/u^2)] w^2 sigma(w^2) dw`, `u^2 = kT m/M`,
  of the Reich-Moore cross section written out, with scipy's adaptive quadrature; the broadening lowers the 6.674 eV
  peak to 32 % and triples the wing at 6.75 eV, so the bound TOL_DOPPLER (2e-4) tests it; measured 5.0e-5 (capture)
  and 6.4e-5 (elastic), the interpolation between the mesh nodes;
- (b) the unbroadened capture against the same cross section, 1e-7;
- (c) the Gaussian spread with the Doppler from 0.1 eV up against the Gaussian fold of the free-gas integral
  (`spread_ev`); with the 25.3 meV point, where the 10 meV kernel reaches zero energy, refused (`spread`);
- (d) the sample transmission against exp(-N sigma_D) (Doppler first, then the transform, as SAMMY), TOL_DOPPLER;
  measured 1.3e-6;
- (e) the capture across the floor, TOL_STEP 3e-5, against the integral over the engine's own window (`verify.py
  ... window`: w = v -+ 5 u/sqrt(2), the kernel's +-5 standard deviations, `kConvolutionRange`): measured 8.8e-6.
  The relative floor is decided in `EffectSupport` for every neutral point folded by Doppler alone (or with UDR), so
  a point just above 1 keV whose window reaches under it is not cut there. The engine before 2026-12-15 cut it:
  -2.1 % at E_cm 1000.16 eV, -4.4e-4 at 1001.76 eV.
  The window itself leaves out the kernel beyond +-5 standard deviations, at every energy (it is not the floor):
  against the full tail, (e) differs by 3.7e-4 at E_cm 1002.75 eV and 2.0e-4 at 997.77 eV, where the window's edge
  (2.4 eV from the point at 300 K) falls on the narrow level, whose peak is 365 times the cross section there.
  `verify.py` prints this full-tail difference beside the windowed one.

**Origin.** The 238U+n resolved-resonance work (2026-12-15): Olsen 1977 transmissions at 1-110 eV and 300 K, compared
with SAMMY; the principal investigator's "start on the gaps".

**Run.** `./tests/doppler_low_energy/check.sh build/src/AZURE2` (about a minute; scipy for the truth).
