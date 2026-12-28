# Gamma-ray profiles as data (`quantity gamma_profile`)

The Doppler-broadened line of the gamma ray of a recoiling residual nucleus, A(a, b)B\*(gamma), as an observable of a
fit. The calculation without a fit is `pyazr.doppler_profile`; the engine's is a second, independent evaluation of the
same formula, and the two are compared in `tests/pyazr/gamma_profile_data_test.py`.

## 1. The observable

With theta the c.m. angle of the unobserved b, phi its azimuth from the plane of the beam and the detector, and rho the
density matrix of B\* (spin J) at theta,

    d2sigma/dOmega_g dE = Int dOmega_b (dsigma/dOmega_b)(W/4 pi) G(E - E_g(theta, phi); FWHM)               (1)
    W = Sum_MM' rho_MM' K_MM' exp(-i (M - M') phi)                                                          (2)
    E_g = E_0 [1 + beta_cm cos t - beta_B (cos theta cos t + sin theta cos phi sin t)]                      (3)

t is the detector's lab angle; K comes from the photon's decay amplitudes of multipolarity L (and L + 1 times delta) to
the spin Ic; beta_cm is the velocity of the centre of mass, beta_B that of B\* in it. The shift is of first order in
beta (the second order is below 1e-4 of E_0), the masses are the pairs' of `<levels>`, the kinematics non-relativistic.

## 2. How it is evaluated

rho is a Hermitian form in the reaction's amplitudes C(a, l'), a one slot of `Polarization::AmplitudeMatrix`. A site
(one energy) holds only C: `SiteObservable::kGammaProfile`, `profile_record`. Everything about the gamma ray and the
detector belongs to the reader:

| what | where |
|---|---|
| line, detector, spins, the map from slots to substates | `physics::GammaProfileTable`, one per data set, immutable, built by `Segment::BuildGammaProfile` |
| the weights at one gamma-ray energy and one site energy | `GammaProfileTable::row`: the "angular row" of the point (`Site::LegendreRowAt`), one per slot because beta depends on the energy |
| the value and 2 dV/dC\* | `GammaProfileTable::value` |
| dV/dT for the gradient | `AMatrixFunc::GammaProfileTBar` (`PointTBar`) |

Data sets of one reaction and energy in different detectors therefore share the T matrix and the amplitudes. The phi
integral is done in the row; the theta integral has 2 l'max + 1 Gauss-Legendre nodes for the amplitudes and is done
with the Gaussian on a finer mesh of the row (`physics/src/GammaProfile.cpp`).

The gamma-ray energy (MeV) is stored where other kinds store the c.m. angle: the point's second coordinate. Output
files print it in the angle's column. No lab conversion acts on it.

Each pathway carries the phase (-1)^(l + l' + s + s' - 2J), from the coupling (s l)J of the amplitude matrix to the
(l s)J of the secondary-decay observables. Without it two exit channel spins interfere with the wrong sign.

## 3. What is refused

A reaction that is not between two different particle pairs; sums, ratios, `[total]`; a photon that does not couple J to
Ic (`E_REACTION_NOT_ALLOWED`); a gamma-ray energy above the residual nucleus's excitation (`E_OUT_OF_RANGE`); a sample
or infinite target; an extrapolation (use `pyazr.doppler_profile`); an angle column.

## 4. What is not in the model

- the slowing of B\* before it emits (levels whose lifetime is not short against the stopping time);
- the detector's opening angle, a tail or a background under the line, a second line in the window;
- an offset of the gamma-ray energy scale as a fit parameter;
- the sign convention of delta has no reference test (values with delta = 0 do not depend on it).

## 5. Checks

`physics_gamma_profile` (radiation patterns, the narrow on-axis profile against |Y_31|^2, the closed quadrature against
a sum over directions, the cotangent, the energy integral); `pyazr_gamma_profile_data` (against `doppler_profile`: 1.3e-9 of
the peak or better at 0, 45, 90 and 135 deg for 12C(alpha, alpha') with two levels and 15N(p, alpha1) with two channel
spins; Jacobian against differences 3e-7; a 60 keV layer against the mean over the loss 7e-6; a joint fit that recovers
six level parameters to 1e-10 and the free norms); `AZURE_NODE_CHECK` on the folded case: 0 differ.
