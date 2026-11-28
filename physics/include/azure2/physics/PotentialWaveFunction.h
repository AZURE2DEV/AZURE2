#ifndef AZURE2_PHYSICS_POTENTIALWAVEFUNCTION_H
#define AZURE2_PHYSICS_POTENTIALWAVEFUNCTION_H

#include <vector>

#include "azure2/physics/HybridPotential.h"

namespace azure2 {
namespace physics {

/*!
 * The radial wave function u(r) of one partial wave of a pair's potential (docs/upgrade/potential_background.md
 * section 13.5), for the Potential panel's third page and pyazr's Session.potential_wave_function.  Every function
 * takes the potential of the wave as ForPartialWave makes it, the charges, the reduced mass mu (MeV), l and <2 l.i>, as
 * IntegrateOutward, and returns u on the Numerov grid of IntegrateOutward inside, on steps of about 0.05 fm outside.
 * Nothing here is new physics: the interior is IntegrateOutward's regular solution, the exterior DecayingSolution's
 * W~ (bound) or the Coulomb functions beyond r_m (scattering), the normalisations those of PotentialBoundStateANC and
 * PotentialPhaseShift.
 */
struct RadialWave {
  std::vector<double> r_fm;  ///< ascending, from 0
  std::vector<double> u;     ///< u(r): fm^-1/2 for a normalised state, dimensionless for a scattering wave
  int nodes = 0;             ///< sign changes of u on (0, r_last)
  double E_MeV = 0.0;        ///< the energy (MeV, c.m.)
  double anc = 0.0;          ///< bound: the ANC (fm^-1/2), u = anc W~(r) beyond a; else 0
  double phase = 0.0;        ///< scattering: delta (rad, PotentialPhaseShift); else 0
};

/// A box state at its eigenvalue E_p (InteriorBoxStates): u on [0, a] normalised to int_0^a u^2 dr = 1 (fm^-1/2),
/// u(a) > 0.  Its reduced width is gamma_p^2 = hbar^2 u(a)^2 / (2 mu a) (the residue InteriorBoxStates gives).
RadialWave BoxStateWave(const HybridPotential &p, int z1, int z2, double mu_MeV, int l, double two_l_dot_i, double a_fm,
                        double E_MeV);

/// The potential's bound state at an eigenvalue E < 0 (NearestEigenvalue): the regular solution inside a, the decaying
/// solution W~ outside, normalised to int_0^inf u^2 dr = 1 and positive at large r, sampled to r_max (> a); `anc` is
/// PotentialBoundStateANC's.  Throws std::invalid_argument for E >= 0 or r_max <= a.
RadialWave BoundStateWave(const HybridPotential &p, int z1, int z2, double mu_MeV, int l, double two_l_dot_i, double a_fm,
                          double E_MeV, double r_max_fm);

/// The eigenvalue below threshold of the potential's bound state with `nodes` nodes (the sign changes of the state,
/// BoundStateWave's count), matched at a (min of the channel radius and r_m, as NearestEigenvalue): the zeros of
/// BoundMatching on 800 points in sqrt(-E) from -(V0 + 50 MeV) to -1e-6 MeV, bisected to 1e-10 MeV.  found = false
/// when the potential has no such state (too few bound states, or one too close to the threshold for the scan).
PotentialEigenvalue BoundStateOfNodes(const HybridPotential &p, int z1, int z2, double mu_MeV, int l, double two_l_dot_i,
                                      double a_fm, int nodes);

/// The scattering wave at E > 0, normalised as the phase shift is defined: u = cos(delta) F_l(kr) + sin(delta) G_l(kr)
/// beyond the matching radius r_m (the point-Coulomb or free waves), the regular solution scaled to it inside,
/// sampled to r_max (>= r_m).  Throws std::invalid_argument for E <= 0 or where the Coulomb functions fail.
RadialWave ScatteringWave(const HybridPotential &p, int z1, int z2, double mu_MeV, int l, double two_l_dot_i, double E_MeV,
                          double r_max_fm);

}  // namespace physics
}  // namespace azure2

#endif
