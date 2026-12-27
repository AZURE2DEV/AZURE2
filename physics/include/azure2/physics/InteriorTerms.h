#ifndef AZURE2_PHYSICS_INTERIORTERMS_H
#define AZURE2_PHYSICS_INTERIORTERMS_H

#include <complex>

#include "azure2/physics/HybridPotential.h"

namespace azure2 {
namespace physics {

/*!
 * Absorption and a depth slope inside the channel radius (docs/upgrade/potential_background.md section 15).
 *
 * A partial wave with InteriorTerms has, at r <= a_c and at the channel energy E (MeV, c.m.), the potential
 *
 *   V(r, E) = V_C(r) - [V0 + V1 (E - E0)] f(r) - i W(E) f_I(r) + centrifugal and spin-orbit terms,
 *
 * f the form factor of the wave's central term and f_I that of the absorption.  Its regular solution has a complex
 * logarithmic derivative at a_c, and the interior R-function R_t = 1/(l_t(E) - B_bg) differs from that of the
 * energy-independent real potential, R_pot (InteriorRFunction), by
 *
 *   Delta R(E) = R_t(E) - R_pot(E)      (complex, dimensionless; 0 when W(E) = 0 and V1 (E - E0) = 0).
 *
 * Delta R is one more term of the channel's diagonal R-matrix element, defined with the background's boundary
 * constant B_bg, and is folded into the channel's row on top of the real background (FoldInteriorTerms).  Outside
 * a_c nothing changes: the exterior functions are those of the energy-independent real potential.
 */

/// The terms of the partial wave (l, 2J) of p, or nullptr.
const InteriorTerms *InteriorTermsOf(const HybridPotential &p, int l, int two_j);

/// W(E) (MeV) of the terms at the channel energy E: W0 without an onset; with one, 0 at and below it and
/// W0 (step) or W0 x^2/(x^2 + rise^2), x = E - onset, above it.
double AbsorptionStrength(const InteriorTerms &t, double E_MeV);

/// V1 (E - E0) (MeV): the change of the real depth at the channel energy E.
double DepthChange(const InteriorTerms &t, double E_MeV);

/// f_I(r) of the absorption for the wave whose potential is q (ForPartialWave): the terms' own geometry where
/// given, the wave's real one otherwise.  Throws std::invalid_argument for a surface form of a Gaussian term.
double AbsorptionFormFactor(const HybridPotential &q, const InteriorTerms &t, double r_fm);

/*!
 * The interior R-function with the terms, 1/(l_t(E) - boundary): the regular solution of the radial equation with
 * V(r, E) above on the grid of IntegrateOutward (a on a node, the same Numerov recurrence with a complex g, the same
 * five-point difference; the two nodes beyond a that the difference needs take the same V, continued smoothly).
 * q is the wave's potential (ForPartialWave); the other arguments as InteriorRFunction.
 */
std::complex<double> InteriorRFunctionWithTerms(const HybridPotential &q, int z1, int z2, double mu_MeV, int l,
                                                double two_l_dot_i, double a_fm, double E_MeV, double boundary,
                                                const InteriorTerms &t);

/// Delta R(E) = InteriorRFunctionWithTerms - InteriorRFunction; exactly 0, without an integration, when W(E) = 0
/// and V1 (E - E0) = 0.
std::complex<double> InteriorTermsDeltaR(const HybridPotential &q, int z1, int z2, double mu_MeV, int l,
                                         double two_l_dot_i, double a_fm, double E_MeV, double boundary,
                                         const InteriorTerms &t);

/*!
 * One channel's row with Delta R folded in.  With L_b = S~ - B_bg + i P~ the row's element relative to the
 * background's boundary constant (S~, P~ the functions dressed by the real background), D = 1 - Delta R L_b and
 * Dbar = 1 - Delta R L_b*, the R-matrix R_levels + Delta R gives the collision matrix of R_levels alone with
 *
 *   L_b -> L_b / D,   U0 = Omega~^2 Dbar / D,   level term: Omega~ sqrt(P~) / D per channel,
 *
 * which the row holds as  e^{-i phi} -> e^{-i phi} s,  sqrt(P) -> |p|,  outer phase p / |p|,  with s = sqrt(Dbar/D)
 * and p = sqrt(P~) / (D s): the elastic term reads (e^{-i phi} s)^2 and the level term e^{-i phi} s p.  For a real
 * Delta R this is fold_external_r (Dbar = D*, p real up to a sign that s carries).  For Im Delta R > 0 (absorption)
 * |Dbar / D| < 1: the background alone is sub-unitary, and the flux it removes appears in no channel.  Im(L_b / D)
 * is then no longer the square of the outer factor: the level matrix reads the first, the collision matrix the
 * second.  Delta R = 0 leaves the row unchanged, bit for bit (outer phase 1).
 */
struct InteriorFoldedRow {
  std::complex<double> lo_background;  ///< L_b / D, relative to B_bg (add B_bg - B_c for the channel's L^0 element)
  double sqrt_p = 0.0;
  std::complex<double> exp_hard_sphere;
  std::complex<double> outer_phase{1.0, 0.0};
};
InteriorFoldedRow FoldInteriorTerms(std::complex<double> delta_r, std::complex<double> lo_background, double sqrt_p,
                                    std::complex<double> exp_hard_sphere);

}  // namespace physics
}  // namespace azure2

#endif
