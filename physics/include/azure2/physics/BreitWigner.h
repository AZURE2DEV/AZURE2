#ifndef AZURE2_PHYSICS_BREITWIGNER_H
#define AZURE2_PHYSICS_BREITWIGNER_H

// The Breit-Wigner cross sections of ENDF's resolved-resonance formats LRF=1 (single-level, SLBW) and LRF=2
// (multilevel, MLBW), ENDF-102 (2023 edition) Appendix D.1.1-D.1.2, pp. 345-350, written per entrance channel c
// (l, s, J) of a J^pi group (docs/source/theory/conventions.rst, "Breit-Wigner calculation mode"):
//
//   Gamma_lambda c(E) = 2 P_c(E) gamma_lambda c^2         eq. (D.7): Gamma_n(E) = P(E) Gamma_n(|E_r|) / P(|E_r|),
//                                                         with gamma^2 = Gamma_n(|E_r|) / (2 P(|E_r|))
//   E'_lambda = E_lambda + gamma_lambda c^2 [S_c(|E_lambda c|) - S_c(E)]                               eq. (D.9)
//   D_lambda = (E - E'_lambda)^2 + Gamma_lambda^2 / 4,   Gamma_lambda = sum over the level's channels
//   MLBW elastic   g_c |1 - U_cc|^2,  U_cc = e^{-2 i phi_c} [1 + sum_lambda i Gamma_lambda c /
//                                                                (E'_lambda - E - i Gamma_lambda / 2)]  (D.20)-(D.21)
//   SLBW elastic   g_c { 4 sin^2 phi_c + sum_lambda [Gamma_lambda c^2 - 2 Gamma_lambda c Gamma_lambda sin^2 phi_c
//                                   + 2 (E - E'_lambda) Gamma_lambda c sin 2 phi_c] / D_lambda }        (D.2)
//   reaction c -> c'   g_c sum_lambda Gamma_lambda c Gamma_lambda c' / D_lambda          (D.3)-(D.6), both forms
//
// each in units of pi/k^2 (the caller's geometrical factor), with g_c = (2J + 1) / ((2 i + 1)(2 I + 1)).  For one
// level the two elastic forms are the same number; MLBW adds the level-level interference of eq. (D.15) inside one
// channel, which SLBW leaves out.  Every capture, fission and competitive cross section is single-level in both
// ("the ENDF version of the multilevel Breit-Wigner formalism ... allows multilevel computations only for elastic",
// p. 350).  The hard-sphere phase phi_c enters as e^{-i phi_c}, the engine's channel row.

#include <complex>
#include <vector>

namespace azure2 {
namespace physics {

/// One level as an entrance channel sees it at the energy E: its primed energy, total width and the channel's width.
struct BreitWignerLevel {
  double e_prime = 0.0;      ///< E'_lambda (MeV, the scale of E)
  double width_total = 0.0;  ///< Gamma_lambda(E) (MeV), every channel of the level
  double width_c = 0.0;      ///< Gamma_lambda c(E) (MeV), the entrance channel's
};

/// The primed level energy of eq. (D.9): E_lambda + gamma^2 [S(|E_lambda c|) - S(E)] (gamma^2 in MeV; S
/// dimensionless).  ENDF evaluates the shift factor at the level with the positive-energy formula at |E_r| (p. 348).
double bw_primed_energy(double e_level, double gamma_sq, double shift_at_level, double shift_at_e);

/// The level's denominator D = (E - E')^2 + Gamma^2 / 4 (MeV^2).
double bw_denominator(double e, const BreitWignerLevel &level);

/// |1 - U_cc|^2 of the MLBW collision-matrix element, eqs. (D.20)-(D.21), of one channel with hard-sphere factor
/// e^{-i phi} and the levels `levels` (those with Gamma_c = 0 add nothing).
double mlbw_elastic(double e, std::complex<double> exp_minus_i_phi, const std::vector<BreitWignerLevel> &levels);

/// The SLBW elastic term of one channel, eq. (D.2): 4 sin^2 phi plus each level's single-level term.
double slbw_elastic(double e, std::complex<double> exp_minus_i_phi, const std::vector<BreitWignerLevel> &levels);

/// One level's single-level reaction term Gamma_c Gamma_c' / D (dimensionless), eqs. (D.3)-(D.6).
double bw_reaction_term(double e, const BreitWignerLevel &level, double width_exit);

}  // namespace physics
}  // namespace azure2

#endif  // AZURE2_PHYSICS_BREITWIGNER_H
