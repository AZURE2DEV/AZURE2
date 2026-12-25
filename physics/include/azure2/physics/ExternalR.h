#ifndef AZURE2_PHYSICS_EXTERNALR_H
#define AZURE2_PHYSICS_EXTERNALR_H

#include <complex>

namespace azure2 {
namespace physics {

/*!
 * The external R-function of a channel (ENDF-102 eq. D.77, LRF=7 KBK > 0 with LBK = 2; SAMMY manual section
 * II.B.1.d, eq. d.1): a real, smooth function added to the diagonal element R_cc of the channel's R-matrix, the
 * levels outside the evaluated range,
 *
 *   R_ext(E) = R_con + R_lin E + R_q E^2 - s_lin (E_up - E_down) - (s_con + s_lin E) ln[(E_up - E) / (E - E_down)].
 *
 * E is the record's energy, x E_c with x = `energy_factor` (E_c the channel's c.m. energy in MeV; ENDF: the lab
 * energy of the incident neutron in eV, x = 1e6 (m1 + m2) / m2).  The coefficients are in the matching units
 * (R_lin per unit of E, R_q per unit of E^2, s_lin per unit of E).  Outside (E_down, E_up) the logarithm is not
 * defined: the value is NaN when s_con or s_lin is nonzero (the polynomial alone is defined everywhere).
 */
struct ExternalR {
  double e_down = 0.0, e_up = 0.0;
  double r_con = 0.0, r_lin = 0.0, r_q = 0.0, s_con = 0.0, s_lin = 0.0;
  double energy_factor = 1.0;  ///< the record's energy per MeV of c.m. channel energy
};

/// R_ext at the c.m. channel energy e_MeV (MeV); NaN where the logarithm is needed and E is not in (E_down, E_up).
double external_r(const ExternalR &x, double e_MeV);

/*!
 * One channel's row of a point with R_ext folded in (docs/source/theory/conventions.rst, "External R-function").
 * With D = 1 - R_ext L (L = S - B + i P, the row's L^0 element), the R-matrix R_levels + R_ext gives the same
 * collision matrix as R_levels alone with the row
 *
 *   L -> L / D,   sqrt(P) -> sqrt(P) / |D|,   e^{-i phi} -> e^{-i phi} D* / |D|
 *
 * (the level matrix A^-1 = E_lambda - E - gamma (L/D) gamma^T; the background U_cc = Omega_c^2 (1 - R_ext L*) /
 * (1 - R_ext L)).  The fold is exact for a diagonal R_ext; R_ext = 0 leaves the row unchanged, bit for bit.
 */
struct FoldedRow {
  std::complex<double> lo;
  double sqrt_p = 0.0;
  std::complex<double> exp_hard_sphere;
};
FoldedRow fold_external_r(double r_ext, std::complex<double> lo, double sqrt_p, std::complex<double> exp_hard_sphere);

}  // namespace physics
}  // namespace azure2

#endif
