#ifndef AZURE2_PHYSICS_GAMMAPROFILE_H
#define AZURE2_PHYSICS_GAMMAPROFILE_H

#include <complex>
#include <cstddef>
#include <vector>

namespace azure2 {
namespace physics {

/*!
 * The Doppler-broadened profile of the gamma ray of a recoiling residual nucleus, A(a,b)B*(gamma)C, in a detector at a
 * fixed direction (docs/upgrade/gamma_profile.md; Cloud and Ophel, Nucl. Phys. A136 (1969) 592).  B* recoils against
 * the unobserved b, so to first order in v/c the gamma-ray energy is
 *
 *   E_gamma(theta, phi) = E_0 [1 + beta_cm cos(theta_d) - beta_B (cos(theta) cos(theta_d) + sin(theta) cos(phi) sin(theta_d))]
 *
 * with (theta, phi) the c.m. direction of b relative to the beam and the plane of beam and detector, and
 *
 *   d^2 sigma / dOmega_gamma dE = int dOmega_b (dsigma/dOmega_b) W(theta, phi) / (4 pi) G(E - E_gamma(theta, phi)),
 *
 * W the b-gamma angular correlation (average 1 over the photon's directions), G the detector's Gaussian.
 */
struct GammaLine {
  double energy_MeV = 0.0;  ///< E_0, the transition's energy
  int multipole = 0;        ///< L
  double finalSpin = 0.0;   ///< the spin of the level C the gamma ray feeds
  double mixing = 0.0;      ///< the amplitude ratio of L + 1 to L
  double detector_deg = 0.0;
  double fwhm_MeV = 0.0;  ///< the detector's Gaussian FWHM (> 0)
};

/// The two-body kinematics of the primary: the particles' masses (u) and E_cm,exit - E_cm,entrance.
struct GammaRecoil {
  double ma = 0.0, mA = 0.0, mb = 0.0, mB = 0.0;
  double q_MeV = 0.0;
};

/// v/c of the centre of mass at the c.m. energy ecm of the entrance pair (non-relativistic).
double centre_of_mass_beta(const GammaRecoil &r, double ecm_MeV);
/// v/c of B* in the centre of mass; 0 at and below the threshold of the exit pair.
double recoil_beta(const GammaRecoil &r, double ecm_MeV);

/*!
 * K(M, M') of W = sum rho(M, M') K(M, M') for the photon emitted towards (theta_d, phi = 0), both helicities and every
 * substate of the final level summed, average over directions 1 for tr rho = 1.  Real; row-major, M = J, J-1, .., -J.
 * With b at the azimuth phi relative to the detector's, K takes the factor exp(-i (M - M') phi).
 */
std::vector<double> photon_kernel(double J, const GammaLine &line);

/// One channel-spin amplitude's share of an amplitude between the particles' projections: F(out, in) += coefficient
/// M_a, with out = r_b (2 J + 1) + r_M (r the row of a projection, m = j first).
struct ProductTerm {
  int amplitude, out, in;
  double coefficient;
};

/*!
 * What a data set of profiles needs of its reaction, detector and gamma ray, at every energy.  Immutable once built.
 *
 * sum F(M) F*(M') over in and m_b, for |M - M'| = q, is sin^q(theta) times a polynomial in cos(theta) of degree at most
 * 2 (orders - 1) - q, so its values at the 2 orders - 1 Gauss-Legendre nodes here determine it; `row` integrates that
 * interpolation against the detector's Gaussian on as many points as the Gaussian needs.
 */
class GammaProfileTable {
 public:
  /// `mu`: the orbital projection of each amplitude; `orders`: one more than the largest exit orbital momentum.
  GammaProfileTable(const GammaLine &line, const GammaRecoil &recoil, double J, int orders, std::vector<int> mu,
                    std::vector<ProductTerm> terms, int numOut, int numIn);

  const GammaLine &line() const { return line_; }
  const GammaRecoil &recoil() const { return recoil_; }
  int orders() const { return orders_; }
  int numAmplitudes() const { return (int)mu_.size(); }
  /// The doubles of a row: per node, one weight for each |M - M'| = 0 .. 2J.
  std::size_t rowLength() const { return (std::size_t)nodes_ * d_; }
  /// The row (1/MeV) of a point at E_gamma for a site at ecm; zero at and below the exit threshold.
  void row(double ecm_MeV, double eGamma_MeV, double *weights) const;

  /*!
   * sum_{in, m_b, M, M'} int F(M) F*(M') K(M, M') G / (4 pi) (1/MeV): the profile without the reaction's kinematic
   * factor, for the coefficients C(a, l') (`orders` per amplitude, at most the table's) of M_a(theta) = sum_l' C(a, l') Y_l'^{mu_a}(theta, 0).
   * With `bar`, scale x 2 dV/dC* is added at the same positions (the engine's cotangent of a complex number).
   */
  double value(const double *weights, const std::complex<double> *c, int orders, double scale = 0.0,
               std::complex<double> *bar = nullptr) const;

 private:
  GammaLine line_;
  GammaRecoil recoil_;
  int orders_, d_, nodes_, numOut_, numIn_;
  std::vector<int> mu_;
  std::vector<ProductTerm> terms_;
  std::vector<double> x_, w_;            // the interpolation's nodes and weights
  std::vector<double> kernel_;           // K(M, M')
  std::vector<double> y_;                // Y_l'^{mu_a}(x_j, 0) at [(j a) orders + l']
  std::vector<double> panelX_, panelW_;  // the rule of one panel of the fine integration
};

}  // namespace physics
}  // namespace azure2

#endif
