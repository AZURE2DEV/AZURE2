#ifndef AZURE2_INFERENCE_EFFECTIVEVARIANCE_H
#define AZURE2_INFERENCE_EFFECTIVEVARIANCE_H

#include <algorithm>
#include <cmath>

namespace azure2 {
namespace inference {

/*!
 * The effective variance of a datum with an uncertainty on its x coordinate (an energy now; an angle could use the
 * same rule later): the objective divides the residual by sqrt(sigma_y^2 + V_x), where V_x is the variance of the
 * model prediction f over a Gaussian of width sigma_x in the point's x (J. Orear, Am. J. Phys. 50 (1982) 912; the
 * x scatter is point-to-point and uncorrelated).  docs/source/user_guide/x_errors.rst.
 *
 * V_x is taken with the three-point Gauss-Hermite rule of a unit Gaussian, nodes x and x +- sqrt(3) sigma_x with
 * weights 2/3, 1/6, 1/6 (exact for a polynomial of degree 5 in the mean, of degree 2 in the variance):
 *   fbar = sum_k w_k f_k,   V_x = sum_k w_k (f_k - fbar)^2.
 * For a linear f this is (f' sigma_x)^2 exactly; unlike the first-order term it does not vanish at a peak.  The
 * prediction compared with the datum stays f(x): the mean fbar is not used for the comparison (that would be a
 * resolution fold, which the engine has as a beam spread).
 *
 * The rule degrades where sigma_x is not small against the local structure of f.  Measured against dense quadrature
 * on a Breit-Wigner resonance (tests/reference/effective_variance_reference_test.cpp): sqrt(V_x) is within 1 % of the
 * exact value while sigma_x/Gamma <= 0.03, within 10 % while StructureRatio <= kCoarseRatio (0.3), and off by tens
 * of per cent once sigma_x/Gamma >= 0.3.  The engine says so (W_ENERGY_ERROR_COARSE) where StructureRatio exceeds
 * kCoarseRatio.
 */

/// The nodes in units of sigma_x: x + kNodeFactor * side * sigma_x, side = -1, 0, +1.
constexpr double kNodeFactor = 1.7320508075688772935;  // sqrt(3)
/// The weights of the centre node and of each outer node.
constexpr double kCentreWeight = 2.0 / 3.0;
constexpr double kOuterWeight = 1.0 / 6.0;
/// StructureRatio above which the three-point rule is doubtful (the warning W_ENERGY_ERROR_COARSE).
constexpr double kCoarseRatio = 0.3;

/// V_x from the prediction at the three nodes: fCentre = f(x), fLow = f(x - sqrt3 sigma), fHigh = f(x + sqrt3 sigma).
inline double ThreePointVariance(double fCentre, double fLow, double fHigh) {
  const double mean = kCentreWeight * fCentre + kOuterWeight * (fLow + fHigh);
  const double c = fCentre - mean, l = fLow - mean, h = fHigh - mean;
  return kCentreWeight * c * c + kOuterWeight * (l * l + h * h);
}

/// How far the outer nodes reach in units of the prediction: max |f(x +- sqrt3 sigma) - f(x)| / |f(x)| (infinite for
/// f(x) = 0 with a change).
inline double StructureRatio(double fCentre, double fLow, double fHigh) {
  const double change = std::max(std::fabs(fLow - fCentre), std::fabs(fHigh - fCentre));
  if (change == 0.0) return 0.0;
  return fCentre == 0.0 ? INFINITY : change / std::fabs(fCentre);
}

/// The error the objective divides by: sqrt(sigma_y^2 + V_x), V_x >= 0 in the units of sigma_y squared.
inline double EffectiveError(double sigmaY, double variance) { return std::sqrt(sigmaY * sigmaY + variance); }

}  // namespace inference
}  // namespace azure2

#endif
