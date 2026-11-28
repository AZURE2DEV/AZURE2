// inference_effective_variance: the three-point effective variance (azure2/inference/EffectiveVariance.h) by hand.
// A linear f gives (f' sigma)^2 exactly; a parabola f = a + b x + c x^2 gives b^2 sigma^2 + 2 c^2 sigma^4 (the exact
// Gaussian variance, which the rule reproduces for degree 2); a constant gives 0; the structure ratio and the
// effective error by hand.  The comparison with dense quadrature on curved models is the reference test
// tests/reference/effective_variance_reference_test.cpp.
#include "azure2/inference/EffectiveVariance.h"

#include <cmath>

#include "check.h"

using namespace azure2::inference;

int main() {
  const double s = 0.013, x0 = 1.7;
  auto at = [&](double (*f)(double), int side) { return f(x0 + side * kNodeFactor * s); };
  // linear: f = 3 - 2 x
  auto lin = [](double x) { return 3.0 - 2.0 * x; };
  const double vLin = ThreePointVariance(at(lin, 0), at(lin, -1), at(lin, 1));
  check("linear f: V = (f' sigma)^2", std::fabs(vLin - 4.0 * s * s) < 1e-14 * 4.0 * s * s + 1e-18);
  // parabola: f = 1 + 0.5 x + 7 x^2 about x0: local slope b = 0.5 + 14 x0, curvature c = 7
  auto par = [](double x) { return 1.0 + 0.5 * x + 7.0 * x * x; };
  const double b = 0.5 + 14.0 * x0, c = 7.0;
  const double exact = b * b * s * s + 2.0 * c * c * s * s * s * s;
  const double vPar = ThreePointVariance(at(par, 0), at(par, -1), at(par, 1));
  check("parabola: V = b^2 s^2 + 2 c^2 s^4", std::fabs(vPar - exact) < 1e-12 * exact);
  check("constant: V = 0", ThreePointVariance(2.0, 2.0, 2.0) == 0.0);
  check("weights sum to 1", std::fabs(kCentreWeight + 2.0 * kOuterWeight - 1.0) < 1e-16);
  check("structure ratio by hand", std::fabs(StructureRatio(2.0, 1.5, 2.2) - 0.25) < 1e-15);
  check("structure ratio of a flat f is 0", StructureRatio(0.0, 0.0, 0.0) == 0.0);
  check("effective error sqrt(3^2 + 16) = 5", std::fabs(EffectiveError(3.0, 16.0) - 5.0) < 1e-15);
  check("effective error with V = 0 is sigma_y bit for bit", EffectiveError(0.123, 0.0) == std::sqrt(0.123 * 0.123));
  return result();
}
