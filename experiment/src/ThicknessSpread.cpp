// The transmission averaged over the distribution of a sample's areal density (azure2/experiment/ThicknessSpread.h).
#include "azure2/experiment/ThicknessSpread.h"

#include <cmath>
#include <limits>

namespace azure2 {
namespace experiment {
namespace node {
namespace {

const double kNaN = std::numeric_limits<double>::quiet_NaN();
const double kSqrtHalfPi = 1.2533141373155002512;   // sqrt(pi / 2)
const double kInvSqrt2Pi = 0.39894228040143267794;  // 1 / sqrt(2 pi)
const double kSqrt2 = 1.4142135623730950488;

/// M(z) = Phi(z) / phi(z) for z < 0 (the Mills ratio of -z) and M'(z) = 1 + z M(z).  Above z = -14 from the
/// complementary error function; below, the asymptotic series M = -(1/z) sum_k (-1)^k (2k - 1)!! / z^(2k), whose terms
/// fall below 1e-17 of the sum before they grow (z^2 >= 196), and M' from the same series without its cancellation.
void Mills(double z, double &m, double &dm) {
  if (z > -14.0) {
    const double x = -z / kSqrt2;
    m = kSqrtHalfPi * std::exp(x * x) * std::erfc(x);
    dm = 1.0 + z * m;
    return;
  }
  const double q = 1.0 / (z * z);
  double term = 1.0, sum = 1.0, tail = 0.0;  // sum = 1 - 1/z^2 + 3/z^4 - ...; tail = sum - 1
  for (int k = 1; k <= 60; k++) {
    term *= -(2.0 * k - 1.0) * q;
    sum += term;
    tail += term;
    if (std::fabs(term) < 1.0e-17) break;
  }
  m = -sum / z;
  dm = -tail;  // 1 + z M = 1 - sum
}

double Gaussian(double n, double d, double s, double *dTds, double *dTdn, double *dTdd) {
  const double a = n / d, z = a - d * s;
  const double cumA = 0.5 * std::erfc(-a / kSqrt2);
  const double lambda = kInvSqrt2Pi * std::exp(-0.5 * a * a) / cumA;  // phi(a) / Phi(a)
  double T, slope;  // slope = z T + lambda = -(dT/ds) / d
  if (z >= 0.0) {
    T = std::exp(-n * s + 0.5 * d * d * s * s) * (0.5 * std::erfc(-z / kSqrt2)) / cumA;
    slope = z * T + lambda;
  } else {
    double m, dm;
    Mills(z, m, dm);
    T = lambda * m;  // exp(-n s + (d s)^2 / 2) phi(z) = phi(a)
    slope = lambda * dm;
  }
  if (dTds) *dTds = -d * slope;
  if (dTdn) *dTdn = -s * T + (lambda / d) * (1.0 - T);
  if (dTdd) *dTdd = d * s * s * T - lambda * s - (lambda * a / d) * (1.0 - T);
  return T;
}

double Uniform(double n, double h, double s, double *dTds, double *dTdn, double *dTdh) {
  const double x = h * s;
  // T = e^{-n s} S(x), S = sinh(x) / x; D = e^{-n s} S'(x), S' = (cosh x - S) / x
  double T, D;
  if (std::fabs(x) < 0.1) {
    const double x2 = x * x, e = std::exp(-n * s);
    T = e * (1.0 + x2 / 6.0 * (1.0 + x2 / 20.0 * (1.0 + x2 / 42.0 * (1.0 + x2 / 72.0 * (1.0 + x2 / 110.0)))));
    D = e * x / 3.0 * (1.0 + x2 / 10.0 * (1.0 + x2 / 28.0 * (1.0 + x2 / 54.0 * (1.0 + x2 / 88.0))));
  } else {
    const double lo = std::exp(-(n - h) * s), hi = std::exp(-(n + h) * s);  // the thinnest and the thickest part
    T = (lo - hi) / (2.0 * x);
    D = (0.5 * (lo + hi) - T) / x;
  }
  if (dTds) *dTds = -n * T + h * D;
  if (dTdn) *dTdn = -s * T;
  if (dTdh) *dTdh = s * D;
  return T;
}

}  // namespace

double SpreadTransmission(const ThicknessSpread &spread, double n, double s, double *dTds, double *dTdn, double *dTdw) {
  const double w = spread.Width(n);
  const bool uniform = spread.shape == ThicknessSpread::Shape::Uniform;
  if (!(n > 0.0) || !(w > 0.0) || (uniform && w > n)) {
    if (dTds) *dTds = kNaN;
    if (dTdn) *dTdn = kNaN;
    if (dTdw) *dTdw = kNaN;
    return kNaN;
  }
  double dn = 0.0, dw = 0.0;
  const double T = uniform ? Uniform(n, w, s, dTds, &dn, &dw) : Gaussian(n, w, s, dTds, &dn, &dw);
  // a relative width w = value n moves with n
  if (dTdn) *dTdn = spread.relative ? dn + spread.value * dw : dn;
  if (dTdw) *dTdw = spread.relative ? n * dw : dw;
  return T;
}

}  // namespace node
}  // namespace experiment
}  // namespace azure2
