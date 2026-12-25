// The external R-function of a channel and its fold into the channel's row (ExternalR.h).
#include "azure2/physics/ExternalR.h"

#include <cmath>
#include <limits>

namespace azure2 {
namespace physics {

double external_r(const ExternalR &x, double e_MeV) {
  const double e = x.energy_factor * e_MeV;
  double r = x.r_con + e * (x.r_lin + e * x.r_q);
  if (x.s_con == 0.0 && x.s_lin == 0.0) return r;
  if (!(e > x.e_down && e < x.e_up)) return std::numeric_limits<double>::quiet_NaN();
  return r - x.s_lin * (x.e_up - x.e_down) - (x.s_con + x.s_lin * e) * std::log((x.e_up - e) / (e - x.e_down));
}

FoldedRow fold_external_r(double r_ext, std::complex<double> lo, double sqrt_p, std::complex<double> exp_hard_sphere) {
  if (r_ext == 0.0) return {lo, sqrt_p, exp_hard_sphere};
  const std::complex<double> d = 1.0 - r_ext * lo;
  const double m = std::abs(d);
  return {lo / d, sqrt_p / m, exp_hard_sphere * std::conj(d) / m};
}

}  // namespace physics
}  // namespace azure2
