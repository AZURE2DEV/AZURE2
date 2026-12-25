// The Breit-Wigner cross sections of ENDF LRF=1 and LRF=2 (BreitWigner.h; ENDF-102 Appendix D.1.1-D.1.2).
#include "azure2/physics/BreitWigner.h"

namespace azure2 {
namespace physics {

double bw_primed_energy(double e_level, double gamma_sq, double shift_at_level, double shift_at_e) {
  return e_level + gamma_sq * (shift_at_level - shift_at_e);
}

double bw_denominator(double e, const BreitWignerLevel &level) {
  const double x = e - level.e_prime;
  return x * x + 0.25 * level.width_total * level.width_total;
}

double mlbw_elastic(double e, std::complex<double> exp_minus_i_phi, const std::vector<BreitWignerLevel> &levels) {
  // U = e^{-2i phi} (1 + sum), 1 - U = e^{-2i phi} (e^{2i phi} - 1 - sum): |1 - U| = |e^{2i phi} - 1 - sum|
  std::complex<double> sum(0.0, 0.0);
  for (const BreitWignerLevel &l : levels) {
    if (l.width_c == 0.0) continue;
    sum += std::complex<double>(0.0, l.width_c) / std::complex<double>(l.e_prime - e, -0.5 * l.width_total);
  }
  const std::complex<double> exp_2i_phi = std::conj(exp_minus_i_phi * exp_minus_i_phi);
  return std::norm(exp_2i_phi - 1.0 - sum);
}

double slbw_elastic(double e, std::complex<double> exp_minus_i_phi, const std::vector<BreitWignerLevel> &levels) {
  const double sin_phi = -std::imag(exp_minus_i_phi), cos_phi = std::real(exp_minus_i_phi);
  const double sin_sq = sin_phi * sin_phi, sin_2phi = 2.0 * sin_phi * cos_phi;
  double sum = 4.0 * sin_sq;
  for (const BreitWignerLevel &l : levels) {
    if (l.width_c == 0.0) continue;
    sum += (l.width_c * l.width_c - 2.0 * l.width_c * l.width_total * sin_sq +
            2.0 * (e - l.e_prime) * l.width_c * sin_2phi) /
           bw_denominator(e, l);
  }
  return sum;
}

double bw_reaction_term(double e, const BreitWignerLevel &level, double width_exit) {
  if (level.width_c == 0.0 || width_exit == 0.0) return 0.0;
  return level.width_c * width_exit / bw_denominator(e, level);
}

}  // namespace physics
}  // namespace azure2
