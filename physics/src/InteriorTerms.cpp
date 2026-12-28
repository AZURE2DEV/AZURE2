// Absorption and a depth slope inside the channel radius (InteriorTerms.h).
#include "azure2/physics/InteriorTerms.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "azure2/physics/Constants.h"

namespace azure2 {
namespace physics {

namespace {

constexpr double kCoulombE2_MeV_fm = kFineStructure * kHbarC_MeV_fm;

using complex = std::complex<double>;

/// The Numerov step of HybridPotential.cpp with a complex g.
inline complex NumerovNext(complex g_next, complex g_cur, complex g_prev, complex u_cur, complex u_prev, double dr2) {
  const complex denom = 1.0 + (dr2 / 12.0) * g_next;
  if (!(std::abs(denom) > 1e-20)) return u_cur;
  return ((2.0 - (5.0 * dr2 / 6.0) * g_cur) * u_cur - (1.0 + (dr2 / 12.0) * g_prev) * u_prev) / denom;
}

}  // namespace

const InteriorTerms *InteriorTermsOf(const HybridPotential &p, int l, int two_j) {
  const PartialWave *w = FindWave(p, l, two_j);
  return (w && w->interior_terms) ? &*w->interior_terms : nullptr;
}

double AbsorptionStrength(const InteriorTerms &t, double E_MeV) {
  if (!t.onset_MeV) return t.absorption_MeV;
  const double x = E_MeV - *t.onset_MeV;
  if (!(x > 0.0)) return 0.0;
  if (!(t.rise_MeV > 0.0)) return t.absorption_MeV;
  return t.absorption_MeV * x * x / (x * x + t.rise_MeV * t.rise_MeV);
}

double DepthChange(const InteriorTerms &t, double E_MeV) {
  return t.depth_slope == 0.0 ? 0.0 : t.depth_slope * (E_MeV - t.depth_reference_MeV);
}

double AbsorptionFormFactor(const HybridPotential &q, const InteriorTerms &t, double r) {
  if (q.central.shape == FormShape::Gaussian) {
    if (t.shape == AbsorptionShape::Surface)
      throw std::invalid_argument("AbsorptionFormFactor: the surface form belongs to a Woods-Saxon central term");
    const double x = r / t.width_fm.value_or(q.central.width_fm);
    return std::exp(-x * x);
  }
  const double R = t.radius_fm.value_or(q.central.radius_fm), a = t.diffuseness_fm.value_or(q.central.diffuseness_fm);
  const double x = (r - R) / a;
  if (t.shape == AbsorptionShape::Volume) return 1.0 / (1.0 + std::exp(x));
  const double e = std::exp(-std::fabs(x));  // 4 e^x/(1 + e^x)^2, symmetric in x: no overflow
  return 4.0 * e / ((1.0 + e) * (1.0 + e));
}

std::complex<double> InteriorRFunctionWithTerms(const HybridPotential &q, int z1, int z2, double mu_MeV, int l,
                                                double two_l_dot_i, double a_fm, double E_MeV, double boundary,
                                                const InteriorTerms &t) {
  if (!(a_fm > 0.0) || !(q.step_fm > 0.0))
    throw std::invalid_argument("InteriorRFunctionWithTerms: a and the step must be positive");
  HybridPotential real = q;
  real.central_depth_MeV = q.central_depth_MeV + DepthChange(t, E_MeV);
  const double W = AbsorptionStrength(t, E_MeV);
  // The grid of IntegrateOutward: a on node n_a; two nodes beyond it for the five-point difference.
  const int n_a = std::max(2, static_cast<int>(std::lround(a_fm / q.step_fm)));
  const double dr = a_fm / n_a;
  const int npts = n_a + 3;
  const double dr2 = dr * dr;
  const double k2 = 2.0 * mu_MeV / (kHbarC_MeV_fm * kHbarC_MeV_fm);
  std::vector<complex> g(npts, 0.0);
  for (int i = 1; i < npts; ++i) {
    const double r = i * dr;
    // E - V with V = V_real - i W f_I: the imaginary part of g is + k2 W f_I
    g[i] = k2 * complex(E_MeV - RadialPotential(real, z1, z2, mu_MeV, l, two_l_dot_i, r),
                        W != 0.0 ? W * AbsorptionFormFactor(q, t, r) : 0.0);
  }
  std::vector<complex> u(npts);
  u[0] = 0.0;
  u[1] = std::pow(dr, l + 1);
  // the limit of (dr2/12) g u at the origin, as IntegrateOutward (the absorptive term is finite there: no part of it)
  double origin = 0.0;
  if (l == 1) origin = -(dr2 / 12.0) * 2.0 * u[1].real() / dr2;
  if (l == 0 && !(q.coulomb_radius_fm > 0.0))
    origin = -(dr2 / 12.0) * k2 * z1 * z2 * kCoulombE2_MeV_fm * u[1].real() / dr;
  const double kRescale = 1e250;
  for (int i = 1; i + 1 < npts; ++i) {
    if (i == 1)
      u[2] = NumerovNext(g[2], g[1], 0.0, u[1], complex(origin, 0.0), dr2);
    else
      u[i + 1] = NumerovNext(g[i + 1], g[i], g[i - 1], u[i], u[i - 1], dr2);
    if (std::abs(u[i + 1]) > kRescale)
      for (int j = 0; j <= i + 1; ++j) u[j] /= kRescale;
  }
  const complex du_dr = (u[n_a - 2] - 8.0 * u[n_a - 1] + 8.0 * u[n_a + 1] - u[n_a + 2]) / (12.0 * dr);
  return u[n_a] / (a_fm * du_dr - boundary * u[n_a]);
}

std::complex<double> InteriorTermsDeltaR(const HybridPotential &q, int z1, int z2, double mu_MeV, int l,
                                         double two_l_dot_i, double a_fm, double E_MeV, double boundary,
                                         const InteriorTerms &t) {
  if (AbsorptionStrength(t, E_MeV) == 0.0 && DepthChange(t, E_MeV) == 0.0) return complex(0.0, 0.0);
  return InteriorRFunctionWithTerms(q, z1, z2, mu_MeV, l, two_l_dot_i, a_fm, E_MeV, boundary, t) -
         InteriorRFunction(q, z1, z2, mu_MeV, l, two_l_dot_i, a_fm, E_MeV, boundary);
}

InteriorFoldedRow FoldInteriorTerms(std::complex<double> delta_r, std::complex<double> lo_background, double sqrt_p,
                                    std::complex<double> exp_hard_sphere) {
  if (delta_r == complex(0.0, 0.0)) return {lo_background, sqrt_p, exp_hard_sphere, complex(1.0, 0.0)};
  const complex d = 1.0 - delta_r * lo_background;
  const complex dbar = 1.0 - delta_r * std::conj(lo_background);
  InteriorFoldedRow out;
  out.lo_background = lo_background / d;
  const complex s = std::sqrt(dbar / d);
  out.exp_hard_sphere = exp_hard_sphere * s;
  // p = sqrt(P)/(D s): |p| in the row's square root of the penetrability, its phase beside it.  A closed channel
  // (sqrt(P) = 0) and the one energy of complete absorption (Dbar = 0, where the level term of this channel is
  // finite but cannot be written as (e^{-i phi} s) p) keep the phase 1 and p = 0.
  const complex ds = d * s;
  if (sqrt_p == 0.0 || std::abs(ds) == 0.0) {
    out.sqrt_p = 0.0;
    return out;
  }
  const complex p = sqrt_p / ds;
  out.sqrt_p = std::abs(p);
  out.outer_phase = p / out.sqrt_p;
  return out;
}

}  // namespace physics
}  // namespace azure2
