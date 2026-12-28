// Coupling coefficients of the observables (ObservableCoupling.h; docs/upgrade/cnuc_split.md section 9).  The
// expressions and the order of their factors are those of CNuc::CalcAngularDists and of the capture-A_y build (now
// BuildPathwayTable) before step 5, with AngCoeff's Clebsch-Gordan and Racah coefficients replaced by AngularCoupling's.
#include "azure2/physics/ObservableCoupling.h"

#include <cmath>
#include <cstdlib>

#include "azure2/physics/AngularCoupling.h"

namespace azure2 {
namespace physics {

namespace {

// (-1)^(twice/2) for an even argument (an integer exponent passed doubled).
double PhaseOfTwice(int twice) { return ((std::abs(twice) / 2) % 2 == 0) ? 1.0 : -1.0; }

// x^ = (2x + 1)^(1/2) for x passed doubled.
double HatOfTwice(int two_x) { return std::sqrt((double)two_x + 1.0); }

}  // namespace

double z_bar(int l1, int two_j1, int l2, int two_j2, int two_s, int k) {
  return std::sqrt(2. * l1 + 1.) * std::sqrt(2. * l2 + 1.) * HatOfTwice(two_j1) * HatOfTwice(two_j2) *
         clebsch_gordan(2 * l1, 0, 2 * l2, 0, 2 * k, 0) * racah_w(2 * l1, two_j1, 2 * l2, two_j2, two_s, 2 * k);
}

double z_bar_photon(int L1, int two_j1, int L2, int two_j2, int two_jf, int k) {
  return std::sqrt(2. * L1 + 1.) * std::sqrt(2. * L2 + 1.) * HatOfTwice(two_j1) * HatOfTwice(two_j2) *
         clebsch_gordan(2 * L1, 2, 2 * L2, -2, 2 * k, 0) * racah_w(2 * L1, two_j1, 2 * L2, two_j2, two_jf, 2 * k);
}

double particle_interference(int l1, int l1p, int two_j1, int l2, int l2p, int two_j2, int two_s, int two_sp, int k) {
  const double z1 = z_bar(l1, two_j1, l2, two_j2, two_s, k);
  const double z2 = z_bar(l1p, two_j1, l2p, two_j2, two_sp, k);
  return PhaseOfTwice(two_sp - two_s) / 4. * z1 * z2;
}

double photon_interference(int l1, int L1, int two_j1, int l2, int L2, int two_j2, int two_s, int two_jf, int k) {
  const double z1 = z_bar(l1, two_j1, l2, two_j2, two_s, k);
  const double z2 = z_bar_photon(L1, two_j1, L2, two_j2, two_jf, k);
  return PhaseOfTwice(2 + two_s - two_jf) / 4. * z1 * z2;
}

double upos_interference(int l1, int l1p, int two_j1, int l2, int two_j2, int two_s, int two_sp, int two_sp2,
                         int two_jb, int two_jB, int k) {
  return PhaseOfTwice(two_sp - two_sp2) * PhaseOfTwice(2 * k + two_sp2 - two_sp) * (two_j1 + 1.) * (two_j2 + 1.) *
         std::pow((2. * l1 + 1.) * (two_jB + 1.) * (two_sp + 1.) * (two_sp2 + 1.), 0.5) *
         clebsch_gordan(2 * k, 0, 2 * l1, 0, 2 * l2, 0) * racah_w(2 * k, two_jB, two_sp2, two_jb, two_jB, two_sp) *
         racah_w(2 * k, two_sp, two_j2, 2 * l1p, two_sp2, two_j1) * racah_w(2 * k, two_j1, 2 * l2, two_s, two_j2, 2 * l1);
}

double secondary_particle_rk(int two_J, int l, int lp, int two_s, int k) {
  return HatOfTwice(two_J) * std::sqrt(2. * l + 1.) * std::sqrt(2. * lp + 1.) *
         PhaseOfTwice(two_J - two_s + 2 * (l - lp + k)) * clebsch_gordan(2 * lp, 0, 2 * l, 0, 2 * k, 0) *
         racah_w(2 * l, 2 * lp, two_J, two_J, 2 * k, two_s);
}

double gamma_deorientation_uk(int two_J1, int two_J2, int L, int k) {
  return PhaseOfTwice(two_J1 + two_J2 + 2 * (L + k)) * HatOfTwice(two_J1) * HatOfTwice(two_J2) *
         racah_w(two_J1, two_J1, two_J2, two_J2, 2 * k, 2 * L);
}

std::vector<std::complex<double>> statistical_tensors(int two_J, const std::vector<std::complex<double>> &rho) {
  const int d = two_J + 1;
  std::complex<double> trace(0.0, 0.0);
  for (int i = 0; i < d; i++) trace += rho[(std::size_t)i * d + i];
  if (std::abs(trace) == 0.0) return {};
  std::vector<std::complex<double>> t((std::size_t)d * d, std::complex<double>(0.0, 0.0));
  for (int k = 0; k <= two_J; k++)
    for (int i = 0; i < d; i++)
      for (int j = 0; j < d; j++) {
        const int two_M = two_J - 2 * i, two_Mp = two_J - 2 * j, q = (two_M - two_Mp) / 2;
        if (q < -k || q > k) continue;
        const double c = clebsch_gordan(two_J, two_M, two_J, -two_Mp, 2 * k, 2 * q);
        if (c == 0.0) continue;
        t[(std::size_t)(k * k + q + k)] += PhaseOfTwice(two_J - two_Mp) * c * rho[(std::size_t)i * d + j];
      }
  for (std::complex<double> &x : t) x *= HatOfTwice(two_J) / trace;
  return t;
}

CaptureAyCoefficients capture_ay_coefficients(const CapturePathway &t1, const CapturePathway &t2, int k, int two_x,
                                              int two_a, int two_c) {
  CaptureAyCoefficients out;
  // Eq. (15): the empty bracket, [ ] = 1/2 [1 + (-1)^(L + p + L' + p' + k)].
  if ((t1.L + t1.p + t2.L + t2.p + k) % 2 != 0) return out;
  // Both coefficients carry (l 0, l' 0 | k 0) and (L 1, L' -1 | k 0).
  const double cgL = clebsch_gordan(2 * t1.l, 0, 2 * t2.l, 0, 2 * k, 0);
  if (std::fabs(cgL) < 1.e-12) return out;
  const double cgG = clebsch_gordan(2 * t1.L, 2, 2 * t2.L, -2, 2 * k, 0);
  if (std::fabs(cgG) < 1.e-12) return out;
  const double wG = racah_w(2 * t1.L, t1.two_b, 2 * t2.L, t2.two_b, two_c, 2 * k);
  if (std::fabs(wG) < 1.e-12) return out;

  const double common = cgL * cgG * wG * std::sqrt(2. * t1.l + 1.) * std::sqrt(2. * t2.l + 1.) *
                        std::sqrt(2. * t1.L + 1.) * std::sqrt(2. * t2.L + 1.) * (t1.two_b + 1.) * (t2.two_b + 1.);

  // Eq. (20). Only the channel-spin diagonal contributes.
  if (t1.two_s == t2.two_s) {
    const double wL = racah_w(2 * t1.l, t1.two_b, 2 * t2.l, t2.two_b, t1.two_s, 2 * k);
    out.a = PhaseOfTwice(t1.two_s - two_c + 2) * common * wL;
  }

  // Eq. (21). Channel-spin off-diagonal terms are kept; the prefactor is 3 sqrt(x) x^ k^ / [(x+1) k (k+1)]^(1/2).
  if (k >= 1) {
    const double wS = racah_w(two_x, t1.two_s, two_x, t2.two_s, two_a, 2);
    if (std::fabs(wS) >= 1.e-12) {
      const double x9j = wigner_9j(2 * t1.l, t1.two_s, t1.two_b, 2 * t2.l, t2.two_s, t2.two_b, 2 * k, 2, 2 * k);
      if (std::fabs(x9j) >= 1.e-14) {
        const double x = two_x / 2.0;
        const double prefactor =
            3.0 * std::sqrt(x) * HatOfTwice(two_x) * std::sqrt(2. * k + 1.) / std::sqrt((x + 1.0) * (double)k * ((double)k + 1.0));
        out.b = prefactor * common * HatOfTwice(t1.two_s) * HatOfTwice(t2.two_s) * wS * x9j *
                PhaseOfTwice(two_a - two_x + two_c - t1.two_b - t1.two_s + 2 * t1.l) *
                PhaseOfTwice(t1.two_s - t2.two_s);
      }
    }
  }
  return out;
}

CaptureTensorCoefficients capture_tensor_coefficients(const CapturePathway &t1, const CapturePathway &t2, int k,
                                                      int two_x, int two_a, int two_c) {
  CaptureTensorCoefficients out;
  if (two_x < 2) return out;  // no rank-2 polarization below spin 1
  if ((t1.L + t1.p + t2.L + t2.p + k) % 2 != 0) return out;
  const double cgG = clebsch_gordan(2 * t1.L, 2, 2 * t2.L, -2, 2 * k, 0);
  if (std::fabs(cgG) < 1.e-12) return out;
  const double wG = racah_w(2 * t1.L, t1.two_b, 2 * t2.L, t2.two_b, two_c, 2 * k);
  if (std::fabs(wG) < 1.e-12) return out;
  const double wS = racah_w(two_x, t1.two_s, two_x, t2.two_s, two_a, 4);
  if (std::fabs(wS) < 1.e-12) return out;
  // Eq. (22) without the k_l-dependent factors: 2^ x^ s^ s'^ l^ l'^ L^ L'^ b^2 b'^2 (-1)^(a-x+c-b-s+l+1) W(x s x s'; a 2)
  // (L 1 L' -1 | k 0) W(L b L' b'; c k), times the light-first (-1)^(s - s').
  const double common = std::sqrt(5.0) * HatOfTwice(two_x) * HatOfTwice(t1.two_s) * HatOfTwice(t2.two_s) *
                        std::sqrt(2. * t1.l + 1.) * std::sqrt(2. * t2.l + 1.) * std::sqrt(2. * t1.L + 1.) *
                        std::sqrt(2. * t2.L + 1.) * (t1.two_b + 1.) * (t2.two_b + 1.) *
                        PhaseOfTwice(two_a - two_x + two_c - t1.two_b - t1.two_s + 2 * t1.l + 2) * wS * cgG * wG *
                        PhaseOfTwice(t1.two_s - t2.two_s);
  // Eqs. (23)-(25): parity leaves k_l = k, k +- 2.
  for (int kl = k - 2; kl <= k + 2; kl += 2) {
    if (kl < 0) continue;
    const double cgl = clebsch_gordan(2 * t1.l, 0, 2 * t2.l, 0, 2 * kl, 0);
    if (std::fabs(cgl) < 1.e-12) continue;
    const double x9j = wigner_9j(2 * t1.l, t1.two_s, t1.two_b, 2 * t2.l, t2.two_s, t2.two_b, 2 * kl, 4, 2 * k);
    if (std::fabs(x9j) < 1.e-14) continue;
    const double F = common * std::sqrt(2. * kl + 1.) * cgl * x9j;
    out.c += clebsch_gordan(2 * kl, 0, 4, 0, 2 * k, 0) * F;
    if (k >= 1) out.d += -2.0 / std::sqrt(k * (k + 1.0)) * clebsch_gordan(2 * kl, 0, 4, 2, 2 * k, 2) * F;
    if (k >= 2)
      out.e += 2.0 / std::sqrt((k - 1.0) * k * (k + 1.0) * (k + 2.0)) * clebsch_gordan(2 * kl, 0, 4, 4, 2 * k, 4) * F;
  }
  return out;
}

}  // namespace physics
}  // namespace azure2
