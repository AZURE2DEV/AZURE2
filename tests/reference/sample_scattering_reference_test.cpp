// Reference checks for the pieces of the single- and multiple-scattering yield (SampleScattering.h, after SAMMY's
// section III.D), against mpmath values and closed-form identities:
//   * E_3(x) on both sides of the series / continued-fraction switch at x = 1 (mpmath expint(3, x));
//   * the interaction probability 1 - p_esc of Eq. (III D.13)-(III D.14) for F = 1 and F > 1 (mpmath);
//   * the slab kernel G(mu) of Eqs. (III D.7)-(III D.8) against the printed forms evaluated in mpmath, its limit
//     d = s - s'/mu -> 0, and finite (no overflow) at mu -> 0+, where it tends to (1 - e^{-ns})/s;
//   * E'/E = 1 at mu = 1 and ((A-1)/(A+1))^2 at mu = -1, and CosineOfRatio its inverse;
//   * the lab distribution integrates to the elastic cross section: 2 pi int dmu dsigma/dOmega_lab = 4 pi B_0, for
//     any B_L (the Jacobian d cos(alpha)/d mu of SAMMY's Xsect);
//   * the disk's edge term Q(mu) (III D.9-D.12) against its definition integrated over the beam spot, the azimuth and
//     the depth in mpmath; the chord distribution P(l) at its ends and at the closed form of a beam as wide as the
//     sample; Q = 0 at cosines that reach no side, a beam wider than the sample = the sample's radius.
// The values: tests/reference/sample_scattering_reference.py.  It needs no model and runs in milliseconds.

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "azure2/experiment/SampleScattering.h"

namespace sc = azure2::experiment::scattering;

namespace {

int failures = 0;

void check(const char *what, double got, double want, double relTol) {
  const bool ok = std::isfinite(got) && std::fabs(got - want) <= relTol * std::fabs(want);
  std::printf("%-64s %s  (%.17g vs %.17g)\n", what, ok ? "PASS" : "FAIL", got, want);
  if (!ok) failures++;
}

}  // namespace

int main() {
  const double e3[][2] = {{1e-08, 0.49999999000000095}, {0.0001, 0.49990005066579019}, {0.01, 0.49027656418466509},
                          {0.3, 0.30004182656401435},   {0.999, 0.10984057245784717},  {1.0, 0.10969196719776014},
                          {1.001, 0.10954358132166883}, {2.5, 0.016295369376668829},   {10, 3.5487625530843821e-06},
                          {40, 9.8952937946572367e-20}};
  char what[128];
  for (const auto &v : e3) {
    std::snprintf(what, sizeof what, "E_3(%g)", v[0]);
    check(what, sc::ExponentialIntegral3(v[0]), v[1], 2e-14);
  }
  const double b[][3] = {{1e-06, 1, 7.3691476131980161e-06}, {0.3, 1.25, 0.27943000563608777},
                         {1.0, 1, 0.60969196719776009},      {2.5, 1, 0.80651814775066755},
                         {2.5, 1.5, 0.73210205073169354},    {30, 1.25, 0.97925170068027223}};
  for (const auto &v : b) {
    std::snprintf(what, sizeof what, "1 - p_esc(n sigma_t = %g, F = %g)", v[0], v[1]);
    // 1 - p_esc cancels at small x: an absolute 2e-16 (b is in [0, 1])
    check(what, sc::InteractionProbability(v[0], v[1]), v[2], std::max(2e-13, 2e-16 / v[2]));
  }
  const double g[][5] = {{0.03, 10, 5, 0.7, 0.0027133437185432154},
                         {0.03, 10, 30, 0.2, 0.020705969187946243},
                         {0.03, 10, 5, -0.4, 0.0041029077366081758},
                         {0.5, 2, 7, 0.001, 0.31600771018861845},
                         {0.03, 10, 5, 0.5, 0.0036936313113766772}};  // d = 0: (1 - e^{-ns})/s - n e^{-ns}
  for (const auto &v : g) {
    std::snprintf(what, sizeof what, "G(n %g, s %g, s' %g, mu %g)", v[0], v[1], v[2], v[3]);
    check(what, sc::SlabKernel(v[0], v[1], v[2], v[3]), v[4], 1e-12);
  }
  check("G at mu = 1e-300 (forward, no overflow)", sc::SlabKernel(0.03, 10, 5, 1e-300), 0.025918177931828212, 1e-14);
  check("G at mu = -1e-300 (backward)", sc::SlabKernel(0.03, 10, 5, -1e-300), 0.025918177931828212, 1e-14);

  const double A = 57.935 / 1.00866491595;
  check("E'/E at mu = 1", sc::EnergyRatio(1.0, A), 1.0, 1e-15);
  check("E'/E at mu = -1", sc::EnergyRatio(-1.0, A), sc::LowestRatio(A), 1e-14);
  for (double mu : {-0.9, -0.3, 0.0, 0.4, 0.95}) {
    std::snprintf(what, sizeof what, "CosineOfRatio(EnergyRatio(%g))", mu);
    check(what, sc::CosineOfRatio(sc::EnergyRatio(mu, A), A) + 2.0, mu + 2.0, 1e-14);
  }
  // 2 pi int_{-1}^{1} dsigma/dOmega_lab dmu = 4 pi B_0 (Gauss-Legendre on 400 pieces, 3 points each)
  const double B[5] = {0.7, -0.3, 0.25, 0.1, -0.05};
  for (double a : {1.5, 2.0, 11.9, A}) {
    const double x3[3] = {-0.7745966692414834, 0.0, 0.7745966692414834}, w3[3] = {5.0 / 9, 8.0 / 9, 5.0 / 9};
    double s = 0.0;
    const int pieces = 400;
    for (int p = 0; p < pieces; p++) {
      const double mid = -1.0 + (p + 0.5) * 2.0 / pieces, half = 1.0 / pieces;
      for (int q = 0; q < 3; q++) s += half * w3[q] * sc::LabElastic(B, 5, mid + half * x3[q], a);
    }
    std::snprintf(what, sizeof what, "2 pi int dsigma/dOmega_lab dmu = 4 pi B_0 (A = %g)", a);
    check(what, 2.0 * M_PI * s, 4.0 * M_PI * B[0], 1e-11);
  }
  // the disk: n, s, s', mu, thickness, sample radius, beam radius, Q (mpmath, 30 digits)
  const double q[][8] = {{0.0382, 10, 12, 0.5, 0.58, 2.1, 1.8, -0.00026875087885106869},
                         {0.0382, 0.5, 0.3, 0.1, 0.58, 2.1, 1.0, -0.00087133598977657688},
                         {0.03, 10, 5, 0.05, 0.5, 2.0, 1.5, -0.0084593995184506134},
                         {0.03, 10, 5, -0.05, 0.5, 2.0, 1.5, -0.0076344161269322917}};
  for (const auto &v : q) {
    sc::Disk d;
    d.thickness = v[4];
    d.sample = v[5];
    d.beam = v[6];
    std::snprintf(what, sizeof what, "Q(n %g, s %g, s' %g, mu %g; disk %g x %g, beam %g)", v[0], v[1], v[2], v[3], v[4],
                  v[5], v[6]);
    check(what, sc::EdgeCorrection(v[0], v[1], v[2], v[3], d), v[7], 1e-9);
  }
  sc::Disk full;
  full.thickness = 0.58;
  full.sample = 2.1;
  full.beam = 2.1;
  check("P(l = R) with the beam as wide as the sample", sc::RimDistanceProbability(2.1, full), 0.6089977810442293, 1e-13);
  check("P(l = 2R) = 1", sc::RimDistanceProbability(4.2, full), 1.0, 0.0);
  sc::Disk spot = full;
  spot.beam = 1.0;
  check("P(l = R_s - R_0) = 0 + 1 (a beam spot clear of the rim)", sc::RimDistanceProbability(1.1, spot) + 1.0, 1.0, 0.0);
  check("edge-free cosine D / sqrt(D^2 + (R_s - R_0)^2)", sc::EdgeFreeCosine(spot), 0.58 / std::sqrt(0.58 * 0.58 + 1.21),
        1e-15);
  check("Q = 0 + 1 above the edge-free cosine", sc::EdgeCorrection(0.0382, 10, 12, 0.5, spot) + 1.0, 1.0, 0.0);
  sc::Disk wide = full;
  wide.beam = 5.0;
  check("Q with a beam wider than the sample = Q with beam = sample", sc::EdgeCorrection(0.0382, 10, 12, -0.4, wide),
        sc::EdgeCorrection(0.0382, 10, 12, -0.4, full), 0.0);
  std::printf("%s\n", failures ? "FAILED" : "all reference checks passed");
  return failures ? 1 : 0;
}
