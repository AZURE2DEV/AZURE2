// Reference test of the effective variance of a datum with an energy uncertainty (inference/EffectiveVariance.h,
// the rule the engine applies: src/EffectiveVariance.cpp).  The three-point Gauss-Hermite variance V_3 against the
// variance of f(E + sigma z), z ~ N(0, 1), by dense quadrature (a 2001-point trapezoid over |z| <= 8, which is exact to
// rounding for these smooth integrands), for
//   (a) a linear model: V_3 equals (f' sigma)^2 exactly (the first-order term);
//   (b) a smooth S-factor-like curve, sigma(E) = S0 exp(-2 pi eta(E)) / E with eta ~ E^-1/2 (12C(p,g)-like numbers):
//       sqrt(V_3) within 1 % at sigma_E/E <= 1 %;
//   (c) a Breit-Wigner of width Gamma with sigma_E comparable to Gamma: where the rule holds and where it degrades.
//       sqrt(V_3) within 2 % for sigma_E/Gamma <= 0.03 everywhere on the line, within 10 % wherever
//       StructureRatio <= kCoarseRatio (the bound of the warning W_ENERGY_ERROR_COARSE), and wrong by more than
//       25 % somewhere for sigma_E = Gamma (the warning is raised there: StructureRatio > kCoarseRatio).
// Shown to fail: with kNodeFactor replaced by 1 (nodes at +-sigma) case (a) fails by a factor 3 and (c) by tens of
// per cent; with the weights swapped (1/6 centre) every case fails.
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>

#include "azure2/inference/EffectiveVariance.h"

using namespace azure2::inference;

namespace {
int failures = 0;
void check(const std::string &name, bool ok, double value) {
  std::printf("  %s  %s  (%.6g)\n", ok ? "ok  " : "FAIL", name.c_str(), value);
  if (!ok) failures++;
}

double DenseVariance(const std::function<double(double)> &f, double E, double s) {
  const int n = 2001;
  const double zmax = 8.0, h = 2.0 * zmax / (n - 1);
  double m0 = 0.0, m1 = 0.0, m2 = 0.0;
  for (int k = 0; k < n; k++) {
    const double z = -zmax + k * h, w = std::exp(-0.5 * z * z) * ((k == 0 || k == n - 1) ? 0.5 : 1.0);
    const double v = f(E + s * z);
    m0 += w;
    m1 += w * v;
  }
  const double mean = m1 / m0;
  for (int k = 0; k < n; k++) {
    const double z = -zmax + k * h, w = std::exp(-0.5 * z * z) * ((k == 0 || k == n - 1) ? 0.5 : 1.0);
    const double d = f(E + s * z) - mean;
    m2 += w * d * d;
  }
  return m2 / m0;
}
double ThreePoint(const std::function<double(double)> &f, double E, double s, double *ratio = nullptr) {
  const double c = f(E), l = f(E - kNodeFactor * s), h = f(E + kNodeFactor * s);
  if (ratio) *ratio = StructureRatio(c, l, h);
  return ThreePointVariance(c, l, h);
}
}  // namespace

int main() {
  // (a) linear
  {
    auto f = [](double E) { return 2.5 + 40.0 * E; };
    const double s = 0.004, E = 0.8;
    const double v3 = ThreePoint(f, E, s), exact = 40.0 * 40.0 * s * s;
    check("(a) linear: V_3 = (f' sigma)^2", std::fabs(v3 / exact - 1.0) < 1e-12, v3 / exact - 1.0);
    check("(a) linear: dense quadrature agrees", std::fabs(DenseVariance(f, E, s) / exact - 1.0) < 1e-9,
          DenseVariance(f, E, s) / exact - 1.0);
  }
  // (b) a sub-barrier cross section, 2 pi eta = b / sqrt(E), b = 3.0 MeV^1/2 (E in MeV, c.m.)
  {
    auto f = [](double E) { return 1.0e-3 * std::exp(-3.0 / std::sqrt(E)) / E; };
    double worst = 0.0;
    for (double E : {0.1, 0.2, 0.5, 1.0})
      for (double rel : {0.001, 0.003, 0.01}) {
        const double s = rel * E;
        worst = std::fmax(worst, std::fabs(std::sqrt(ThreePoint(f, E, s) / DenseVariance(f, E, s)) - 1.0));
      }
    check("(b) S-factor-like curve, sigma_E/E <= 1 %: sqrt(V_3) within 1 %", worst < 0.01, worst);
  }
  // (c) a Breit-Wigner on a small background, Gamma = 1 (energies in units of Gamma)
  {
    auto f = [](double E) { return 0.25 / (E * E + 0.25) + 0.01; };
    double worstFine = 0.0, worstBelow = 0.0, worstWide = 0.0, ratioWide = 0.0;
    for (double sG : {0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0})
      for (double E : {0.0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0}) {
        double ratio = 0.0;
        const double err = std::fabs(std::sqrt(ThreePoint(f, E, sG, &ratio) / DenseVariance(f, E, sG)) - 1.0);
        if (sG <= 0.03) worstFine = std::fmax(worstFine, err);
        if (ratio <= kCoarseRatio) worstBelow = std::fmax(worstBelow, err);
        if (sG == 1.0 && err > worstWide) {
          worstWide = err;
          ratioWide = ratio;
        }
        std::printf("    sigma/Gamma %5.2f  E/Gamma %5.2f  sqrt(V3/V)-1 %+8.4f  ratio %7.3f\n", sG, E,
                    std::sqrt(ThreePoint(f, E, sG) / DenseVariance(f, E, sG)) - 1.0, ratio);
      }
    check("(c) resonance, sigma_E/Gamma <= 0.03: sqrt(V_3) within 2 %", worstFine < 0.02, worstFine);
    check("(c) resonance, StructureRatio <= kCoarseRatio: sqrt(V_3) within 10 %", worstBelow < 0.10, worstBelow);
    check("(c) resonance, sigma_E = Gamma: the rule fails (> 25 %) somewhere", worstWide > 0.25, worstWide);
    check("(c) ... and the warning would be raised there", ratioWide > kCoarseRatio, ratioWide);
  }
  std::printf("%s\n", failures ? "FAILED" : "passed");
  return failures ? 1 : 0;
}
