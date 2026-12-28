// interior_terms (docs/upgrade/potential_background.md section 15): absorption and a depth slope inside the channel
// radius of a partial wave, and their fold into a channel's row.
//
//  1. W(E): no onset, a step, and the rise W0 x^2/(x^2 + rise^2); the depth change V1 (E - E0); the surface form
//     (1 at r = R, symmetric about it).
//  2. Without terms that act (W(E) = 0 and V1 (E - E0) = 0) Delta R is exactly 0, and the fold returns the row it
//     was given, bit for bit.
//  3. A constant complex well over the whole interior (Woods-Saxon forms with R = a + 4 fm, diffuseness 0.05 fm),
//     neutral, l = 0: R_t = tan(K a)/(K a) at B = 0 with K^2 = 2 mu (E + V0 + i W)/hbar^2; to 2e-6 relative.
//  4. A complex Woods-Saxon with the Coulomb sphere, l = 0-2: against a fourth-order Runge-Kutta integration written
//     here (step a/40000, started from the series u = r^(l+1)), compared in the logarithmic derivative
//     l = B + 1/R_t, the quantity the Numerov grid computes, to 2e-6 max(1, |l|) (as parts 1-3 of
//     potential_background_test; R_t itself is 2.6e-6 off next to one of its poles, R = 3.5 at l = 0, a = 4.7 fm,
//     E = 2 MeV, where the real routine InteriorRFunction gives the same digits).  Volume and surface absorption,
//     with a depth slope.
//  5. The fold on top of the real background.  Neutral pair, l = 0 (P = rho, S = 0, phi = rho), the real well as the
//     background (fold_external_r), then Delta R (FoldInteriorTerms): the row's elastic factor (e^{-i phi})^2 equals
//     U = e^{-2 i rho} (1 - R_t Lbar)/(1 - R_t L) of the whole complex well, L = -B + i rho, to 1e-12; |U| < 1 for
//     W > 0 and |U| = 1 for W = 0 with a depth slope alone.
//  6. With a level on top: U from the row, e^2 (1 + 2 i p^2 g^2/(E_l - E - g^2 L')), equals
//     Omega^2 (1 - R Lbar)/(1 - R L) with R = g^2/(E_l - E) + R_t; to 1e-12.  The phase of p is not 0 there, and
//     Im L' is not |p|^2 (the two readings of the penetrability separate).
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <string>

#include "azure2/physics/Constants.h"
#include "azure2/physics/ExternalR.h"
#include "azure2/physics/HybridPotential.h"
#include "azure2/physics/InteriorTerms.h"

using namespace azure2::physics;

namespace {

using complex = std::complex<double>;

int failures = 0;

void Check(bool ok, const std::string &what) {
  if (!ok) {
    std::printf("FAIL: %s\n", what.c_str());
    ++failures;
  }
}

const double kM1 = 3.0160293, kM2 = 4.0026032;
const double kMu_MeV = kM1 * kM2 / (kM1 + kM2) * kAtomicMassUnit_MeV;
const double kK2 = 2.0 * kMu_MeV / (kHbarC_MeV_fm * kHbarC_MeV_fm);

// R_t = u/(a u' - B u) of the regular solution of u'' = k2 (V - E) u by RK4 from r0 = a/n with u = r^(l+1).
complex RungeKuttaR(const HybridPotential &q, const InteriorTerms &t, int z1, int z2, int l, double a, double E,
                    double B, int n) {
  HybridPotential real = q;
  real.central_depth_MeV += DepthChange(t, E);
  const double W = AbsorptionStrength(t, E);
  auto g = [&](double r) {
    return kK2 * complex(E - RadialPotential(real, z1, z2, kMu_MeV, l, 0.0, r), W * AbsorptionFormFactor(q, t, r));
  };
  const double h = a / n;
  double r = h;
  complex u = std::pow(r, l + 1), v = (l + 1) * std::pow(r, l);
  for (int i = 1; i < n; ++i) {
    const complex g1 = g(r), g2 = g(r + 0.5 * h), g3 = g(r + h);
    const complex k1u = v, k1v = -g1 * u;
    const complex k2u = v + 0.5 * h * k1v, k2v = -g2 * (u + 0.5 * h * k1u);
    const complex k3u = v + 0.5 * h * k2v, k3v = -g2 * (u + 0.5 * h * k2u);
    const complex k4u = v + h * k3v, k4v = -g3 * (u + h * k3u);
    u += h / 6.0 * (k1u + 2.0 * k2u + 2.0 * k3u + k4u);
    v += h / 6.0 * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);
    r += h;
    if (std::abs(u) > 1e200) u /= 1e200, v /= 1e200;
  }
  return u / (a * v - B * u);
}

double Rel(complex x, complex ref) { return std::abs(x - ref) / std::abs(ref); }

}  // namespace

int main() {
  // 1. the strength, the depth change, the forms
  {
    InteriorTerms t;
    t.absorption_MeV = 3.0;
    Check(AbsorptionStrength(t, -5.0) == 3.0 && AbsorptionStrength(t, 7.0) == 3.0, "no onset: W0 at every energy");
    t.onset_MeV = 4.0;
    Check(AbsorptionStrength(t, 4.0) == 0.0 && AbsorptionStrength(t, 3.0) == 0.0 && AbsorptionStrength(t, 4.001) == 3.0,
          "a step at the onset");
    t.rise_MeV = 2.0;
    Check(AbsorptionStrength(t, 4.0) == 0.0 && std::fabs(AbsorptionStrength(t, 6.0) - 1.5) < 1e-15 &&
              std::fabs(AbsorptionStrength(t, 4.0 + 2e4) - 3.0) < 1e-7,
          "the rise: half of W0 one rise above the onset, W0 far above");
    t.depth_slope = -0.5;
    t.depth_reference_MeV = 2.0;
    Check(DepthChange(t, 2.0) == 0.0 && std::fabs(DepthChange(t, 6.0) + 2.0) < 1e-15, "V1 (E - E0)");
    const HybridPotential q = WoodsSaxonPotential(40.0, 2.5, 0.6);
    t.shape = AbsorptionShape::Surface;
    Check(std::fabs(AbsorptionFormFactor(q, t, 2.5) - 1.0) < 1e-15 &&
              std::fabs(AbsorptionFormFactor(q, t, 2.0) - AbsorptionFormFactor(q, t, 3.0)) < 1e-15 &&
              AbsorptionFormFactor(q, t, 6.0) < 0.02,
          "surface form: 1 at R, symmetric, small away from it");
    t.shape = AbsorptionShape::Volume;
    t.radius_fm = 3.0;
    Check(std::fabs(AbsorptionFormFactor(q, t, 3.0) - 0.5) < 1e-15, "volume form with its own radius");
  }

  // 2. nothing that acts: exactly zero, and the row unchanged
  {
    const HybridPotential q = WoodsSaxonPotential(40.0, 2.5, 0.6);
    InteriorTerms t;
    t.absorption_MeV = 3.0;
    t.onset_MeV = 4.0;
    const complex zero(0.0, 0.0);
    Check(InteriorTermsDeltaR(q, 2, 2, kMu_MeV, 1, 0.0, 4.5, 3.9, 0.3, t) == zero, "below the onset: Delta R = 0");
    Check(InteriorTermsDeltaR(q, 2, 2, kMu_MeV, 1, 0.0, 4.5, 4.5, 0.3, t) != zero, "above the onset: Delta R != 0");
    const complex lo(0.37, 1.21), e(0.6, -0.8);
    const InteriorFoldedRow f = FoldInteriorTerms(complex(0.0, 0.0), lo, 1.1, e);
    Check(f.lo_background == lo && f.sqrt_p == 1.1 && f.exp_hard_sphere == e && f.outer_phase == complex(1.0, 0.0),
          "Delta R = 0: the row as given");
  }

  // 3. a constant complex well, neutral, l = 0
  {
    const double a = 4.0, V0 = 40.0, W = 3.0;
    HybridPotential q = WoodsSaxonPotential(V0, a + 4.0, 0.05);
    q.coulomb_radius_fm = 0.0;
    InteriorTerms t;
    t.absorption_MeV = W;
    for (double E : {0.5, 2.0, 6.0}) {
      const complex K = std::sqrt(kK2 * complex(E + V0, W));
      const complex exact = std::tan(K * a) / (K * a);
      const complex R = InteriorRFunctionWithTerms(q, 0, 0, kMu_MeV, 0, 0.0, a, E, 0.0, t);
      Check(Rel(R, exact) < 2e-6,
            "constant complex well, E = " + std::to_string(E) + ": " + std::to_string(Rel(R, exact)));
      Check(R.imag() > 0.0, "absorption: Im R > 0");
    }
  }

  // 4. a complex Woods-Saxon with the Coulomb sphere against Runge-Kutta
  {
    HybridPotential q = WoodsSaxonPotential(62.0, 3.1, 0.6);
    q.coulomb_radius_fm = 3.095;
    for (int form = 0; form < 2; ++form) {
      InteriorTerms t;
      t.absorption_MeV = 4.0;
      t.shape = form ? AbsorptionShape::Surface : AbsorptionShape::Volume;
      t.radius_fm = 2.6;
      t.diffuseness_fm = 0.5;
      t.onset_MeV = 4.0;
      t.rise_MeV = 2.0;
      t.depth_slope = -0.4;
      t.depth_reference_MeV = 3.0;
      for (int l = 0; l <= 2; ++l)
        for (double a : {4.7, 5.2})
          for (double E : {2.0, 5.0, 8.0}) {
            const double B = -0.7;
            const complex R = InteriorRFunctionWithTerms(q, 2, 2, kMu_MeV, l, 0.0, a, E, B, t);
            const complex ref = RungeKuttaR(q, t, 2, 2, l, a, E, B, 40000);
            const complex ell = B + 1.0 / R, ellRef = B + 1.0 / ref;
            const double off = std::abs(ell - ellRef) / std::max(1.0, std::abs(ellRef));
            Check(off < 2e-6, "complex Woods-Saxon form " + std::to_string(form) + " l " + std::to_string(l) + " a " +
                                  std::to_string(a) + " E " + std::to_string(E) + ": " + std::to_string(off));
            // Delta R is the difference from the real, energy-independent potential
            const complex dR = InteriorTermsDeltaR(q, 2, 2, kMu_MeV, l, 0.0, a, E, B, t);
            const double Rpot = InteriorRFunction(q, 2, 2, kMu_MeV, l, 0.0, a, E, B);
            Check(std::abs(dR - (R - Rpot)) < 1e-14 * std::abs(R), "Delta R = R_t - R_pot");
            if (E > 4.0) Check(dR.imag() > 0.0, "above the onset: Im Delta R > 0");
            else Check(dR.imag() == 0.0, "below the onset: a real Delta R (the depth slope alone)");
          }
    }
  }

  // 5 and 6. the fold: neutral pair, l = 0, free exterior (P = rho, S = 0, phi = rho)
  {
    const double a = 4.0, B = -0.4;
    HybridPotential q = WoodsSaxonPotential(35.0, 2.4, 0.5);
    q.coulomb_radius_fm = 0.0;
    for (int kind = 0; kind < 2; ++kind) {
      InteriorTerms t;
      if (kind == 0) t.absorption_MeV = 2.5;
      t.depth_slope = 0.3;
      t.depth_reference_MeV = 1.0;
      for (double E : {0.7, 3.0, 9.0}) {
        const double rho = std::sqrt(kK2 * E) * a;
        const complex L(-B, rho), Lbar(-B, -rho), omega2 = std::exp(complex(0.0, -2.0 * rho));
        const double R0 = InteriorRFunction(q, 0, 0, kMu_MeV, 0, 0.0, a, E, B);
        const complex Rt = InteriorRFunctionWithTerms(q, 0, 0, kMu_MeV, 0, 0.0, a, E, B, t);
        // the row: the real background first (as the dressed channel functions), then Delta R
        const FoldedRow real = fold_external_r(R0, L, std::sqrt(rho), std::exp(complex(0.0, -rho)));
        const InteriorFoldedRow row = FoldInteriorTerms(Rt - R0, real.lo, real.sqrt_p, real.exp_hard_sphere);
        const complex U0 = omega2 * (1.0 - Rt * Lbar) / (1.0 - Rt * L);
        Check(std::abs(row.exp_hard_sphere * row.exp_hard_sphere - U0) < 1e-12,
              "the elastic factor is U of the whole well");
        if (kind == 0) Check(std::abs(U0) < 1.0 - 1e-4, "absorption: |U0| < 1 (" + std::to_string(std::abs(U0)) + ")");
        else Check(std::fabs(std::abs(U0) - 1.0) < 1e-12, "a depth slope alone keeps |U0| = 1");
        Check(std::fabs(std::abs(row.outer_phase) - 1.0) < 1e-14, "the outer phase has modulus 1");
        // a level on top
        const double El = 4.0, g2 = 0.8;
        const complex R = g2 / (El - E) + Rt;
        const complex U = omega2 * (1.0 - R * Lbar) / (1.0 - R * L);
        const complex p = row.sqrt_p * row.outer_phase;
        const complex fromRow = row.exp_hard_sphere * row.exp_hard_sphere *
                                (1.0 + complex(0.0, 2.0) * p * p * g2 / (El - E - g2 * row.lo_background));
        Check(std::abs(fromRow - U) < 1e-12, "a level on top: U from the row, E = " + std::to_string(E) + ": " +
                                                 std::to_string(std::abs(fromRow - U)));
        if (kind == 0) {
          Check(std::fabs(row.outer_phase.imag()) > 1e-4, "absorption: the outer factor has a phase");
          Check(std::fabs(row.lo_background.imag() - row.sqrt_p * row.sqrt_p) > 1e-4,
                "Im L' is not |p|^2 with absorption");
        } else {
          Check(std::fabs(row.lo_background.imag() - row.sqrt_p * row.sqrt_p) < 1e-12,
                "Im L' = p^2 without absorption");
        }
      }
    }
  }

  if (failures) {
    std::printf("%d check(s) failed\n", failures);
    return 1;
  }
  std::printf("interior_terms: all checks passed\n");
  return 0;
}
