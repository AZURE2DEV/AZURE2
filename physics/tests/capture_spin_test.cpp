// The spin observables of radiative capture by Seyler and Weller's Legendre sums (ObservableCoupling.h,
// capture_ay_coefficients and capture_tensor_coefficients; SpinObservable.h, CaptureSpinWeightsOf), checked against
// things that do not use them:
//
//  1. the trace Re(c Tr(F A F^dagger))/Tr(F F^dagger) of the m-scheme capture amplitude (SpinObservableValue), for
//     random complex pathway amplitudes R_t, projectile spins 1/2, 1 and 3/2, target spins 0, 1/2 and 1, E1, M1, E2
//     and M2 pathways from l <= 2, at four angles, for every beam operator of the grammar (vectors, Cartesian
//     tensors, T_kq and iT_kq).  The amplitude is the one under which the engine's Seyler-Weller coefficients
//     reproduce its Blatt-Biedenharn cross section and the end-to-end substate check of tests/capture_ay_coupling
//     (verify.py):
//       F(m_f lambda; m_x m_a) = sum_t R_t l^ L^ (x m_x a m_a | s nu) (s nu l 0 | b nu) (c m_f L mu | b nu)
//                                d^L_{mu lambda}(theta) c_p,   c_p = 1 (electric), -lambda (magnetic),
//     the channel spin coupled light particle first; the photon helicity lambda = +-1 is the exit's first "particle"
//     (two states) and the residual nucleus its second;
//  2. the closed form of E1 capture from s-wave d + t to a 3/2- state (Balbes et al., Phys. Rev. C 49 (1994) 912,
//     p. 916): A_yy = [ (2/sqrt 10) |R_2| |R_4| cos delta + 0.8 |R_4|^2 ] / (2 |R_2|^2 + 4 |R_4|^2), independent of
//     the angle, A_y = 0; with AZURE2's light-first channel spin the cross term has the opposite sign of theirs, so the
//     check is on the sum and the difference of delta and delta + pi;
//  3. the weights of the named operators against the Madison relations of a spin-1 beam: iT_11 = (sqrt 3 / 2) A_y,
//     A_yy = -T_20/sqrt 2 - sqrt 3 T_22, A_xx = -T_20/sqrt 2 + sqrt 3 T_22, A_zz = sqrt 2 T_20, A_xz = -sqrt 3 T_21,
//     and the refusals (target and exit operators, rank 3).
// Y, d^L and P_k^M are computed here from their own formulas.
#include <cmath>
#include <complex>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "azure2/physics/AngularCoupling.h"
#include "azure2/physics/ObservableCoupling.h"
#include "azure2/physics/SpinObservable.h"

using namespace azure2::physics;
typedef std::complex<double> complex;

namespace {

int failures = 0;

void close(const std::string &what, double got, double want, double tol) {
  if (!(std::fabs(got - want) <= tol)) {
    failures++;
    std::printf("  FAIL  %s: %.12g, expected %.12g\n", what.c_str(), got, want);
  }
}

double Factorial(int n) { return std::tgamma(n + 1.0); }

/// Wigner d^j_{m1 m2}(theta), all doubled.
double SmallD(int two_j, int two_m1, int two_m2, double th) {
  const int jpm1 = (two_j + two_m1) / 2, jmm1 = (two_j - two_m1) / 2, jpm2 = (two_j + two_m2) / 2,
            jmm2 = (two_j - two_m2) / 2;
  double sum = 0.0;
  for (int k = 0; k <= two_j; k++) {
    const int a = jpm2 - k, c = jmm1 - k, d = (two_m1 - two_m2) / 2 + k;
    if (a < 0 || c < 0 || d < 0) continue;
    sum += ((k + (two_m1 - two_m2) / 2) % 2 == 0 ? 1.0 : -1.0) *
           std::pow(std::cos(th / 2), two_j / 2.0 * 2 + (two_m2 - two_m1) / 2.0 - 2 * k) *
           std::pow(std::sin(th / 2), (two_m1 - two_m2) / 2.0 + 2 * k) / (Factorial(a) * Factorial(k) * Factorial(c) * Factorial(d));
  }
  return std::sqrt(Factorial(jpm1) * Factorial(jmm1) * Factorial(jpm2) * Factorial(jmm2)) * sum;
}

/// P_k^M(x) without the Condon-Shortley phase (Seyler and Weller's Eq. (12)), M = 0, 1, 2.
double Plm(int k, int m, double x) {
  if (m > k) return 0.0;
  // P_m^m = (2m-1)!! (1-x^2)^(m/2), then the upward recurrence in k
  double pmm = 1.0;
  for (int i = 1; i <= m; i++) pmm *= (2.0 * i - 1.0) * std::sqrt(1.0 - x * x);
  if (k == m) return pmm;
  double p1 = x * (2.0 * m + 1.0) * pmm;
  if (k == m + 1) return p1;
  double p0 = pmm;
  for (int l = m + 2; l <= k; l++) {
    const double p = (x * (2.0 * l - 1.0) * p1 - (l + m - 1.0) * p0) / (l - m);
    p0 = p1, p1 = p;
  }
  return p1;
}

/// One capture pathway with its amplitude.
struct Path {
  CapturePathway t;
  complex R;
};

/// F (exit rows: photon helicity +1, -1 times the residual's m_f = c ... -c; entrance columns m_x = x ... -x times m_a).
std::vector<complex> Amplitude(const std::vector<Path> &paths, int two_x, int two_a, int two_c, double th) {
  const int nx = two_x + 1, na = two_a + 1, nc = two_c + 1;
  std::vector<complex> F((std::size_t)2 * nc * nx * na, complex(0.0, 0.0));
  for (const Path &p : paths) {
    const CapturePathway &t = p.t;
    for (int ix = 0; ix < nx; ix++)
      for (int ia = 0; ia < na; ia++) {
        const int tmx = two_x - 2 * ix, tma = two_a - 2 * ia, tnu = tmx + tma;
        if (std::abs(tnu) > t.two_s) continue;
        const double c1 = clebsch_gordan(two_x, tmx, two_a, tma, t.two_s, tnu);
        const double c2 = clebsch_gordan(t.two_s, tnu, 2 * t.l, 0, t.two_b, tnu);
        if (c1 == 0.0 || c2 == 0.0) continue;
        for (int ic = 0; ic < nc; ic++) {
          const int tmf = two_c - 2 * ic, tmu = tnu - tmf;
          if (std::abs(tmu) > 2 * t.L) continue;
          const double c3 = clebsch_gordan(two_c, tmf, 2 * t.L, tmu, t.two_b, tnu);
          if (c3 == 0.0) continue;
          for (int il = 0; il < 2; il++) {
            const int lam = il == 0 ? 1 : -1;
            const double cp = t.p == 1 ? 1.0 : -(double)lam;
            F[(std::size_t)(il * nc + ic) * nx * na + ix * na + ia] +=
                p.R * std::sqrt(2. * t.l + 1.) * std::sqrt(2. * t.L + 1.) * c1 * c2 * c3 * SmallD(2 * t.L, tmu, 2 * lam, th) * cp;
          }
        }
      }
  }
  return F;
}

/// The Legendre sums of Seyler and Weller at cos(theta) = xc: den = sum a_k P_k, and the numerators.
struct Sums {
  double den = 0.0, b = 0.0, c = 0.0, d = 0.0, e = 0.0;
};
Sums LegendreSums(const std::vector<Path> &paths, int two_x, int two_a, int two_c, double xc) {
  Sums s;
  for (const Path &p1 : paths)
    for (const Path &p2 : paths) {
      const complex prod = p1.R * std::conj(p2.R);
      for (int k = 0; k <= 8; k++) {
        const CaptureAyCoefficients ab = capture_ay_coefficients(p1.t, p2.t, k, two_x, two_a, two_c);
        const CaptureTensorCoefficients cde = capture_tensor_coefficients(p1.t, p2.t, k, two_x, two_a, two_c);
        s.den += ab.a * std::real(prod) * Plm(k, 0, xc);
        s.b += ab.b * std::real(complex(0.0, 1.0) * prod) * Plm(k, 1, xc);
        s.c += cde.c * std::real(prod) * Plm(k, 0, xc);
        s.d += cde.d * std::real(prod) * Plm(k, 1, xc);
        s.e += cde.e * std::real(prod) * Plm(k, 2, xc);
      }
    }
  return s;
}

double ByWeights(const CaptureSpinWeights &w, const Sums &s) {
  return w.constant + (w.vector * s.b + w.t20 * s.c + w.t21 * s.d + w.t22 * s.e) / s.den;
}

/// Every pathway with l <= 2, L <= 2 to a final state of spin c whose parity gives `parity` = (l + L + 1 - p) mod 2.
std::vector<CapturePathway> Pathways(int two_x, int two_a, int two_c, int parity) {
  std::vector<CapturePathway> out;
  for (int l = 0; l <= 2; l++)
    for (int two_s = std::abs(two_x - two_a); two_s <= two_x + two_a; two_s += 2)
      for (int two_b = std::abs(2 * l - two_s); two_b <= 2 * l + two_s; two_b += 2)
        for (int L = 1; L <= 2; L++)
          for (int p = 0; p <= 1; p++) {
            if (two_b < std::abs(2 * L - two_c) || two_b > 2 * L + two_c) continue;
            if ((l + L + 1 - p) % 2 != parity) continue;
            out.push_back(CapturePathway{l, L, two_b, two_s, p});
          }
  return out;
}

}  // namespace

int main() {
  // ---- 1. Seyler and Weller's sums with the operator weights against the m-scheme trace ----
  std::printf("capture spin observables vs the m-scheme trace\n");
  const char *const ops[] = {"b:y", "b:x", "b:z", "b:iT11", "b:T11", "b:T10", "b:T20", "b:T21", "b:T22", "b:iT21",
                             "b:iT22", "b:yy", "b:xx", "b:zz", "b:xz", "b:xy", "b:yz"};
  std::mt19937 rng(20261214);
  std::normal_distribution<double> gauss(0.0, 1.0);
  long cases = 0;
  double worst = 0.0;
  struct Spins {
    int two_x, two_a, two_c, parity;
  };
  for (const Spins sp : {Spins{1, 0, 1, 0}, Spins{1, 2, 3, 1}, Spins{2, 1, 3, 1}, Spins{2, 1, 3, 0}, Spins{2, 1, 1, 1},
                         Spins{2, 2, 2, 0}, Spins{2, 0, 2, 0}, Spins{3, 1, 2, 1}, Spins{3, 0, 3, 0}}) {
    const std::vector<CapturePathway> all = Pathways(sp.two_x, sp.two_a, sp.two_c, sp.parity);
    for (int trial = 0; trial < 4; trial++) {
      std::vector<Path> paths;
      for (const CapturePathway &t : all)
        if (std::uniform_real_distribution<double>(0.0, 1.0)(rng) < 0.5) paths.push_back(Path{t, complex(gauss(rng), gauss(rng))});
      if (paths.size() < 2) continue;
      for (double th : {0.3, 1.2, 2.2, 3.0}) {
        const std::vector<complex> F = Amplitude(paths, sp.two_x, sp.two_a, sp.two_c, th);
        const Sums s = LegendreSums(paths, sp.two_x, sp.two_a, sp.two_c, std::cos(th));
        for (const char *op : ops) {
          SpinObservable o;
          std::string error;
          if (!o.Parse(op, error)) {
            failures++;
            std::printf("  FAIL  parse %s: %s\n", op, error.c_str());
            continue;
          }
          if (!o.Check(sp.two_x / 2.0, sp.two_a / 2.0, 0.5, sp.two_c / 2.0, error)) continue;  // not for this spin
          CaptureSpinWeights w;
          if (!CaptureSpinWeightsOf(&o, sp.two_x / 2.0, w, error)) {
            failures++;
            std::printf("  FAIL  weights of %s for spin %d/2: %s\n", op, sp.two_x, error.c_str());
            continue;
          }
          const double trace = SpinObservableValue(o, sp.two_x / 2.0, sp.two_a / 2.0, 0.5, sp.two_c / 2.0, F);
          const double sums = ByWeights(w, s);
          worst = std::max(worst, std::fabs(trace - sums));
          cases++;
          close(std::string(op) + " 2x=" + std::to_string(sp.two_x) + " 2a=" + std::to_string(sp.two_a) +
                    " 2c=" + std::to_string(sp.two_c) + " theta=" + std::to_string(th),
                sums, trace, 1e-12);
        }
        // A_y without an operator: <S_y>/x
        CaptureSpinWeights w;
        std::string error;
        SpinObservable ay;
        ay.Parse("b:y", error);
        CaptureSpinWeightsOf(nullptr, sp.two_x / 2.0, w, error);
        close("A_y (no operator) 2x=" + std::to_string(sp.two_x), ByWeights(w, s),
              SpinObservableValue(ay, sp.two_x / 2.0, sp.two_a / 2.0, 0.5, sp.two_c / 2.0, F), 1e-12);
      }
    }
  }
  std::printf("  %ld cases, largest difference %.2g\n", cases, worst);
  if (cases < 1000) {
    failures++;
    std::printf("  FAIL  only %ld cases\n", cases);
  }

  // ---- 2. E1 from s-wave d + t to 3/2-: Balbes et al. (1994), p. 916 ----
  std::printf("E1 capture from s-wave d + t (Balbes 1994)\n");
  {
    SpinObservable yy, y;
    std::string error;
    yy.Parse("b:yy", error);
    y.Parse("b:y", error);
    const CapturePathway s2{0, 1, 1, 1, 1}, s4{0, 1, 3, 3, 1};  // 2S1/2 and 4S3/2 -> E1 -> 3/2-
    for (double r2 : {0.0, 1.0, 0.4}) {
      for (double r4 : {0.0, 1.0, 0.9}) {
        if (r2 == 0.0 && r4 == 0.0) continue;
        for (double delta : {0.0, 0.7, 2.0}) {
          double sum = 0.0, diff = 0.0, ay = 0.0;
          for (double th : {0.4, 1.5, 2.6}) {
            auto value = [&](const SpinObservable &o, double dl) {
              const std::vector<Path> paths = {Path{s2, std::polar(r2, dl)}, Path{s4, complex(r4, 0.0)}};
              return SpinObservableValue(o, 1.0, 0.5, 0.5, 1.5, Amplitude(paths, 2, 1, 3, th));
            };
            sum = value(yy, delta) + value(yy, delta + M_PI);
            diff = value(yy, delta) - value(yy, delta + M_PI);
            ay = std::max(ay, std::fabs(value(y, delta)));
            const double den = 2.0 * r2 * r2 + 4.0 * r4 * r4;
            close("A_yy(delta) + A_yy(delta + pi), |2s| " + std::to_string(r2) + " |4s| " + std::to_string(r4), sum,
                  2.0 * 0.8 * r4 * r4 / den, 1e-12);
            close("|A_yy(delta) - A_yy(delta + pi)|", std::fabs(diff),
                  std::fabs(2.0 * 2.0 / std::sqrt(10.0) * r2 * r4 * std::cos(delta) / den), 1e-12);
          }
          close("A_y = 0 for s-wave E1", ay, 0.0, 1e-14);
        }
      }
    }
    // and through the Legendre sums: pure 4S3/2 gives A_yy = 0.2 at every angle
    SpinObservable o;
    o.Parse("b:yy", error);
    CaptureSpinWeights w;
    CaptureSpinWeightsOf(&o, 1.0, w, error);
    for (double th : {0.1, 1.0, 2.0, 3.1})
      close("pure 4S3/2: A_yy = 0.2 by the Legendre sums", ByWeights(w, LegendreSums({Path{s4, 1.0}}, 2, 1, 3, std::cos(th))),
            0.2, 1e-13);
  }

  // ---- 3. the named weights for a spin-1 beam, and the refusals ----
  std::printf("weights for a spin-1 beam\n");
  {
    auto weights = [](const char *op, double x) {
      SpinObservable o;
      std::string error;
      o.Parse(op, error);
      CaptureSpinWeights w;
      if (!CaptureSpinWeightsOf(&o, x, w, error)) {
        failures++;
        std::printf("  FAIL  %s refused: %s\n", op, error.c_str());
      }
      return w;
    };
    const double r3 = std::sqrt(3.0), r2 = std::sqrt(2.0);
    // A_y = (x+1)/(3x) sum b P^1 / sum a P: 1 for spin 1/2, 2/3 for spin 1
    close("b:y, spin 1/2", weights("b:y", 0.5).vector, 1.0, 1e-14);
    close("b:y, spin 1", weights("b:y", 1.0).vector, 2.0 / 3.0, 1e-14);
    close("b:iT11 = (sqrt 3/2) A_y, spin 1", weights("b:iT11", 1.0).vector, r3 / 2.0 * 2.0 / 3.0, 1e-14);
    // T_2q: T20 = sum c P / D, T21 = sum d P^1 / (2D), T22 = sum e P^2 / (2D)
    close("b:T20", weights("b:T20", 1.0).t20, 1.0, 1e-14);
    close("b:T21", weights("b:T21", 1.0).t21, 0.5, 1e-14);
    close("b:T22", weights("b:T22", 1.0).t22, 0.5, 1e-14);
    const CaptureSpinWeights yy = weights("b:yy", 1.0), xx = weights("b:xx", 1.0), zz = weights("b:zz", 1.0),
                             xz = weights("b:xz", 1.0);
    close("A_yy: -T20/sqrt 2", yy.t20, -1.0 / r2, 1e-14);
    close("A_yy: -sqrt 3 T22", yy.t22, -r3 * 0.5, 1e-14);
    close("A_xx: -T20/sqrt 2", xx.t20, -1.0 / r2, 1e-14);
    close("A_xx: +sqrt 3 T22", xx.t22, r3 * 0.5, 1e-14);
    close("A_zz: sqrt 2 T20", zz.t20, r2, 1e-14);
    close("A_zz: no T22", zz.t22, 0.0, 1e-14);
    close("A_xz: -sqrt 3 T21", xz.t21, -r3 * 0.5, 1e-14);
    close("A_yy: no vector part", yy.vector, 0.0, 1e-14);
    // refusals
    for (const char *op : {"t:y", "e1:y", "b:y>e1:y", "b:y*t:y"}) {
      SpinObservable o;
      std::string error;
      o.Parse(op, error);
      CaptureSpinWeights w;
      if (CaptureSpinWeightsOf(&o, 1.0, w, error) || error.empty()) {
        failures++;
        std::printf("  FAIL  %s was not refused\n", op);
      }
    }
    SpinObservable t30;
    std::string error;
    t30.Parse("b:T30", error);
    CaptureSpinWeights w;
    if (CaptureSpinWeightsOf(&t30, 1.5, w, error) || error.find("rank 3") == std::string::npos) {
      failures++;
      std::printf("  FAIL  b:T30 for spin 3/2 was not refused for its rank (%s)\n", error.c_str());
    }
  }

  std::printf("%s\n", failures ? "FAILED" : "all checks passed");
  return failures ? 1 : 0;
}
