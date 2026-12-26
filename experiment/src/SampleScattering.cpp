// SAMMY's single- and multiple-scattering corrections to a capture yield, infinite slab (SampleScattering.h).
#include "azure2/experiment/SampleScattering.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace azure2 {
namespace experiment {
namespace scattering {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kEuler = 0.57721566490153286061;
/// The widest mu piece of a quadrature: a piece between two table nodes is cut further where it is wider.
constexpr double kMaxPiece = 1.0 / 32.0;
/// Pieces narrower than this take 2 Gauss points instead of 6 (between close table nodes the integrand is a ratio of
/// linear functions times a smooth kernel).
constexpr double kNarrowPiece = 1.0 / 256.0;
// 2-point Gauss-Legendre on [-1, 1]
constexpr double kG2 = 0.5773502691896257645;
// 6-point Gauss-Legendre on [-1, 1]
constexpr double kGx[6] = {-0.9324695142031521, -0.6612093864662645, -0.2386191860831969,
                           0.2386191860831969,  0.6612093864662645,  0.9324695142031521};
constexpr double kGw[6] = {0.1713244923791704, 0.3607615730481386, 0.4679139345726910,
                           0.4679139345726910, 0.3607615730481386, 0.1713244923791704};

/// (e^x - 1)/x, 1 at x = 0.
double Phi(double x) { return x == 0.0 ? 1.0 : std::expm1(x) / x; }

/// (1/2 - E_3(x)) / x for x > 0 (SAMMY Hmez3x), by the series of E_3 for x <= 1 (A&S 5.1.12, no cancellation).
double HalfMinusE3OverX(double x) {
  if (x > 1.0) return (0.5 - ExponentialIntegral3(x)) / x;
  // E_3 = 1/2 - x + x^2/2 (-ln x + psi(3)) - sum_{k>=3} (-x)^k / ((k - 2) k!), psi(3) = 3/2 - gamma, so
  double s = 1.0 - 0.5 * x * (-std::log(x) + 1.5 - kEuler);
  // (1/2 - E_3)/x = 1 - (x/2)(-ln x + psi(3)) + sum_{k>=3} (-1)^k x^(k-1) / ((k - 2) k!)
  double term = x * x / 6.0;  // x^(k-1) / k! at k = 3
  for (int k = 3; k < 40; k++) {
    if (k > 3) term *= x / k;
    const double add = ((k % 2) ? -1.0 : 1.0) * term / (k - 2);
    s += add;
    if (std::fabs(add) < 1e-18 * std::fabs(s)) break;
  }
  return s;
}

/// The c.m. Legendre coefficients and the interpolation of the table at E: interval k (e[k] <= E <= e[k+1]) and
/// fraction f; false outside the table.
bool Locate(const Table &t, double E, std::size_t &k, double &f) {
  const std::size_t n = t.size();
  if (n < 2 || !(E >= t.e.front()) || !(E <= t.e.back())) return false;
  k = static_cast<std::size_t>(std::upper_bound(t.e.begin(), t.e.end(), E) - t.e.begin());
  k = std::min<std::size_t>(k == 0 ? 0 : k - 1, n - 2);
  f = (E - t.e[k]) / (t.e[k + 1] - t.e[k]);
  return true;
}

double Lerp(const std::vector<double> &v, std::size_t k, double f) { return v[k] + f * (v[k + 1] - v[k]); }

void LegendreAt(const Table &t, std::size_t k, double f, std::vector<double> &B) {
  B.resize(t.numL);
  for (int L = 0; L < t.numL; L++)
    B[L] = t.legendre[k * t.numL + L] + f * (t.legendre[(k + 1) * t.numL + L] - t.legendre[k * t.numL + L]);
}

/*!
 * The quadrature over the lab cosine at energy E for E' in [lo, E]: the E' pieces between the table nodes (and at
 * E' = E eps(0), where the slab kernel changes form), each cut into mu pieces no wider than kMaxPiece, 6-point
 * Gauss-Legendre on each.  fn(mu, weight, k, f) for every node, E' = e[k] + f (e[k+1] - e[k]).
 */
template <class Fn>
void ForEachNode(const Table &t, double E, double lo, Fn fn) {
  std::vector<double> cuts;
  cuts.push_back(lo);
  const std::size_t first = static_cast<std::size_t>(std::upper_bound(t.e.begin(), t.e.end(), lo) - t.e.begin());
  for (std::size_t j = first; j < t.size() && t.e[j] < E; j++) cuts.push_back(t.e[j]);
  const double e0 = E * EnergyRatio(0.0, t.A);
  cuts.push_back(e0);
  cuts.push_back(E);
  std::sort(cuts.begin(), cuts.end());
  for (std::size_t c = 0; c + 1 < cuts.size(); c++) {
    const double a = std::max(cuts[c], lo), b = std::min(cuts[c + 1], E);
    if (!(b > a)) continue;
    std::size_t k;
    double f;
    if (!Locate(t, 0.5 * (a + b), k, f)) continue;
    const double ma = CosineOfRatio(a / E, t.A), mb = CosineOfRatio(b / E, t.A);
    const int pieces = std::max(1, static_cast<int>(std::ceil((mb - ma) / kMaxPiece)));
    const double h = (mb - ma) / pieces;
    const double span = t.e[k + 1] - t.e[k];
    for (int p = 0; p < pieces; p++) {
      const double mid = ma + (p + 0.5) * h, half = 0.5 * h;
      if (h < kNarrowPiece) {
        for (double x : {-kG2, kG2}) {
          const double mu = mid + half * x;
          fn(mu, half, k, (E * EnergyRatio(mu, t.A) - t.e[k]) / span);
        }
        continue;
      }
      for (int g = 0; g < 6; g++) {
        const double mu = mid + half * kGx[g];
        const double ep = E * EnergyRatio(mu, t.A);
        fn(mu, half * kGw[g], k, (ep - t.e[k]) / span);
      }
    }
  }
}

}  // namespace

double EnergyRatio(double mu, double A) {
  const double r = (mu + std::sqrt(A * A - 1.0 + mu * mu)) / (1.0 + A);
  return r * r;
}

double CosineOfRatio(double ratio, double A) {
  const double s = std::sqrt(ratio) * (1.0 + A);
  return std::max(-1.0, std::min(1.0, (s * s - A * A + 1.0) / (2.0 * s)));
}

double LowestRatio(double A) {
  const double r = (A - 1.0) / (A + 1.0);
  return r * r;
}

double LabElastic(const double *B, int K, double mu, double A) {
  const double sin2 = 1.0 - mu * mu;
  const double r = std::sqrt(A * A - sin2);
  const double x = (mu * r - sin2) / A;                  // cos alpha (c.m.)
  const double dadmu = (2.0 * mu + (mu * mu + A * A - sin2) / r) / A;  // d cos alpha / d mu
  double p0 = 1.0, p1 = x, sum = 0.0;
  for (int L = 0; L < K; L++) {
    double p;
    if (L == 0)
      p = p0;
    else if (L == 1)
      p = p1;
    else {
      p = ((2.0 * L - 1.0) * x * p1 - (L - 1.0) * p0) / L;
      p0 = p1;
      p1 = p;
    }
    sum += B[L] * p;
  }
  return sum * dadmu;
}

double SlabKernel(double n, double s, double sp, double mu) {
  if (mu == 0.0) return n * Phi(-n * s);
  const double d = s - sp / mu;
  // forward: (e^{-ns} - e^{-ns'/mu})/(s - s'/mu) = -n e^{-ns'/mu} phi(-nd) = -n e^{-ns} phi(nd), the form whose
  // argument is <= 0 (no overflow at mu -> 0+)
  if (mu > 0.0) return n * (Phi(-n * s) - (d >= 0.0 ? std::exp(-n * sp / mu) * Phi(-n * d) : std::exp(-n * s) * Phi(n * d)));
  return n * (Phi(-n * s) - Phi(-n * d));
}

double ExponentialIntegral3(double x) {
  if (x <= 0.0) return 0.5;
  if (x <= 1.0) return 0.5 - x * HalfMinusE3OverX(x);
  // continued fraction (modified Lentz), E_n(x) = e^{-x} / (x + n - 1 * n / (x + n + 2 - ...))
  const int n = 3;
  const double tiny = 1e-300;
  double b = x + n, c = 1.0 / tiny, d = 1.0 / b, h = d;
  for (int i = 1; i < 1000; i++) {
    const double a = -static_cast<double>(i) * (n - 1 + i);
    b += 2.0;
    d = 1.0 / (a * d + b);
    c = b + a / c;
    const double del = c * d;
    h *= del;
    if (std::fabs(del - 1.0) < 1e-16) break;
  }
  return h * std::exp(-x);
}

double InteractionProbability(double x, double F) {
  if (!(x > 0.0)) return 0.0;
  const double pEsc = HalfMinusE3OverX(x) * (0.5 + x) / (0.5 + x / F);
  return 1.0 - pEsc;
}

void SolveMultiple(Table &t, double n, double F) {
  // In the c.m. cosine, 2 pi dsigma/dOmega_lab dmu = 2 pi sum_L B_L(E) P_L(cos a) d cos a, and cos a is linear in E':
  // cos a = 1 + kappa (E' - E)/E, kappa = (A + 1)^2 / (2A).  So
  //   y(E) = 2 pi (kappa/E) sum_L B_L(E) sum_m d_Lm (kappa/E)^m int_{alpha E}^{E} (E' - E)^m g(E') dE',
  // d_Lm = P_L^(m)(1)/m! = (L + m)! / (2^m m!^2 (L - m)!), g = b (sigma_c + y)/sigma_t linear between the nodes, and
  // the integrals are differences of cumulative moments S_k(x) = int^x x'^k g dx' in x = (E' - O)/D (O, D the middle
  // and half width of the table): O(N K^2) instead of a quadrature over the window at every node.  The top interval
  // holds the unknown y_j linearly.
  const std::size_t N = t.size();
  t.y.assign(N, 0.0);
  t.yN = n;
  t.yF = F;
  if (N < 2) return;
  const int K = t.numL;
  const double A = t.A, alpha = LowestRatio(A), kappa = (A + 1.0) * (A + 1.0) / (2.0 * A);
  const double O = 0.5 * (t.e.front() + t.e.back()), D = 0.5 * (t.e.back() - t.e.front());
  auto X = [&](double E) { return (E - O) / D; };
  // d_Lm and binomial coefficients
  std::vector<double> d(K * K, 0.0), binom(K * K, 0.0);
  for (int L = 0; L < K; L++) {
    double c = 1.0;  // (L + m)! / ((L - m)! m!^2 2^m), built up in m
    for (int m = 0; m <= L; m++) {
      d[L * K + m] = c;
      c *= static_cast<double>((L + m + 1) * (L - m)) / (2.0 * (m + 1) * (m + 1));
    }
  }
  for (int m = 0; m < K; m++) {
    binom[m * K] = 1.0;
    for (int k = 1; k <= m; k++) binom[m * K + k] = binom[m * K + k - 1] * (m - k + 1) / k;
  }
  std::vector<double> b(N), g(N, 0.0);
  for (std::size_t k = 0; k < N; k++) b[k] = InteractionProbability(n * t.sigmaT[k], F);
  // cumulative moments at the nodes, S[k * K + q] = int_{x_0}^{x_k} x^q g dx (3-point Gauss on each interval)
  std::vector<double> S(N * K, 0.0);
  constexpr double g3x[3] = {-0.7745966692414834, 0.0, 0.7745966692414834}, g3w[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
  // int_{xa}^{xb} x^q (ga + (gb - ga)(x - xa)/(xb - xa)) dx = P_q + Q_q gb, for q < K
  auto pieceMoments = [&](double xa, double xb, double ga, double gb, double *P, double *Q) {
    for (int q = 0; q < K; q++) P[q] = Q[q] = 0.0;
    const double h = 0.5 * (xb - xa), mid = 0.5 * (xa + xb);
    for (int r = 0; r < 3; r++) {
      const double x = mid + h * g3x[r], f = (x - xa) / (xb - xa), w = h * g3w[r];
      double xq = 1.0;
      for (int q = 0; q < K; q++) {
        P[q] += w * xq * ga * (1.0 - f);
        Q[q] += w * xq * f;
        xq *= x;
      }
    }
    (void)gb;
  };
  std::vector<double> P(K), Q(K), Slow(K), M(K), Mq(K);
  g[0] = b[0] * t.sigmaC[0] / t.sigmaT[0];  // y_0 = 0: no window below the table
  for (std::size_t j = 1; j < N; j++) {
    const double E = t.e[j], xE = X(E), lo = alpha * E;
    // S at the window's lower edge (g there is known: the edge lies below node j - 1)
    std::fill(Slow.begin(), Slow.end(), 0.0);
    if (lo > t.e.front()) {
      std::size_t i = static_cast<std::size_t>(std::upper_bound(t.e.begin(), t.e.end(), lo) - t.e.begin()) - 1;
      if (i + 1 >= j) i = j - 1;  // not reached: the table's intervals are narrower than (1 - alpha) E / 4
      const double f = (lo - t.e[i]) / (t.e[i + 1] - t.e[i]);
      const double gl = g[i] + f * ((i + 1 < j ? g[i + 1] : g[i]) - g[i]);
      pieceMoments(X(t.e[i]), X(lo), g[i], gl, P.data(), Q.data());
      for (int q = 0; q < K; q++) Slow[q] = S[i * K + q] + P[q] + Q[q] * gl;
    }
    // the top interval: g_j = p + qy y_j
    const double p = b[j] * t.sigmaC[j] / t.sigmaT[j], qy = b[j] / t.sigmaT[j];
    pieceMoments(X(t.e[j - 1]), xE, g[j - 1], 0.0, P.data(), Q.data());
    // M_m = int_{x(lo)}^{xE} (x - xE)^m g dx = known_m + coef_m g_j
    for (int m = 0; m < K; m++) {
      double known = 0.0, coef = 0.0, pw = 1.0;  // pw = (-xE)^(m - q), q from m down
      for (int q = m; q >= 0; q--) {
        const double w = binom[m * K + q] * pw;
        known += w * (S[(j - 1) * K + q] + P[q] - Slow[q]);
        coef += w * Q[q];
        pw *= -xE;
      }
      M[m] = known;
      Mq[m] = coef;
    }
    const double *B = &t.legendre[j * K];
    double U = 0.0, V = 0.0;
    const double z = kappa * D / E;
    for (int L = 0; L < K; L++) {
      double zm = 1.0, u = 0.0, v = 0.0;
      for (int m = 0; m <= L; m++) {
        u += d[L * K + m] * zm * M[m];
        v += d[L * K + m] * zm * Mq[m];
        zm *= z;
      }
      U += B[L] * u;
      V += B[L] * v;
    }
    const double c = 2.0 * kPi * kappa * D / E;
    U *= c;
    V *= c;
    t.y[j] = (U + V * p) / (1.0 - V * qy);
    g[j] = p + qy * t.y[j];
    // the cumulative moments through node j
    pieceMoments(X(t.e[j - 1]), xE, g[j - 1], g[j], P.data(), Q.data());
    for (int q = 0; q < K; q++) S[j * K + q] = S[(j - 1) * K + q] + P[q] + Q[q] * g[j];
  }
}

Terms ScatteredYield(const Table &t, double E, double sigmaT, double n) {
  Terms out;
  const double lo = LowestRatio(t.A) * E;
  std::size_t k;
  double f;
  if (!(lo >= t.e.front()) || !Locate(t, E, k, f)) {
    out.y1 = out.y2 = kNaN;
    return out;
  }
  std::vector<double> B;
  LegendreAt(t, k, f, B);
  const bool multiple = !t.y.empty();
  double y1 = 0.0, y2 = 0.0;
  ForEachNode(t, E, lo, [&](double mu, double w, std::size_t kk, double ff) {
    const double st = Lerp(t.sigmaT, kk, ff);
    if (!(st > 0.0)) return;
    const double common = w * LabElastic(B.data(), t.numL, mu, t.A) * SlabKernel(n, sigmaT, st, mu) / st;
    y1 += common * Lerp(t.sigmaC, kk, ff);
    if (multiple) y2 += common * Lerp(t.y, kk, ff);
  });
  out.y1 = 2.0 * kPi * y1;
  out.y2 = 2.0 * kPi * y2;
  return out;
}

}  // namespace scattering
}  // namespace experiment
}  // namespace azure2
