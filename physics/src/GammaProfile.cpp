// The Doppler-broadened profile of a recoiling nucleus' gamma ray (GammaProfile.h).
#include "azure2/physics/GammaProfile.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "azure2/physics/AngularCoupling.h"
#include "azure2/physics/Constants.h"

namespace azure2 {
namespace physics {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kFwhmPerSigma = 2.3548200450309493;  // 2 sqrt(2 ln 2)
constexpr int kPanelPoints = 16;

double Factorial(int n) {
  double f = 1.0;
  for (int i = 2; i <= n; i++) f *= i;
  return f;
}

/// Wigner's d^j_{m n}(beta) of integer j, d^1_{1 0} = -sin(beta) / sqrt(2) (Rose, Edmonds).
double WignerD(int j, int m, int n, double beta) {
  const double c = std::cos(0.5 * beta), s = std::sin(0.5 * beta);
  const double pre = std::sqrt(Factorial(j + m) * Factorial(j - m) * Factorial(j + n) * Factorial(j - n));
  double total = 0.0;
  for (int k = std::max(0, n - m); k <= std::min(j + n, j - m); k++)
    total += ((m - n + k) % 2 == 0 ? 1.0 : -1.0) * std::pow(c, 2 * j - m + n - 2 * k) * std::pow(s, m - n + 2 * k) /
             (Factorial(j + n - k) * Factorial(k) * Factorial(m - n + k) * Factorial(j - m - k));
  return pre * total;
}

/// Gauss-Legendre nodes and weights on [-1, 1] (Newton on P_n).
void GaussLegendre(int n, std::vector<double> &x, std::vector<double> &w) {
  x.assign(n, 0.0);
  w.assign(n, 0.0);
  for (int i = 0; i < n; i++) {
    double z = std::cos(kPi * (i + 0.75) / (n + 0.5)), dp = 1.0;
    for (int it = 0; it < 100; it++) {
      double p0 = 1.0, p1 = z;
      for (int k = 2; k <= n; k++) {
        const double p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
        p0 = p1;
        p1 = p2;
      }
      dp = n * (z * p1 - p0) / (z * z - 1.0);
      const double dz = p1 / dp;
      z -= dz;
      if (std::fabs(dz) < 1e-15) break;
    }
    x[n - 1 - i] = z;
    w[n - 1 - i] = 2.0 / ((1.0 - z * z) * dp * dp);
  }
}

/// Y_l^m(theta, 0), l = 0 .. count - 1, at x = cos(theta) (Condon and Shortley's phase).
void HarmonicColumn(int m, double x, int count, double *y) {
  std::fill(y, y + count, 0.0);
  const int am = std::abs(m);
  if (am >= count) return;
  const double s = std::sqrt(std::max(0.0, 1.0 - x * x));
  double value = std::sqrt(1.0 / (4.0 * kPi));
  for (int k = 1; k <= am; k++) value *= -std::sqrt((2.0 * k + 1.0) / (2.0 * k)) * s;
  if (m < 0 && am % 2 == 1) value = -value;  // Y_l^-m = (-1)^m Y_l^m at phi = 0
  y[am] = value;
  double before = 0.0;
  for (int l = am + 1; l < count; l++) {
    const double a = std::sqrt((4.0 * l * l - 1.0) / ((double)l * l - (double)am * am));
    const double b = std::sqrt((((double)l - 1.0) * (l - 1.0) - (double)am * am) / (4.0 * (l - 1.0) * (l - 1.0) - 1.0));
    const double next = a * (x * y[l - 1] - b * before);
    before = y[l - 1];
    y[l] = next;
  }
}

}  // namespace

double centre_of_mass_beta(const GammaRecoil &r, double ecm_MeV) {
  if (!(ecm_MeV > 0.0)) return 0.0;
  return std::sqrt(2.0 * r.ma * ecm_MeV / (r.mA * (r.ma + r.mA) * kAtomicMassUnit_MeV));
}

double recoil_beta(const GammaRecoil &r, double ecm_MeV) {
  const double e = ecm_MeV + r.q_MeV;
  if (!(e > 0.0)) return 0.0;
  return std::sqrt(2.0 * e * r.mb / (r.mB * (r.mb + r.mB) * kAtomicMassUnit_MeV));
}

std::vector<double> photon_kernel(double J, const GammaLine &line) {
  const int twoJ = (int)std::lround(2.0 * J), d = twoJ + 1, twoF = (int)std::lround(2.0 * line.finalSpin);
  const double theta = line.detector_deg * kPi / 180.0;
  std::vector<double> k((std::size_t)d * d, 0.0), amp(d);
  for (int helicity : {1, -1})
    for (int twoMf = -twoF; twoMf <= twoF; twoMf += 2) {
      for (int i = 0; i < d; i++) {
        const int twoM = twoJ - 2 * i;
        amp[i] = 0.0;
        if ((twoM - twoMf) % 2 != 0) continue;  // the spins do not couple: refused before
        const int mu = (twoM - twoMf) / 2;
        for (int step = 0; step <= (line.mixing != 0.0 ? 1 : 0); step++) {
          const int L = line.multipole + step;
          if (std::abs(mu) > L) continue;
          const double a = step == 0 ? 1.0 : helicity * line.mixing;  // electric against magnetic: the helicity's sign
          amp[i] += a * std::sqrt(2.0 * L + 1.0) * clebsch_gordan(twoF, twoMf, 2 * L, 2 * mu, twoJ, twoM) *
                    WignerD(L, mu, helicity, theta);
        }
      }
      for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) k[(std::size_t)i * d + j] += amp[i] * amp[j];
    }
  for (double &v : k) v /= 2.0 * (1.0 + line.mixing * line.mixing);
  return k;
}

GammaProfileTable::GammaProfileTable(const GammaLine &line, const GammaRecoil &recoil, double J, int orders,
                                     std::vector<int> mu, std::vector<ProductTerm> terms, int numOut, int numIn)
    : line_(line), recoil_(recoil), orders_(orders), d_((int)std::lround(2.0 * J) + 1), nodes_(2 * orders - 1),
      numOut_(numOut), numIn_(numIn), mu_(std::move(mu)), terms_(std::move(terms)) {
  if (orders < 1 || numOut % d_ != 0 || !(line.fwhm_MeV > 0.0))
    throw std::invalid_argument("GammaProfileTable: needs an exit partial wave, whole substates and a resolution");
  GaussLegendre(nodes_, x_, w_);
  GaussLegendre(kPanelPoints, panelX_, panelW_);
  kernel_ = photon_kernel(J, line_);
  y_.resize((std::size_t)nodes_ * mu_.size() * orders_);
  for (int j = 0; j < nodes_; j++)
    for (std::size_t a = 0; a < mu_.size(); a++)
      HarmonicColumn(mu_[a], x_[j], orders_, &y_[((std::size_t)j * mu_.size() + a) * orders_]);
}

void GammaProfileTable::row(double ecm, double eGamma, double *weights) const {
  std::fill(weights, weights + rowLength(), 0.0);
  const double betaB = recoil_beta(recoil_, ecm);
  if (!(betaB > 0.0)) return;
  const double sigma = line_.fwhm_MeV / kFwhmPerSigma, theta = line_.detector_deg * kPi / 180.0;
  const double cd = std::cos(theta), sd = std::fabs(std::sin(theta)) < 1e-12 ? 0.0 : std::sin(theta);
  // z(x, phi) = (E - E_gamma(x, phi)) / sigma = z0 + a x + b sin(theta_b) cos(phi)
  const double z0 = (eGamma - line_.energy_MeV * (1.0 + centre_of_mass_beta(recoil_, ecm) * cd)) / sigma;
  const double width = line_.energy_MeV * betaB / sigma, a = width * cd, b = width * sd;
  const double norm = 1.0 / (4.0 * kPi * sigma * std::sqrt(2.0 * kPi));
  constexpr double kReach = 9.0;  // exp(-81/2) = 3e-18
  const int panels = 1 + (int)std::ceil(0.5 * width) + orders_ / 6;
  std::vector<double> moments((std::size_t)nodes_ * d_, 0.0), g(d_), p(nodes_);  // int g_q sin^q P_k dx at [k d + q]
  for (int panel = 0; panel < panels; panel++)
    for (int i = 0; i < kPanelPoints; i++) {
      const double x = -1.0 + (2.0 * panel + 1.0 + panelX_[i]) / panels, wx = panelW_[i] / panels;
      const double s = std::sqrt(std::max(0.0, 1.0 - x * x)), z = z0 + a * x, bs = std::fabs(b) * s;
      if (std::fabs(z) > kReach + bs) continue;
      std::fill(g.begin(), g.end(), 0.0);
      if (b == 0.0) {
        g[0] = 2.0 * kPi * std::exp(-0.5 * z * z);
      } else {
        // the midpoint rule of a periodic function: converges faster than any power once it resolves the Gaussian
        const int half = 10 + d_ + (int)std::ceil(5.0 * bs);
        for (int j = 0; j < half; j++) {
          const double c = std::cos(kPi * (j + 0.5) / half), zz = z + b * s * c;
          if (std::fabs(zz) > kReach) continue;
          const double e = std::exp(-0.5 * zz * zz) * 2.0 * kPi / half;
          double t0 = 1.0, t1 = c;  // cos(q phi) by Chebyshev's recurrence
          for (int q = 0; q < d_; q++) {
            g[q] += e * t0;
            const double t2 = 2.0 * c * t1 - t0;
            t0 = t1;
            t1 = t2;
          }
        }
      }
      p[0] = 1.0;
      if (nodes_ > 1) p[1] = x;
      for (int k = 2; k < nodes_; k++) p[k] = ((2.0 * k - 1.0) * x * p[k - 1] - (k - 1.0) * p[k - 2]) / k;
      double sq = wx * norm;
      for (int q = 0; q < d_; q++, sq *= s)
        for (int k = 0; k < nodes_; k++) moments[(std::size_t)k * d_ + q] += sq * g[q] * p[k];
    }
  // the Lagrange polynomial of node j is w_j sum_k (2k + 1)/2 P_k(x_j) P_k(x)
  for (int j = 0; j < nodes_; j++) {
    const double x = x_[j], s = std::sqrt(1.0 - x * x);
    double p0 = 1.0, p1 = x;
    double *to = weights + (std::size_t)j * d_;
    for (int k = 0; k < nodes_; k++) {
      for (int q = 0; q < d_; q++) to[q] += w_[j] * (k + 0.5) * p0 * moments[(std::size_t)k * d_ + q];
      const double p2 = ((2.0 * k + 3.0) * x * p1 - (k + 1.0) * p0) / (k + 2.0);
      p0 = p1;
      p1 = p2;
    }
    double sq = 1.0;
    for (int q = 0; q < d_; q++, sq *= s) to[q] /= sq;
  }
}

double GammaProfileTable::value(const double *weights, const std::complex<double> *c, int orders, double scale,
                                std::complex<double> *bar) const {
  using complex = std::complex<double>;
  if (orders > orders_) throw std::invalid_argument("GammaProfileTable::value: more orders than the table's");
  const std::size_t na = mu_.size();
  std::vector<complex> f((std::size_t)numOut_ * numIn_), g(bar ? f.size() : 0), m(na);
  std::vector<double> k((std::size_t)d_ * d_);
  double total = 0.0;
  for (int j = 0; j < nodes_; j++) {
    const double *wj = weights + (std::size_t)j * d_, *yj = &y_[(std::size_t)j * na * orders_];
    for (int r = 0; r < d_; r++)
      for (int t = 0; t < d_; t++) k[(std::size_t)r * d_ + t] = kernel_[(std::size_t)r * d_ + t] * wj[std::abs(r - t)];
    for (std::size_t a = 0; a < na; a++) {
      complex sum = 0.0;
      for (int l = std::abs(mu_[a]); l < orders; l++) sum += c[a * orders + l] * yj[a * orders_ + l];
      m[a] = sum;
    }
    std::fill(f.begin(), f.end(), complex(0.0));
    for (const ProductTerm &t : terms_) f[(std::size_t)t.out * numIn_ + t.in] += t.coefficient * m[t.amplitude];
    if (bar) std::fill(g.begin(), g.end(), complex(0.0));
    for (int group = 0; group < numOut_; group += d_)
      for (int in = 0; in < numIn_; in++)
        for (int r = 0; r < d_; r++) {
          complex kf = 0.0;  // dV/dF*(r)
          for (int t = 0; t < d_; t++) kf += k[(std::size_t)r * d_ + t] * f[(std::size_t)(group + t) * numIn_ + in];
          const std::size_t at = (std::size_t)(group + r) * numIn_ + in;
          total += std::real(std::conj(f[at]) * kf);
          if (bar) g[at] = kf;
        }
    if (!bar) continue;
    std::fill(m.begin(), m.end(), complex(0.0));
    for (const ProductTerm &t : terms_) m[t.amplitude] += t.coefficient * g[(std::size_t)t.out * numIn_ + t.in];
    for (std::size_t a = 0; a < na; a++)
      for (int l = std::abs(mu_[a]); l < orders; l++)
        bar[a * orders + l] += 2.0 * scale * m[a] * yj[a * orders_ + l];
  }
  return total;
}

}  // namespace physics
}  // namespace azure2
