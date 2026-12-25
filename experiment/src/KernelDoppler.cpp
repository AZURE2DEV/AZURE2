// The free-gas Doppler broadening (SAMMY's FGM, Kernels.h): a broadening of the node values applied before the
// effect's resolution kernel.
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include "azure2/experiment/DopplerMemo.h"
#include "azure2/experiment/Kernels.h"
#include "azure2/experiment/LinearForm.h"

namespace azure2 {
namespace experiment {
namespace {
constexpr double kPi = 3.14159265358979323846;
}

double DopplerU(double cmFactor, double temperature) {
  if (!(cmFactor > 0.0) || !(cmFactor < 1.0)) return 0.0;
  const double kT = 8.617333262e-11 * temperature;     // MeV
  return std::sqrt(kT * (1.0 - cmFactor) / cmFactor);  // m/M = (1 - c)/c for c = M/(m+M)
}

void DopplerWindow(const KernelParameters &p, double eCM, double cmFactor, double &lo, double &hi) {
  lo = hi = eCM;
  const double u = DopplerU(cmFactor, p.dopplerLayout);
  if (!(u > 0.0) || !(eCM > 0.0)) return;
  // the kernel is a Gaussian in velocity, exp(-(v-w)^2/u^2): standard deviation u/sqrt(2)
  const double v = std::sqrt(eCM / cmFactor), dv = kConvolutionRange * u / std::sqrt(2.0);
  hi = cmFactor * (v + dv) * (v + dv);
  lo = (v > dv) ? cmFactor * (v - dv) * (v - dv) : 0.0;
}

namespace {

/*!
 *   sigma_D(E) = 1/(u sqrt(pi) v^2) int_0^inf [exp(-(v-w)^2/u^2) - exp(-(v+w)^2/u^2)] w^2 sigma(w^2) dw,
 * v = sqrt(E), w = sqrt(E'), E the lab-equivalent energy (E_cm over the point's c.m./lab factor), u^2 = kT m/M, sigma
 * linear in E between nodes: the weights w with sigma_D(eCM) = sum w.second * value(node w.first), 4-point
 * Gauss-Legendre on pieces no wider than u0/4.  The window (layout temperature) and the pieces (layout base)
 * do not move with T: only the kernel values do, so sigma_D is smooth in a fitted T; dwdT, if given, receives dw/dT
 * (per K) on the same nodes.  The weights read the nodes [first, end] alone (the run from the first node above the
 * window to the first at or below it), each interval's share of a node depending on the interval and the window
 * alone; with p.dopplerMemo the shares are looked up by the window and the run (a run inside a longer one kept for
 * the same window is read from it) and computed only when the memo does not have them (DopplerMemo.h).  The term
 * exp(-(v+w)^2/u^2) is skipped where it is 0 in double precision (its exponent beyond 746), which leaves every number
 * as it was.
 */
void DopplerWeights(const KernelParameters &p, const KernelPoint &point, const KernelNodes &nodes, double eCM,
                    std::vector<std::pair<int, double>> &w, std::vector<std::pair<int, double>> *dwdT) {
  w.clear();
  if (dwdT) dwdT->clear();
  const int n = nodes.n;
  const double c = point.cmFactor;
  const double T = point.temperature;
  const double u = DopplerU(c, T);
  if (n < 2 || !(u > 0.0) || !(eCM > 0.0)) return;
  const double u0 = DopplerU(c, p.dopplerLayoutBase);
  double lo, hi;
  DopplerWindow(p, eCM, c, lo, hi);
  const double v = std::sqrt(eCM / c);
  const double norm = 1.0 / (u * std::sqrt(kPi) * v * v);
  // 4-point Gauss-Legendre on [-1, 1]
  static const double gx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
  static const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
  auto energy = [&nodes](int j) { return nodes.Energy(j); };
  // nodes run from high to low energy: the first interval (j, j+1) whose lower end lies below hi
  int first = 1, last = n - 1;
  {
    int a = 1, b = n;  // energy(a) >= ... >= energy(b)
    while (b - a > 1) {
      const int m = (a + b) / 2;
      (energy(m) > hi ? a : b) = m;
    }
    first = a;
  }
  int end = n;  // the last node read: the first interval whose upper node lies at or below lo ends the loop
  for (int j = first; j < n; j++)
    if (energy(j) <= lo) {
      end = j;
      break;
    }
  DopplerMemo::Key key;
  key.energy = eCM;
  key.cmFactor = c;
  key.temperature = T;
  key.layout = p.dopplerLayout;
  key.layoutBase = p.dopplerLayoutBase;
  key.nodes = nodes.energy + (first - 1);
  key.count = end - first + 1;
  // what each interval of the run gives its two nodes: from the memo, or computed (and kept)
  DopplerMemo::Run run;
  if (!(p.dopplerMemo && p.dopplerMemo->Find(key, dwdT != nullptr, run))) {
    const std::size_t m = static_cast<std::size_t>(key.count);
    run.up.assign(m, 0.0);
    run.down.assign(m, 0.0);
    run.reaches.assign(m, 0);
    if (dwdT) {
      run.dUp.assign(m, 0.0);
      run.dDown.assign(m, 0.0);
    }
    // d(norm k)/dT = norm [-k/u + dk/du] du/dT, du/dT = u/(2T)
    const double dudT = (T > 0.0) ? 0.5 * u / T : 0.0;
    const double u2 = u * u, u3 = u2 * u;
    for (int j = first; j <= last; j++) {
      const double Ea = energy(j), Eb = energy(j + 1);
      if (Ea <= lo) break;
      if (Eb >= hi) continue;
      const double a = std::min(Ea, hi), b = std::max(Eb, lo);
      if (!(a > b) || !(Ea > Eb)) continue;
      const double wa = std::sqrt(a / c), wb = std::sqrt(b / c);
      const int pieces = std::max(1, static_cast<int>(std::ceil((wa - wb) / (0.25 * u0))));
      const double hw = (wa - wb) / pieces;
      double toA = 0.0, toB = 0.0, dToA = 0.0, dToB = 0.0;
      for (int q = 0; q < pieces; q++) {
        const double mid = wb + (q + 0.5) * hw, half = 0.5 * hw;
        for (int g = 0; g < 4; g++) {
          const double x = mid + half * gx[g];
          const double plus = (v + x) * (v + x) / (u * u);
          const double ePlus = plus < 746.0 ? std::exp(-plus) : 0.0;  // exp(-746) is below half the least subnormal
          const double k = (std::exp(-(v - x) * (v - x) / (u * u)) - ePlus) * x * x;
          const double frac = (Ea - c * x * x) / (Ea - Eb);  // 0 at node j, 1 at node j + 1
          toA += half * gw[g] * k * (1.0 - frac);
          toB += half * gw[g] * k * frac;
          if (dwdT) {
            const double dm2 = (v - x) * (v - x), dp2 = (v + x) * (v + x);
            const double dk = -k / u + x * x * 2.0 * (dm2 * std::exp(-dm2 / u2) - dp2 * ePlus) / u3;
            dToA += half * gw[g] * dk * (1.0 - frac);
            dToB += half * gw[g] * dk * frac;
          }
        }
      }
      const std::size_t i = static_cast<std::size_t>(j - first);
      run.reaches[i] = 1;
      run.up[i] = norm * toA;
      run.down[i + 1] = norm * toB;
      if (dwdT) {
        run.dUp[i] = norm * dToA * dudT;
        run.dDown[i + 1] = norm * dToB * dudT;
      }
    }
    if (p.dopplerMemo) p.dopplerMemo->Store(key, run);
  }
  // node i: the share of the interval above it, then of the one below it (the order in which a sweep down the
  // intervals adds them); a node no interval reached gets no weight (as a map's absent key)
  for (int i = 0; i < key.count; i++) {
    const bool above = i > 0 && run.reaches[i - 1], below = i + 1 < key.count && run.reaches[i];
    if (!above && !below) continue;
    double s = 0.0, ds = 0.0;
    if (above) s += run.down[i];
    if (below) s += run.up[i];
    w.emplace_back(first + i, s);
    if (dwdT) {
      if (above) ds += run.dDown[i];
      if (below) ds += run.dUp[i];
      dwdT->emplace_back(first + i, ds);
    }
  }
}

/// The broadened values at the energies e[0..m): out[r] = sum of the weights at e[r] times the node values.
template <class V>
void BroadenDoppler(const KernelParameters &p, const KernelPoint &point, const KernelNodes &nodes, const V *values,
                    const double *e, int m, V *out) {
  std::vector<std::pair<int, double>> w;
  for (int r = 0; r < m; r++) {
    DopplerWeights(p, point, nodes, e[r], w, nullptr);
    V s = 0.0;
    for (const auto &t : w) s += t.second * values[t.first - 1];
    out[r] = s;
  }
}

/// d/dT of BroadenDoppler<double>.
void BroadenDopplerDT(const KernelParameters &p, const KernelPoint &point, const KernelNodes &nodes,
                      const double *values, const double *e, int m, double *out) {
  std::vector<std::pair<int, double>> w, dw;
  for (int r = 0; r < m; r++) {
    DopplerWeights(p, point, nodes, e[r], w, &dw);
    double s = 0.0;
    for (const auto &t : dw) s += t.second * values[t.first - 1];
    out[r] = s;
  }
}

/// The resolution kernel's interval widened by the Doppler width at each end: every node the kernel reaches needs
/// its own Doppler window inside the grid.
void DopplerSupport(const KernelParameters &p, const SupportPoint &s, double &high, double &low) {
  double lo, hi, unused;
  DopplerWindow(p, high, s.cmFactor, unused, hi);
  DopplerWindow(p, low, s.cmFactor, lo, unused);
  high = std::max(high, hi);
  // Under a time-of-flight kernel (SupportPoint::udr), and at a neutral point with no other resolution kernel
  // (belowFloorNeutral, set by EffectSupport), the floor is relative to the point: a thermal or eV neutron point has
  // its whole window below the 1 keV of the other kernels (KernelUdr.cpp, UdrSupport), and one just above 1 keV
  // reaches under it.  The kernel is the exact free gas, valid down to E' = 0.
  low = std::max(std::min(low, lo), (s.udr || s.belowFloorNeutral) ? 1.0e-6 * s.energy : 0.001);
}

}  // namespace

Kernel DopplerKernel() {
  Kernel k;
  k.name = "doppler";
  k.stage = Kernel::Stage::kBroadening;
  k.keyword = "target.doppler free_gas";
  k.parameters = {{"temperature", "temperature", "K", true, "the effective temperature of the target atoms"}};
  k.broaden = BroadenDoppler<double>;
  k.broadenForm = BroadenDoppler<LinearForm>;
  k.broadenDT = BroadenDopplerDT;
  k.broadeningWeights = DopplerWeights;
  k.thinLimit = AverageThinLimit;
  k.support = DopplerSupport;
  k.doc = "SAMMY's free-gas Doppler broadening of the cross section, applied before the resolution kernel";
  return k;
}

}  // namespace experiment
}  // namespace azure2
