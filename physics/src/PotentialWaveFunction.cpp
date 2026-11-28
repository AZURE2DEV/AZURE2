// The radial wave function of a wave of a pair's potential (PotentialWaveFunction.h).
#include "azure2/physics/PotentialWaveFunction.h"

#include <cmath>
#include <stdexcept>

#include "azure2/physics/Constants.h"
#include "azure2/physics/PotentialTuning.h"
#include "azure2/physics/coulomb/Coulomb.h"

namespace azure2 {
namespace physics {

namespace {

int SignChanges(const std::vector<double> &u) {
  int n = 0;
  double last = 0.0;
  for (double x : u) {
    if (x == 0.0) continue;
    if (last != 0.0 && (x > 0.0) != (last > 0.0)) ++n;
    last = x;
  }
  return n;
}

/// Simpson's rule over equally spaced values (the trapezoid on a last odd interval).
double Simpson(const std::vector<double> &f, double h) {
  const int n = static_cast<int>(f.size()) - 1;
  if (n < 1) return 0.0;
  double s = 0.0;
  const int even = n - n % 2;
  for (int i = 0; i + 2 <= even; i += 2) s += h / 3.0 * (f[i] + 4.0 * f[i + 1] + f[i + 2]);
  if (n % 2) s += 0.5 * h * (f[n - 1] + f[n]);
  return s;
}

}  // namespace

RadialWave BoxStateWave(const HybridPotential &p, int z1, int z2, double mu_MeV, int l, double two_l_dot_i, double a_fm,
                        double E_MeV) {
  const RegularGrid g = RegularSolutionGrid(p, z1, z2, mu_MeV, l, two_l_dot_i, a_fm, E_MeV);
  RadialWave out;
  out.E_MeV = E_MeV;
  std::vector<double> u2(g.u.size());
  for (std::size_t i = 0; i < g.u.size(); ++i) u2[i] = g.u[i] * g.u[i];
  const double norm = 1.0 / std::sqrt(Simpson(u2, g.dr_fm));  // u(a) = 1 on the grid: u(a) > 0 after the scale
  for (std::size_t i = 0; i < g.u.size(); ++i) {
    out.r_fm.push_back(i * g.dr_fm);
    out.u.push_back(norm * g.u[i]);
  }
  out.nodes = SignChanges(out.u);
  return out;
}

RadialWave BoundStateWave(const HybridPotential &p, int z1, int z2, double mu_MeV, int l, double two_l_dot_i, double a_fm,
                          double E_MeV, double r_max_fm) {
  if (!(E_MeV < 0.0)) throw std::invalid_argument("BoundStateWave: E must be below threshold");
  if (!(r_max_fm > a_fm)) throw std::invalid_argument("BoundStateWave: r_max must exceed the radius a");
  RadialWave out;
  out.E_MeV = E_MeV;
  out.anc = PotentialBoundStateANC(p, z1, z2, mu_MeV, l, two_l_dot_i, a_fm, E_MeV);
  // u = anc W~(r) beyond a (W~ of unit ANC), anc W~(a) phi(r) inside (phi = u/u(a)): the state PotentialBoundStateANC
  // normalised; its sign so that u > 0 at large r (W~ > 0 beyond r_m)
  const DecayingValue wa = DecayingSolution(p, z1, z2, mu_MeV, l, two_l_dot_i, a_fm, -E_MeV);
  const double ua = out.anc * wa.sign * std::exp(wa.log_W);
  const RegularGrid g = RegularSolutionGrid(p, z1, z2, mu_MeV, l, two_l_dot_i, a_fm, E_MeV);
  for (std::size_t i = 0; i < g.u.size(); ++i) {
    out.r_fm.push_back(i * g.dr_fm);
    out.u.push_back(ua * g.u[i]);
  }
  const int n = std::max(1, static_cast<int>(std::ceil((r_max_fm - a_fm) / 0.05)));
  for (int i = 1; i <= n; ++i) {
    const double r = a_fm + (r_max_fm - a_fm) * i / n;
    const DecayingValue w = DecayingSolution(p, z1, z2, mu_MeV, l, two_l_dot_i, r, -E_MeV);
    out.r_fm.push_back(r);
    out.u.push_back(out.anc * w.sign * std::exp(w.log_W));
  }
  out.nodes = SignChanges(out.u);
  return out;
}

PotentialEigenvalue BoundStateOfNodes(const HybridPotential &p, int z1, int z2, double mu_MeV, int l, double two_l_dot_i,
                                      double a_fm, int nodes) {
  PotentialEigenvalue out;
  if (nodes < 0) return out;
  auto f = [&](double e) { return BoundMatching(p, z1, z2, mu_MeV, l, two_l_dot_i, a_fm, e); };
  const double xMax = std::sqrt(std::fabs(p.central_depth_MeV) + 50.0), xMin = 1e-3;  // x = sqrt(-E)
  const int n = 800;
  double e0 = -xMax * xMax, f0 = f(e0);
  for (int k = 1; k <= n; ++k) {
    const double x = xMax + (xMin - xMax) * k / n, e1 = -x * x, f1 = f(e1);
    if (std::isfinite(f0) && std::isfinite(f1) && (f0 < 0.0) != (f1 < 0.0)) {
      double a = e0, b = e1, fa = f0;
      while (b - a > 1e-10) {
        const double m = 0.5 * (a + b), fm = f(m);
        if ((fm < 0.0) == (fa < 0.0)) {
          a = m;
          fa = fm;
        } else {
          b = m;
        }
      }
      const double E = 0.5 * (a + b);
      // a zero of BoundMatching, not a sign change across a pole of u'/u: the solutions match there.  Its nodes are
      // those of the state itself (the regular solution inside a, the decaying one outside): the regular solution
      // carried on beyond a would grow with the error of E and could change sign once more.
      if (std::fabs(f(E)) < 1e-6 * (std::fabs(f0) + std::fabs(f1)) &&
          BoundStateWave(p, z1, z2, mu_MeV, l, two_l_dot_i, a_fm, E, p.matching_radius_fm + 1.0).nodes == nodes) {
        out.found = true;
        out.E_MeV = E;
        return out;
      }
    }
    e0 = e1;
    f0 = f1;
  }
  return out;
}

RadialWave ScatteringWave(const HybridPotential &p, int z1, int z2, double mu_MeV, int l, double two_l_dot_i, double E_MeV,
                          double r_max_fm) {
  if (!(E_MeV > 0.0)) throw std::invalid_argument("ScatteringWave: E must be above threshold");
  const double rm = p.matching_radius_fm;
  RadialWave out;
  out.E_MeV = E_MeV;
  out.phase = PotentialPhaseShift(p, z1, z2, mu_MeV, l, two_l_dot_i, E_MeV);
  const double k = std::sqrt(2.0 * mu_MeV * E_MeV) / kHbarC_MeV_fm;
  const double eta = z1 * z2 * kFineStructure * mu_MeV / (kHbarC_MeV_fm * k);
  auto outside = [&](double r) {
    const coulomb::CoulombWaves w = coulomb::coulomb(l, eta, k * r);
    if (w.status != coulomb::Status::ok || !std::isfinite(out.phase))
      throw std::invalid_argument("ScatteringWave: the Coulomb functions fail at this energy");
    return std::cos(out.phase) * w.F + std::sin(out.phase) * w.G;
  };
  // inside r_m the regular solution, scaled to the exterior wave at r_m (both solve the same equation there)
  const RegularGrid g = RegularSolutionGrid(p, z1, z2, mu_MeV, l, two_l_dot_i, rm, E_MeV);
  const double scale = outside(rm);
  for (std::size_t i = 0; i < g.u.size(); ++i) {
    out.r_fm.push_back(i * g.dr_fm);
    out.u.push_back(scale * g.u[i]);
  }
  const int n = r_max_fm > rm ? static_cast<int>(std::ceil((r_max_fm - rm) / 0.05)) : 0;
  for (int i = 1; i <= n; ++i) {
    const double r = rm + (r_max_fm - rm) * i / n;
    out.r_fm.push_back(r);
    out.u.push_back(outside(r));
  }
  out.nodes = SignChanges(out.u);
  return out;
}

}  // namespace physics
}  // namespace azure2
