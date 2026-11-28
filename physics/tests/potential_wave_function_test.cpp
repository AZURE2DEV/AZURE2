// potential_wave_function (PotentialWaveFunction.h; docs/upgrade/potential_background.md section 13.5): u(r) of a wave of
// a pair's potential, against identities that do not use the functions' own arithmetic.
//
//  1. The p3/2 bound state of 3He + 4He (the Gaussian VD of Tursunov et al., depth 83.589554 MeV: the bound state of
//     tests/potential_background/models/bound_level_a40.azr): int_0^inf u^2 dr = 1 to 1e-6 (Simpson on the returned
//     grid); its node count is Sturm's (IntegrateOutward's sign changes on (0, r_m)) and 1; beyond the matching radius u
//     equals the ANC times the Whittaker function W_{-eta_b, l+1/2}(2 kappa r) of physics/coulomb (computed here) to
//     1e-6; the same u at r = 10 fm whether the interior is matched at a = 4 or 6 fm.
//     The state of a node count (BoundStateOfNodes): 1 node is that eigenvalue, 0 nodes a deeper one, 5 nodes none.
//  2. Each box state of VD's p3/2 wave at a = 4 fm, B = 0: normalised on [0, a], its nodes those InteriorBoxStates
//     counts, and gamma_p^2 = hbar^2 u(a)^2 / (2 mu a) equal to InteriorBoxStates' residue -1/(dl/dE) to 1e-5.
//  3. A neutral pair with a vanishing potential (V0 = 1e-10 MeV): the scattering wave is the free one, sin(kr) for
//     l = 0 and sin(kr)/(kr) - cos(kr) for l = 1, to 1e-6 at every r inside and outside r_m; delta ~ 0.
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "azure2/physics/Constants.h"
#include "azure2/physics/HybridPotential.h"
#include "azure2/physics/PotentialWaveFunction.h"
#include "azure2/physics/coulomb/Whittaker.h"

using namespace azure2::physics;

namespace {

int failures = 0;

void Check(bool ok, const std::string &what) {
  std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
  if (!ok) ++failures;
}

/// int u^2 dr over the returned grid: Simpson on each run of equal steps, the trapezoid where a run is odd.
double NormOf(const RadialWave &w) {
  double s = 0.0;
  std::size_t i = 0;
  while (i + 1 < w.r_fm.size()) {
    const double h = w.r_fm[i + 1] - w.r_fm[i];
    std::size_t j = i + 1;
    while (j + 1 < w.r_fm.size() && std::fabs((w.r_fm[j + 1] - w.r_fm[j]) - h) < 1e-9) ++j;
    std::size_t k = i;
    for (; k + 2 <= j; k += 2) s += h / 3.0 * (w.u[k] * w.u[k] + 4.0 * w.u[k + 1] * w.u[k + 1] + w.u[k + 2] * w.u[k + 2]);
    if (k < j) s += 0.5 * h * (w.u[k] * w.u[k] + w.u[j] * w.u[j]);
    i = j;
  }
  return s;
}

double ValueAt(const RadialWave &w, double r) {
  for (std::size_t i = 0; i + 1 < w.r_fm.size(); ++i)
    if (w.r_fm[i] <= r && r <= w.r_fm[i + 1]) {
      const double t = (r - w.r_fm[i]) / (w.r_fm[i + 1] - w.r_fm[i]);
      return (1.0 - t) * w.u[i] + t * w.u[i + 1];
    }
  return NAN;
}

}  // namespace

int main() {
  // 1. the bound state
  const double m1 = 3.0160293, m2 = 4.0026032, mu = m1 * m2 / (m1 + m2) * kAtomicMassUnit_MeV;
  const int z1 = 2, z2 = 2, l = 1;
  HybridPotential vd = GaussianPotential(83.589554, 2.5200031651);
  vd.coulomb_radius_fm = 3.095;
  const double ldoti = 0.0;  // central only
  const PotentialEigenvalue ev = NearestEigenvalue(vd, z1, z2, mu, l, ldoti, 4.0, -1.45, 0.3);
  Check(ev.found && std::fabs(ev.E_MeV + 1.4549) < 1e-3, "the p3/2 eigenvalue of VD near -1.455 MeV: " + std::to_string(ev.E_MeV));
  const RadialWave b = BoundStateWave(vd, z1, z2, mu, l, ldoti, 4.0, ev.E_MeV, 80.0);
  const double norm = NormOf(b);
  Check(std::fabs(norm - 1.0) < 1e-6, "int u^2 dr = 1 (" + std::to_string(norm) + ")");
  int sturm = 0;
  IntegrateOutward(vd, z1, z2, mu, l, ldoti, vd.matching_radius_fm, ev.E_MeV, &sturm);
  Check(b.nodes == 1 && b.nodes == sturm, "nodes " + std::to_string(b.nodes) + " = Sturm's " + std::to_string(sturm) + " = 1");
  const double kappa = std::sqrt(2.0 * mu * -ev.E_MeV) / kHbarC_MeV_fm;
  const double etaB = z1 * z2 * kFineStructure * mu / (kHbarC_MeV_fm * kappa);
  double worst = 0.0;
  for (double r : {16.0, 20.0, 30.0, 45.0}) {
    const coulomb::WhittakerWave W = coulomb::whittaker(l, etaB, kappa * r);
    worst = std::max(worst, std::fabs(ValueAt(b, r) / (b.anc * W.W) - 1.0));
  }
  Check(worst < 1e-6 && b.anc > 4.09 && b.anc < 4.097,
        "beyond r_m: u = ANC W_{-eta,3/2}(2 kappa r), worst " + std::to_string(worst) + "; ANC " + std::to_string(b.anc));
  const RadialWave b6 = BoundStateWave(vd, z1, z2, mu, l, ldoti, 6.0, ev.E_MeV, 80.0);
  Check(std::fabs(ValueAt(b, 10.0) / ValueAt(b6, 10.0) - 1.0) < 1e-5 && std::fabs(ValueAt(b, 2.0) / ValueAt(b6, 2.0) - 1.0) < 1e-4,
        "matched at a = 4 or 6 fm: the same u at 2 and 10 fm");
  // the state of a node count: Sturm's state with one node is the eigenvalue above, no state with five nodes
  const PotentialEigenvalue n1 = BoundStateOfNodes(vd, z1, z2, mu, l, ldoti, 4.0, 1), n0 = BoundStateOfNodes(vd, z1, z2, mu, l, ldoti, 4.0, 0);
  Check(n1.found && std::fabs(n1.E_MeV - ev.E_MeV) < 1e-8 && n0.found && n0.E_MeV < n1.E_MeV - 5.0 &&
            !BoundStateOfNodes(vd, z1, z2, mu, l, ldoti, 4.0, 5).found,
        "the bound state of 1 node is the eigenvalue near -1.455 MeV; that of 0 nodes deeper (" + std::to_string(n0.E_MeV) +
            " MeV); none of 5");
  // 2. box states
  const std::vector<BoxState> box = InteriorBoxStates(vd, z1, z2, mu, l, ldoti, 4.0, 0.0, -60.0, 30.0);
  bool same = !box.empty();
  std::string said;
  for (const BoxState &s : box) {
    const RadialWave w = BoxStateWave(vd, z1, z2, mu, l, ldoti, 4.0, s.E_MeV);
    const double ua = w.u.back(), g2 = kHbarC_MeV_fm * kHbarC_MeV_fm * ua * ua / (2.0 * mu * 4.0);
    same = same && std::fabs(NormOf(w) - 1.0) < 1e-6 && w.nodes == s.nodes && std::fabs(g2 / s.gamma2_MeV - 1.0) < 1e-5;
    said += " " + std::to_string(s.nodes) + ":" + std::to_string(g2 / s.gamma2_MeV);
  }
  Check(same, std::to_string(box.size()) + " box states: normalised, their nodes, gamma^2 = hbar^2 u(a)^2/(2 mu a) (ratios" + said + ")");
  // 3. free waves
  const double mn = 1.00866491595, ma = 4.0026032, mun = mn * ma / (mn + ma) * kAtomicMassUnit_MeV;
  HybridPotential none = GaussianPotential(1e-10, 2.0);
  none.coulomb_radius_fm = 1.0;
  for (int lf : {0, 1}) {
    const double E = 2.0, k = std::sqrt(2.0 * mun * E) / kHbarC_MeV_fm;
    const RadialWave s = ScatteringWave(none, 0, 2, mun, lf, 0.0, E, 30.0);
    double err = 0.0;
    for (std::size_t i = 1; i < s.r_fm.size(); ++i) {
      const double x = k * s.r_fm[i], free = lf == 0 ? std::sin(x) : std::sin(x) / x - std::cos(x);
      err = std::max(err, std::fabs(s.u[i] - free));
    }
    Check(err < 1e-6 && std::fabs(s.phase) < 1e-8,
          "n + 4He, V0 -> 0, l = " + std::to_string(lf) + ": the free wave to " + std::to_string(err) + ", delta " + std::to_string(s.phase));
  }
  std::printf("%s\n", failures ? "FAILED" : "all passed");
  return failures ? 1 : 0;
}
