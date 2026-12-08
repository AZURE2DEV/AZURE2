// AZUREAPI: the joint correlation of an unobserved primary and the decay of the residual nucleus it leaves
// (SecondaryCorrelationReport.h): pyazr's Session.secondary_correlation, for Monte Carlos that do the two-step
// kinematics of a sequential decay themselves (the 10B(a,p)13C*(n) and 10B(a,n)13N*(p) analyses of MANA).
//
// Nothing here is a formula of its own.  The T-matrix of each J^pi group is JpiBlockAllRWA's (physics/
// CollisionMatrix.h at the session's levels, the engine's channel functions); the amplitude matrix in the channel-spin
// representation and its decomposition into the particles' projections are Polarization::AmplitudeMatrix's (Seyler,
// NPA 124 (1969) 253, Eq. 4; the A_y and spin-observable route), whose spin sum is the unpolarized cross section; B's
// density matrix is AmplitudeMatrix::HeavyDensity and its tensors physics::statistical_tensors.
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "AZUREAPI.h"
#include "AChannel.h"
#include "CompoundSystem.h"
#include "JGroup.h"
#include "Kinematics.h"
#include "PPair.h"
#include "PolarizationFunc.h"
#include "SecondaryCorrelationReport.h"
#include "azure2/physics/ObservableCoupling.h"

namespace {

constexpr int kParticlePair = 0;

const PPair *ParticlePair(const CompoundSystem *lc, int key, const char *role) {
  if (!lc->IsPairKey(key))
    throw std::invalid_argument(std::string("secondary correlation: no pair with key ") + std::to_string(key) + " (" +
                                role + ")");
  const PPair *pair = lc->GetPair(lc->GetPairNumFromKey(key));
  if (pair->GetPType() != kParticlePair)
    throw std::invalid_argument(std::string("secondary correlation: the ") + role + " pair " + std::to_string(key) +
                                " is not a particle pair");
  return pair;
}

}  // namespace

SecondaryCorrelationReport AZUREAPI::SecondaryCorrelationAllRWA(const vector_r &p, int entranceKey, int exitKey,
                                                                const vector_r &excitation, const vector_r &angles) {
  if (p.size() != all_rwa_.size())
    throw std::invalid_argument("secondary correlation: expected every parameter (" + std::to_string(all_rwa_.size()) +
                                " values, fixed ones included), got " + std::to_string(p.size()));
  const CompoundSystem *lc = compound();
  const PPair *in = ParticlePair(lc, entranceKey, "entrance"), *out = ParticlePair(lc, exitKey, "exit");
  if (entranceKey == exitKey)
    throw std::invalid_argument("secondary correlation: entrance and exit are the same pair (elastic scattering has a "
                                "Coulomb amplitude this does not include)");
  const int aa = lc->GetPairNumFromKey(entranceKey), ir = lc->GetPairNumFromKey(exitKey);
  SecondaryCorrelationReport r;
  r.entranceKey = entranceKey;
  r.exitKey = exitKey;
  r.J = out->GetJ(2);
  r.ex.assign(excitation.begin(), excitation.end());
  r.theta.assign(angles.begin(), angles.end());
  const int twoJ = (int)std::lround(2.0 * r.J), d = twoJ + 1;
  const size_t ne = r.ex.size(), nt = r.theta.size(), dd = (size_t)d * d;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  r.ecm.assign(ne, nan);
  r.ecmExit.assign(ne, nan);
  r.dsdo.assign(ne * nt, nan);
  r.rho.assign(ne * nt * dd, std::complex<double>(nan, nan));
  r.tensors.assign(ne * nt * dd, std::complex<double>(nan, nan));

  // The T-matrix of every J group that couples the two pairs, at every energy (the group's own fill of the levels).
  struct Block {
    int jgroup;
    JpiBlockReport report;
  };
  std::vector<Block> blocks;
  for (int j = 1; j <= lc->NumJGroups(); j++) {
    const JGroup *group = lc->GetJGroup(j);
    if (!group->IsInRMatrix()) continue;
    bool hasIn = false, hasOut = false;
    for (int ch = 1; ch <= group->NumChannels(); ch++) {
      hasIn = hasIn || group->GetChannel(ch)->GetPairNum() == aa;
      hasOut = hasOut || group->GetChannel(ch)->GetPairNum() == ir;
    }
    if (hasIn && hasOut) blocks.push_back({j, JpiBlockAllRWA(p, j, excitation)});
  }

  for (size_t e = 0; e < ne; e++) {
    const double ecIn = r.ex[e] - in->GetSepE() - in->GetExE(), ecOut = r.ex[e] - out->GetSepE() - out->GetExE();
    r.ecm[e] = ecIn;
    r.ecmExit[e] = ecOut;
    if (!(ecIn > 0.0) || !(ecOut > 0.0)) continue;  // a closed pair: NaN rows
    const double geom = Kinematics::Channel(in).PiOverK2(ecIn);
    for (size_t t = 0; t < nt; t++) {
      Polarization::AmplitudeMatrix m(lc, r.theta[t], aa, ir);
      for (const Block &b : blocks) {
        const size_t nc = b.report.channels.size();
        for (size_t c = 0; c < nc; c++) {
          if (b.report.channels[c].pairKey != entranceKey) continue;
          for (size_t cp = 0; cp < nc; cp++) {
            if (b.report.channels[cp].pairKey != exitKey) continue;
            const std::complex<double> T = b.report.T[e * nc * nc + c * nc + cp];
            if (std::isnan(T.real()) || std::isnan(T.imag())) continue;
            // AmplitudeMatrix couples (s l)J (docs/source/theory/conventions.rst); the UPOS tensors of the
            // secondary_gamma and secondary_particle kinds are those of (l s)J, light particle first (equivalently
            // (s l)J, heavy first).  No unpolarized cross section sees the difference; this density, integrated
            // over the primary, is the UPOS one only with (l 0 s v|J v) = (-1)^(l+s-J) (s v l 0|J v) on both
            // channels (tests/pyazr/secondary_correlation_test.py (d)).
            const auto &ci = b.report.channels[c], &co = b.report.channels[cp];
            const long k = std::lround(ci.l + co.l + ci.s + co.s - 2.0 * b.report.J);
            m.AddPathway(b.jgroup, (int)c + 1, (int)cp + 1, (k % 2 == 0) ? T : -T);
          }
        }
      }
      const std::vector<std::complex<double>> rho = m.HeavyDensity();
      std::complex<double> trace(0.0, 0.0);
      for (int i = 0; i < d; i++) trace += rho[(size_t)i * d + i];
      const size_t at = e * nt + t;
      // The spin sum of the amplitude matrix times pi/k^2 (fm^2), in b/sr (the A_y route's normalization).
      r.dsdo[at] = geom * m.UnpolarizedCrossSection() / 100.0;
      if (trace.real() <= 0.0) continue;
      const std::vector<std::complex<double>> tk = azure2::physics::statistical_tensors(twoJ, rho);
      for (size_t i = 0; i < dd; i++) {
        r.rho[at * dd + i] = rho[i] / trace;
        r.tensors[at * dd + i] = tk[i];
      }
    }
  }
  return r;
}
