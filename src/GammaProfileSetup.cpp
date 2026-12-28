// A data set of gamma-ray profiles (physics/GammaProfile.h; docs/upgrade/gamma_profile.md): the table its readers
// contract the sites' amplitudes with, and the record and adjoint of a site's amplitudes.
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

#include "AMatrixFunc.h"
#include "CompoundSystem.h"
#include "GenMatrixFunc.h"
#include "PathwayTable.h"
#include "PolarizationFunc.h"
#include "PPair.h"
#include "Segment.h"
#include "Site.h"
#include "azure2/physics/GammaProfile.h"

namespace {

/// The phase between AmplitudeMatrix's coupling (s l)J and the (l s)J, light particle first, of the secondary decays
/// (the UPOS observables and pyazr's secondary_correlation; docs/source/theory/conventions.rst).  No unpolarized cross
/// section sees it.
double CouplingPhase(const CompoundSystem &compound, const azure2::InternalRow &r) {
  const JGroup *group = compound.GetJGroup(r.group);
  const AChannel *in = group->GetChannel(r.ch), *out = group->GetChannel(r.chp);
  return std::lround(in->GetL() + out->GetL() + in->GetS() + out->GetS() - 2.0 * group->GetJ()) % 2 == 0 ? 1.0 : -1.0;
}

}  // namespace

void Segment::BuildGammaProfile(const CompoundSystem *compound) {
  if (reaction_.observable != azure2::experiment::Observable::GammaProfile) return;
  const int aa = compound->GetPairNumFromKey(entrancekey_), ir = compound->GetPairNumFromKey(exitkey_);
  const PPair *in = compound->GetPair(aa), *out = compound->GetPair(ir);
  azure2::physics::GammaRecoil recoil;
  recoil.ma = in->GetM(1), recoil.mA = in->GetM(2), recoil.mb = out->GetM(1), recoil.mB = out->GetM(2);
  recoil.q_MeV = in->GetSepE() + in->GetExE() - out->GetSepE() - out->GetExE();
  int orders = 1;
  for (int j = 1; j <= compound->NumJGroups(); j++) {
    const JGroup *group = compound->GetJGroup(j);
    for (int ch = 1; ch <= group->NumChannels(); ch++)
      if (group->GetChannel(ch)->GetPairNum() == ir) orders = std::max(orders, group->GetChannel(ch)->GetL() + 1);
  }
  const Polarization::AmplitudeMatrix m(in->GetJ(1), in->GetJ(2), out->GetJ(1), out->GetJ(2));
  std::vector<std::vector<std::pair<int, double>>> slots;
  m.ProductBasis(&slots);
  const int numIn = (int)std::lround((2.0 * in->GetJ(1) + 1.0) * (2.0 * in->GetJ(2) + 1.0));
  const int numOut = (int)std::lround((2.0 * out->GetJ(1) + 1.0) * (2.0 * out->GetJ(2) + 1.0));
  std::vector<int> mu;
  std::vector<azure2::physics::ProductTerm> terms;
  for (int a = 0; a < (int)m.size(); a++) {
    mu.push_back((int)std::lround(m.AmplitudeAt(a).v - m.AmplitudeAt(a).vp));
    for (const auto &slot : slots[a]) terms.push_back({a, slot.first / numIn, slot.first % numIn, slot.second});
  }
  gammaProfile_ = std::make_shared<const azure2::physics::GammaProfileTable>(
      reaction_.gammaLine, recoil, out->GetJ(2), orders, std::move(mu), std::move(terms), numOut, numIn);
}

void GenMatrixFunc::WriteGammaProfile(const Site *point, azure2::Results &results, const azure2::EntrancePathways &P,
                                      const azure2::ExitRow &theDecay, int aa, int exitPairNum) {
  const Polarization::AmplitudeMatrix M(compound(), aa, exitPairNum);
  int orders = 1;
  auto pathways = [&](auto &&use) {
    for (int k = 1; k <= theDecay.num_groups; k++) {
      const azure2::SpinGroupRow &g = P.Group(theDecay, k);
      if (g.CrossSpin()) continue;  // a cross-spin group repeats pathways of the equal-spin groups
      for (int m = 1; m <= g.num_internal; m++) use(P.Internal(g, m), k, m);
    }
  };
  pathways([&](const azure2::InternalRow &r, int, int) {
    orders = std::max(orders, compound()->GetJGroup(r.group)->GetChannel(r.chp)->GetL() + 1);
  });
  vector_c c(M.size() * orders, complex(0.0, 0.0));
  pathways([&](const azure2::InternalRow &r, int k, int m) {
    M.AddPathwayCoefficients(r.group, r.ch, r.chp, CouplingPhase(*compound(), r) * this->GetTMatrixElement(k, m), c.data(),
                             orders);
  });
  // (pi/k^2) / (number of entrance substates), fm^2 -> b, twice for an identical entrance pair (as sigma has it)
  const PPair *in = compound()->GetPair(aa);
  const double states = (2.0 * in->GetJ(1) + 1.0) * (2.0 * in->GetJ(2) + 1.0);
  point->SetGammaProfileCoefficients(
      results, point->GetGeometricalFactor() * LegendreSymmetryFactor(*in, false) / (100.0 * states), orders, c);
}

void AMatrixFunc::GammaProfileTBar(const Site *point, const azure2::Results &results, const Site &reader, int slot,
                                   double fitBar, const azure2::EntrancePathways &P, const azure2::ExitRow &theDecay,
                                   int aa, int exitPairNum, std::vector<vector_c> &tBar) {
  int orders = 0;
  const vector_c bar = point->GammaProfileCotangent(reader, slot, results, fitBar, orders);
  const Polarization::AmplitudeMatrix M(compound(), aa, exitPairNum);
  vector_c one(bar.size());
  for (int k = 1; k <= theDecay.num_groups; k++) {
    const azure2::SpinGroupRow &g = P.Group(theDecay, k);
    if (g.CrossSpin()) continue;
    for (int m = 1; m <= g.num_internal; m++) {
      const azure2::InternalRow &r = P.Internal(g, m);
      std::fill(one.begin(), one.end(), complex(0.0, 0.0));
      M.AddPathwayCoefficients(r.group, r.ch, r.chp, CouplingPhase(*compound(), r), one.data(), orders);
      complex sum(0.0, 0.0);
      for (std::size_t i = 0; i < one.size(); i++) sum += std::conj(one[i]) * bar[i];
      tBar[k - 1][m - 1] += sum;
    }
  }
}
