#include "InteriorTermsRow.h"

#include "ChannelFunc.h"
#include "Constants.h"
#include "CoulFunc.h"
#include "PPair.h"
#include "azure2/physics/HybridPotential.h"
#include "azure2/physics/InteriorTerms.h"

namespace phys = azure2::physics;

namespace {

const phys::InteriorTerms *ActingTerms(const PPair *pair, int l, int two_j, double radius) {
  const std::optional<phys::HybridPotential> &pot = pair->GetHybridPotential();
  if (!pot || radius > pot->matching_radius_fm || !phys::BackgroundOf(*pot, l, two_j)) return nullptr;
  const phys::InteriorTerms *t = phys::InteriorTermsOf(*pot, l, two_j);
  return (t && (t->absorption_MeV != 0.0 || t->depth_slope != 0.0)) ? t : nullptr;
}

}  // namespace

bool HasInteriorTerms(const PPair *pair, int l, int two_j, double radius) {
  return ActingTerms(pair, l, two_j, radius) != nullptr;
}

std::complex<double> InteriorTermsDeltaR(const PPair *pair, int l, int two_j, double radius, double Ec) {
  const phys::InteriorTerms *t = ActingTerms(pair, l, two_j, radius);
  if (!t) return std::complex<double>(0.0, 0.0);
  const phys::HybridPotential &pot = *pair->GetHybridPotential();
  return phys::InteriorTermsDeltaR(phys::ForPartialWave(pot, l, two_j), pair->GetZ(1), pair->GetZ(2),
                                   pair->GetRedMass() * uconv, l, pair->SpinOrbitFactor(l, two_j), radius, Ec,
                                   phys::BackgroundOf(pot, l, two_j)->boundary, *t);
}

std::complex<double> FoldInteriorTermsIntoRow(const PPair *pair, int l, int two_j, std::complex<double> deltaR,
                                              double S, double P, double boundary, std::complex<double> &lo,
                                              double &sqrtP, std::complex<double> &expHSP) {
  if (deltaR == std::complex<double>(0.0, 0.0)) return std::complex<double>(1.0, 0.0);
  const double bBg = phys::BackgroundOf(*pair->GetHybridPotential(), l, two_j)->boundary;
  const phys::InteriorFoldedRow f = phys::FoldInteriorTerms(deltaR, std::complex<double>(S - bBg, P), sqrtP, expHSP);
  lo = f.lo_background + (bBg - boundary);
  sqrtP = f.sqrt_p;
  expHSP = f.exp_hard_sphere;
  return f.outer_phase;
}

void FoldInteriorTermsIntoLevelValues(const PPair *pair, int l, int two_j, double radius, double Ec, double &S,
                                      double &P) {
  const std::complex<double> deltaR = InteriorTermsDeltaR(pair, l, two_j, radius, Ec);
  if (deltaR == std::complex<double>(0.0, 0.0)) return;
  const double bBg = phys::BackgroundOf(*pair->GetHybridPotential(), l, two_j)->boundary;
  const std::complex<double> lb(S - bBg, P);
  const std::complex<double> folded = lb / (1.0 - deltaR * lb);
  S = folded.real() + bBg;
  P = folded.imag();
}

InteriorCaptureFactors InteriorTermsCaptureFactors(const PPair *pair, int l, int two_j, double radius, double Ec) {
  InteriorCaptureFactors out;
  const std::complex<double> deltaR = InteriorTermsDeltaR(pair, l, two_j, radius, Ec);
  if (deltaR == std::complex<double>(0.0, 0.0)) return out;
  // S~ and P~ of the real background, as the channel's row has them (ChannelTable::Compute)
  ChannelFunc channelFunc(pair, radius);
  double S, P = 0.0;
  if (channelFunc.IsClosed(Ec)) {
    S = channelFunc.RealShift(l, two_j, Ec);
  } else {
    CoulFunc coulomb(pair);
    P = coulomb.Penetrability(l, two_j, radius, Ec);
    S = coulomb.PEShift(l, two_j, radius, Ec);
  }
  const std::complex<double> lb(S - phys::BackgroundOf(*pair->GetHybridPotential(), l, two_j)->boundary, P);
  const std::complex<double> d = 1.0 - deltaR * lb;
  if (std::abs(d) == 0.0) return out;  // complete absorption at one energy: FoldInteriorTerms keeps the row too
  out.acts = true;
  out.inverseD = 1.0 / d;
  out.s = std::sqrt((1.0 - deltaR * std::conj(lb)) / d);
  return out;
}
