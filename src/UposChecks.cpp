// The set-up checks of a data set with a secondary gamma ray (UposChecks.h), called by WorkingCopy::Fill and MakePoints.
#include "UposChecks.h"

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>

#include "CompoundSystem.h"
#include "Config.h"
#include "PPair.h"
#include "Segment.h"
#include "TermSettings.h"

static std::string Text(double x) {
  std::ostringstream o;
  o << x;
  return o.str();
}

/*!
 * A UPOS (secondary-gamma) segment given as a lab differential is converted with the kinematics of particle b, the
 * light ejectile of the exit pair, which is right for a gamma measured in coincidence with it and not otherwise
 * (segments.rst, UPOS).  Say so instead of converting silently (audit 2026-10-25, item 31).
 */
void UPOSLabNote(const CompoundSystem *compound, const Segment &segment, int key, bool isTest, const Config &configure) {
  if (!segment.IsUPOS() || segment.IsSecondaryParticle() || !segment.IsDifferential() || segment.IsCMDifferential() ||
      segment.IsPhase())
    return;
  // A capture cascade is converted as a capture gamma ray (emitted by the recoiling compound system; the recoil from
  // the primary photon is neglected), which is what the secondary gamma ray is.
  if (compound->IsPairKey(segment.GetExitKey()) &&
      compound->GetPair(compound->GetPairNumFromKey(segment.GetExitKey()))->GetPType() == 10)
    return;
  configure.outStream << "WARNING: " << (isTest ? "test segment #" : "segment #") << key
                      << " (UPOS, lab differential): the lab angle is converted with the kinematics of particle b, "
                      << "the light ejectile of the exit pair (not the gamma's); give c.m. angles if that is not meant."
                      << std::endl;
}

/*!
 * A secondary particle (secondary_particle: l, channel spin s, delta of l + 2) from the state J of the exit pair's heavy
 * partner (the capture final state on a capture pair): l and s must couple to J (and l + 2 too when delta is not 0),
 * or every R_k would vanish without a word.  A laboratory angle is refused: the particle comes from a moving
 * emitter whose velocity depends on the unobserved primary direction, a two-step conversion not built yet; the angle
 * of the c.m. data is that of the secondary in the rest frame of the emitter, relative to the beam.
 */
static bool SecondaryParticleAllowed(const PPair *exitPair, const Segment &segment, int key, bool isTest,
                                     const Config &configure) {
  const double J = exitPair->GetJ(2), s = segment.GetIc();
  const int l = segment.GetSecondaryDecayL();
  auto couples = [&](int ll) {  // a triangle, and l + s + J an integer
    return std::fabs(ll - s) <= J + 1e-9 && J <= ll + s + 1e-9 && std::lround(2. * (J + s)) % 2 == 0;
  };
  std::string why;
  if (!couples(l))
    why = "l = " + std::to_string(l) + " and s = " + Text(s) + " do not couple to the decaying state's J = " + Text(J);
  else if (segment.GetDelta() != 0. && !couples(l + 2))
    why = "delta mixes l + 2 = " + std::to_string(l + 2) + ", which with s = " + Text(s) + " does not couple to J = " +
          Text(J) + "; give delta 0";
  else if (segment.IsDifferential() && !segment.IsCMDifferential() && !segment.IsPhase())
    why = "a laboratory angle needs the two-step kinematics of the moving emitter (not built yet); give the angle in "
          "the emitter's rest frame as theta_cm";
  else if (segment.IsAnalyzingPower())
    why = "an analyzing power of a secondary particle is not implemented";
  if (why.empty()) return true;
  configure.outStream << "ERROR: " << (isTest ? "test segment #" : "segment #") << key << " (secondary_particle): " << why
                      << "." << std::endl;
  return false;
}

/*!
 * A secondary gamma ray (secondary_gamma: L, Ic, delta of L + 1) from the state J of the exit pair's heavy partner
 * (the capture final state on a capture pair): a photon of multipolarity L >= 1 must couple J to Ic (and L + 1 too
 * when delta is not 0), or every R_k vanishes and the data set is 0 at every angle without a word (with delta, the
 * L + 1 part vanishes and the rest is divided by 1 + delta^2).
 */
static bool SecondaryGammaAllowed(const PPair *exitPair, const TermSettings &term, int key, bool isTest,
                                  const Config &configure) {
  const double residual = exitPair->GetJ(2), Ic = term.ic;
  const double J = term.viaL > 0 ? term.viaJ : residual;  // the state that emits the observed gamma ray
  const int L = term.secondaryDecayL;
  auto couples = [](double from, double to, int ll) {  // a triangle, and from + to an integer
    return ll >= 1 && std::fabs(from - to) <= ll + 1e-9 && ll <= from + to + 1e-9 &&
           std::lround(2. * (from + to)) % 2 == 0;
  };
  std::string why;
  if (L < 1)
    why = "L = " + std::to_string(L) + " is not a photon's multipolarity (L >= 1)";
  else if (term.viaL > 0 && !couples(residual, J, term.viaL))
    why = "via_L = " + std::to_string(term.viaL) + " does not couple the residual state's J = " + Text(residual) +
          " to via_J = " + Text(J);
  else if (term.viaL > 0 && term.viaDelta != 0. && !couples(residual, J, term.viaL + 1))
    why = "via_delta mixes via_L + 1 = " + std::to_string(term.viaL + 1) + ", which does not couple J = " +
          Text(residual) + " to via_J = " + Text(J) + "; give via_delta 0";
  else if (!couples(J, Ic, L))
    why = "L = " + std::to_string(L) + " does not couple the decaying state's J = " + Text(J) + " to Ic = " + Text(Ic);
  else if (term.delta != 0. && !couples(J, Ic, L + 1))
    why = "delta mixes L + 1 = " + std::to_string(L + 1) + ", which does not couple J = " + Text(J) + " to Ic = " +
          Text(Ic) + "; give delta 0";
  if (why.empty()) return true;
  configure.outStream << "ERROR: " << (isTest ? "test segment #" : "segment #") << key
                      << " (secondary_gamma, exit pair " << exitPair->GetPairKey() << "): " << why << "." << std::endl;
  return false;
}

/*!
 * The UPOS coefficient (CompoundSystem, Brune and deBoer 2020 Eq. 22) is written for a secondary gamma ray from the HEAVY
 * partner of the exit pair: its final-state spin is J2.  With the light particle excited (column 32 of the
 * <levels> line, 2026-11-05) the gamma ray would come from the light particle, which that formula does not
 * describe -- refuse instead of computing the heavy partner's correlation silently.
 */
static bool TermAllowed(const CompoundSystem *compound, const Segment &segment, const TermSettings &term, int key,
                        bool isTest, const Config &configure);

bool UPOSAllowed(const CompoundSystem *compound, const Segment &segment, int key, bool isTest, const Config &configure) {
  if (!segment.IsUPOS() || !compound->IsPairKey(segment.GetExitKey())) return true;
  TermSettings own;  // before the segment is filled it has no term settings: its members
  own.exitKey = segment.GetExitKey();
  own.secondaryDecayL = segment.GetSecondaryDecayL();
  own.ic = segment.GetIc();
  own.delta = segment.GetDelta();
  own.viaL = segment.GetSecondaryVia().L;
  own.viaJ = segment.GetSecondaryVia().J;
  own.viaDelta = segment.GetSecondaryVia().delta;
  return TermAllowed(compound, segment, own, key, isTest, configure);
}

bool UPOSTermAllowed(const CompoundSystem *compound, const Segment &segment, int t, int key, bool isTest,
                     const Config &configure) {
  return TermAllowed(compound, segment, *segment.TermSettingsOf(t), key, isTest, configure);
}

static bool TermAllowed(const CompoundSystem *compound, const Segment &segment, const TermSettings &term, int key,
                        bool isTest, const Config &configure) {
  const int exitKey = term.exitKey;
  if (!segment.IsUPOS() || !compound->IsPairKey(exitKey)) return true;
  const PPair *exitPair = compound->GetPair(compound->GetPairNumFromKey(exitKey));
  if (exitPair->GetPType() != 10 && exitPair->GetLightExE() != 0.) {
    configure.outStream << "ERROR: " << (isTest ? "test segment #" : "segment #") << key << " (UPOS): exit pair "
                        << exitKey << " has an excited light particle (column 32, " << exitPair->GetLightExE()
                        << " MeV); the secondary-gamma correlation is implemented for the decay of the heavy partner "
                        << "only." << std::endl;
    return false;
  }
  const bool particle = segment.IsSecondaryParticle();
  if (particle && !SecondaryParticleAllowed(exitPair, segment, key, isTest, configure)) return false;
  if (!particle && !SecondaryGammaAllowed(exitPair, term, key, isTest, configure)) return false;
  if (exitPair->GetPType() == 10) {
    // A capture cascade (the secondary gamma ray of the capture final state, primary photon unobserved).
    std::string why;
    if (compound->Mode(exitPair->GetNucleus()).rmc)
      why = "not with the R-matrix-for-capture formalism (--use-rmc)";
    else if (segment.GetLineWindow() > 0.0)
      why = "not together with a line window (the line-shape integration has no secondary-gamma form yet)";
    else if (segment.IsAnalyzingPower())
      why = "an analyzing power of the secondary gamma ray is not implemented";
    if (why.empty()) return true;
    configure.outStream << "ERROR: " << (isTest ? "test segment #" : "segment #") << key
                        << " (UPOS on a capture pair, the secondary gamma ray of a capture cascade): " << why << "."
                        << std::endl;
    return false;
  }
  return true;
}
