// The checks of a compound nucleus and their messages (CompoundSystemChecks.h).  Reads the nucleus through const access only.
#include "CompoundSystemChecks.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <optional>
#include <vector>

#include "AChannel.h"
#include "ALevel.h"
#include "CoulFunc.h"
#include "Kinematics.h"
#include "CompoundSystem.h"
#include "Config.h"
#include "Constants.h"
#include "InteriorTermsRow.h"
#include "JGroup.h"
#include "PPair.h"
#include "ParameterLabel.h"
#include "azure2/physics/Constants.h"
#include "azure2/physics/HybridPotential.h"
#include "azure2/physics/LevelParameters.h"

namespace {

/// Why a wave with interior terms (absorption, a depth slope; potential_background.md section 15) cannot be computed
/// with this configuration, or "".  The terms are folded into the channel's row for the level route with the shift
/// function; the other routes read sqrt(P) and the phase of the real potential.
std::string InteriorTermsRefusal(const AChannel *channel, const Config &configure) {
  if (!(configure.paramMask & Config::USE_AMATRIX))
    return "the R-matrix route is chosen (<config>, A-matrix false), which is not built for them";
  if (!configure.useShift) return "use_shift=0 leaves out the shift function their fold is defined with";
  if (configure.paramMask & Config::USE_PARK_FORMALISM)
    return "Park's parameters need a second derivative of the shift function, which is not built for them";
  if (configure.useMLBW || configure.useSLBW) return "a Breit-Wigner mode is on";
  if (channel->GetExternalR())
    return "the channel also has an external_r record (the two folds are not built together)";
  return "";
}

}  // namespace

int CheckInteriorTermsCapture(const CompoundSystem &compound, const Config &configure) {
  bool any = false;
  for (int p = 1; p <= compound.NumPairs() && !any; p++)
    if (const std::optional<azure2::physics::HybridPotential> &pot = compound.GetPair(p)->GetHybridPotential())
      for (const azure2::physics::PartialWave &w : pot->waves)
        any = any || (w.interior_terms &&
                      (w.interior_terms->absorption_MeV != 0.0 || w.interior_terms->depth_slope != 0.0));
  if (!any) return 0;
  const char *lead =
      "ERROR (E_POTENTIAL_WAVE): absorption or depth_slope inside the channel radius with external capture: ";
  const char *where = " (potential_background.md section 15.5).";
  if (configure.paramMask & Config::CALCULATE_REACTION_RATE) {
    configure.outStream << lead << "the reaction-rate mode is not built for them" << where << std::endl;
    return -1;
  }
  for (int j = 1; j <= compound.NumJGroups(); j++) {
    const JGroup *group = compound.GetJGroup(j);
    for (int la = 1; la <= group->NumLevels(); la++) {
      const ALevel *level = group->GetLevel(la);
      if (!level->IsECLevel()) continue;
      for (int ch = 1; ch <= group->NumChannels(); ch++) {
        const AChannel *c = group->GetChannel(ch);
        if (c->GetRadType() != 'P') continue;
        const PPair *pair = compound.GetPair(c->GetPairNum());
        const double ec = (level->FileE() - pair->GetSepE()) - pair->GetExE();
        const std::string state = "the final state at E_x = " + std::to_string(level->FileE()) + " MeV";
        if (ec > 0.0) {
          configure.outStream << lead << state << " is unbound in pair " << pair->GetPairKey()
                              << ", and the line of an unbound final state is not built for them" << where << std::endl;
          return -1;
        }
        const int l = c->GetL(), twoJ = pair->SpinOrbitTwoJ(group->GetJ());
        if (InteriorTermsDeltaR(pair, l, twoJ, c->GetRadius(), ec) != std::complex<double>(0.0, 0.0)) {
          configure.outStream << lead << state << " has a channel in the wave l = " << l << " of pair "
                              << pair->GetPairKey() << ", whose terms act at its energy: a bound state is a state of "
                              << "the real potential.  Switch the absorption on above a threshold (absorption_above, "
                              << "absorption_onset) and give that wave no depth_slope" << where << std::endl;
          return -1;
        }
      }
    }
  }
  return 0;
}

int CheckPotentialWaves(const CompoundSystem &compound, const Config &configure) {
  for (int p = 1; p <= compound.NumPairs(); p++) {
    const PPair *pair = compound.GetPair(p);
    const std::optional<azure2::physics::HybridPotential> &pot = pair->GetHybridPotential();
    if (!pot || pot->waves.empty()) continue;
    std::vector<bool> used(pot->waves.size(), false);
    for (int j = 1; j <= compound.NumJGroups(); j++) {
      const JGroup *group = compound.GetJGroup(j);
      for (int ch = 1; ch <= group->NumChannels(); ch++) {
        const AChannel *c = group->GetChannel(ch);
        if (c->GetRadType() != 'P' || c->GetPairNum() != p) continue;
        const int l = c->GetL(), twoJ = pair->SpinOrbitTwoJ(group->GetJ());
        const azure2::physics::PartialWave *w = azure2::physics::FindWave(*pot, l, twoJ);
        if (!w) continue;
        used[w - pot->waves.data()] = true;
        if (!w->background) continue;
        const std::string what = "pair " + std::to_string(pair->GetPairKey()) + ", wave l = " + std::to_string(l) +
                                 (w->two_j >= 0 ? ", J = " + std::to_string(w->two_j) + "/2" : std::string());
        if (c->GetRadius() > pot->matching_radius_fm) {
          configure.outStream << "ERROR (E_POTENTIAL_WAVE): " << what << ": an interior background at the channel radius "
                              << c->GetRadius() << " fm, beyond the matching radius " << pot->matching_radius_fm
                              << " fm, where the potential does not act: it would be ignored.  Raise matching_radius or "
                                 "lower the channel radius." << std::endl;
          return -1;
        }
        if (HasInteriorTerms(pair, l, twoJ, c->GetRadius())) {
          const std::string refusal = InteriorTermsRefusal(c, configure);
          if (!refusal.empty()) {
            configure.outStream << "ERROR (E_POTENTIAL_WAVE): " << what << ": absorption or depth_slope inside the "
                                << "channel radius, and " << refusal << " (potential_background.md section 15)."
                                << std::endl;
            return -1;
          }
        }
        if (!w->background->subtract_nodes.empty()) {
          try {
            azure2::physics::SubtractedBoxStates(azure2::physics::ForPartialWave(*pot, l, twoJ), pair->GetZ(1),
                                                 pair->GetZ(2), pair->GetRedMass() * uconv, l, pair->SpinOrbitFactor(l, twoJ),
                                                 c->GetRadius(), *w->background);
          } catch (const std::exception &e) {
            configure.outStream << "ERROR (E_POTENTIAL_WAVE): " << what << ", channel radius " << c->GetRadius()
                                << " fm: subtract names a box state the potential does not have there (" << e.what()
                                << ").  Name the node number of a state the box has (potential_background.md section 3)."
                                << std::endl;
            return -1;
          }
        }
      }
    }
    for (size_t i = 0; i < pot->waves.size(); i++)
      if (!used[i])
        configure.outStream << "WARNING: pair " << pair->GetPairKey() << ": the wave l = " << pot->waves[i].l
                            << (pot->waves[i].two_j >= 0 ? ", J = " + std::to_string(pot->waves[i].two_j) + "/2" : std::string())
                            << " of its potential is no channel of the model: it does nothing." << std::endl;
  }
  return 0;
}

/*!
 * An identical pair with spin (p+p, d+d, 3He+3He) may not have a channel forbidden by Bose/Fermi symmetry, one with
 * L+S odd.  With spin the elastic cross section symmetrizes each pathway by 1 + (-1)^(L'+S'), which the cross-section
 * route applies as a factor 4 on every channel it is given: a forbidden channel would be counted four times instead of
 * not at all, and the result would be wrong without any sign of it.  Such channels were also what the previous fermion
 * rule, (-1)^(L+S) = -1, asked for (3S1 instead of 1S0 in p+p), so an old model is stopped here with the reason rather
 * than silently re-interpreted.  For spin-0 pairs such a channel only draws a warning (WarnForbiddenSpinlessChannels).
 */
int RefuseForbiddenIdenticalChannels(const CompoundSystem &compound, const Config &configure) {
  int bad = 0;
  for (int j = 1; j <= compound.NumJGroups(); j++) {
    const JGroup *jg = compound.GetJGroup(j);
    for (int ch = 1; ch <= jg->NumChannels(); ch++) {
      const AChannel *channel = jg->GetChannel(ch);
      if (channel->GetRadType() != 'P') continue;
      const PPair *pp = compound.GetPair(channel->GetPairNum());
      if (!pp->HasSpinDependentExchange()) continue;
      const int twoS = (int)std::lround(2.0 * channel->GetS());
      if ((channel->GetL() + twoS / 2) % 2 == 0) continue;
      configure.outStream << "ERROR: Identical-particle pair (Z=" << pp->GetZ(1)
                          << ", A=" << pp->GetM(1) << ", j=" << pp->GetJ(1)
                          << ") has a channel with J=" << jg->GetJ()
                          << ", L=" << channel->GetL() << ", S=" << channel->GetS()
                          << ", which Bose/Fermi symmetry forbids (L+S must be even)."
                          << std::endl;
      bad++;
    }
  }
  if (bad) {
    configure.outStream << "       Remove them from the model: allowed channels have L+S even (1S0, 3P0,1,2, 1D2, ... for p+p)."
                        << std::endl;
    return -1;
  }
  return 0;
}

/*!
 * Bose/Fermi symmetry requires L+S even (for bosons the same as (-1)^(L+S) == +1).  Such channels still contribute to
 * the calculation, but the result does not respect identical-particle symmetry.  Only spin-0 pairs get this far: for a
 * pair with spin CompoundSystem::Fill has refused the model (RefuseForbiddenIdenticalChannels).
 */
void WarnForbiddenSpinlessChannels(const CompoundSystem &compound, const Config &configure) {
  for (int j = 1; j <= compound.NumJGroups(); j++) {
    const JGroup *jg = compound.GetJGroup(j);
    for (int ch = 1; ch <= jg->NumChannels(); ch++) {
      const AChannel *channel = jg->GetChannel(ch);
      if (channel->GetRadType() != 'P') continue;
      const PPair *pp = compound.GetPair(channel->GetPairNum());
      if (!pp->IsIdentical()) continue;
      int chL = channel->GetL();
      int chS_twice = (int)(2.0 * channel->GetS() + 0.5);
      // Half-integer S in an identical pair would only arise for half-integer-spin particles in an asymmetric
      // coupling; the even/odd test is skipped there to avoid false positives.
      if (chS_twice % 2 != 0) continue;
      if ((chL + chS_twice / 2) % 2 != 0) {
        configure.outStream << "**WARNING: Identical-particle pair (Z="
                            << pp->GetZ(1) << ", A=" << pp->GetM(1)
                            << ") has channel with L=" << chL
                            << ", S=" << channel->GetS()
                            << " violating Bose/Fermi symmetry "
                            << "(L+S must be even). This channel should be removed from the input."
                            << std::endl;
      }
    }
  }
}

/*!
 * Legendre orders above Config::maxLOrder are never computed, so a particle channel with l > maxLOrder/2 contributes
 * terms (l + l' > maxLOrder) that are silently dropped from every differential cross section (angle-integrated values
 * are complete).  Said once per such channel (checklist t3-24).
 */
void WarnTruncatedLegendreOrders(const CompoundSystem &compound, const Config &configure) {
  for (int j = 1; j <= compound.NumJGroups(); j++) {
    const JGroup *jg = compound.GetJGroup(j);
    for (int ch = 1; ch <= jg->NumChannels(); ch++) {
      const AChannel *channel = jg->GetChannel(ch);
      if (channel->GetRadType() != 'P' || 2 * channel->GetL() <= Config::maxLOrder) continue;
      configure.outStream << "**WARNING: channel l = " << channel->GetL() << " (J = " << jg->GetJ() << ", pair "
                          << compound.GetPair(channel->GetPairNum())->GetPairKey() << ") exceeds " << Config::maxLOrder / 2
                          << ": Legendre terms above order " << Config::maxLOrder
                          << " are not computed, so differential cross sections involving it are truncated." << std::endl;
    }
  }
}

/*!
 * Separation energies against masses, per compound nucleus (DeBoer 2026-10-29): S_b - S_a should equal
 * (m1b + m2b - m1a - m2a) c^2.  Thresholds come from the separation energies and the kinematics from the masses, so a
 * mismatch is never an error in the calculation, but it is how typos and mixed mass conventions show up.  Every
 * particle pair (pType 0) of a nucleus is compared with the first one.  Gamma and beta pairs are left out -- their
 * heavy mass is only a label (the photon energies come from excitation energies), and many projects enter it as a
 * mass number.  A mismatch within 5 keV of a multiple of the electron mass gets a hint: atomic and nuclear (or
 * bare-proton) masses mixed.  Nothing in the calculation changes.
 */
int WarnMassSeparationMismatch(const CompoundSystem &compound, const Config &configure) {
  const double me = azure2::physics::kElectronMass_MeV;
  const int kMaxListed = 3;
  // A pair whose masses are mass numbers (both integers, other than 12C's exact 12) carries no Q value: it is
  // reported once, not compared.
  auto massNumbers = [](const PPair *p) {
    auto integral = [](double m) { return std::fabs(m - std::round(m)) < 1e-6; };
    return integral(p->GetM(1)) && integral(p->GetM(2)) && !(std::round(p->GetM(1)) == 12 && std::round(p->GetM(2)) == 12);
  };
  int warnings = 0, unlisted = 0;
  std::map<int, int> reference;  // nucleus -> pair number of its first particle pair with real masses
  std::set<int> massNumberPairs;
  for (int i = 1; i <= compound.NumPairs(); i++) {
    const PPair *pb = compound.GetPair(i);
    if (pb->GetPType() != 0) continue;
    if (massNumbers(pb)) {
      massNumberPairs.insert(pb->GetPairKey());
      continue;
    }
    auto it = reference.find(pb->GetNucleus());
    if (it == reference.end()) {
      reference[pb->GetNucleus()] = i;
      continue;
    }
    const PPair *pa = compound.GetPair(it->second);
    const double fromS = pb->GetSepE() - pa->GetSepE();
    const double fromM = (pb->GetM(1) + pb->GetM(2) - pa->GetM(1) - pa->GetM(2)) * uconv;
    const double diff = fromS - fromM;
    if (!(std::fabs(diff) > kMassCheckTolerance)) continue;
    if (++warnings > kMaxListed) {
      ++unlisted;
      continue;
    }
    std::ostringstream msg;
    msg << std::setprecision(6) << "**WARNING: separation energies and masses disagree";
    if (compound.NumNuclei() > 1) msg << " in " << compound.NucleusLabel(pb->GetNucleus());
    msg << ": pair " << pb->GetPairKey() << " (S = " << pb->GetSepE() << " MeV, m1 + m2 = " << std::setprecision(10)
        << pb->GetM(1) + pb->GetM(2) << " u) and pair " << pa->GetPairKey() << " (S = " << std::setprecision(6)
        << pa->GetSepE() << " MeV, m1 + m2 = " << std::setprecision(10) << pa->GetM(1) + pa->GetM(2)
        << " u): the separation energies differ by " << std::fixed << std::setprecision(4) << fromS
        << " MeV, the masses by " << fromM << " MeV (" << std::showpos << std::setprecision(1) << diff * 1e3
        << std::noshowpos << " keV).";
    const double ne = diff / me;
    if (std::fabs(ne) > 0.5 && std::fabs(ne - std::round(ne)) * me < 5.0e-3)
      msg << "  That is " << std::lround(std::fabs(ne)) << " electron mass" << (std::lround(std::fabs(ne)) > 1 ? "es" : "")
          << ": atomic and nuclear masses mixed (a bare-proton 1.00728 u among atomic masses, for one).";
    msg << "  Thresholds use the separation energies and the kinematics the masses; take both from one mass table "
           "(S = m1 + m2 - M of the compound nucleus).";
    configure.outStream << msg.str() << std::endl;
  }
  if (unlisted > 0)
    configure.outStream << "**WARNING: " << unlisted << " more pair" << (unlisted > 1 ? "s" : "")
                        << " disagree in the same way (separation energies against masses)." << std::endl;
  if (!massNumberPairs.empty()) {
    std::ostringstream msg;
    msg << "**NOTE: pair" << (massNumberPairs.size() > 1 ? "s" : "");
    for (int k : massNumberPairs) msg << " " << k;
    msg << " use" << (massNumberPairs.size() > 1 ? "" : "s") << " mass numbers as masses: the kinematics are good to "
        << "about 0.1 % and the separation energies cannot be checked against them.";
    configure.outStream << msg.str() << std::endl;
  }
  return warnings;
}

/*!
 * The R-matrix description of radiative capture treats the photon channels perturbatively (the gamma widths are
 * assumed to make a negligible contribution to the total width entering the level matrix), so a level with
 * Gamma_gamma >~ 0.1 Gamma_particle is outside the range in which the calculated cross section can be trusted.  The
 * widths are the observed ones the levels hold (parameters.out's: open particle channels and photon channels, with the
 * level's normalization and the external part of the photon amplitude).  Bound channels and static moments carry no
 * width and are skipped; levels with no open particle channel are not checked.  One warning lists every flagged
 * level, worst first.
 */
void WarnLargeRadiativeWidths(const CompoundSystem &compound, const LevelInputs &inputs, const ObservedLevelTable &table, const Config &configure) {
  namespace phys = azure2::physics;
  const double warningRatio = 0.1;
  struct FlaggedLevel {
    double ratio;
    double radWidth;
    double particleWidth;
    std::string label;
  };
  std::vector<FlaggedLevel> flagged;

  for (int j = 1; j <= compound.NumJGroups(); j++) {
    const JGroup *theJGroup = compound.GetJGroup(j);
    if (!theJGroup->IsInRMatrix()) continue;
    for (int la = 1; la <= theJGroup->NumLevels(); la++) {
      const ALevel *theLevel = theJGroup->GetLevel(la);
      if (!theLevel->IsInRMatrix()) continue;
      const ObservedLevel &observed = table.Level(j, la);
      double particleWidth = 0.0;
      double radiativeWidth = 0.0;
      for (int ch = 1; ch <= theJGroup->NumChannels(); ch++) {
        if (static_cast<phys::ObservedKind>(observed.kind[ch - 1]) != phys::ObservedKind::Width) continue;
        const char type = theJGroup->GetChannel(ch)->GetRadType();
        if (type == 'P')
          particleWidth += fabs(observed.W[ch - 1]);
        else if (type == 'M' || type == 'E')
          radiativeWidth += fabs(observed.W[ch - 1]);
      }
      if (particleWidth <= 0.0 || radiativeWidth <= 0.0) continue;

      double ratio = radiativeWidth / particleWidth;
      if (ratio > warningRatio) {
        FlaggedLevel entry;
        entry.ratio = ratio;
        entry.radWidth = radiativeWidth;
        entry.particleWidth = particleWidth;
        entry.label = AZURELabel::Level(theJGroup, inputs.E(j, la), j, la);
        flagged.push_back(entry);
      }
    }
  }
  if (flagged.empty()) return;

  std::sort(flagged.begin(), flagged.end(), [](const FlaggedLevel &a, const FlaggedLevel &b) { return a.ratio > b.ratio; });
  const int numFlagged = (int)flagged.size();
  configure.outStream << std::endl
                      << "**WARNING: " << numFlagged << " level"
                      << ((numFlagged == 1) ? " has" : "s have")
                      << " a radiative width larger than " << warningRatio * 100.
                      << "% of the particle width." << std::endl
                      << "  R-Matrix capture assumes G_gamma << G_particle, so the calculated"
                      << " cross section may be incorrect for "
                      << ((numFlagged == 1) ? "this level." : "these levels.") << std::endl;
  // Cap the list so a badly-configured model cannot bury the rest of the log.
  const int maxListed = 10;
  const int listed = std::min(numFlagged, maxListed);
  for (int i = 0; i < listed; i++) {
    configure.outStream << "    " << flagged[i].label << std::endl
                        << "      G_gamma/G_particle = "
                        << std::scientific << std::setprecision(2) << flagged[i].ratio
                        << " (G_gamma = " << flagged[i].radWidth * 1e6
                        << " eV, G_particle = " << flagged[i].particleWidth * 1e6 << " eV)"
                        << std::endl;
    configure.outStream.unsetf(std::ios::scientific);
    configure.outStream.precision(6);
  }
  if (numFlagged > listed)
    configure.outStream << "    ...and " << (numFlagged - listed)
                        << " more level" << (((numFlagged - listed) == 1) ? "" : "s")
                        << " with a smaller ratio." << std::endl;
  configure.outStream << std::endl;
}

std::vector<PotentialState> BackgroundPotentialStates(const PPair &pair, int l, int twoJ, double radius, double low, double high) {
  namespace phys = azure2::physics;
  std::vector<PotentialState> states;
  const std::optional<phys::HybridPotential> &pot = pair.GetHybridPotential();
  if (!pot || !phys::BackgroundOf(*pot, l, twoJ) || radius > pot->matching_radius_fm || !(high > low)) return states;
  const phys::HybridPotential wave = phys::ForPartialWave(*pot, l, twoJ);
  const double mu = pair.GetRedMass() * uconv, ldoti = pair.SpinOrbitFactor(l, twoJ);
  const int z1 = pair.GetZ(1), z2 = pair.GetZ(2);
  CoulFunc coul(&pair);
  double P = 0.0;
  auto mismatch = [&](double E) {  // l - S, with the undressed waves outside the radius
    const double ell = phys::InteriorLogDerivative(wave, z1, z2, mu, l, ldoti, radius, E);
    if (E <= 0.0) return ell - phys::HybridBoundShift(wave, z1, z2, mu, l, ldoti, radius, -E);
    const struct CoulWaves w = coul(l, twoJ, radius, E);
    const double rho = Kinematics::Channel(&pair).Rho(radius, E), norm = w.F * w.F + w.G * w.G;
    P = rho / norm;
    return ell - rho * (w.F * w.dF + w.G * w.dG) / norm;
  };
  const double step = 0.05;
  const int n = std::max(1, static_cast<int>(std::ceil((high - low) / step)));
  double prevE = low, prev = mismatch(low);
  for (int i = 1; i <= n; i++) {
    const double E = low + (high - low) * i / n, g = mismatch(E);
    if (std::isfinite(g) && std::isfinite(prev) && g * prev < 0.0 && prevE * E > 0.0) {  // not across the threshold
      double lo = prevE, hi = E, glo = prev;
      for (int it = 0; it < 50; it++) {
        const double mid = 0.5 * (lo + hi), gm = mismatch(mid);
        if (gm * glo < 0.0) hi = mid;
        else {
          lo = mid;
          glo = gm;
        }
      }
      const double Er = 0.5 * (lo + hi);
      if (std::fabs(mismatch(Er)) < 1e-5) {  // a zero, not a pole of l
        PotentialState state;
        state.Ec = Er;
        bool counted = true;
        if (Er > 0.0) {
          const double h = std::min(1e-3, 0.25 * Er);
          const double slope = (mismatch(Er + h) - mismatch(Er - h)) / (2.0 * h);  // < 0: l falls, S rises
          mismatch(Er);
          state.width = slope < 0.0 ? 2.0 * P / -slope : 0.0;
          counted = slope < 0.0 && state.width <= 0.5 * Er;
        }
        if (counted) states.push_back(state);
      }
    }
    prevE = E;
    prev = g;
  }
  return states;
}

const PotentialState *StateUnderLevel(const std::vector<PotentialState> &states, double Ec, double levelWidth) {
  for (const PotentialState &state : states)
    if (std::fabs(Ec - state.Ec) <= std::max(std::max(levelWidth, state.width), 1e-3)) return &state;
  return nullptr;
}

int WarnLevelDoublesPotential(const CompoundSystem &compound, const LevelInputs &inputs, const ObservedLevelTable &table, const Config &configure) {
  namespace phys = azure2::physics;
  struct Key {
    int pair, l, twoJ;
    double radius;
    bool operator<(const Key &o) const { return std::tie(pair, l, twoJ, radius) < std::tie(o.pair, o.l, o.twoJ, o.radius); }
  };
  const double margin = kPotentialStateMargin;
  std::map<Key, std::vector<PotentialState>> statesOf;
  int flagged = 0;
  for (int j = 1; j <= compound.NumJGroups(); j++) {
    const JGroup *group = compound.GetJGroup(j);
    if (!group->IsInRMatrix()) continue;
    for (int ch = 1; ch <= group->NumChannels(); ch++) {
      const AChannel *channel = group->GetChannel(ch);
      if (channel->GetRadType() != 'P') continue;
      const PPair *pair = compound.GetPair(channel->GetPairNum());
      const int l = channel->GetL(), twoJ = pair->SpinOrbitTwoJ(group->GetJ());
      const phys::InteriorBackground *bg = pair->GetHybridPotential() ? phys::BackgroundOf(*pair->GetHybridPotential(), l, twoJ) : nullptr;
      if (!bg) continue;
      const double threshold = pair->GetSepE() + pair->GetExE();
      std::vector<int> levels;  // those with a width in this channel
      double low = 0.0, high = 0.0;
      for (int la = 1; la <= group->NumLevels(); la++) {
        if (!group->GetLevel(la)->IsInRMatrix() || table.Level(j, la).gamma[ch - 1] == 0.0) continue;
        const double Ec = table.Level(j, la).E - threshold;
        low = levels.empty() ? Ec : std::min(low, Ec);
        high = levels.empty() ? Ec : std::max(high, Ec);
        levels.push_back(la);
      }
      if (levels.empty()) continue;
      const Key key{channel->GetPairNum(), l, twoJ, channel->GetRadius()};
      if (!statesOf.count(key))
        statesOf[key] = BackgroundPotentialStates(*pair, l, twoJ, channel->GetRadius(), low - margin, high + margin);
      for (int la : levels) {
        const ObservedLevel &observed = table.Level(j, la);
        double levelWidth = 0.0;
        for (int c = 1; c <= group->NumChannels(); c++)
          if (group->GetChannel(c)->GetRadType() == 'P' && static_cast<phys::ObservedKind>(observed.kind[c - 1]) == phys::ObservedKind::Width)
            levelWidth += std::fabs(observed.W[c - 1]);
        const double Ec = observed.E - threshold;
        if (const PotentialState *found = StateUnderLevel(statesOf[key], Ec, levelWidth)) {
          const PotentialState &state = *found;
          const bool subtracted = !bg->subtract_nodes.empty();
          std::ostringstream msg;
          msg << std::setprecision(6) << (subtracted ? "NOTE: " : "**WARNING: ") << AZURELabel::Level(group, inputs.E(j, la), j, la)
              << " lies within one width of a " << (state.Ec > 0.0 ? "resonance" : "bound state") << " of the potential of pair "
              << channel->GetPairNum() << " (l = " << l << ") whose interior is the channel's background: E_x = "
              << state.Ec + threshold << " MeV";
          if (state.Ec > 0.0) msg << ", width " << state.width * 1e3 << " keV";
          msg << " (the level: " << observed.E << " MeV, particle width " << levelWidth * 1e3 << " keV)." << std::endl;
          if (subtracted)
            msg << "  The wave subtracts a box state of the potential (subtract " << bg->subtract_nodes.front()
                << "): the level stands for that state if the subtracted one is this one (potential_background.md section 3)."
                << std::endl;
          else {
            msg << "  The background already produces this state; a level on top of it describes it twice.  `subtract <n>` on"
                << " the wave takes the potential's state out (potential_background.md section 3)." << std::endl;
            flagged++;
          }
          configure.outStream << msg.str();
        }
      }
    }
  }
  return flagged;
}

UnsubtractedState UnsubtractedOwnState(const PPair &pair, int l, int twoJ, double radius, double Ec) {
  UnsubtractedState out;
  const std::optional<azure2::physics::HybridPotential> &pot = pair.GetHybridPotential();
  if (!pot || !(Ec < 0.0) || radius > pot->matching_radius_fm) return out;
  const azure2::physics::InteriorBackground *bg = azure2::physics::BackgroundOf(*pot, l, twoJ);
  if (!bg) return out;
  const azure2::physics::HybridPotential q = azure2::physics::ForPartialWave(*pot, l, twoJ);
  const double mu = pair.GetRedMass() * uconv, ldoti = pair.SpinOrbitFactor(l, twoJ);
  const int z1 = pair.GetZ(1), z2 = pair.GetZ(2);
  const azure2::physics::PotentialEigenvalue ev =
      azure2::physics::NearestEigenvalue(q, z1, z2, mu, l, ldoti, radius, Ec, std::min(2.0, -Ec));
  if (!ev.found || std::fabs(ev.E_MeV - Ec) > kOwnStateTolerance) return out;
  int nodes = 0;
  azure2::physics::IntegrateOutward(q, z1, z2, mu, l, ldoti, radius, ev.E_MeV, &nodes);
  for (int n : bg->subtract_nodes)
    if (n == nodes) return out;
  out.nodes = nodes;
  out.Ec = ev.E_MeV;
  return out;
}

std::string UnsubtractedOwnStateMessage(int pairKey, int l, int twoJ, double Ec, const UnsubtractedState &state) {
  std::ostringstream m;
  m.precision(10);
  m << "external capture into a final state at E_f = " << Ec << " MeV (c.m.) in the partial wave l = " << l
    << (twoJ >= 0 ? ", 2J = " + std::to_string(twoJ) : std::string()) << " of pair " << pairKey
    << ", which has an interior background: the potential binds that wave at " << state.Ec << " MeV, so the final state "
    << "is the potential's own " << state.nodes << "-node state, which the background already holds (its decaying "
    << "solution at a_c, W~_d, vanishes there).  Subtract it from the background (`subtract " << state.nodes
    << "` on that wave) so that the level replaces it (docs/upgrade/potential_background.md sections 3 and 14.10), or "
    << "take the background off that wave.";
  return m.str();
}
