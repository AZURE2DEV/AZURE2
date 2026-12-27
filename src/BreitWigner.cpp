// The Breit-Wigner calculation mode, use_mlbw=1 or use_slbw=1 (BreitWigner.h): the cross sections of ENDF's LRF=2 and
// LRF=1 resolved-resonance formats from the levels and the channel rows of a point, and what the mode refuses.
#include "BreitWigner.h"

#include <cmath>
#include <complex>
#include <sstream>
#include <string>
#include <vector>

#include "AChannel.h"
#include "ALevel.h"
#include "CompoundSystem.h"
#include "Config.h"
#include "EngineChannelFunctions.h"
#include "JGroup.h"
#include "LevelInputs.h"
#include "LevelState.h"
#include "PPair.h"
#include "Results.h"
#include "Site.h"
#include "azure2/experiment/ProjectReader.h"
#include "azure2/physics/BreitWigner.h"

namespace {

// The width of channel ch of level la of group j at the point (MeV): 2 P gamma^2 for a particle channel (P = 0 below
// its threshold, ENDF-102 p. 349: "Pl(E < 0) is zero" in an exit channel), 2 gamma^2 for a photon channel that is
// open (GG, constant: eq. D.4) and for a fission channel (GF, constant: eq. D.6).
double ChannelWidth(const CompoundSystem *compound, const LevelState &state, const Site *point, int j, int la,
                    int ch) {
  const double g = state.Gamma(j, la, ch);
  if (g == 0.0) return 0.0;
  const PPair *pair = compound->GetPair(compound->GetJGroup(j)->GetChannel(ch)->GetPairNum());
  const double sqrtP = point->GetSqrtPenetrability(j, ch);
  if (pair->GetPType() == 0) return 2.0 * sqrtP * sqrtP * g * g;
  return sqrtP > 0.0 ? 2.0 * g * g : 0.0;
}

}  // namespace

void BreitWignerCrossSection(const CompoundSystem *compound, const LevelState &state, Site *point,
                             azure2::Results &results) {
  const int aa = compound->GetPairNumFromKey(point->GetEntranceKey());
  const int exitPair = compound->GetPairNumFromKey(point->GetExitKey());
  const PPair *entrance = compound->GetPair(aa);
  const NucleusMode &mode = compound->Mode(entrance->GetNucleus());  // use_mlbw or use_slbw, use_shift of the nucleus
  const bool total = point->IsTotal(), elastic = exitPair == aa;
  const double e = point->GetCMEnergy() + entrance->GetSepE() + entrance->GetExE();  // E_x of the compound nucleus
  const double i1i2 = entrance->GetI1I2Factor();
  double sum = 0.0;  // in units of pi/k^2
  std::vector<azure2::physics::BreitWignerLevel> levels;
  std::vector<double> exitWidths;
  for (int j = 1; j <= compound->NumJGroups(); j++) {
    const JGroup *group = compound->GetJGroup(j);
    if (!group->IsInRMatrix() || group->GetNucleus() != entrance->GetNucleus()) continue;
    const double g = (2.0 * group->GetJ() + 1.0) * i1i2;
    for (int c = 1; c <= group->NumChannels(); c++) {
      const AChannel *channel = group->GetChannel(c);
      if (channel->GetPairNum() != aa) continue;
      // S_c(E) of the entrance channel: the row's L^0 = S - B + i P (S = B = 0 with use_shift=0)
      const double shiftAtE = std::real(point->GetLoElement(j, c)) + channel->GetBoundaryCondition();
      levels.clear();
      exitWidths.clear();
      for (int la = 1; la <= group->NumLevels(); la++) {
        if (!group->GetLevel(la)->IsInRMatrix()) continue;
        azure2::physics::BreitWignerLevel level;
        double widthExit = 0.0, widthEntrancePair = 0.0;
        for (int ch = 1; ch <= group->NumChannels(); ch++) {
          const double w = ChannelWidth(compound, state, point, j, la, ch);
          level.width_total += w;
          const int pairNum = group->GetChannel(ch)->GetPairNum();
          if (ch == c) level.width_c = w;
          if (pairNum == aa) widthEntrancePair += w;
          if (pairNum == exitPair) widthExit += w;
        }
        const double gamma = state.Gamma(j, la, c);
        level.e_prime = state.E(j, la);
        if (mode.shift && gamma != 0.0) {
          // eq. D.9: the shift factor at |E_lambda c| by the positive-energy formula (ENDF-102 p. 348)
          const double atLevel = std::fabs(state.E(j, la) - entrance->GetSepE() - entrance->GetExE());
          const double shiftAtLevel = ParticleChannelValues(*entrance, channel->GetL(),
                                                            entrance->SpinOrbitTwoJ(group->GetJ()),
                                                            channel->GetRadius(), atLevel)
                                          .S;
          level.e_prime = azure2::physics::bw_primed_energy(state.E(j, la), gamma * gamma, shiftAtLevel, shiftAtE);
        }
        levels.push_back(level);
        // total: every reaction, the level's width outside the entrance pair (one channel of a pair per level)
        exitWidths.push_back(total ? level.width_total - widthEntrancePair : widthExit);
      }
      const std::complex<double> phase = point->GetExpHardSpherePhase(j, c);
      if (elastic || total)
        sum += g * (mode.mlbw ? azure2::physics::mlbw_elastic(e, phase, levels)
                                      : azure2::physics::slbw_elastic(e, phase, levels));
      if (!elastic || total)
        for (std::size_t k = 0; k < levels.size(); k++)
          sum += g * azure2::physics::bw_reaction_term(e, levels[k], exitWidths[k]);
    }
  }
  // pi/k^2 in fm^2 (the geometrical factor), / 100: barns; (1 + delta_12) of an identical entrance pair as the level
  // matrix's angle-integrated cross section (GenMatrixFunc.cpp)
  const double barns = point->GetGeometricalFactor() * sum / 100.0 * entrance->GetEntranceSymmetryFactor();
  point->SetFitCrossSection(results, barns);
  point->SetFitE1CrossSection(results, 0.0);
  point->SetFitE2CrossSection(results, 0.0);
}

namespace {

std::string ObservableProblem(const azure2::experiment::ReactionSpec &r) {
  using azure2::experiment::Observable;
  if (r.thm) return "a THM (half-off-shell) observable";
  if (r.lineWindow_keV > 0.0) return "capture into a broad final state (line_window)";
  switch (r.observable) {
    case Observable::CrossSection:
    case Observable::TotalCapture: return "";
    case Observable::CrossSectionE1:
    case Observable::CrossSectionE2: return "the E1 or E2 part of capture";
    case Observable::DifferentialLab:
    case Observable::DifferentialCM: return "a differential cross section";
    case Observable::AnalyzingPower: return "an analyzing power or spin observable";
    case Observable::GammaProfile: return "a gamma-ray profile";
    case Observable::PhaseShift: return "a phase shift";
    case Observable::AngularCoefficients:
    case Observable::AngularDistribution: return "angular-distribution coefficients";
  }
  return "an observable of an unknown kind";
}

// Whether the reaction of a data set or an extrapolation has a term whose entrance pair forms a Breit-Wigner nucleus.
bool InBreitWignerNucleus(const CompoundSystem &compound, const azure2::experiment::ReactionSpec &r) {
  auto of = [&compound](int key) {
    const PPair *pair = compound.GetPairFromKey(key);
    return pair && compound.Mode(pair->GetNucleus()).BreitWigner();
  };
  bool any = of(r.entranceKey);
  for (const azure2::experiment::ComponentSpec &c : r.components) any = any || of(c.entranceKey);
  return any;
}

}  // namespace

int RefuseOutsideBreitWigner(const CompoundSystem &compound, const LevelInputs &inputs, const Config &configure) {
  if (!compound.Modes().AnyBreitWigner()) return 0;
  // the nuclei in the mode, for the message: the project's option, or the nucleus_mode records' nuclei
  std::string mode;
  for (int n = 1; n <= compound.NumNuclei(); n++) {
    const NucleusMode &m = compound.Mode(n);
    if (!m.BreitWigner()) continue;
    const std::string one = m.mlbw ? "use_mlbw=1 (multilevel Breit-Wigner)" : "use_slbw=1 (single-level Breit-Wigner)";
    if (!compound.Modes().Mixed()) {
      mode = one;
      break;
    }
    mode += (mode.empty() ? "" : ", ") + one + " of the nucleus " + compound.NucleusLabel(n);
  }
  auto inMode = [&compound](int nucleus) { return compound.Mode(nucleus).BreitWigner(); };
  std::ostringstream why;
  for (int p = 1; p <= compound.NumPairs() && why.str().empty(); p++) {
    const PPair *pair = compound.GetPair(p);
    if (!inMode(pair->GetNucleus())) continue;
    if (pair->GetPType() == 20) why << "pair " << pair->GetPairKey() << " is a beta-decay pair";
    if (pair->GetPType() == 0 && pair->GetZ(1) * pair->GetZ(2) != 0)
      why << "pair " << pair->GetPairKey() << " is a charged-particle pair (Coulomb penetrabilities and phases are "
          << "not in ENDF's Breit-Wigner formulas)";
  }
  for (int j = 1; j <= compound.NumJGroups() && why.str().empty(); j++) {
    const JGroup *group = compound.GetJGroup(j);
    if (!inMode(group->GetNucleus())) continue;
    for (int la = 1; la <= group->NumLevels() && why.str().empty(); la++) {
      if (group->GetLevel(la)->IsECLevel())
        why << "the J=" << group->GetJ() << " level at " << inputs.E(j, la) << " MeV is a final state of external "
            << "capture";
      for (int c1 = 1; c1 <= group->NumChannels() && why.str().empty(); c1++)
        for (int c2 = c1 + 1; c2 <= group->NumChannels(); c2++) {
          const AChannel *a = group->GetChannel(c1), *b = group->GetChannel(c2);
          if (a->GetPairNum() != b->GetPairNum() || compound.GetPair(a->GetPairNum())->GetPType() != 0) continue;
          if (inputs.Gamma(j, la, c1) != 0.0 && inputs.Gamma(j, la, c2) != 0.0) {
            why << "the J=" << group->GetJ() << " level at " << inputs.E(j, la) << " MeV has nonzero amplitudes on two "
                << "channels of pair " << compound.GetPair(a->GetPairNum())->GetPairKey()
                << " (a Breit-Wigner resonance has one neutron width)";
            break;
          }
        }
    }
  }
  if (why.str().empty() && configure.project) {
    const auto &built = configure.project->built;
    // an external_r record on a channel of a nucleus in the mode; the records after it have no rule per nucleus and
    // are refused with any nucleus in the mode
    bool externalR = false;
    for (int j = 1; j <= compound.NumJGroups(); j++)
      for (int c = 1; c <= compound.GetJGroup(j)->NumChannels() && inMode(compound.GetJGroup(j)->GetNucleus()); c++)
        externalR = externalR || compound.GetJGroup(j)->GetChannel(c)->GetExternalR();
    if (externalR || (!built.externalR.empty() && !compound.Modes().Mixed()))
      why << "<externalR> holds external_r records";
    if (why.str().empty() && !built.gammaDecays.empty()) why << "<gammaDecays> holds gamma_decay records";
    if (why.str().empty() && !built.modelData.empty()) why << "<modelData> holds datum records (level-matrix quantities)";
    if (why.str().empty() && !built.isospin.Empty()) why << "<isospin> holds isospin records";
    if (why.str().empty() && (configure.paramMask & Config::CALCULATE_REACTION_RATE))
      why << "the reaction rate is not computed in this mode";
    if (why.str().empty() && (configure.paramMask & Config::CALCULATE_WITH_DATA)) {
      for (const auto &item : built.data.datasets.items) {
        const bool in = item.spec.active && InBreitWignerNucleus(compound, item.spec.reaction);
        const std::string problem = in ? ObservableProblem(item.spec.reaction) : "";
        if (!problem.empty()) {
          why << "data set " << item.spec.key << " is " << problem;
          break;
        }
      }
    } else if (why.str().empty()) {
      for (const auto &item : built.extrapolations.extrapolations.items) {
        const bool in = item.spec.active && InBreitWignerNucleus(compound, item.spec.reaction);
        const std::string problem = in ? ObservableProblem(item.spec.reaction) : "";
        if (!problem.empty()) {
          why << "extrapolation " << item.spec.key << " is " << problem;
          break;
        }
      }
    }
  }
  if (why.str().empty()) return 0;
  configure.outStream << "ERROR: " << mode << " computes the angle-integrated and total cross sections of neutral "
                      << "pairs (ENDF-102 Appendix D.1.1-D.1.2); " << why.str() << ". Remove it or calculate with "
                      << "the level matrix (use_mlbw=0, use_slbw=0)." << std::endl;
  return -1;
}
