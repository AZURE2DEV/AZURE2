// The set-up's check of a level on a state of a background potential, for --validate (LevelsOnPotential.h).
#include "LevelsOnPotential.h"

#include <cmath>
#include <map>
#include <memory>
#include <sstream>
#include <tuple>

#include "CompoundSystemChecks.h"
#include "PPair.h"
#include "azure2/experiment/ChannelRadii.h"
#include "azure2/experiment/FinalStates.h"
#include "azure2/experiment/LevelTables.h"
#include "azure2/experiment/PotentialChecks.h"
#include "azure2/experiment/ProjectReader.h"
#include "azure2/io/LevelRows.h"
#include "azure2/physics/HybridPotential.h"

namespace {

/// A level of <levels>: its rows share the level ID, J^pi and E_x.
struct LevelKey {
  int id;
  double J;
  int parity;
  double E;
  bool operator<(const LevelKey &o) const { return std::tie(id, J, parity, E) < std::tie(o.id, o.J, o.parity, o.E); }
};

double Threshold(const azure2::io::LevelRow &r) { return r.sepE() + r.e1() + r.e2(); }

std::string Spin(double J) {
  const int twoJ = static_cast<int>(std::lround(2.0 * J));
  return twoJ % 2 ? std::to_string(twoJ) + "/2" : std::to_string(twoJ / 2);
}

}  // namespace

std::vector<azure2::experiment::Diagnostic> LevelsOnPotentialStates(const azure2::experiment::Format3Project &project) {
  namespace ex = azure2::experiment;
  namespace phys = azure2::physics;
  std::vector<ex::Diagnostic> out;
  if (!project.Ok() || !project.levelSection || project.built.potentials.pairs.empty()) return out;
  const std::vector<azure2::io::LevelRow> &rows = project.levelSection->rows;
  // the observed particle width of each level (MeV): |Gamma| of its open particle channels given as widths
  std::map<LevelKey, double> widthOf;
  for (const azure2::io::LevelRow &r : rows) {
    const LevelKey key{r.levelID(), r.levelJ(), r.levelPi(), r.levelE()};
    double &w = widthOf[key];
    if (r.pType() == 0 && r.gammaIsRWA() == 0 && r.levelE() - Threshold(r) > 0.0) w += std::fabs(r.gamma()) * 1e-6;
  }
  // the final states of external capture (the set-up's ParseExternalCapture decides them the same way)
  const ex::LevelTables tables = ex::LevelTablesOfRows(rows);
  const std::vector<ex::FinalStateOfPair> finals =
      tables.externalCapturePairs.empty() ? std::vector<ex::FinalStateOfPair>()
                                          : ex::ExternalCaptureFinalStates(tables, tables.externalCapturePairs);
  for (const auto &setting : project.built.potentials.pairs) {
    const int pairKey = setting.first;
    const auto named = project.built.potentialRecords.find(pairKey);
    const azure2::io::LevelRow *pairRow = nullptr;
    for (const azure2::io::LevelRow &r : rows)
      if (r.ir() == pairKey && r.pType() == 0) {
        pairRow = &r;
        break;
      }
    if (!pairRow || named == project.built.potentialRecords.end()) continue;
    std::unique_ptr<PPair> pair;
    try {
      pair = std::make_unique<PPair>(*pairRow, PairFunctionSettings());
      pair->SetHybridPotential(setting.second.Potential());
    } catch (const std::exception &) {
      continue;  // the set-up refuses this pair with its own words; nothing to say here
    }
    const phys::HybridPotential &potential = *pair->GetHybridPotential();
    const double threshold = Threshold(*pairRow);
    // A bound capture final state on an unsubtracted bound state of its wave's potential (potential_background.md
    // section 14.10): the run's set-up refuses it (ECFinalStateFactors); the same error here.
    for (const ex::FinalStateOfPair &f : finals) {
      if (f.levels.size() != 1 || f.sharedWithPairKey) continue;
      const ex::LevelInfo &level = tables.levels[f.levels[0]];
      const double Ec = level.energy - threshold;
      if (!(Ec < 0.0)) continue;
      for (const ex::LevelChannelInfo &channel : level.channels) {
        if (channel.pairKey != pairKey) continue;
        const int twoJ = pair->SpinOrbitTwoJ(0.5 * level.twoJ);
        if (!phys::BackgroundOf(potential, channel.l, twoJ)) continue;
        const ex::ChannelRadiusEntry *e =
            ex::ChannelRadiusFor(project.built.channelRadii, pairKey, channel.l, channel.twoS, level.twoJ, nullptr);
        const UnsubtractedState state =
            UnsubtractedOwnState(*pair, channel.l, twoJ, e ? e->radius_fm : pair->GetPairRadius(), Ec);
        if (state.nodes < 0) continue;
        ex::Diagnostic d;
        d.severity = ex::Severity::Error;
        d.code = ex::codes::kPotentialWave;
        d.section = "potentials";
        d.recordKind = "potential";
        d.record = named->second.first;
        d.field = "wave";
        d.message = UnsubtractedOwnStateMessage(pairKey, channel.l, twoJ, Ec, state);
        out.push_back(d);
      }
    }
    // the levels with a width in each channel (l, 2J of the wave, radius) whose wave has a background and no subtract
    struct Channel {
      int l, twoJ;
      double radius;
      bool operator<(const Channel &o) const { return std::tie(l, twoJ, radius) < std::tie(o.l, o.twoJ, o.radius); }
    };
    std::map<Channel, std::vector<const azure2::io::LevelRow *>> levelsOf;
    for (const azure2::io::LevelRow &r : rows) {
      if (r.ir() != pairKey || r.pType() != 0 || r.isActive() != 1 || r.gamma() == 0.0) continue;
      const int twoJ = pair->SpinOrbitTwoJ(r.levelJ());
      const phys::InteriorBackground *bg = phys::BackgroundOf(potential, r.l(), twoJ);
      if (!bg || !bg->subtract_nodes.empty()) continue;  // a subtracted wave: the level stands for a state (a note at run time)
      const int twoS = static_cast<int>(std::lround(2.0 * r.s())), twoLevelJ = static_cast<int>(std::lround(2.0 * r.levelJ()));
      const ex::ChannelRadiusEntry *e = ex::ChannelRadiusFor(project.built.channelRadii, pairKey, r.l(), twoS, twoLevelJ, nullptr);
      levelsOf[{r.l(), twoJ, e ? e->radius_fm : pair->GetPairRadius()}].push_back(&r);
    }
    for (const auto &channel : levelsOf) {
      double low = 0.0, high = 0.0;
      bool first = true;
      for (const azure2::io::LevelRow *r : channel.second) {
        const double Ec = r->levelE() - threshold;
        low = first ? Ec : std::min(low, Ec);
        high = first ? Ec : std::max(high, Ec);
        first = false;
      }
      const std::vector<PotentialState> states = BackgroundPotentialStates(
          *pair, channel.first.l, channel.first.twoJ, channel.first.radius, low - kPotentialStateMargin, high + kPotentialStateMargin);
      for (const azure2::io::LevelRow *r : channel.second) {
        const double width = widthOf[{r->levelID(), r->levelJ(), r->levelPi(), r->levelE()}];
        const PotentialState *state = StateUnderLevel(states, r->levelE() - threshold, width);
        if (!state) continue;
        std::ostringstream level;
        level.precision(8);
        level << "the " << Spin(r->levelJ()) << (r->levelPi() > 0 ? "+" : "-") << " level at E_x = " << r->levelE() << " MeV";
        out.push_back(ex::LevelDoublesPotential(named->second.first, level.str(), pairKey, channel.first.l,
                                                state->Ec + threshold, state->Ec > 0.0, state->width));
      }
    }
  }
  return out;
}
