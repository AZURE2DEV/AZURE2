// The `boundary_condition` records of <boundaryConditions> (experiment/BoundaryConditionEntry.h) on the engine's
// channels: a fixed boundary value B_c of the formal level matrix, L_c = S_c(E) - B_c + i P_c, for the particle
// channels a record names, in place of B_c = S_c at the lowest level of the J^pi group
// (CompoundSystem::CalcBoundaryConditions writes it).  docs/source/theory/conventions.rst, "Fixed boundary values".
#include <cmath>
#include <string>
#include <vector>

#include "CompoundSystem.h"
#include "Config.h"
#include "IsospinTies.h"
#include "azure2/experiment/BoundaryConditionEntry.h"
#include "azure2/experiment/ProjectReader.h"

/*!
 * Each particle channel a record names (the most specific, as ChannelRadiusFor) takes the record's value as its B_c.
 * Refused, because the value would be without effect or the calculation wrong: the Brune and Park level matrices (no
 * boundary value enters them), observed input (transform=1: not tested with a fixed B_c), use_shift=0 (S_c = 0 with
 * B_c != 0 is neither convention), the Breit-Wigner modes (no boundary value in their formulas), isospin records
 * (the formal ties set B_c = -l themselves) and a hybrid potential (not tested).  External capture is refused in
 * AZURESetup's run preparation, a THM data set when the records are built.  Returns -1 after an error.
 */
namespace {
const char *const kWithoutShift =
    "use_shift=0 sets S_c - B_c = 0, which a boundary value contradicts: write use_shift=1 or remove the records";
const char *const kBreitWigner =
    "the Breit-Wigner formulas (use_mlbw, use_slbw) have no boundary value: remove the records";
}  // namespace

int CompoundSystem::ApplyBoundaryConditions(const Config &configure) {
  if (!configure.project || configure.project->built.boundaryConditions.empty()) return 0;
  const std::vector<azure2::experiment::BoundaryConditionEntry> &entries = configure.project->built.boundaryConditions;
  std::string why;
  if (configure.paramMask & Config::USE_BRUNE_FORMALISM)
    why = "the Brune (and Park) level matrix has no boundary value: write use_brune=0";
  else if (configure.paramMask & Config::TRANSFORM_PARAMETERS)
    why = "observed input (transform=1) is not implemented with a fixed boundary value: write formal energies and "
          "reduced-width amplitudes with transform=0";
  else if (!modes_->Mixed() && !modes_->Project().shift)
    why = kWithoutShift;
  else if (!modes_->Mixed() && modes_->Project().BreitWigner())
    why = kBreitWigner;
  else if (!isospin_->Groups().empty() || !configure.project->built.isospin.Empty())
    why = "the isospin records' formal ties set B_c = -l themselves: remove one of the two";
  else if (configure.useHybridMethod)
    why = "a nuclear potential in a channel (<potentials>) is not implemented with a fixed boundary value";
  if (!why.empty()) {
    configure.outStream << "ERROR: <boundaryConditions>: a boundary_condition record fixes B_c of the formal level "
                        << "matrix (use_brune=0, transform=0, use_shift=1); " << why << "." << std::endl;
    return -1;
  }
  std::vector<bool> used(entries.size(), false);
  for (int j = 1; j <= NumJGroups(); j++) {
    JGroup *group = Group(j);
    for (int ch = 1; ch <= group->NumChannels(); ch++) {
      AChannel *channel = group->GetChannel(ch);
      const PPair *pair = GetPair(channel->GetPairNum());
      if (channel->GetRadType() != 'P' || pair->GetPType() != 0) continue;
      bool ambiguous = false;
      const azure2::experiment::BoundaryConditionEntry *e = azure2::experiment::BoundaryConditionFor(
          entries, pair->GetPairKey(), channel->GetL(), (int)std::lround(2.0 * channel->GetS()),
          (int)std::lround(2.0 * group->GetJ()), &ambiguous);
      if (!e) continue;
      if (ambiguous) {
        configure.outStream << "ERROR: <boundaryConditions>: the channel l = " << channel->GetL() << ", s = "
                            << channel->GetS() << ", J = " << group->GetJ() << " of pair " << pair->GetPairKey()
                            << " is named by a boundary_condition record with s and by one with J, and by none with "
                            << "both: give a record with s and J." << std::endl;
        return -1;
      }
      // use_shift and the Breit-Wigner mode are the compound nucleus's (NucleusModes.h): a record is refused on a
      // channel of a nucleus without the shift function or in a Breit-Wigner mode, and read on the others'.
      const NucleusMode &mode = this->Mode(group->GetNucleus());
      if (!mode.shift || mode.BreitWigner()) {
        configure.outStream << "ERROR: <boundaryConditions>: boundary_condition " << e->channel.record << " (line "
                            << e->channel.line << ") names a channel of the nucleus "
                            << this->NucleusLabel(group->GetNucleus()) << " (" << NucleusModes::Text(mode) << "); "
                            << (!mode.shift ? kWithoutShift : kBreitWigner) << "." << std::endl;
        return -1;
      }
      used[e - entries.data()] = true;
      channel->SetFixedBoundary(e->value);
    }
  }
  for (std::size_t i = 0; i < entries.size(); i++)
    if (!used[i])
      configure.outStream << "WARNING: boundary_condition " << entries[i].channel.record << " (line "
                          << entries[i].channel.line << "; " << entries[i].channel.Text()
                          << ") names no channel of the model." << std::endl;
  return 0;
}
