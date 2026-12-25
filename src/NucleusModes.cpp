// The calculation modes of the compound nuclei of a project (NucleusModes.h; docs/upgrade/endf.md section 13.22):
// the project's options with the values the nucleus_mode records state, checked against the run's options.
#include "NucleusModes.h"

#include <stdexcept>

#include "Config.h"
#include "ProjectOptions.h"
#include "azure2/experiment/Diagnostics.h"
#include "azure2/experiment/LevelTables.h"
#include "azure2/experiment/NucleusModeEntry.h"
#include "azure2/experiment/ProjectReader.h"

namespace ex = azure2::experiment;

namespace {

std::vector<ex::NucleusModeEntry> EntriesOf(const Config &configure) {
  return configure.project ? configure.project->built.nucleusModes : std::vector<ex::NucleusModeEntry>();
}

// The project's mode with the values `entry` states.
NucleusMode WithRecord(NucleusMode mode, const ex::NucleusModeEntry &entry) {
  if (entry.Stated("use_rmc") >= 0) mode.rmc = entry.Stated("use_rmc") == 1;
  if (entry.Stated("use_shift") >= 0) mode.shift = entry.Stated("use_shift") == 1;
  if (entry.Stated("use_mlbw") >= 0) mode.mlbw = entry.Stated("use_mlbw") == 1;
  if (entry.Stated("use_slbw") >= 0) mode.slbw = entry.Stated("use_slbw") == 1;
  return mode;
}

void Print(const Config &configure, const char *code, const ex::NucleusModeEntry &entry, const std::string &message) {
  ex::Diagnostic d;
  d.code = code;
  d.file = configure.configfile;
  d.line = entry.line;
  d.section = "nucleusModes";
  d.record = entry.record;
  d.message = message;
  configure.outStream << "ERROR: " << d.ToText() << std::endl;
}

}  // namespace

NucleusMode NucleusModes::OfProject(const Config &configure) {
  NucleusMode mode;
  mode.rmc = (configure.paramMask & Config::USE_RMC_FORMALISM) != 0;
  mode.shift = configure.useShift;
  mode.mlbw = configure.useMLBW;
  mode.slbw = configure.useSLBW;
  return mode;
}

std::shared_ptr<const NucleusModes> NucleusModes::Resolve(const std::vector<std::pair<int, int>> &nuclei,
                                                          const Config &configure) {
  auto table = std::make_shared<NucleusModes>();
  table->project_ = OfProject(configure);
  table->modes_.assign(nuclei.size(), table->project_);
  bool ok = true;
  for (const ex::NucleusModeEntry &entry : EntriesOf(configure)) {
    // the run's options: the project's keys with the flags and keywords that replaced them
    const std::vector<std::string> problems = ex::NucleusModeContradictions(
        entry, [&configure](const char *name) { return OptionIsOn(configure, name); },
        [&configure](const char *name) {
          const OptionSource source = OptionSourceOf(configure, name);
          return source == OptionSource::kProject ? std::string("<config>")
                                                  : "the " + std::string(OptionSourceName(source));
        });
    for (const std::string &text : problems) Print(configure, ex::codes::kNucleusModeOptions, entry, text);
    ok = ok && problems.empty();
    // A nucleus none of `nuclei` is has no active line of <levels> (the build refused one no pair forms,
    // E_NUCLEUS_MODE_NUCLEUS): the record then has nothing to act on.
    for (std::size_t i = 0; i < nuclei.size(); i++)
      if (nuclei[i].first == entry.Z && nuclei[i].second == entry.A)
        table->modes_[i] = WithRecord(table->project_, entry);
  }
  return ok ? table : nullptr;
}

const NucleusMode &NucleusModes::Of(int nucleus) const {
  if (nucleus < 1 || nucleus > (int)modes_.size())
    throw std::logic_error("NucleusModes::Of: nucleus " + std::to_string(nucleus) + " of " +
                           std::to_string(modes_.size()) + " (the modes are resolved by CompoundSystem::Fill)");
  return modes_[nucleus - 1];
}

bool NucleusModes::AnyRmc() const {
  for (const NucleusMode &m : modes_)
    if (m.rmc) return true;
  return false;
}

bool NucleusModes::AnyBreitWigner() const {
  for (const NucleusMode &m : modes_)
    if (m.BreitWigner()) return true;
  return false;
}

bool NucleusModes::AnyWithoutShift() const {
  for (const NucleusMode &m : modes_)
    if (!m.shift) return true;
  return false;
}

bool NucleusModes::AllBreitWigner() const {
  for (const NucleusMode &m : modes_)
    if (!m.BreitWigner()) return false;
  return !modes_.empty() || project_.BreitWigner();
}

bool NucleusModes::Mixed() const {
  for (const NucleusMode &m : modes_)
    if (m != project_) return true;
  return false;
}

std::string NucleusModes::Text(const NucleusMode &mode) {
  auto bit = [](bool on) { return on ? "1" : "0"; };
  return std::string("use_rmc=") + bit(mode.rmc) + ", use_shift=" + bit(mode.shift) + ", use_mlbw=" + bit(mode.mlbw) +
         ", use_slbw=" + bit(mode.slbw);
}

bool NucleusModeRecordsChangeMode(const Config &configure) {
  const NucleusMode project = NucleusModes::OfProject(configure);
  for (const ex::NucleusModeEntry &entry : EntriesOf(configure))
    if (WithRecord(project, entry) != project) return true;
  return false;
}

std::string NucleusModesDescribed(const Config &config, const std::vector<ex::NucleusModeEntry> &entries, bool json) {
  if (entries.empty()) return "";
  const NucleusMode project = NucleusModes::OfProject(config);
  std::string out = json ? "[" : "calculation mode of a compound nucleus (nucleus_mode record):\n";
  for (std::size_t i = 0; i < entries.size(); i++) {
    const NucleusMode m = WithRecord(project, entries[i]);
    const std::string name = ex::NuclideLabel(entries[i].Z, entries[i].A);
    auto word = [json](bool on) { return json ? (on ? "true" : "false") : (on ? "1" : "0"); };
    if (json)
      out += std::string(i ? ", " : "") + "{\"nucleus\": \"" + name + "\", \"Z\": " + std::to_string(entries[i].Z) +
             ", \"A\": " + std::to_string(entries[i].A) + ", \"record\": \"" + entries[i].record +
             "\", \"use_rmc\": " + word(m.rmc) + ", \"use_shift\": " + word(m.shift) + ", \"use_mlbw\": " +
             word(m.mlbw) + ", \"use_slbw\": " + word(m.slbw) + "}";
    else
      out += "  " + name + " (" + entries[i].record + "): use_rmc = " + word(m.rmc) + ", use_shift = " + word(m.shift) +
             ", use_mlbw = " + word(m.mlbw) + ", use_slbw = " + word(m.slbw) + "\n";
  }
  return out + (json ? "]" : "");
}

std::string FeatureWithoutNucleusRule(const Config &configure) {
  if (configure.paramMask & Config::CALCULATE_REACTION_RATE) return "the reaction rate";
  if (!configure.project) return "";
  const ex::BuiltProject &built = configure.project->built;
  if (!built.modelData.empty()) return "a datum record of <modelData>";
  if (!built.gammaDecays.empty()) return "a gamma_decay record";
  if (!built.isospin.Empty()) return "an isospin record";
  for (const auto &item : built.data.datasets.items)
    if (item.spec.reaction.thm) return "a THM data set";
  for (const auto &item : built.extrapolations.extrapolations.items)
    if (item.spec.reaction.thm) return "a THM extrapolation";
  return "";
}

int RefuseWithMixedNucleusModes(const Config &configure, const std::string &what) {
  std::string records;
  const NucleusMode project = NucleusModes::OfProject(configure);
  for (const ex::NucleusModeEntry &entry : EntriesOf(configure))
    if (WithRecord(project, entry) != project) records += (records.empty() ? "" : ", ") + entry.record;
  configure.outStream << "ERROR: " << what << " is not implemented in a project whose compound nuclei have different "
                      << "calculation modes (nucleus_mode " << records << " of <nucleusModes>): calculate the nuclei "
                      << "with one mode (remove the records), or put the nucleus that needs it in a project of its own."
                      << std::endl;
  return -1;
}
