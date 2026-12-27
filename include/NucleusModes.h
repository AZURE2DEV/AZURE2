#ifndef NUCLEUSMODES_H
#define NUCLEUSMODES_H

#include <memory>
#include <string>
#include <vector>

#include "azure2/experiment/NucleusModeEntry.h"

class Config;

/*!
 * The calculation mode of one compound nucleus (docs/upgrade/endf.md section 13.22): the four options of the
 * calculation that a project with several compound nuclei can state per nucleus (a `nucleus_mode` record of
 * <nucleusModes>), each the project's value (<config>, a flag, a keyword) where no record of the nucleus states it.
 * The level basis and the input (use_brune, use_park, transform) are the project's for every nucleus and are read
 * from the Config as before.
 */
struct NucleusMode {
  bool rmc = false;   ///< use_rmc: the Reich-Moore approximation for capture
  bool shift = true;  ///< use_shift: the shift function in the level matrix (false: S_c - B_c = 0)
  bool mlbw = false;  ///< use_mlbw: multilevel Breit-Wigner cross sections (ENDF LRF=2), no level matrix
  bool slbw = false;  ///< use_slbw: single-level Breit-Wigner cross sections (ENDF LRF=1), no level matrix
  bool BreitWigner() const { return mlbw || slbw; }
  bool operator==(const NucleusMode &o) const {
    return rmc == o.rmc && shift == o.shift && mlbw == o.mlbw && slbw == o.slbw;
  }
  bool operator!=(const NucleusMode &o) const { return !(*this == o); }
};

/*!
 * The modes of the compound nuclei of a compound system: the one table the engine reads use_rmc, use_shift, use_mlbw
 * and use_slbw from, with the nucleus of the J^pi group, the pair or the energy task at hand
 * (CompoundSystem::Mode, ModeOfPair, ModeOfGroup).  Made once by CompoundSystem::Fill when the pairs are known
 * (Resolve) and constant afterwards.  Without a nucleus_mode record every row is the project's mode, and every
 * reader gets what the Config gave it before the table existed.
 */
class NucleusModes {
 public:
  /// The table of a compound system before its set-up: no nucleus.
  NucleusModes() = default;
  /// The project's mode: the four options as the Config holds them (<config>, flags, keywords).
  static NucleusMode OfProject(const Config &configure);
  /*!
   * The table for the nuclei `nuclei` (Z, A; index nucleus - 1): the project's mode, with the values a nucleus_mode
   * record of the nucleus states (configure.project->built.nucleusModes).  nullptr after an ERROR line on the
   * configuration's stream: a record whose mode cannot hold together with the run's options (E_NUCLEUS_MODE_OPTIONS:
   * io::ConfigOptionContradictions with the flags and keywords in force).  A record of a nucleus that is not one of
   * `nuclei` (its <levels> lines are all inactive; the build refused a nucleus no pair forms) acts on nothing.
   */
  static std::shared_ptr<const NucleusModes> Resolve(const std::vector<std::pair<int, int>> &nuclei,
                                                     const Config &configure);
  /// The mode of nucleus `nucleus` (1-based); std::logic_error for a nucleus the table does not have (a read before
  /// CompoundSystem::Fill resolved it).
  const NucleusMode &Of(int nucleus) const;
  int NumNuclei() const { return (int)modes_.size(); }
  /// The project's mode (what a nucleus without a record has).
  const NucleusMode &Project() const { return project_; }
  bool AnyRmc() const;
  bool AnyBreitWigner() const;
  bool AnyWithoutShift() const;
  /// Every nucleus in a Breit-Wigner mode (no nucleus: the project's mode).
  bool AllBreitWigner() const;
  /// Whether some nucleus's mode is not the project's: what the run-wide features that have no rule per nucleus
  /// refuse (external capture, gamma_decay and isospin records, THM, model data, the reaction rate).
  bool Mixed() const;
  /// "use_rmc=1, use_shift=0, use_mlbw=0, use_slbw=0" of a mode, for a message.
  static std::string Text(const NucleusMode &mode);

 private:
  NucleusMode project_;
  std::vector<NucleusMode> modes_;
};

/// Before the compound system exists (the run preparation): whether a nucleus_mode record of the project states a
/// value that is not the project's, i.e. whether the table will be Mixed().
bool NucleusModeRecordsChangeMode(const Config &configure);

/// The modes of the nuclei the nucleus_mode records `entries` name, with the options of `config`, for AZURE2 --describe:
/// text lines "calculation mode of a compound nucleus (nucleus_mode record):" and one "  <nuclide> (<record>): use_rmc =
/// 1, ..." per record, or a JSON list of {"nucleus", "Z", "A", "record", "use_rmc", ...}; "" without records.
std::string NucleusModesDescribed(const Config &config, const std::vector<azure2::experiment::NucleusModeEntry> &entries,
                                  bool json);

/// The first feature of the project that has no rule per compound nucleus and is refused when the nuclei's modes differ
/// (docs/upgrade/endf.md section 13.22): a datum record of <modelData>, a gamma_decay record, an isospin record, a THM
/// data set or extrapolation, the reaction rate; "" when the project has none.  (External capture: the run
/// preparation, which decides it before the compound system exists.)
std::string FeatureWithoutNucleusRule(const Config &configure);

/// "<what> is not implemented in a project whose compound nuclei have different calculation modes (nucleus_mode
/// records ...); <fix>": the one refusal of the run-wide features, as an ERROR line; returns -1.
int RefuseWithMixedNucleusModes(const Config &configure, const std::string &what);

#endif
