#ifndef AZURE2_EXPERIMENT_NUCLEUSMODEENTRY_H
#define AZURE2_EXPERIMENT_NUCLEUSMODEENTRY_H

#include <string>
#include <vector>

namespace azure2 {
namespace experiment {

/*!
 * One `nucleus_mode` record of <nucleusModes> (NucleusModes.cpp): the options of the calculation that one compound
 * nucleus of the project takes in place of the project's (docs/upgrade/endf.md section 13.22).  The four options a
 * record can state are those of NucleusModeOptions(); one it does not state is the project's <config> value (or the
 * flag's or keyword's that replaced it).  The level basis (use_brune) and transform stay the project's.
 */
struct NucleusModeEntry {
  int Z = 0, A = 0;    ///< the compound nucleus
  std::string record;  ///< the record's name
  int line = 0;        ///< the record's line in the file
  /// The values the record states, in the order of NucleusModeOptions(): -1 not stated, else 0 or 1.
  int stated[4] = {-1, -1, -1, -1};
  /// The value the record states of option `name` (-1: not stated, or not one of the four).
  int Stated(const std::string &name) const;
};

/// The options a nucleus_mode record can state: use_rmc, use_shift, use_mlbw, use_slbw.
const std::vector<std::string> &NucleusModeOptions();
/// Whether `name` is one of them.
bool IsNucleusModeOption(const std::string &name);

/// The record of the compound nucleus (Z, A), or nullptr.
const NucleusModeEntry *NucleusModeFor(const std::vector<NucleusModeEntry> &entries, int Z, int A);

}  // namespace experiment
}  // namespace azure2

#endif
