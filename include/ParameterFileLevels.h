#ifndef PARAMETERFILELEVELS_H
#define PARAMETERFILELEVELS_H

#include <string>
#include <vector>

/*!
 * The level list of a parameter file (param.sav, param.par, param.fit): which level each level number names.
 *
 * A level's parameters are named by its number over the run's levels, energy_<n> and width_<n>_<c>
 * (inference/LevelParameterLayout.h), and only ACTIVE levels are numbered.  So a file written while a level was
 * active, read once it is switched off (or the other way round), handed every later level its neighbour's values,
 * with nothing but a warning that a few names did not match (2026-12-05, tests/13N with its 1/2+ 2.3682 MeV level
 * switched off: the 20 MeV pole got the 2.3689 MeV energy, the 3/2- pair swapped).
 *
 * A file therefore says which level each number is: the line
 *
 *     #levels <count> <key of level 1> <key of level 2> ...
 *
 * after `#parametrization`, a comment to numpy.loadtxt and pyazr.  A level's key is "<IDs>:<J><parity>:<nucleus>",
 * its <levels> IDs (column 9; several joined by '+'), J^pi and compound nucleus (1-based), all of which stay when
 * another level is switched on or off.  A file with the line is read by key: each of its level numbers goes to the
 * number the same level has in this run, and a level the run does not have (switched off, removed) is not applied.
 * A file without it (written before 2026-12-06, or by a script) is read by number as before, but refused when it
 * names a level number beyond the run's levels, the mark of a level switched off since it was written.
 */
namespace parameter_file_levels {

/// The key of a level: "<IDs>:<J><parity>:<nucleus>", IDs joined by '+', parity '+' or '-'.
std::string LevelKey(const std::vector<int> &ids, double j, int parity, int nucleus);

/// The `#levels` line of these keys (without the newline); empty when there are none.
std::string LevelsLine(const std::vector<std::string> &keys);

/// The keys of a `#levels` line split into `tokens` after its first word (the count first); false when the count
/// is not the number of keys that follow.
bool ParseLevelsLine(const std::vector<std::string> &tokens, std::vector<std::string> &keys);

/// A level parameter's name split around its level number: "energy_" n "" or "width_" n "_<c>"; false for any
/// other name.
bool SplitLevelName(const std::string &name, std::string &head, int &number, std::string &tail);

/// The file's names renumbered for this run by the two level lists.
struct Renumbered {
  std::vector<std::string> names;  ///< the file's names, level names renumbered
  std::vector<bool> drop;          ///< a name of a level this run does not have
  int moved = 0;                   ///< levels whose number changed
  int missing = 0;                 ///< levels of the file this run does not have
  std::string firstMoved;          ///< e.g. "energy_5 -> energy_4 (6:1.5-:1)"
  std::string firstMissing;        ///< e.g. "energy_3 (3:0.5+:1)"
};
Renumbered Renumber(const std::vector<std::string> &names, const std::vector<std::string> &fileKeys,
                    const std::vector<std::string> &runKeys);

/// Of an untagged file's names, the energy_<n> with n beyond the run's `runLevels` levels (the mark of a level
/// switched off since the file was written), in file order.
std::vector<std::string> LevelNumbersBeyond(const std::vector<std::string> &names, int runLevels);

/// The largest level number an untagged file's energy_<n> names, 0 without one.
int LargestLevelNumber(const std::vector<std::string> &names);

}  // namespace parameter_file_levels

#endif
