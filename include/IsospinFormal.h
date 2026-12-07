#ifndef ISOSPINFORMAL_H
#define ISOSPINFORMAL_H

#include <map>
#include <string>
#include <utility>
#include <vector>

class CompoundSystem;
class LevelState;

/*!
 * The formal parameters of one J-group at B_c = -l_c on its particle channels, from Brune values: what the soft
 * isospin ties compare in a Brune run with `isospin_reference ... tie_basis formal` (IsospinTies.h; Hale's B, as the
 * formal basis of --no-brune uses on the groups of isospin levels).  physics/ formal_from_brune over every R-matrix
 * level of the group (background poles included), with the engine's channel functions.
 *
 * The derivatives d(formal)/d(Brune) are central differences of the transform (the mirror design's choice for a
 * first version): one step per level energy and per particle amplitude, the channel functions memoized so that an
 * amplitude step costs one small eigenproblem.  Photon and beta amplitudes do not enter the formal particle values.
 */
struct FormalGroupValues {
  bool ok = false;
  std::string error;  ///< why no formal parameters correspond (M not positive definite), when !ok
  /// The formal value at a level-block index of the group's levels: energies and particle amplitudes.
  std::map<int, double> value;
  /// d(formal value at index i)/d(Brune value at index k), (k, derivative) pairs; filled on request.
  std::map<int, std::vector<std::pair<int, double>>> jacobian;
};

/// From explicit Brune values: E[lb] and gamma[lb * nc + k] in the block order of the group's R-matrix levels and the
/// group's channels (k = channel - 1).
FormalGroupValues FormalOfGroup(const CompoundSystem &compound, int group, const std::vector<double> &E,
                                const std::vector<double> &gamma, bool withJacobian);
/// From the Brune values a level state holds (the last fill of a Brune run).
FormalGroupValues FormalOfGroup(const CompoundSystem &compound, const LevelState &state, int group, bool withJacobian);
/// The group's R-matrix levels (1-based) in block order; empty for a group outside the R-matrix structure.
std::vector<int> FormalGroupLevels(const CompoundSystem &compound, int group);

#endif
