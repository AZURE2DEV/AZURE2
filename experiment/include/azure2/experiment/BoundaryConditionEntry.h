#ifndef AZURE2_EXPERIMENT_BOUNDARYCONDITIONENTRY_H
#define AZURE2_EXPERIMENT_BOUNDARYCONDITIONENTRY_H

#include <vector>

#include "azure2/experiment/ChannelRadii.h"

namespace azure2 {
namespace experiment {

/*!
 * One `boundary_condition` record of <boundaryConditions> (BoundaryConditions.cpp): the boundary value B_c of the
 * channels (l, and where given s and J) of one particle pair in the formal level matrix, L_c = S_c(E) - B_c + i P_c,
 * in place of the default B_c = S_c at the lowest level of the J^pi group.  The channels are selected as a
 * channel_radius record selects them (`channel`, whose radius fields are unused).
 */
struct BoundaryConditionEntry {
  ChannelRadiusEntry channel;  ///< the selection (pair, l, s, J), the record's name and line
  double value = 0.0;          ///< B_c (dimensionless)
};

/// The entry of channel (l, 2s) of a group 2J of pair `key`: the most specific that matches (ChannelRadiusFor), or
/// nullptr; `ambiguous` as there.
const BoundaryConditionEntry *BoundaryConditionFor(const std::vector<BoundaryConditionEntry> &entries, int key, int l,
                                                   int twoS, int twoJ, bool *ambiguous);

}  // namespace experiment
}  // namespace azure2

#endif
