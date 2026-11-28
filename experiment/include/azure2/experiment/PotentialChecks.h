#ifndef AZURE2_EXPERIMENT_POTENTIALCHECKS_H
#define AZURE2_EXPERIMENT_POTENTIALCHECKS_H

#include <string>

#include "azure2/experiment/Diagnostics.h"

namespace azure2 {
namespace experiment {

/*!
 * The validation's words for a level that sits on a state of the potential whose interior is its channel's background
 * (potential_background.md sections 3 and 14.5): the background produces the state already, and a level on top of it
 * describes it twice.  The engine finds the case (the states of the potential and the rule "within one width" are the
 * set-up's, src/CompoundSystemChecks.cpp: WarnLevelDoublesPotential at a run's set-up, LevelsOnPotentialStates for
 * --validate); this is its diagnostic, W_LEVEL_DOUBLES_POTENTIAL, on the pair's potential record and its wave field.
 */
/// `potential` the record's name, `level` the level in words ("the 3/2- level at E_x = 0.13171 MeV"), `pairKey` and
/// `l` the channel, `stateEx` the state's E_x (MeV), `resonance` above the threshold (with `stateWidth`, MeV).
Diagnostic LevelDoublesPotential(const std::string &potential, const std::string &level, int pairKey, int l, double stateEx,
                                 bool resonance, double stateWidth);

}  // namespace experiment
}  // namespace azure2

#endif
