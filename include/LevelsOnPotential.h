#ifndef LEVELSONPOTENTIAL_H
#define LEVELSONPOTENTIAL_H

#include <vector>

#include "azure2/experiment/Diagnostics.h"

namespace azure2 {
namespace experiment {
struct Format3Project;
}
}  // namespace azure2

/*!
 * The check of a run's set-up WarnLevelDoublesPotential (CompoundSystemChecks.h), made from a project as --validate
 * reads it, without a run (docs/upgrade/potential_background.md section 14.5): a level with a width in a channel whose
 * wave has an interior background and no `subtract`, within one width of a state of that wave's potential.  The pair
 * is the engine's from its <levels> row with the record's potential, the states and the rule are the set-up's
 * (BackgroundPotentialStates, StateUnderLevel); the levels are the file's values, which are the observed ones in
 * format 3 (E_x; Gamma in eV for an open channel, an ANC for a closed one; an amplitude row has no width).  One
 * W_LEVEL_DOUBLES_POTENTIAL warning per level (experiment/PotentialChecks.h).  Also the error E_POTENTIAL_WAVE for a bound
 * final state of external capture on an unsubtracted bound state of its wave's potential (UnsubtractedOwnState, the
 * set-up's rule, potential_background.md section 14.10).  Nothing for a project that did not build.
 */
std::vector<azure2::experiment::Diagnostic> LevelsOnPotentialStates(const azure2::experiment::Format3Project &project);

#endif
