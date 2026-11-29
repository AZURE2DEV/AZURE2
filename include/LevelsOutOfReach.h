#ifndef LEVELSOUTOFREACH_H
#define LEVELSOUTOFREACH_H

#include <string>
#include <vector>

#include "azure2/experiment/Diagnostics.h"

namespace azure2 {
namespace experiment {
struct Format3Project;
}
}  // namespace azure2

/*!
 * The input transformation's check of a run's set-up (CompoundSystem::TransformIn, WarnObservedOutOfReach), made from a
 * project as --validate reads it, without a run: a level whose observed widths no reduced width reproduces (Brune's
 * 1 - sum_c Gamma_c (dS_c/dE)/(2 P_c) < 0, or Park's J <= 0 when the project asks for Park's basis).  The compound
 * system is set up by the one set-up (SetUpCompoundSystem) from `bytes` with no data, as a run would make it with the
 * project's own options (a command-line flag such as --use-park is not seen).  One W_WIDTHS_OUT_OF_REACH warning per
 * level, on its first <levels> line (experiment/LevelChecks.h).  Nothing for a project that did not build or whose set-up
 * refuses (the run says why).
 */
std::vector<azure2::experiment::Diagnostic> LevelsOutOfReach(const azure2::experiment::Format3Project &project,
                                                             const std::string &bytes, const std::string &file,
                                                             const std::string &projectDir);

#endif
