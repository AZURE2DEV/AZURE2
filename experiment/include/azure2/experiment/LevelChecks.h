#ifndef AZURE2_EXPERIMENT_LEVELCHECKS_H
#define AZURE2_EXPERIMENT_LEVELCHECKS_H

#include <string>

#include "azure2/experiment/Diagnostics.h"

namespace azure2 {
namespace experiment {

/*!
 * The validation's words for a level whose observed widths no reduced width reproduces (level_parameters.md section
 * 2): in Brune's basis 1 - sum_c Gamma_c (dS_c/dE)/(2 P_c) < 0, in Park's J = 1 - sum_c gamma_c^2 dS_c/dE <= 0.  The
 * engine keeps its old arithmetic for such a level (real projects carry them): it takes sqrt(|gamma^2|), a width the
 * file does not state.  The engine finds the case (the input transformation, CompoundSystem::TransformIn; for
 * --validate src/LevelsOutOfReach.cpp); this is its diagnostic, W_WIDTHS_OUT_OF_REACH, on the level's <levels> line.
 */
/// `level` the level in words ("the 1- level at E_x = 13.0274 MeV"), `line` its first <levels> row (1-based, 0 when
/// unknown), `channel` the channel of the largest term in words ("" when none), `value` the denominator's half (Brune)
/// or Park's J, `park` which of the two.
Diagnostic WidthsOutOfReach(const std::string &level, int line, const std::string &channel, double value, bool park);

}  // namespace experiment
}  // namespace azure2

#endif
