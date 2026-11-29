#ifndef LEVEL_INPUT_MESSAGES_H
#define LEVEL_INPUT_MESSAGES_H

#include <cstddef>
#include <optional>
#include <string>

#include "LevelInputs.h"
#include "azure2/experiment/Diagnostics.h"
#include "azure2/physics/LevelParameters.h"

class CompoundSystem;
class Config;
class LevelState;

/*!
 * The messages of the level-parameter transformations (CompoundSystem::TransformIn, CompoundSystem::TransformToBrune): what physics/
 * level_parameters reports about a level, worded for the user with the level's and channel's labels.  Each function
 * reads the nucleus through const access and writes to the configuration's output stream only.  j, la and ch are the
 * engine's 1-based J-group, level and channel numbers; lb and nc index the block arrays of the physics/ result.
 */

/// An input column that level_parameters could not convert as given (amplitude flag on a non-particle channel, a
/// width where P = 0, an ANC exactly at threshold); `input` is the file's value.
void WarnInputColumn(const CompoundSystem &compound, const LevelInputs &inputs, const Config &configure, int j, int la, int ch,
                     azure2::physics::ColumnNote note, double input);
/// Observed widths that no reduced width reproduces: Park's J not positive (Park basis), or the Brune denominator
/// 1 - sum_c Gamma_c (dS_c/dE)/(2 P_c) negative, with its largest term and the likely cause.  Silent otherwise.
/// Returns the level's record for the run's end summary (LevelInputs::OutOfReach) when it warned.
std::optional<LevelInputs::OutOfReach> WarnObservedOutOfReach(const CompoundSystem &compound, const LevelInputs &inputs, const Config &configure, int j, int la,
                            const azure2::physics::BasisAmplitudes &amp, const azure2::physics::ProjectLevels &in,
                            std::size_t lb, std::size_t nc);
/// The imaginary part of the external-capture amplitude exceeds the total photon amplitude of (j, la, ch).
void WarnExternalExceedsTotal(const CompoundSystem &compound, const LevelInputs &inputs, const Config &configure, int j, int la, int ch);
/// Park's J of level (j, la), as the level holds it, is not positive.
void WarnParkNormNotPositive(const CompoundSystem &compound, const LevelState &state, const LevelInputs &inputs,
                             const Config &configure, int j, int la);
/// A level whose formal -> Brune conversion failed, was bracketed or did not converge (brune_from_formal's status).
void WarnFormalToBrune(const CompoundSystem &compound, const LevelInputs &inputs, const Config &configure, int j, int la,
                       const azure2::physics::LevelSet &out, std::size_t lb, std::size_t nc,
                       const azure2::physics::FormalToBruneOptions &options);

/// The level of an out-of-reach record in words, as the diagnostic names it: "the 1- level at E_x = 13.0274 MeV".
std::string OutOfReachLevelText(const LevelInputs::OutOfReach &level);
/// The diagnostic W_WIDTHS_OUT_OF_REACH of an out-of-reach record (experiment/LevelChecks.h), without a file line.
azure2::experiment::Diagnostic OutOfReachDiagnostic(const LevelInputs::OutOfReach &level);
/// The run's end summary of the levels out of reach (CompoundSystem::TransformIn warned of each at the set-up, with the
/// numbers): one WARNING line naming the code and one line per level, also handed to the run's observer
/// (ProgramObserver::levelWarning).  Nothing when there is none.
void SummarizeOutOfReach(const LevelInputs &inputs, const Config &configure);

#endif
