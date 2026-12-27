#ifndef AZURE2_EXPERIMENT_DIAGNOSTICS_H
#define AZURE2_EXPERIMENT_DIAGNOSTICS_H

#include <string>
#include <vector>

#include "azure2/io/Record.h"

namespace azure2 {
namespace experiment {

/*!
 * Diagnostics of a format-3 project (docs/upgrade/project_format3.md section 6.2): every problem the reader and the
 * validator find, as data -- a stable code, where (line, column, section, record, field), what was found, what is
 * allowed, a message that names the record and field, and optionally a fix that changes syntax only (a misspelled key,
 * a unit's spelling, a missing field as a '?' placeholder; never a number, decision F18).
 *
 * The codes are listed with their severity and meaning by DiagnosticCodes(); the schema exports that list
 * (Schema::ToJson), and every code has a test that triggers it alone (repo_consistency check 24).
 */
enum class Severity { Error, Warning, Ask };

struct Fix {
  std::string action;  ///< "replace_key", "replace_token" (at line, col) or "insert_field" (after afterLine)
  int line = 0;
  int col = 0;
  int afterLine = 0;
  std::string text;  ///< the new key or token, or the line to insert
};

struct Diagnostic {
  Severity severity = Severity::Error;
  std::string code;
  std::string file;  ///< set by the caller that knows it (the validator works on records)
  int line = 0;
  int column = 0;
  std::string section;
  std::string recordKind;
  std::string record;
  std::string field;
  bool hasFound = false;
  std::string found;
  std::vector<std::string> allowed;
  std::string message;
  bool hasFix = false;
  Fix fix;

  /// One JSON object, keys as in section 6.2 (absent members omitted, "found": null when nothing was found).
  std::string ToJson() const;
  /// "file:line: record.field: message" (section 6.2's text form; parts that are empty are left out).
  std::string ToText() const;
};

struct DiagnosticCode {
  const char *code;
  Severity severity;
  const char *meaning;
};

/// Every code the reader (io::record_codes) and the validator emit.
const std::vector<DiagnosticCode> &DiagnosticCodes();

/// The reader's diagnostic as a project diagnostic of `section`.
Diagnostic FromRecordDiagnostic(const io::RecordDiagnostic &d, const std::string &section);

const char *SeverityName(Severity s);

/// The validator's codes (the reader's are io::record_codes).
namespace codes {
// Records and names
constexpr const char *kWrongSection = "E_WRONG_SECTION";
constexpr const char *kBadName = "E_BAD_NAME";
constexpr const char *kDuplicateName = "E_DUPLICATE_NAME";
// Fields
constexpr const char *kUnknownField = "E_UNKNOWN_FIELD";
constexpr const char *kFieldTwice = "E_FIELD_TWICE";
constexpr const char *kFieldRequired = "E_FIELD_REQUIRED";
constexpr const char *kFieldNotApplicable = "E_FIELD_NOT_APPLICABLE";
constexpr const char *kFieldDeleted = "E_FIELD_DELETED";
constexpr const char *kValueMissing = "E_VALUE_MISSING";
constexpr const char *kPlaceholder = "E_PLACEHOLDER";
// Values
constexpr const char *kTooFewTokens = "E_TOO_FEW_TOKENS";
constexpr const char *kTooManyTokens = "E_TOO_MANY_TOKENS";
constexpr const char *kNotANumber = "E_NOT_A_NUMBER";
constexpr const char *kNotAnInteger = "E_NOT_AN_INTEGER";
constexpr const char *kOutOfRange = "E_OUT_OF_RANGE";
constexpr const char *kEmptyRange = "E_EMPTY_RANGE";
constexpr const char *kNotInList = "E_NOT_IN_LIST";
constexpr const char *kUnknownUnit = "E_UNKNOWN_UNIT";
constexpr const char *kUnitMissing = "E_UNIT_MISSING";
constexpr const char *kUnitNotAllowed = "E_UNIT_NOT_ALLOWED";
constexpr const char *kNuisanceMode = "E_NUISANCE_MODE";
constexpr const char *kModeNotAllowed = "E_MODE_NOT_ALLOWED";
constexpr const char *kPriorSyntax = "E_PRIOR_SYNTAX";
constexpr const char *kPriorCentre = "E_PRIOR_CENTRE";
constexpr const char *kPartMissing = "E_PART_MISSING";
constexpr const char *kPartTwice = "E_PART_TWICE";
constexpr const char *kFormulaSyntax = "E_FORMULA_SYNTAX";
constexpr const char *kSpinSyntax = "E_SPIN_SYNTAX";
constexpr const char *kSpinOperator = "E_SPIN_OPERATOR";
constexpr const char *kNucleusSyntax = "E_NUCLEUS_SYNTAX";
constexpr const char *kUnknownElement = "E_UNKNOWN_ELEMENT";
constexpr const char *kPairSyntax = "E_PAIR_SYNTAX";
// Reactions
constexpr const char *kReactionSyntax = "E_REACTION_SYNTAX";
constexpr const char *kReactionOrdinal = "E_REACTION_ORDINAL";
constexpr const char *kReactionBalance = "E_REACTION_BALANCE";
constexpr const char *kReactionNotAllowed = "E_REACTION_NOT_ALLOWED";
// Column roles
constexpr const char *kUnknownRole = "E_UNKNOWN_ROLE";
constexpr const char *kRoleUnit = "E_ROLE_UNIT";
constexpr const char *kRoleTwice = "E_ROLE_TWICE";
constexpr const char *kRoleRequired = "E_ROLE_REQUIRED";
constexpr const char *kRoleNotAllowed = "E_ROLE_NOT_ALLOWED";
// Between records
constexpr const char *kUnknownReference = "E_UNKNOWN_REFERENCE";
constexpr const char *kReferenceKind = "E_REFERENCE_KIND";
constexpr const char *kUnknownEpoch = "E_UNKNOWN_EPOCH";
constexpr const char *kTargetKind = "E_TARGET_KIND";
constexpr const char *kDegenerateNuisance = "E_DEGENERATE_NUISANCE";
// Model data against <levels> (ModelDatum.h, BuildModelData)
constexpr const char *kUnknownLevel = "E_UNKNOWN_LEVEL";
constexpr const char *kLevelJpi = "E_LEVEL_JPI";
constexpr const char *kUnknownPair = "E_UNKNOWN_PAIR";
constexpr const char *kAmbiguousPair = "E_AMBIGUOUS_PAIR";
constexpr const char *kNotAChannel = "E_NOT_A_CHANNEL";
// A level's radiative decay against <levels> (GammaDecay.h, BuildGammaDecays)
constexpr const char *kGammaMixture = "E_GAMMA_MIXTURE";
constexpr const char *kBranchingSum = "E_BRANCHING_SUM";
constexpr const char *kBranchingRemainder = "E_BRANCHING_REMAINDER";
constexpr const char *kMixingOneMultipole = "E_MIXING_ONE_MULTIPOLE";
constexpr const char *kGammaRecord = "E_GAMMA_RECORD";
// Build checks (Schema::Build: they need <levels> or the data files)
constexpr const char *kPairKey = "E_PAIR_KEY";
constexpr const char *kDataFile = "E_DATA_FILE";
constexpr const char *kDataFileNotRead = "W_DATA_FILE_NOT_READ";
constexpr const char *kDataRow = "E_DATA_ROW";
constexpr const char *kDataError = "W_DATA_ERROR";
constexpr const char *kCovarianceFile = "E_COVARIANCE_FILE";
constexpr const char *kFinalStateNotLevel = "E_FINAL_STATE_NOT_LEVEL";
constexpr const char *kFinalStateShared = "E_FINAL_STATE_SHARED";
constexpr const char *kFinalStateUnbound = "E_FINAL_STATE_UNBOUND";
constexpr const char *kNotBuilt = "E_NOT_BUILT";
constexpr const char *kThmRelativistic = "E_THM_RELATIVISTIC";
constexpr const char *kThmCovariance = "E_THM_COVARIANCE";
constexpr const char *kThmExperimentUnknown = "E_THM_EXPERIMENT_UNKNOWN";  // ReadFormat3Project: <thm> lacks the name
constexpr const char *kThmOldList = "E_THM_OLD_LIST";  // ReadFormat3Project: segments= / weight[k]= in a format-3 <thm>
constexpr const char *kFoldConflict = "E_FOLD_CONFLICT";
// A yield on a layer, refused by the engine's set-up, which evaluates the stopping on the sub-point grid (LayerChecks.h)
constexpr const char *kLayerStopping = "E_LAYER_STOPPING";
constexpr const char *kLayerExitBelowModel = "E_LAYER_EXIT_BELOW_MODEL";
// A target's stopping from the engine's stopping/ library (evaluation, table, scale): the projectile, the active element
// and the shared scale at build; the library's data and range at the engine's set-up (StoppingChecks.h)
constexpr const char *kStoppingProjectile = "E_STOPPING_PROJECTILE";
constexpr const char *kStoppingActive = "E_STOPPING_ACTIVE";
constexpr const char *kStoppingScaleConflict = "E_STOPPING_SCALE_CONFLICT";
constexpr const char *kStoppingData = "E_STOPPING_DATA";
constexpr const char *kStoppingRange = "E_STOPPING_RANGE";
constexpr const char *kReferenceTable = "E_REFERENCE_TABLE";
// A laboratory-frame differential datum at the kinematic maximum lab angle, refused by the engine's set-up (Frames.h)
constexpr const char *kLabJacobianAtLimit = "E_LAB_JACOBIAN_AT_LIMIT";
constexpr const char *kEnergyError = "E_ENERGY_ERROR";
// A data set naming an angle_scale record (angle_shift) that the offset cannot be applied to (BuildAngleScales.cpp)
constexpr const char *kAngleShift = "E_ANGLE_SHIFT";
constexpr const char *kEnergyErrorCoarse = "W_ENERGY_ERROR_COARSE";
// Hybrid potentials (`potential` records: BuildPotentials; the old block in a format-3 file: ReadFormat3Project)
constexpr const char *kPotentialTwice = "E_POTENTIAL_TWICE";
constexpr const char *kPotentialPairKind = "E_POTENTIAL_PAIR_KIND";
// A `wave` field of a potential record that does not hold together (potential_background.md)
constexpr const char *kPotentialWave = "E_POTENTIAL_WAVE";
constexpr const char *kChannelRadiusTwice = "E_CHANNEL_RADIUS_TWICE";
constexpr const char *kChannelRadiusPairKind = "E_CHANNEL_RADIUS_PAIR_KIND";
constexpr const char *kChannelRadiusThm = "E_CHANNEL_RADIUS_THM";
constexpr const char *kChannelRadiusPhaseTable = "E_CHANNEL_RADIUS_PHASE_TABLE";
constexpr const char *kExternalRTwice = "E_EXTERNAL_R_TWICE";
constexpr const char *kExternalRPairKind = "E_EXTERNAL_R_PAIR_KIND";
constexpr const char *kExternalRRange = "E_EXTERNAL_R_RANGE";
constexpr const char *kExternalRThm = "E_EXTERNAL_R_THM";
constexpr const char *kBoundaryConditionTwice = "E_BOUNDARY_CONDITION_TWICE";
constexpr const char *kBoundaryConditionPairKind = "E_BOUNDARY_CONDITION_PAIR_KIND";
constexpr const char *kBoundaryConditionThm = "E_BOUNDARY_CONDITION_THM";
// A nucleus_mode record (NucleusModeEntry.h): a nucleus the project does not form, a second record of a nucleus, a
// mode that cannot hold together with the project's options (ReadFormat3Project, and the set-up with the flags)
constexpr const char *kNucleusModeNucleus = "E_NUCLEUS_MODE_NUCLEUS";
constexpr const char *kNucleusModeTwice = "E_NUCLEUS_MODE_TWICE";
constexpr const char *kNucleusModeOptions = "E_NUCLEUS_MODE_OPTIONS";
constexpr const char *kIsospinRecord = "E_ISOSPIN_RECORD";
constexpr const char *kIsospinPair = "E_ISOSPIN_PAIR";
constexpr const char *kPotentialRelativistic = "E_POTENTIAL_RELATIVISTIC";
constexpr const char *kThmHybridPotential = "E_THM_HYBRID_POTENTIAL";
constexpr const char *kOldPotentialBlock = "E_OLD_POTENTIAL_BLOCK";
// A <config> key that format 3 no longer has (ReadFormat3Project)
constexpr const char *kRemovedConfigKey = "E_CONFIG_KEY_REMOVED";
// What the engine would read nothing of (ReadFormat3Project): a section format 3 does not have, or a section inside one
// that does not hold it; a <config> key it does not have, or a line of <config> or <mcmc> that no reader reads
constexpr const char *kUnknownSection = "E_UNKNOWN_SECTION";
constexpr const char *kUnreadLine = "E_UNREAD_LINE";
// The file's structure (io::Document::Problems, ReadFormat3Project): a section without its closing tag (the run would
// read it to the end of the file while no check sees its records); a repeated section, a closing tag without its
// opening tag, crossing tags
constexpr const char *kSectionNotClosed = "E_SECTION_NOT_CLOSED";
constexpr const char *kSectionStructure = "W_SECTION_STRUCTURE";
// An option of the calculation in <config> (project_format3.md section 3.12): a value other than 0, 1, true, false; two
// options that cannot hold together (ReadFormat3Project, and the run once the flags or keywords are applied)
constexpr const char *kConfigOptionValue = "E_CONFIG_OPTION_VALUE";
constexpr const char *kConfigOptionsContradict = "E_CONFIG_OPTIONS_CONTRADICT";
// The names of a parameter file given as a run's start (ParameterFileNames.h)
constexpr const char *kParameterFileNoMatch = "E_PARAMETER_FILE_NO_MATCH";
constexpr const char *kParameterFileNames = "W_PARAMETER_FILE_NAMES";
// A <parameterSettings> row that names no parameter (ParameterFileNames.h)
constexpr const char *kParameterSettingUnknown = "W_PARAMETER_SETTING_UNKNOWN";
// Spin-orbit terms (a potential record's spin_orbit, pyazr, the API: SpinOrbitChecks.h)
constexpr const char *kSoTwoSpins = "E_SO_TWO_SPINS";
constexpr const char *kSoZeroSpin = "E_SO_ZERO_SPIN";
constexpr const char *kSoRelativistic = "E_SO_RELATIVISTIC";
constexpr const char *kSoThm = "E_SO_THM";
constexpr const char *kSoNeedsJ = "E_SO_NEEDS_J";
constexpr const char *kSoNoTerm = "E_SO_NO_TERM";
// Warnings
constexpr const char *kNotMeasurable = "W_NOT_MEASURABLE";
constexpr const char *kBroadLevel = "W_BROAD_LEVEL";
constexpr const char *kNearbyLevel = "W_NEARBY_LEVEL";
constexpr const char *kLevelDoublesPotential = "W_LEVEL_DOUBLES_POTENTIAL";  ///< PotentialChecks.h
constexpr const char *kWidthsOutOfReach = "W_WIDTHS_OUT_OF_REACH";  ///< LevelChecks.h
}  // namespace codes

}  // namespace experiment
}  // namespace azure2

#endif
