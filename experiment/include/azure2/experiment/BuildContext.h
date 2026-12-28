// Internal to Schema::Build (experiment/src/Build.cpp, BuildEffects.cpp, BuildFinalStates.cpp): the state of one
// build and the helpers the files use.  Not for other callers: Schema::Build (Schema.h) is the interface.
#ifndef AZURE2_EXPERIMENT_BUILDCONTEXT_H
#define AZURE2_EXPERIMENT_BUILDCONTEXT_H

#include <map>
#include <string>
#include <vector>

#include "azure2/experiment/ProjectPaths.h"
#include "azure2/experiment/Schema.h"

namespace azure2 {
namespace experiment {
namespace build {

/// A data set or an extrapolation as Build resolved it: its record, its key and the pair keys of its first term.
struct Member {
  const ValidatedRecord *record = nullptr;
  int key = 0;
  bool active = true;
  bool isData = true;
  int entranceKey = 0;               ///< the pair key of the first term's entrance
  std::vector<int> termEntranceKeys; ///< every term's entrance pair key, in order
};

class Context {
 public:
  Context(const ValidationResult &v, const std::vector<PairInfo> &pairs, const BuildOptions &options, BuiltProject &out)
      : v_(v), pairs_(pairs), opt_(options), out_(out) {}

  const ValidationResult &v_;
  const std::vector<PairInfo> &pairs_;
  const BuildOptions &opt_;
  BuiltProject &out_;
  std::vector<Member> data_, extrapolations_;

  /// An error of `record`, at `field` (its first line when given, else the record's header).
  void Error(const char *code, const ValidatedRecord &record, const std::string &field, const std::string &message,
             const std::vector<std::string> &allowed = {});
  /// A warning of `record` at `field` (as Error, severity Warning).
  void Warn(const char *code, const ValidatedRecord &record, const std::string &field, const std::string &message,
            const std::string &found = "");
  const PairInfo *Pair(int key) const;
  /// A file's path as the engine opens it: relative to the project directory ("" = the working directory;
  /// ProjectPaths.h).  For opening only: messages and specs keep the name the project writes.
  std::string ProjectPath(const std::string &file) const { return PathToOpen(opt_.projectDir, file); }
  /// The record named `name` of kind `kind`, or nullptr.
  const ValidatedRecord *Record(const std::string &name, const std::string &kind) const;
  /// The position of a record in the project (records in input order), for ordering.
  int Position(const ValidatedRecord *r) const;
  /// The value in the engine's unit of its dimension (Units.h ToBase: the unit table's factor; bit-exact for factor 1).
  static double InBase(const Number &n, const Unit *unit) { return ToBase(n.value, unit); }
};

/// The centre of a nuisance's prior as the specs carry it (PriorCentre, docs/upgrade/parameter_kinds.md section 4):
/// written when the nuisance has a prior; `centre` is its value in the engine's unit of the kind, `what` names the
/// field in messages.
inline PriorCentre PriorCentreOf(const Nuisance &n, double centre, const std::string &what) {
  PriorCentre c;
  if (!n.hasPrior) return c;
  c.written = true;
  c.value = centre;
  c.source = what + " prior " + n.priorCentre.text;
  return c;
}

/// The pair key `labelField` names by its label (light, heavy, state; `text` as written, `what` for the messages:
/// "the entrance of 15N(p,g)16O", "the pair p+12C"), with the pair-key field `keyField` where the label names several
/// pairs (section 3.5, D2/D3): accepted only there and required there; "" where the record cannot carry a key.
/// Returns false after an error (E_UNKNOWN_PAIR, E_AMBIGUOUS_PAIR, E_PAIR_KEY).
bool ResolvePair(Context &c, const ValidatedRecord &r, const std::string &labelField, const std::string &what,
                 const Particle &light, const Particle &heavy, const ResidualState &state, const std::string &text,
                 const std::string &keyField, int &key);

/// The unit of a data set's or an extrapolation's values (BuildUnits.cpp): for a data set (`columns` given) the factor
/// of its value column; for an extrapolation a constant on the model; for a yield the factor per unit charge and the
/// efficiency (ReactionSpec::scale), and fold windows refused on a layer.  Returns false after an error.
bool ValueUnit(Context &c, const ValidatedRecord &r, ReactionSpec &spec, ColumnConversion *columns);
/// The column layout of a data set's file and the conversion of its rows (DatasetSpec::columns): units of the energy
/// and angle roles, an E_cm column taken to E_lab with the entrance pair's masses.  Returns false after an error.
bool DataColumns(Context &c, const ValidatedRecord &r, const Columns &cols, const std::string &secondRole, DatasetSpec &d);
/// The field energy_error (x errors, XErrors.h) into d.columns.xError, with the refusals of E_ENERGY_ERROR (after the
/// covariance and thm fields are read); true without the field.
bool XErrorInto(Context &c, const ValidatedRecord &r, const Columns *cols, DatasetSpec &d);
/// The data set's energy window in lab MeV (the frame and unit of its energy column), after DataColumns.
void EnergyWindow(const ValidatedRecord &r, DatasetSpec &d);

/// The function of an energy_scale record and its parameters into the data set that owns it (BuildShiftFunction.cpp):
/// each `param` value at the index j of its name aj; refuses (E_FORMULA_SYNTAX) a name that is not a0..a(n-1), a name
/// given twice, and an expression that uses an undeclared parameter or leaves a declared one unused.
void ShiftFunctionInto(Context &c, const ValidatedRecord &scale, DatasetSpec &d);
/// Which `param` field of `scale` (0-based occurrence) gives the parameter aj; -1 if none (where a fitted aj is
/// written back).
int ShiftFunctionParamField(const ValidatedRecord &scale, std::size_t j);

/// The `potential` records of <potentials> (BuildPotentials.cpp): one setting per pair into out_.potentials, and the
/// refusals that need the pairs, the THM data sets and the relativistic flag.  After the data sets are built.
void BuildPotentials(Context &c);

/// The `channel_radius` records of <channelRadii> (ChannelRadii.cpp): one entry per record into out_.channelRadii, and
/// the refusals that need the pairs (a photon or beta pair, a selection of channels given twice).
void BuildChannelRadii(Context &c);

/// The `external_r` records of <externalR> (ExternalR.cpp): one entry per record into out_.externalR, and the
/// refusals that need the pairs (not a particle pair, a selection given twice, e_up <= e_down, a THM entrance pair).
void BuildExternalR(Context &c);

/// The `boundary_condition` records of <boundaryConditions> (BoundaryConditions.cpp): one entry per record into
/// out_.boundaryConditions, and the refusals that need the pairs (not a particle pair, a selection given twice, a
/// THM data set in the project).
void BuildBoundaryConditions(Context &c);

/// The `nucleus_mode` records of <nucleusModes> (NucleusModes.cpp): one entry per record into out_.nucleusModes, and
/// the refusals that need the pairs (a nucleus that is no compound nucleus of the project, a nucleus named twice).
void BuildNucleusModes(Context &c);

/// A fission pair (pair type 30) in a reaction (BuildFission.cpp): refused as an entrance, and as an exit of anything
/// but an angle-integrated cross section (E_REACTION_NOT_ALLOWED).  After the observable is read.  False after an error.
bool FissionObservable(Context &c, const ValidatedRecord &r, const ReactionSpec &spec);

/// The quantity gamma_profile (BuildGammaProfile.cpp): the observable and its gamma_line into spec, refused for a
/// reaction that is not between two different particle pairs, a photon that does not couple the residual nucleus's
/// spin to Ic, or an energy above its excitation.  False after an error.
bool GammaProfileObservable(Context &c, const ValidatedRecord &r, ReactionSpec &spec);

/// The records of <isospin> (Isospin.cpp): into out_.isospin, with the refusals that need the pairs and level IDs of
/// <levels> or another record (a nucleus or a level named twice, no reference, a mix or a factor on a level without
/// an isospin_level record, a threshold pair that is not a particle pair of its nucleus).
void BuildIsospin(Context &c, const LevelTables &levels);

/// The angle_scale records into DataSpecs::angleScales, in file order, with their parameters' sources
/// (BuildAngleScales.cpp); E_ANGLE_SHIFT for a prior width in per cent.
void BuildAngleScales(Context &c);
/// The data set's angle_shift field (DatasetSpec::angleScale) and its refusals (E_ANGLE_SHIFT): a target, beam or
/// detector record, a sum or ratio, a lab offset on c.m. angles (angleFrame "cm") with a photon exit or relativistic=1.
/// After the reaction is read.  False after an error.
bool AngleShiftInto(Context &c, const ValidatedRecord &r, const std::string &angleFrame, DatasetSpec &d);

/// The data set's secondary decay (BuildSecondary.cpp): secondary_particle, or secondary_gamma, which may be written
/// once for every term and once more with `term <n>` for each term of a sum or ratio that has its own L, Ic and
/// delta (ComponentSpec::ownSecondary; term 1 is the data set's).  Refused: both fields, two lines for one term, a
/// term the reaction has not, and a term left without a secondary gamma ray.  After the reaction is read.
bool SecondaryInto(Context &c, const ValidatedRecord &r, DatasetSpec &d);

/// The effects of targets, beams and detectors on the data sets and extrapolations, the abundances of the targets'
/// isotopes and the sample thicknesses (BuildEffects.cpp).
void BuildEffects(Context &c);

/// The refusals of the set-up's external capture (BuildFinalStates.cpp): a final state that is not one level of
/// <levels> (E_FINAL_STATE_NOT_LEVEL) or that two photon pairs share (E_FINAL_STATE_SHARED).  BuildOptions::setUpChecks.
void CheckFinalStates(Context &c, const LevelTables &levels);
/// A final state of external capture in a partial wave with an interior background (E_POTENTIAL_WAVE): the set-up's
/// refusal, said by the build.  After the potentials are built.  BuildOptions::setUpChecks.
void CheckFinalStateBackgrounds(Context &c, const LevelTables &levels);
/// A capture into a final state above a particle threshold (E_FINAL_STATE_UNBOUND, FinalStates.h UnboundFinalStates):
/// in every build.  After the data sets and extrapolations are built.
void CheckUnboundFinalStates(Context &c, const LevelTables &levels);

}  // namespace build
}  // namespace experiment
}  // namespace azure2

#endif
