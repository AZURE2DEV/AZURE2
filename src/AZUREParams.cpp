#include "AZUREParams.h"
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include "Config.h"
#include "CompoundSystem.h"
#include "LevelState.h"
#include "azure2/experiment/Build.h"
#include "azure2/experiment/ProjectReader.h"
#include "azure2/experiment/ParameterFileNames.h"
#include "ParameterFileLevels.h"


/*!
 * This function returns the MnUserParameters object used by Minuit to store
 * the fit parameters.
 */

ROOT::Minuit2::MnUserParameters &AZUREParams::GetMinuitParams() {
  return params_;
}

namespace {

// What a parameter belongs to, for a message: its kind and the record fields its ParamKindTable() row names.
std::string OwnerText(const ParameterRecord &r) {
  std::ostringstream s;
  s << r.Row().key;
  if (r.levelNumber > 0) s << " of level " << r.levelNumber << " (J group " << r.jGroup << ", level " << r.level << ")";
  if (r.channel > 0 && r.kind != ParamKind::ThmCoherent) s << ", channel " << r.channel;
  if (r.segment > 0) s << " of data segment " << r.segment << " (key " << r.segmentKey << ")";
  if (r.fnTerm >= 0) s << ", term a" << r.fnTerm;
  if (r.sample > 0) s << " of sample " << r.sample << " '" << r.sampleName << "', nucleus Z=" << r.nucleusZ << " A=" << r.nucleusA;
  if (r.kind == ParamKind::ThmCoherent) s << " of THM experiment '" << r.thmExperiment << "', term " << r.thmTerm;
  if (r.effect > 0) s << " of target effect " << r.effect;
  for (const auto &part : r.owner) s << ", " << part.first << " " << part.second;
  if (!r.decayRecord.empty()) s << ", gamma_decay " << r.decayRecord << " " << r.decayPart;
  return s.str();
}

}  // namespace

void AZUREParams::Add(const std::string &name, double value, double step, ParameterRecord record) {
  if (kindCount_.size() < ParamKindTable().size()) kindCount_.assign(ParamKindTable().size(), 0);
  // Minuit2 refuses a second parameter of a name with a warning only, and the record below would then describe a
  // parameter that does not exist (2026-11-18: two stopping scales of one name).
  const int other = IndexOfName(name);
  if (other >= 0)
    throw std::logic_error("AZUREParams: two parameters named '" + name + "': the " + OwnerText(records_.at(other)) +
                           " and the " + OwnerText(record) + " (each parameter needs its own name)");
  record.ordinal = ++kindCount_[(int)record.kind];
  params_.Add(name, value, step);
  records_.push_back(record);
}

const ParameterRecord &AZUREParams::Record(int i) const {
  if (records_.size() != params_.Params().size())
    throw std::logic_error("AZUREParams: " + std::to_string(params_.Params().size()) + " parameters but " +
                           std::to_string(records_.size()) + " records (a parameter added without AZUREParams::Add)");
  return records_.at(i);
}

int AZUREParams::IndexOfName(const std::string &name) const {
  // Params() returns a copy of every value: taken once, not once per index (cubic set-up time in an ENDF file's
  // thousands of levels, 239Pu: over 6 minutes)
  for (unsigned int i = 0, n = params_.Params().size(); i < n; i++)
    if (params_.GetName(i) == name) return (int)i;
  return -1;
}

/*!
 * This function reads the user specified parameters from a given file.
 * These parameters are formal R-matrix parameters, and overwrite any
 * initial parameters determined from the nuclear input file.
 */

bool AZUREParams::ReadUserParameters(const Config &configure) {
  // A run without data (extrapolation, reaction rates) numbers its <segmentsTest> grids 1..N and emits
  // segment_<k>_* parameters for them, so a param.sav written by a fit would hand DATA segment k's fitted
  // normalization and energy shift to TEST segment k by name and move the requested grid (audit 2026-10-25,
  // item 12; tests/extrap_sav_segments).  Test segments carry no shift: those entries are skipped.
  const std::vector<std::string> projectNames =
      azure2::experiment::ParameterNamesOf(configure.project->built);
  return ApplyUserParameterFile(configure.paramfile, configure.OpenPath(configure.paramfile), configure.outStream,
                                (configure.paramMask & Config::CALCULATE_WITH_DATA) != 0, projectNames);
}

bool AZUREParams::ReadUserParameters(const std::string &filename) {
  return ApplyUserParameterFile(filename, filename, std::cout);
}

/*!
 * Reads a parameter file -- one "name value error [fixed]" line per parameter --
 * and applies it to the parameters of the same names.
 *
 * The lines are parsed one at a time and the numbers with strtod, which accepts
 * "nan" and "inf".  The file used to be read with operator>>, which does not: a
 * failed extraction left the stream in fail() but never eof(), so the loop never
 * ended and grew the vectors until std::bad_alloc.  A fit whose covariance is
 * invalid writes "nan" in the error column, so its own .sav could not be read
 * back (2026-10-19, A=4 session).  A non-finite error now leaves that
 * parameter's step size as it was; a line without a readable value is skipped
 * with a warning; a non-finite value refuses the file (false).
 */
bool AZUREParams::ApplyUserParameterFile(const std::string &filename, const std::string &pathToOpen, std::ostream &out, bool segmentEntries,
                                         const std::vector<std::string> &otherRunNames) {
  std::vector<std::string> names;
  int segmentSkipped = 0;
  vector_r values;
  vector_r errors;
  std::vector<bool> fixed;

  fileSet_.clear();
  std::ifstream in(pathToOpen.c_str());  // `filename` as written names it in the messages
  if (!in) {
    out << "Could not read user parameter file." << std::endl;
    return true;  // the prompt checked that it opens; a file gone since keeps the project's values, as before
  }
  auto number = [](const std::string &token, double &v) {
    if (token.empty()) return false;
    char *end = nullptr;
    v = std::strtod(token.c_str(), &end);
    return end && *end == '\0';
  };
  std::string line;
  int lineNumber = 0, skipped = 0;
  bool hasLevelList = false;
  std::vector<std::string> fileLevelKeys;
  while (std::getline(in, line)) {
    lineNumber++;
    std::istringstream fields(line);
    std::string name, valueToken, errorToken, rest, word;
    if (!(fields >> name)) continue;  // blank line
    if (name == "#levels") {  // which level each level number names (ParameterFileLevels.h)
      std::vector<std::string> tokens;
      while (fields >> word) tokens.push_back(word);
      hasLevelList = parameter_file_levels::ParseLevelsLine(tokens, fileLevelKeys);
      if (!hasLevelList)
        out << "WARNING: " << filename << " line " << lineNumber << ": a #levels line whose count is not the number of"
            << " levels it lists; the file is read by level number." << std::endl;
      continue;
    }
    fields >> valueToken >> errorToken;
    while (fields >> word) rest += word;
    double value, error = 0.0;
    if (!number(valueToken, value)) {
      if (skipped++ < 5)
        out << "WARNING: " << filename << " line " << lineNumber << ": no number for " << name << "; line skipped."
            << std::endl;
      continue;
    }
    if (name == "#parametrization" || name == "parametrization") {
      basisTag_ = (int)value;
      continue;
    }
    // A value that is not finite ("nan", "inf"; a diverged fit's file) is no parameter value: the run is refused,
    // as it would have aborted in its first evaluation (2026-11-20).  A non-finite error is allowed (below).
    if (!std::isfinite(value)) {
      out << "ERROR: " << filename << " line " << lineNumber << ": the value of " << name << " is " << valueToken
          << ", not a finite number.  Give it a finite value (the project's, or one of an earlier fit)." << std::endl;
      return false;
    }
    if (!number(errorToken, error)) error = std::nan("");
    names.push_back(name);
    values.push_back(value);
    errors.push_back(error);
    fixed.push_back(rest == "fixed");
  }
  if (!RenumberFileLevels(filename, out, hasLevelList, fileLevelKeys, names, values, errors, fixed)) return false;

  // The file's names against this run's parameters: none matching refuses the run, a partial match says which.
  {
    azure2::experiment::ParameterFileNames match;
    match.inFile = names;
    match.ofOtherRuns = otherRunNames;
    for (unsigned int i = 0; i < params_.Params().size(); i++) {
      match.ofRun.push_back(params_.GetName(i));
      if (Record(i).Row().segmentField && params_.Parameter(i).IsFixed()) match.optionalOfRun.push_back(params_.GetName(i));
    }
    for (const azure2::experiment::Diagnostic &d : azure2::experiment::MatchParameterFileNames(filename, match)) {
      out << (d.severity == azure2::experiment::Severity::Error ? "ERROR: " : "WARNING: ") << d.ToText() << std::endl;
      if (d.severity == azure2::experiment::Severity::Error) return false;
    }
  }
  // Each row names its parameter by its whole name; the record says what the parameter is.
  std::vector<bool> skip(names.size(), false);
  for (size_t ii = 0; ii < names.size(); ii++) {
    const int i = IndexOfName(names[ii]);
    if (!segmentEntries && i >= 0 && Record(i).Row().segmentField) {
      skip[ii] = true;
      segmentSkipped++;
    }
  }
  if (segmentSkipped > 0)
    out << "Note: " << segmentSkipped << " segment_* entries of " << filename
        << " (data-segment normalizations and energy shifts) are not applied: this run has no data segments,"
        << " and a test segment's grid is the one its line asks for." << std::endl;

  for (int i = 0; i < GetMinuitParams().Params().size(); i++) {
    for (int ii = 0; ii < names.size(); ii++) {
      if (!skip[ii] && GetMinuitParams().GetName(i) == names[ii]) {
        // A level parameter or a normalization fixed at zero is freed by a nonzero .sav value, and a free one fixed
        // by a zero.  An energy shift is not: it follows the vary flag of its .azr segment line, because its penalty
        // does (a freed shift would float with no penalty).  The .sav still sets its value.  A screening potential, a
        // fitted target density and a fitted Doppler temperature likewise follow the fit mode of their target fields, and a
        // fitted sample thickness the vary flag of its segment line (ParamKindRow::varyFromProject).  A level energy or
        // width whose <levels> line sets its fix flag is never freed: that flag is the evaluator's, not a zero's
        // (ParameterRecord::fixedByProject; before 2026-12-06 a nonzero .sav value freed a flagged width given as 0).
        const bool varyFromProject = Record(i).Row().varyFromProject;
        if (!varyFromProject && !Record(i).fixedByProject && GetMinuitParams().Value(i) == 0.0 && values[ii] != 0.0 &&
            GetMinuitParams().Parameter(i).IsFixed()) GetMinuitParams().Release(i);
        if (!varyFromProject && GetMinuitParams().Value(i) != 0.0 && values[ii] == 0.0 &&
            !GetMinuitParams().Parameter(i).IsFixed()) GetMinuitParams().Fix(i);
        GetMinuitParams().SetValue(i, values[ii]);
        fileSet_.push_back(i);
        if (std::isfinite(errors[ii])) GetMinuitParams().SetError(i, errors[ii]);
        if (fixed[ii] && !GetMinuitParams().Parameter(i).IsFixed()) GetMinuitParams().Fix(i);
      }
    }
  }
  return true;
}

/*!
 * A file's level names against this run's levels (ParameterFileLevels.h).  With a `#levels` line, each level number
 * of the file becomes the number the same level has here, and the rows of a level this run does not have are taken
 * out; both are said.  Without one the rows stay as they are, read by number, but a file naming an energy_<n> beyond
 * this run's levels is refused: a level was switched off (or removed) since it was written, and every level after it
 * would get its neighbour's values (before 2026-12-06 a warning that a few names did not match).
 */
bool AZUREParams::RenumberFileLevels(const std::string &filename, std::ostream &out, bool hasLevelList,
                                     const std::vector<std::string> &fileLevelKeys, std::vector<std::string> &names,
                                     vector_r &values, vector_r &errors, std::vector<bool> &fixed) const {
  namespace pfl = parameter_file_levels;
  if (levelKeys_.empty()) return true;
  const int runLevels = (int)levelKeys_.size();
  if (!hasLevelList) {
    const std::vector<std::string> beyond = pfl::LevelNumbersBeyond(names, runLevels);
    if (!beyond.empty()) {
      out << "ERROR: " << filename << " names " << beyond.size() << " level(s) beyond this run's " << runLevels
          << " active levels (first: " << beyond.front() << ") and carries no #levels line, so it is read by level"
          << " number: it was written while more levels were active, and every level after one since switched off"
          << " or removed would get its neighbour's values.  Switch the same levels on as when it was written, or"
          << " write the file again with this AZURE2 (its param.sav and param.par list their levels)." << std::endl;
      return false;
    }
    const int largest = pfl::LargestLevelNumber(names);
    int named = 0;
    for (int n = 1; n <= largest; n++)
      for (const std::string &name : names)
        if (name == "energy_" + std::to_string(n)) {
          named++;
          break;
        }
    if (largest > 1 && named == largest && largest < runLevels)
      out << "Note: " << filename << " gives " << largest << " levels and this run has " << runLevels << "; it carries"
          << " no #levels line and is read by level number, so if a level was switched on or added since it was"
          << " written, the levels after it get their neighbours' values." << std::endl;
    return true;
  }
  const pfl::Renumbered r = pfl::Renumber(names, fileLevelKeys, levelKeys_);
  std::vector<std::string> keptNames;
  vector_r keptValues, keptErrors;
  std::vector<bool> keptFixed;
  for (size_t i = 0; i < names.size(); i++) {
    if (r.drop[i]) continue;
    keptNames.push_back(r.names[i]);
    keptValues.push_back(values[i]);
    keptErrors.push_back(errors[i]);
    keptFixed.push_back(fixed[i]);
  }
  names = keptNames;
  values = keptValues;
  errors = keptErrors;
  fixed = keptFixed;
  if (r.moved > 0)
    out << "Note: " << filename << " numbers its levels as the run that wrote it (#levels): " << r.moved
        << " level(s) renumbered for this run's active levels (first: " << r.firstMoved << ")." << std::endl;
  if (r.missing > 0)
    out << "Note: " << r.missing << " level(s) of " << filename << " are not active in this run (first: "
        << r.firstMissing << "): their parameters are not applied." << std::endl;
  return true;
}

/*!
 * This function writes the formal R-matrix parameters to a file.
 */

void AZUREParams::WriteUserParameters(const Config &configure, bool fitParameters) {
  const std::string filename = configure.outputdir + (fitParameters ? "param.sav" : "param.par");
  std::ofstream out;
  out.open(configure.OpenPath(filename));
  if (out) {
    WriteParameterLines(out, BasisForConfig(configure));
    out.flush();
    out.close();
    if (out.fail()) configure.ReportWriteFailure(filename);
  } else
    configure.ReportWriteFailure(filename);  // said "Could not save param.par file." for param.sav too
}

void AZUREParams::WriteParameterLines(std::ostream &out, int basis) const {
  // First line: which amplitudes the file holds (standard, Brune or Park
  // reduced widths differ by level-dependent factors).  Written as a
  // '#'-prefixed pseudo-parameter: numpy.loadtxt skips it as a comment, so
  // scripts that read the file by row position are unaffected; readers that
  // key on the first column see an unknown name; older AZURE2 binaries
  // parse it as a parameter no model has and ignore it.
  out.precision(7);
  out << std::setw(20) << "#parametrization" << std::scientific << std::setw(25) << (double)basis << std::scientific
      << std::setw(20) << 0.0 << std::endl;
  if (!levelKeys_.empty()) out << parameter_file_levels::LevelsLine(levelKeys_) << std::endl;
  // The value with max_digits10 significant digits (scientific: one before the point), the step with 8.
  const int valueDigits = std::numeric_limits<double>::max_digits10 - 1;
  for (int i = 0; i < GetMinuitParams().Params().size(); i++) {
    out << std::setw(20) << GetMinuitParams().GetName(i) << std::scientific << std::setprecision(valueDigits)
        << std::setw(25) << GetMinuitParams().Value(i) << std::setprecision(7) << std::setw(20)
        << GetMinuitParams().Error(i) << std::endl;
  }
}

int AZUREParams::BasisForConfig(const Config &configure) {
  if (configure.paramMask & Config::USE_PARK_FORMALISM) return kBasisPark;
  if (configure.paramMask & Config::USE_BRUNE_FORMALISM) return kBasisBrune;
  return kBasisStandard;
}

const char *AZUREParams::BasisName(int basis) {
  switch (basis) {
    case kBasisStandard: return "standard (constant boundary condition)";
    case kBasisBrune: return "Brune";
    case kBasisPark: return "Park (observed)";
    default: return "untagged";
  }
}

/*!
 * This function writes the parameter errors to a file if Minos has been invoked.
 */

void AZUREParams::WriteParameterErrors(const std::vector<std::pair<double, double>> &errors, const Config &configure) {
  const std::string filename = configure.outputdir + "param.errors";
  std::ofstream out;
  out.open(configure.OpenPath(filename));
  if (out) {
    out.precision(7);
    for (int i = 0; i < GetMinuitParams().Params().size(); i++) {
      out << std::setw(20) << GetMinuitParams().GetName(i)
          << std::scientific << std::setw(20) << GetMinuitParams().Value(i)
          << std::scientific << std::setw(20) << fabs(errors[i].first)
          << std::scientific << std::setw(20) << fabs(errors[i].second)
          << std::endl;
    }
    out.flush();
    out.close();
  } else
    configure.outStream << "Could not save param.errors file." << std::endl;
}

void AZUREParams::ApplyFileWidthMask(const CompoundSystem *compound, LevelState &state, const Config &configure) {
  if (BasisForConfig(configure) == kBasisStandard) return;
  int masked = 0, unmasked = 0;
  std::string firstMasked, firstUnmasked;
  for (int i : fileSet_) {
    const ParameterRecord &record = Record(i);
    if (record.kind != ParamKind::Gamma) continue;
    if (compound->GetJGroup(record.jGroup)->GetChannel(record.channel)->GetRadType() == 'P') continue;
    const bool zero = params_.Value(i) == 0.0;
    if (zero == state.ZeroInputWidth(record.jGroup, record.level, record.channel)) continue;
    state.SetZeroInputWidth(record.jGroup, record.level, record.channel, zero);
    if (zero && !params_.Parameter(i).IsFixed()) params_.Fix(i);
    (zero ? masked : unmasked)++;
    std::string &first = zero ? firstMasked : firstUnmasked;
    if (first.empty()) first = params_.GetName(i);
  }
  if (masked > 0)
    configure.outStream << "Note: " << masked << " photon width(s) are non-zero in <levels> and exactly 0 in the parameter"
                        << " file (first: " << firstMasked << "): taken as no gamma decay there, without external capture"
                        << " and fixed, as for a 0 in <levels>." << std::endl;
  if (unmasked > 0)
    configure.outStream << "Note: " << unmasked << " photon width(s) are 0 in <levels> and non-zero in the parameter file"
                        << " (first: " << firstUnmasked << "): their external capture is computed." << std::endl;
}

bool AZUREParams::ReconcileBasis(const CompoundSystem *compound, const Config &configure) {
  // A parameter file may hold values (or a free flag) for the derived slots of isospin levels: they follow the file's
  // free parameters, fixed (IsospinTies.h).  Park's basis, the only conversion below, is refused with isospin levels.
  compound->GetIsospin().Sync(params_);
  const int mode = BasisForConfig(configure);
  int tag = basisTag_;
  if (tag == kBasisUnknown) {
    // Files written before the tag existed hold the amplitudes of the mode
    // that wrote them, which could not have been Park's.
    if (mode != kBasisPark) return true;
    configure.outStream << "The parameter file carries no parametrization tag; taking its amplitudes as Brune's."
                        << "  (A param.fit or param.mcmc written by a --use-park run before 2026-11-04 is untagged but"
                        << " holds Park amplitudes: give it the first line '#parametrization 2 0'.)" << std::endl;
    tag = kBasisBrune;
  }
  if (tag == mode) return true;
  if (compound->ConvertAmplitudeBasis(params_, tag, mode, configure)) {
    configure.outStream << "Converted the parameter file from " << BasisName(tag) << " to "
                        << BasisName(mode) << " amplitudes." << std::endl;
    basisTag_ = mode;
    return true;
  }
  configure.outStream << "**ERROR: the parameter file holds " << BasisName(tag) << " amplitudes and this run uses "
                      << BasisName(mode) << " ones; they cannot be converted level by level." << std::endl;
  return false;
}
