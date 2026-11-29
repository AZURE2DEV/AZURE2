#ifndef AZURE2_API_SAVEFIT_H
#define AZURE2_API_SAVEFIT_H

#include <string>
#include <vector>

#include "AZUREAPI.h"

/*!
 * A fit's values written into the project it was made from (pyazr's Session.save_fit, the Qt window's "Write the
 * Fitted Values into the Project"): one implementation in C++, which both call.
 *
 * The level parameters at their physical values (CompoundSystem::TransformOut through TransformAllRWAParameters: a
 * level energy in MeV, a partial width in eV, an ANC in fm^-1/2) go into the <levels> rows they come from, a level by
 * the engine's (group, level) and a channel by its pair key, l and 2s (experiment::LevelValueEdits).  A fixed width
 * whose row states 0 keeps its 0 (it reads back as the amplitude the fit held; written as its external part it would
 * read back free).  Any other level value without a row is refused, so that the result is never a mixture of two fits.
 * Then, with `fittedNorms`, every free parameter that is no level parameter (norms, shift terms, shift-function
 * parameters, abundances, apparatus parameters, ...) is written into the record field it comes from, in that field's
 * unit (experiment::ParameterValueEdit); without it only the abundances.  THM coherent backgrounds (kind cbkg) go into
 * the cbackground= of their <thm> experiments (PlaceCoherentValues), whatever `fittedNorms` says.
 */
struct FitPlacement {
  std::string text;                    ///< the project with the values written
  std::vector<std::string> unplaced;   ///< "name (why)" of a free level value with no row: when not empty, `text` is ""
  std::vector<std::string> notWritten; ///< "name (why)" of a nuisance written nowhere (a value with no record field)
  int cbkg = 0;                        ///< the THM coherent-background parameters (written into <thm>)
  int levelValues = 0, nuisances = 0;  ///< written
};

/// One level parameter at its physical value, named as the engine names it (a channel by its pair KEY, as the file).
struct LevelParameterValue {
  std::string name;
  bool energy = true;  ///< else a width
  int group = 0, level = 0;
  int pairKey = 0, l = 0, twoS = 0;  ///< a width's channel
  bool fixed = false;
  double value = 0;
};
/// The level values into `projectText`'s <levels> rows (the rule above, pyazr's snapshot.place_level_values): the new
/// text, or "" with `unplaced` ("name (why)" of each free value with no row).  `written` counts the values written.
std::string PlaceLevelValues(const std::string &projectText, const std::vector<LevelParameterValue> &values,
                             std::vector<std::string> &unplaced, int &written);

/// One THM coherent-background parameter at its value (no transformation), named by its record as pyazr's Parameter
/// names it (thm_experiment, thm_jpi, thm_exit_key, thm_channels, thm_term).
struct CoherentValue {
  std::string experiment;  ///< the THM experiment
  std::string jpi;         ///< J^pi of the combination as cbackground= writes it ("3/2+")
  int exitKey = 0;         ///< the exit pair's key
  std::string channels;    ///< "s,l,s',l'" of the entrance and exit channels
  int term = 0;            ///< 0 Re c0, 1 Im c0, 2 Re c1, 3 Im c1
  double value = 0;
  bool fixed = false;
};
/// The coherent-background values into `projectText`'s <thm> experiments (pyazr's snapshot.write_cbkg before
/// 2026-11-28): per experiment, one explicit term per (J^pi, exit key, channels) in the order the values first name it,
/// each with its values ("f" for fixed; a term not given 0, free), linear when a c1 term is given; written as the
/// engine's canonical cbackground= value (FormatThmCoherentBackground) by the <thm> editor (ThmExperimentEdits), so
/// that the project reads back as the fit.  The new text; std::invalid_argument when the <thm> section refuses it.
std::string PlaceCoherentValues(const std::string &projectText, const std::vector<CoherentValue> &values);

/// `free`: the fit vector (one entry per free parameter, in the session's order; params_all_rwa() layout otherwise).
/// `projectText` must be the project the session was set up from; `projectDir` its folder.
FitPlacement PlaceFitValues(AZUREAPI &api, const std::string &projectText, const std::string &projectDir,
                            const vector_r &free, bool fittedNorms);

#endif
