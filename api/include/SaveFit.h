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
 * unit (experiment::ParameterValueEdit); without it only the abundances.  THM coherent backgrounds (kind cbkg) are not
 * written here (`cbkg` counts them; pyazr writes them, the window refuses a project that has free ones).
 */
struct FitPlacement {
  std::string text;                    ///< the project with the values written
  std::vector<std::string> unplaced;   ///< "name (why)" of a free level value with no row: when not empty, `text` is ""
  std::vector<std::string> notWritten; ///< "name (why)" of a nuisance written nowhere (a value with no record field)
  int cbkg = 0;                        ///< the THM coherent-background parameters (not written)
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

/// `free`: the fit vector (one entry per free parameter, in the session's order; params_all_rwa() layout otherwise).
/// `projectText` must be the project the session was set up from; `projectDir` its folder.
FitPlacement PlaceFitValues(AZUREAPI &api, const std::string &projectText, const std::string &projectDir,
                            const vector_r &free, bool fittedNorms);

#endif
