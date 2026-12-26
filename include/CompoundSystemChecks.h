#ifndef COMPOUNDSYSTEM_CHECKS_H
#define COMPOUNDSYSTEM_CHECKS_H
#include <string>
#include <vector>

class CompoundSystem;
class LevelInputs;
class ObservedLevelTable;
class Config;

/*!
 * The checks of a compound nucleus and their messages: what is refused at load, and the warnings about channels and
 * levels the calculation handles but the user should know of.  Each function reads the nucleus through const access
 * and writes to the configuration's output stream only.
 */

/// Refuses (returns -1) a channel with L+S odd on an identical pair with spin, after naming each; 0 otherwise.
int RefuseForbiddenIdenticalChannels(const CompoundSystem &compound, const Config &configure);
/// The `wave` fields of the pairs' potentials against the channels (potential_background.md section 6): an interior
/// background on a channel whose radius lies beyond the matching radius (it would not act) and a `subtract` naming a
/// box state the channel does not have are refused (-1, after the message); a `wave` whose (l, J) is no channel of
/// its pair is warned about (it does nothing).
int CheckPotentialWaves(const CompoundSystem &compound, const Config &configure);
/// After the external-capture levels are made: what external capture with a wave that has interior terms (absorption,
/// a depth slope) is not built for -- the rate mode, an unbound final state, terms that act at a bound final state's
/// energy -- is refused (-1, with the reason).
int CheckInteriorTermsCapture(const CompoundSystem &compound, const Config &configure);
/// Warns of a channel with L+S odd on an identical spin-0 pair (it is kept: such a model is refused only with spin).
void WarnForbiddenSpinlessChannels(const CompoundSystem &compound, const Config &configure);
/// Warns of a particle channel with l > Config::maxLOrder / 2, whose Legendre terms above maxLOrder are dropped.
void WarnTruncatedLegendreOrders(const CompoundSystem &compound, const Config &configure);
/// Warns where the separation energies and the masses of a nucleus's particle pairs disagree by more than
/// kMassCheckTolerance; returns the number of disagreeing pairs.
int WarnMassSeparationMismatch(const CompoundSystem &compound, const Config &configure);
constexpr double kMassCheckTolerance = 1.0e-3;  ///< MeV
/// Warns of every R-matrix level whose radiative width exceeds 10 % of its particle width, from the observed widths
/// of `table` (CompoundSystem::ObservedWidthsAt).
void WarnLargeRadiativeWidths(const CompoundSystem &compound, const LevelInputs &inputs, const ObservedLevelTable &table, const Config &configure);

/// A state of a pair's potential in a partial wave with an interior background: its channel energy (MeV; < 0 bound)
/// and width (MeV; 0 below the threshold).
class PPair;
struct PotentialState {
  double Ec = 0.0;
  double width = 0.0;
};
/// The states of the potential of (pair, l, 2J) at `radius` with channel energies in [low, high] (MeV): the zeros of
/// l(E) - S(E), the regular solution's logarithmic derivative at the radius less the shift of the waves outside it
/// (the decaying solution below the threshold), on a 50 keV grid; above the threshold with the width 2P / -(l - S)'
/// and only those narrower than half their energy (above the barrier a zero is no resonance).  Empty for a wave
/// without an interior background (potential_background.md).
std::vector<PotentialState> BackgroundPotentialStates(const PPair &pair, int l, int twoJ, double radius, double low, double high);
/// A bound state of the potential of a background wave that a capture final state at channel energy Ec < 0 lies on, and
/// that is not subtracted (potential_background.md section 14.10): `nodes` its node number inside the radius (-1: none,
/// i.e. the potential does not bind that wave within kOwnStateTolerance of Ec, or that state is subtracted), `Ec` its
/// eigenvalue.  The rule of the run's set-up (ECFinalStateFactors) and of --validate (LevelsOnPotentialStates).
struct UnsubtractedState {
  int nodes = -1;
  double Ec = 0.0;
};
constexpr double kOwnStateTolerance = 1e-3;  ///< MeV
UnsubtractedState UnsubtractedOwnState(const PPair &pair, int l, int twoJ, double radius, double Ec);
/// The refusal of a capture final state on an unsubtracted state of its wave's potential, in the run's and
/// --validate's words.
std::string UnsubtractedOwnStateMessage(int pairKey, int l, int twoJ, double Ec, const UnsubtractedState &state);
/// MeV searched beyond a channel's levels for the states of its potential: a broad state can sit that far off.
constexpr double kPotentialStateMargin = 5.0;
/// The state of `states` that a level at channel energy `Ec` with observed particle width `levelWidth` (MeV) lies on:
/// within one width, the larger of the level's and the state's, 1 keV for two bound ones; nullptr when none.  The one
/// rule of WarnLevelDoublesPotential (a run's set-up) and of LevelsOnPotentialStates (--validate, LevelsOnPotential.h).
const PotentialState *StateUnderLevel(const std::vector<PotentialState> &states, double Ec, double levelWidth);
/// Warns of every level with a width in a channel with an interior background that lies within one width (the larger
/// of the level's observed particle width and the state's; 1 keV for two bound ones) of a state of that wave's
/// potential: the background already produces it, and a level on top describes it twice
/// (potential_background.md section 3).  In a wave with a subtracted box state it is a note: the level is then meant
/// to stand for a state of the potential.  Returns the number of levels warned about.
int WarnLevelDoublesPotential(const CompoundSystem &compound, const LevelInputs &inputs, const ObservedLevelTable &table, const Config &configure);

#endif
