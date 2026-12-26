// The external-capture set-up of the compound system (CompoundSystem.h): the final states of the photon pairs
// (ParseExternalCapture), the formal-basis final-state blocks and capture masks, and their values at a fit vector.
#include "ExternalCaptureAmplitudes.h"

#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>

#include "AChannel.h"
#include "GSLException.h"
#include "ALevel.h"
#include "ChannelFunc.h"
#include "CompoundSystem.h"
#include "CompoundSystemChecks.h"
#include "EngineChannelFunctions.h"
#include "SystemOfCompound.h"
#include "Config.h"
#include "CoulFunc.h"
#include "ECIntegral.h"
#include "Kinematics.h"
#include "JGroup.h"
#include "PPair.h"
#include "NFIntegral.h"
#include "ProjectSetup.h"
#include "ShftFunc.h"
#include "WhitFunc.h"
#include "azure2/experiment/FinalStates.h"
#include "azure2/experiment/ProjectReader.h"
#include "azure2/io/LevelRows.h"
#include "azure2/physics/ExternalCapture.h"
#include "azure2/physics/LevelParameters.h"

namespace phys = azure2::physics;

namespace {
/*!
 * The formal -> Brune iteration inside a formal-basis evaluation (level_parameters.md section 9): 1e-12 MeV or 1e-12
 * relative, the last iterate at the rounding floor, NaN instead of formal values.
 */
phys::FormalToBruneOptions EvaluationIteration(bool wantTransform) {
  phys::FormalToBruneOptions options;
  options.energy_tolerance_MeV = 1e-12;
  options.relative_tolerance = 1e-12;
  options.evaluation = true;
  options.want_transform = wantTransform;
  return options;
}

/// The first warning of an evaluation-time iteration, once per run (a fit evaluates thousands of times).
void WarnOnce(const phys::LevelSet &set, const std::shared_ptr<Config::NoteLog> &printedOnce) {
  if (set.warnings.empty() || !Config::FirstTimeIn(printedOnce, "formal basis, evaluation")) return;
  std::cerr << "WARNING (formal basis, evaluation): " << set.warnings.front()
            << " (further such warnings are not shown)" << std::endl;
}

/// At setup a level that cannot be transformed stops the run, as TransformIn does.
void ThrowIfFailed(const phys::LevelSet &set) {
  for (std::size_t i = 0; i < set.status.size(); i++)
    if (set.status[i] == phys::LevelSet::Status::EigenFailed || set.status[i] == phys::LevelSet::Status::NotConverged)
      throw GSLException("External-capture final states (formal basis): " +
                         (i < set.warnings.size() ? set.warnings[i] : std::string("a level could not be transformed")));
}
}  // namespace

namespace {
/*!
 * The two factors an external-capture final state needs in one particle channel (pair, l) of radius `radius`: the conversion from its
 * reduced width amplitude to the normalization of its exterior wave function, and the N_f integral,
 * int_a^inf u^2 / u(a)^2 dr.
 *
 * Bound (E_f = levelEnergy - threshold < 0): exterior C W(r), so the conversion is sqrt(2 mu a)/hbar / W(a)
 * (gamma -> ANC) and the integral that of W^2 / W(a)^2.
 *
 * Unbound (E_f > 0), a narrow resonance: ECIntegral integrates the outgoing wave normalized at a, u_f = O(r)/O(a), so
 * the conversion is sqrt(2 mu a)/hbar alone, and the N_f integral is continued as (hbar^2 / 2 mu a) dS/dE at E_f --
 * for a bound state that is exactly int W^2/W(a)^2 (checked to 1e-8 for p+12C l = 1 at three energies on dev), and S
 * and dS/dE are smooth through the threshold, so N_f joins the bound case continuously.
 *
 * Bound, in a partial wave with an interior background (potential_background.md section 14.10): the wave beyond a_c is
 * still C W(r), but the level's amplitude is that of the dressed decaying solution, W~_d(a) = W(a) (1 - R0 (S - B_bg)),
 * as for any level below threshold in that wave (EngineChannelFunctions): the conversion is sqrt(2 mu a)/hbar /
 * W~_d(a), and N_f is (hbar^2 / 2 mu a) dS~/dE at E_f with the dressed S~ (Brune's normalisation of the level on top of
 * the background), so that the ANC of the capture equals the level's ANC as the level transforms read it.  The
 * potential's own bound state at E_f must then be subtracted (RequireSubtractedFinalState).  An unbound final state
 * in such a wave stays refused: its outgoing wave with the background is not built.
 */
void RequireSubtractedFinalState(const PPair *pair, double radius, int l, int twoJ, double finalEnergy);

void ECFinalStateFactors(const PPair *pair, double radius, int l, int twoJ, double levelEnergy, const Config &configure,
                         double &nfIntegral, double &conversion) {
  const double finalEnergy = levelEnergy - pair->GetSepE() - pair->GetExE();
  const std::optional<azure2::physics::HybridPotential> &pot = pair->GetHybridPotential();
  const bool background = pot && azure2::physics::BackgroundOf(*pot, l, twoJ) && radius <= pot->matching_radius_fm;
  if (background && !(finalEnergy < 0.0))
    throw std::runtime_error("the partial wave l = " + std::to_string(l) +
                             (twoJ >= 0 ? ", 2J = " + std::to_string(twoJ) : std::string()) + " of pair " +
                             std::to_string(pair->GetPairKey()) + " has an interior background and holds an UNBOUND final "
                             "state of external capture (E_f = " + std::to_string(finalEnergy) + " MeV): refused, the "
                             "outgoing wave of a final state with a background is not built (a bound final state is; "
                             "docs/upgrade/potential_background.md section 14.10)");
  const double toAmplitude = sqrt(2.0 * pair->GetRedMass() * radius * uconv / pow(hbarc, 2.0));
  if (background) {
    RequireSubtractedFinalState(pair, radius, l, twoJ, finalEnergy);
    const double mu = pair->GetRedMass() * uconv;
    WhitFunc whit(pair);
    const double wd = whit(l, twoJ, radius, -finalEnergy) *
                      azure2::physics::BackgroundWFactor(*pot, pair->GetZ(1), pair->GetZ(2), mu, l, twoJ,
                                                         pair->SpinOrbitFactor(l, twoJ), radius, finalEnergy);
    nfIntegral = pow(hbarc, 2.0) / (2.0 * mu * radius) * ChannelFunc(pair, radius).ShiftDerivative(l, twoJ, finalEnergy);
    conversion = toAmplitude / wd;
    return;
  }
  if (finalEnergy > 0.0) {
    CoulFunc coul(pair);
    nfIntegral = pow(hbarc, 2.0) / (2.0 * pair->GetRedMass() * uconv * radius) * coul.PEShift_dE(l, twoJ, radius, finalEnergy);
    conversion = toAmplitude;
  } else {
    NFIntegral newNFIntegral(pair, radius);
    nfIntegral = newNFIntegral(l, twoJ, levelEnergy);
    WhitFunc newWhitFunc(pair);
    conversion = toAmplitude / newWhitFunc(l, twoJ, radius, fabs(finalEnergy));
  }
}

/*!
 * A bound final state in a partial wave with an interior background (section 14.10): if the potential of that wave
 * binds within kOwnStateTolerance of E_f (UnsubtractedOwnState, CompoundSystemChecks.h), the final state is the potential's own state, which the background
 * already holds (section 3): W~_d(a) vanishes there, and the level that is the final state must replace the box state
 * of the same node number (rule 1, `subtract n`).  Refused otherwise, naming n.  A potential with no state near E_f
 * needs nothing.
 */
void RequireSubtractedFinalState(const PPair *pair, double radius, int l, int twoJ, double finalEnergy) {
  const UnsubtractedState state = UnsubtractedOwnState(*pair, l, twoJ, radius, finalEnergy);
  if (state.nodes >= 0)
    throw std::runtime_error(UnsubtractedOwnStateMessage(pair->GetPairKey(), l, twoJ, finalEnergy, state));
}

/*!
 * The bound final state of external capture inside a_c, for a pair whose potential has a background with interior
 * capture (docs/upgrade/potential_background.md section 5.3, the rule approved on 2026-11-20): its shape is the
 * potential's own bound state in the final partial wave (l, 2J) at the level's energy E_f, its normalisation the
 * level's (the exterior W~ x ANC continued at a_c).  The potential must bind there: its eigenvalue nearest E_f must lie
 * within kInteriorCaptureEigenTolerance_MeV of E_f, else the run is refused with the depth that would bind at E_f (no
 * depth is changed).  An unbound final state is continued in value without that rule (a note).  Prints the potential's eigenvalue and its own ANC, C_pot =
 * 1 / (|W~(a)| (int_0^a phi^2 + N_f)^1/2) with phi the interior regular solution normalised at a and N_f = int_a^inf
 * W~^2 / W~(a)^2 (nfIntegral), next to the level's ANC as written in <levels> (`writtenAnc`; NaN when the row holds
 * a reduced-width amplitude).  Only for a final channel that a wave with capture interior reaches by a multipole of
 * the photon pair (`multipoleMask`).
 */
constexpr double kInteriorCaptureEigenTolerance_MeV = 1e-3;

/// The level's ANC as written, or the word that it is not written as one.
std::string WrittenAncText(double writtenAnc) {
  if (std::isnan(writtenAnc)) return "none (the level gives a reduced-width amplitude, MeV^1/2)";
  std::ostringstream t;
  t << writtenAnc << " fm^-1/2";
  return t.str();
}

/// Does a wave with interior capture of `pot` reach a final channel of orbital momentum lf by a multipole of `mask`
/// (isE1, isM1, isE2): E1 |l_i - l_f| = 1, M1 l_i = l_f, E2 |l_i - l_f| = 2 or l_i = l_f > 0?
bool InteriorCaptureReaches(const azure2::physics::HybridPotential &pot, int lf, int mask) {
  for (const azure2::physics::PartialWave &w : pot.waves) {
    if (!w.background || !w.background->capture) continue;
    const int d = std::abs(w.l - lf);
    if (((mask & isE1) && d == 1) || ((mask & isM1) && d == 0) || ((mask & isE2) && (d == 2 || (d == 0 && lf > 0))))
      return true;
  }
  return false;
}

void CheckInteriorCaptureFinalState(int exitPairKey, const PPair *pair, double radius, int l, int twoJ, double levelEnergy,
                                    double nfIntegral, double writtenAnc, int multipoleMask, const Config &configure) {
  const std::optional<azure2::physics::HybridPotential> &pot = pair->GetHybridPotential();
  if (!pot || !azure2::physics::HasInteriorCapture(*pot)) return;
  // only a final channel that a capture wave reaches needs the potential's bound state (review 2026-11-20)
  if (!InteriorCaptureReaches(*pot, l, multipoleMask)) return;
  const double finalEnergy = levelEnergy - pair->GetSepE() - pair->GetExE();
  const std::string wave = "l = " + std::to_string(l) + (twoJ >= 0 ? ", 2J = " + std::to_string(twoJ) : std::string()) +
                           " of pair " + std::to_string(pair->GetPairKey());
  if (!(finalEnergy < 0.0)) {
    // An unbound final state (section 14.3): a narrow resonance whose outgoing wave is continued inside a_c, in value,
    // by the regular solution of this partial wave's potential at E_f.  No requirement that the potential has a
    // resonance there: said, with the mismatch of the logarithmic derivatives at a_c.
    const azure2::physics::HybridPotential qu = azure2::physics::ForPartialWave(*pot, l, twoJ);
    const double ell = azure2::physics::InteriorLogDerivative(qu, pair->GetZ(1), pair->GetZ(2), pair->GetRedMass() * uconv, l,
                                                              pair->SpinOrbitFactor(l, twoJ), radius, finalEnergy);
    CoulFunc coul(pair);
    const struct CoulWaves w = coul(l, twoJ, radius, finalEnergy);
    const double rho = Kinematics::Channel(pair).Rho(radius, finalEnergy);
    const double S = rho * (w.F * w.dF + w.G * w.dG) / (w.F * w.F + w.G * w.G);
    configure.outStream << "NOTE: interior capture into the UNBOUND final state of photon pair " << exitPairKey << " (" << wave
                        << ", E_f = " << finalEnergy << " MeV): inside a_c its outgoing wave is continued in value by the "
                        << "potential's regular solution at E_f; at a_c the interior's a u'/u = " << ell
                        << " against the shift of the waves outside, " << S
                        << " (equal where the potential has its own resonance at E_f)." << std::endl;
    return;
  }
  const azure2::physics::HybridPotential q = azure2::physics::ForPartialWave(*pot, l, twoJ);
  const double mu = pair->GetRedMass() * uconv, ldoti = pair->SpinOrbitFactor(l, twoJ);
  const int z1 = pair->GetZ(1), z2 = pair->GetZ(2);
  const azure2::physics::PotentialEigenvalue ev =
      azure2::physics::NearestEigenvalue(q, z1, z2, mu, l, ldoti, radius, finalEnergy, std::min(2.0, -finalEnergy));
  if (!ev.found || std::fabs(ev.E_MeV - finalEnergy) > kInteriorCaptureEigenTolerance_MeV) {
    const azure2::physics::DepthAtEnergy d = azure2::physics::DepthBindingAt(q, z1, z2, mu, l, ldoti, radius, finalEnergy);
    std::ostringstream m;
    m.precision(10);
    m << "external capture with interior capture (potential_background.md section 5.3): the final state of photon pair "
      << exitPairKey << " lies at E_f = " << finalEnergy << " MeV (c.m.) in the partial wave " << wave
      << ", but the potential (depth " << q.central_depth_MeV << " MeV) ";
    if (ev.found)
      m << "binds that wave at " << ev.E_MeV << " MeV, " << (ev.E_MeV - finalEnergy) * 1e3 << " keV away";
    else
      m << "has no bound state within 2 MeV of it";
    m << " (tolerance " << kInteriorCaptureEigenTolerance_MeV * 1e3 << " keV).  ";
    if (d.found)
      m << "The depth that binds it at E_f is " << d.depth_MeV << " MeV: write it as the `wave` depth of that partial wave, "
        << "or move the level to the potential's eigenvalue.";
    else
      m << "No depth within 30 % of it binds the wave at E_f.";
    throw std::runtime_error(m.str());
  }
  if (azure2::physics::BoundStateOnly(*pot, l, twoJ)) {
    // `only bound_state` (potential_background.md section 5.9): the wave's exterior is the point-Coulomb Whittaker
    // function times the level's ANC; inside a_c the potential's shape, continued in value at a_c.  The potential's
    // own ANC is that of its normalised eigenstate with its own exterior; the jump of the log-derivative at a_c is
    // the mismatch between the potential's interior and the point-Coulomb exterior.
    const double ancPot = azure2::physics::PotentialBoundStateANC(q, z1, z2, mu, l, ldoti, radius, ev.E_MeV);
    const double ell = azure2::physics::InteriorLogDerivative(q, z1, z2, mu, l, ldoti, radius, finalEnergy);
    const double S = ShftFunc(pair, radius)(l, twoJ, levelEnergy);
    configure.outStream << "NOTE: interior capture into the final state of photon pair " << exitPairKey << " (" << wave
                        << ", only bound_state, E_f = " << finalEnergy << " MeV): the potential's eigenvalue " << ev.E_MeV
                        << " MeV (" << (ev.E_MeV - finalEnergy) * 1e3 << " keV from E_f); its own ANC " << ancPot
                        << " fm^-1/2, the level's ANC as written " << WrittenAncText(writtenAnc) << "; at a_c the interior shape's "
                        << "a u'/u = " << ell << " against the point-Coulomb exterior's a W'/W = " << S
                        << " (the interior bound wave is the potential's shape, continued in value from the Whittaker "
                        << "function times the level's ANC)." << std::endl;
    return;
  }
  // the potential's own ANC at the level's energy (its exterior norm int W^2/W(a)^2: in a wave with a background
  // `nfIntegral` holds the dressed (hbar^2/2 mu a) dS~/dE of the level instead, section 14.10)
  const bool background = azure2::physics::BackgroundOf(*pot, l, twoJ) != nullptr;
  const double interior = azure2::physics::InteriorNormIntegral(q, z1, z2, mu, l, ldoti, radius, finalEnergy);
  WhitFunc w(pair);
  const double wa = std::fabs(w(l, twoJ, radius, -finalEnergy));
  const double nfOwn = background ? NFIntegral(pair, radius)(l, twoJ, levelEnergy) : nfIntegral;
  const double ancPot = 1.0 / (wa * std::sqrt(interior + nfOwn));
  configure.outStream << "NOTE: interior capture into the final state of photon pair " << exitPairKey << " (" << wave
                      << ", E_f = " << finalEnergy << " MeV): the potential's eigenvalue " << ev.E_MeV << " MeV ("
                      << (ev.E_MeV - finalEnergy) * 1e3 << " keV from E_f); its own ANC " << ancPot
                      << " fm^-1/2, the level's ANC as written " << WrittenAncText(writtenAnc)
                      << " (the interior bound wave is the potential's shape, normalised to the level's ANC"
                      << (background ? "; the wave's background has this state subtracted and the level replaces it" : "")
                      << ")." << std::endl;
}

/*!
 * An external-capture final state above the threshold of `particlePair`, a pair with a channel in its J^pi group: a
 * narrow resonance (ECIntegral::IntegrateUnbound).  Said once per capture pair and particle pair (`noted`); refused
 * (false) where the outgoing wave cannot be evaluated: eta beyond the open-channel limit, i.e. within about a keV of
 * the threshold of a charged pair.
 */
bool NoteUnboundFinalState(const Config &configure, const PPair *exitPair, const PPair *particlePair,
                           std::set<std::pair<int, int>> &noted) {
  const double finalEnergy = exitPair->GetHeavyExE() - particlePair->GetSepE() - particlePair->GetExE();
  if (!(finalEnergy > 0.0)) return true;
  const double eta = Kinematics::Channel(particlePair).Eta(finalEnergy);
  if (eta > 100.0) {
    configure.outStream << "ERROR: external capture into pair " << exitPair->GetPairKey() << ": its final state E_x = "
                        << exitPair->GetHeavyExE() << " MeV lies only " << finalEnergy * 1e3 << " keV above the threshold of pair "
                        << particlePair->GetPairKey() << " (eta = " << eta << " > 100), too close for its outgoing wave."
                        << "  Treat it as bound (E_x just below the threshold) or move it." << std::endl;
    return false;
  }
  if (noted.insert(std::make_pair(exitPair->GetPairKey(), particlePair->GetPairKey())).second)
    configure.outStream << "NOTE: external capture into pair " << exitPair->GetPairKey() << ": its final state E_x = "
                        << exitPair->GetHeavyExE() << " MeV is UNBOUND, " << finalEnergy * 1e3 << " keV above the threshold of pair "
                        << particlePair->GetPairKey() << ".  It is treated as a narrow resonance: outgoing-wave exterior,"
                        << " strength from the level's observed width in that pair.  Valid while that width is small next to the photon"
                        << " energy and next to " << finalEnergy * 1e3 << " keV." << std::endl;
  return true;
}
}  // namespace

/*!
 * Marks the final state of each photon pair with external capture (`ecPairs`: pair number -> multipole mask) and
 * stores its N_f integrals and Whittaker conversion factors; the final states are decided by
 * experiment::ExternalCaptureFinalStates on the <levels> `rows`, as the validation decides them.
 */

int CompoundSystem::ParseExternalCapture(const Config &configure, std::map<int, int> &ecPairs,
                               const std::vector<azure2::io::LevelRow> &rows) {
  std::vector<int> ecKeys;
  for (const auto &ec : ecPairs) ecKeys.push_back(this->Pair(ec.first)->GetPairKey());
  const azure2::experiment::LevelTables tables = azure2::experiment::LevelTablesOfRows(rows);
  const std::vector<azure2::experiment::FinalStateOfPair> finals = azure2::experiment::ExternalCaptureFinalStates(tables, ecKeys);
  std::set<int> usedExitKeys = ProjectExitPairKeys(configure);  // the exit pairs of the active data sets (their specs)
  std::set<std::pair<int, int>> unboundNoted;  // (capture pair, particle pair) an unbound final state was noted for
  // A total-capture rate (exit key -1) exits into every capture pair of its entrance nucleus.
  if ((configure.paramMask & Config::CALCULATE_REACTION_RATE) && configure.rateParams.exitPair == -1)
    for (int key : CapturePairKeys(configure.rateParams.entrancePair)) usedExitKeys.insert(key);
  for (std::map<int, int>::iterator ec = ecPairs.begin(); ec != ecPairs.end(); ec++) {
    PPair *exitPair = this->Pair(ec->first);
    if (exitPair->GetPType() != 10) {
      configure.outStream << "Final state is not a capture pair." << std::endl;
      continue;
    }
    // The final state must be a level of the project (user guide, "Gamma-Ray Calculations"; it carries the ANC and the
    // gamma widths): refused for a pair an active data set (or the rate) exits into, else warned about and switched off,
    // so no level is ever made up.  tests/ec_final_state_listed.
    double jValue = exitPair->GetJ(2);
    int parity = exitPair->GetPi(2);
    JGroup newJGroup(jValue, parity);
    newJGroup.SetNucleus(exitPair->GetNucleus(), exitPair->GetNucleusZ(), exitPair->GetNucleusA());
    int jGroupNum = this->IsJGroup(newJGroup);
    const azure2::experiment::FinalStateOfPair &finalState = *azure2::experiment::FinalStateOf(finals, exitPair->GetPairKey());
    if (finalState.levels.empty()) {
      const bool used = usedExitKeys.count(exitPair->GetPairKey()) > 0;
      configure.outStream << (used ? "ERROR" : "WARNING") << ": external capture into pair " << exitPair->GetPairKey()
                          << " needs its final state, J^pi = " << jValue << (parity > 0 ? "+" : "-") << " at E_x = "
                          << exitPair->GetHeavyExE() << " MeV, as a level of the project (with its ANC and gamma widths); none is listed"
                          << (jGroupNum ? " within 1 keV in that J^pi group." : " and that J^pi group does not exist.")
                          << (used ? "" : "  No segment uses this pair: external capture into it is switched off for this run.")
                          << std::endl;
      if (used) return -1;
      continue;
    }
    // Two levels of one J^pi within 1 keV of each other (different level IDs): the final state is ambiguous.
    if (finalState.levels.size() > 1) {
      configure.outStream << "ERROR: external capture into pair " << exitPair->GetPairKey() << ": " << finalState.levels.size()
                          << " levels of J^pi = " << jValue << (parity > 0 ? "+" : "-") << " lie within 1 keV of its final-state energy E_x = "
                          << exitPair->GetHeavyExE() << " MeV, so the final state is ambiguous.  Move the extra level(s) by more than 1 keV"
                          << " or give the pair the energy of the one it decays to." << std::endl;
      return -1;
    }
    const azure2::experiment::LevelInfo &level = tables.levels[finalState.levels[0]];
    if (level.group != jGroupNum) throw std::logic_error("ParseExternalCapture: the level tables number J^pi groups unlike Fill");
    const int levelNum = level.level;
    if (finalState.sharedWithPairKey != 0) {
      FinalStateOfAnotherPair(*this, configure, finalState.sharedWithPairKey, levelNum, ec->first);
      return -1;
    }
    this->Group(jGroupNum)->GetLevel(levelNum)->SetECParams(ec->first, ec->second);
    for (int ch = 1; ch <= this->Group(jGroupNum)->NumChannels(); ch++) {
      PPair *theFinalPair = this->Pair(this->Group(jGroupNum)->GetChannel(ch)->GetPairNum());
      const double finalRadius = this->Group(jGroupNum)->GetChannel(ch)->GetRadius();
      double nfIntegralValue = 0.;
      double ecConvert = 0.;
      if (theFinalPair->GetPType() == 0) {
        if (!NoteUnboundFinalState(configure, exitPair, theFinalPair, unboundNoted)) return -1;
        ECFinalStateFactors(theFinalPair, finalRadius, this->Group(jGroupNum)->GetChannel(ch)->GetL(), theFinalPair->SpinOrbitTwoJ(jValue),
                            exitPair->GetHeavyExE(), configure, nfIntegralValue, ecConvert);
        // the level's value as written in <levels>: an ANC (fm^-1/2) for this closed channel unless the row's flag says
        // it is a reduced-width amplitude (MeV^1/2); NaN then (the note says so)
        double writtenAnc = std::numeric_limits<double>::quiet_NaN();
        for (size_t row = 0; row < tables.rowSlots.size() && row < rows.size(); row++) {
          const azure2::experiment::LevelRowSlot &slot = tables.rowSlots[row];
          if (slot.group == jGroupNum && slot.level == levelNum && slot.channel == ch && !rows[row].gammaIsRWA())
            writtenAnc = slot.value;
        }
        try {
          CheckInteriorCaptureFinalState(exitPair->GetPairKey(), theFinalPair, finalRadius, this->Group(jGroupNum)->GetChannel(ch)->GetL(),
                                         theFinalPair->SpinOrbitTwoJ(jValue), exitPair->GetHeavyExE(), nfIntegralValue,
                                         writtenAnc, ec->second, configure);
        } catch (const std::runtime_error &e) {
          configure.outStream << "ERROR: " << e.what() << std::endl;
          return -1;
        }
      }
      this->Group(jGroupNum)->GetLevel(levelNum)->AddNFIntegral(nfIntegralValue);
      this->Group(jGroupNum)->GetLevel(levelNum)->AddECConversionFactor(ecConvert);
    }
  }
  return 0;
}


// ------------------------------------------------------------------ formal basis: Brune quantities per evaluation
// (CompoundSystem members: the final states' Brune amplitudes of step 2 and the --ignore-externals projectors of step 4.)

/*!
 * The R-matrix blocks of the formal basis that hold an external-capture final state with other levels
 * (cnuc_split.md section 8): in them the final state's formal amplitude is a mixture of the block's poles, and its
 * Brune amplitude, the residue of its own pole, is what external capture needs.  Setup state, shared by the clones.
 */
struct CompoundSystem::ECFinalBlocks {
  std::shared_ptr<const SystemOfCompound> structure;
  std::vector<std::size_t> blocks;
  bool rmc = false;
  std::shared_ptr<Config::NoteLog> printedOnce;  ///< the run's once-only warnings (Config::printedOnce)
};

void CompoundSystem::SetUpECFinalBlocks(const Config &configure, const LevelInputs &inputs) {
  ecFinalBlocks_.reset();
  // The final state's energy in external capture (the photon energy, the bound-state wave): its Brune energy, the
  // level energy now except in the formal basis (below).
  for (int j = 1; j <= this->NumJGroups(); j++)
    for (int la = 1; la <= this->Group(j)->NumLevels(); la++)
      if (this->Group(j)->GetLevel(la)->IsECLevel())
        this->Group(j)->GetLevel(la)->SetECEnergy(inputs.E(j, la));
  if ((configure.paramMask & Config::USE_BRUNE_FORMALISM) || !(configure.paramMask & Config::USE_EXTERNAL_CAPTURE))
    return;
  auto record = std::make_shared<ECFinalBlocks>(ECFinalBlocks{
      this->SystemStructureHandle(), {},
      this->Modes().Project().rmc,  // one mode with external capture (the run preparation refuses others)
      configure.printedOnce});
  for (std::size_t b = 0; b < record->structure->system.num_blocks(); b++) {
    const std::vector<int> &levels = record->structure->map.levelOfBlockLevel[b];
    // The lowest level of a block (B_c = S_c at its energy) has formal parameters equal to its Brune ones: the
    // iteration of brune_from_formal moves B_c by S_c(E) - B_c = 0 (level_parameters.md section 3), as long as its
    // energy stays there.  So does the only level of a block.
    const int j = record->structure->map.groupOfBlock[b];
    const JGroup *group = this->Group(j);
    std::size_t lowest = 0;
    for (std::size_t lb = 1; lb < levels.size(); lb++)
      if (inputs.E(j, levels[lb]) < inputs.E(j, levels[lowest])) lowest = lb;
    // A lowest-level final state whose energy a fit may move leaves the energy where B_c was taken, and its formal
    // amplitude then differs from its Brune one at second order: it is recomputed too (external_capture.md section 4).
    // A group that holds an isospin level has B_c = -l_c (IsospinTies.h): none of its levels sits where B_c was taken.
    const bool atBoundary = !isospin_->Groups().count(j);
    for (std::size_t lb = 0; lb < levels.size(); lb++)
      if ((lb != lowest || !atBoundary || !group->GetLevel(levels[lb])->EnergyFixed()) && group->GetLevel(levels[lb])->IsECLevel()) {
        record->blocks.push_back(b);
        break;
      }
  }
  if (record->blocks.empty()) return;
  ecFinalBlocks_ = record;
  // The Brune energies of their final states, from the formal parameters (EvaluationIteration).
  const phys::ChannelFunctions cf = EngineChannelFunctions(*this, record->structure->map, record->rmc);
  const phys::FormalToBruneOptions options = EvaluationIteration(false);
  for (std::size_t b : record->blocks) {
    const int j = record->structure->map.groupOfBlock[b];
    JGroup *group = this->Group(j);
    const std::vector<int> &levels = record->structure->map.levelOfBlockLevel[b];
    const std::size_t nc = group->NumChannels();
    std::vector<double> E, gamma, B(nc);
    for (int la : levels) {
      E.push_back(inputs.E(j, la));
      for (std::size_t k = 0; k < nc; k++) gamma.push_back(inputs.Gamma(j, la, (int)k + 1));
    }
    for (std::size_t k = 0; k < nc; k++) B[k] = group->GetChannel((int)k + 1)->GetBoundaryCondition();
    const phys::LevelSet brune = phys::brune_from_formal(record->structure->system, b, E, gamma, B, cf, options);
    ThrowIfFailed(brune);
    WarnOnce(brune, record->printedOnce);
    for (std::size_t lb = 0; lb < levels.size(); lb++)
      if (group->GetLevel(levels[lb])->IsECLevel()) group->GetLevel(levels[lb])->SetECEnergy(brune.E[lb]);
  }
}

/*!
 * Formal basis: the Brune amplitudes of the final states in ecFinalBlocks_ at the current fit parameters (physics/
 * brune_from_formal), as their external-capture amplitude, with N_f^1/2 formed from them.  The iteration is
 * EvaluationIteration's, so that the capture agrees with the Brune basis to rounding (the reports use 1e-6 MeV).
 */
void CompoundSystem::ECFinalStatesFromFormal(LevelState &state) const {
  const ECFinalBlocks &r = *ecFinalBlocks_;
  const phys::ChannelFunctions cf = EngineChannelFunctions(*this, r.structure->map, r.rmc);
  const phys::FormalToBruneOptions options = EvaluationIteration(false);
  for (std::size_t b : r.blocks) {
    const int j = r.structure->map.groupOfBlock[b];
    const JGroup *group = this->GetJGroup(j);
    const std::vector<int> &levels = r.structure->map.levelOfBlockLevel[b];
    const std::size_t nc = group->NumChannels();
    std::vector<double> E, gamma, B(nc);
    for (int la : levels) {
      E.push_back(state.E(j, la));
      for (std::size_t k = 0; k < nc; k++) gamma.push_back(state.Gamma(j, la, (int)k + 1));
    }
    for (std::size_t k = 0; k < nc; k++) B[k] = group->GetChannel((int)k + 1)->GetBoundaryCondition();
    const phys::LevelSet brune = phys::brune_from_formal(r.structure->system, b, E, gamma, B, cf, options);
    WarnOnce(brune, r.printedOnce);
    for (std::size_t lb = 0; lb < levels.size(); lb++) {
      const ALevel *level = group->GetLevel(levels[lb]);
      if (!level->IsECLevel()) continue;
      const std::vector<double> g(brune.gamma.begin() + lb * nc, brune.gamma.begin() + (lb + 1) * nc);
      for (std::size_t k = 0; k < nc; k++) state.SetECGamma(j, levels[lb], (int)k + 1, g[k]);
      state.SetSqrtNF(j, levels[lb], SqrtNFFactor(*this, group, level, 1.0, g));
    }
  }
}

/*!
 * Formal basis with --ignore-externals: every (block, photon channel) through which channel capture runs, for a block
 * of more than one level (external_capture.md section 3).  Setup state, shared by the clones; the projectors
 * themselves are recomputed with the fit parameters (FormalCaptureMasksFromParams).
 */
struct CompoundSystem::CaptureMaskSetup {
  std::shared_ptr<const SystemOfCompound> structure;
  std::vector<CaptureMaskSlot> slots;
  bool rmc = false;
  std::shared_ptr<Config::NoteLog> printedOnce;  ///< the run's once-only warnings (Config::printedOnce)
};

void CompoundSystem::SetUpFormalCaptureMasks(const Config &configure, LevelState &state) {
  captureMaskSetup_.reset();
  state.ShapeCaptureProjectors(0);
  if ((configure.paramMask & Config::USE_BRUNE_FORMALISM) || !(configure.paramMask & Config::IGNORE_ZERO_WIDTHS) ||
      !(configure.paramMask & Config::TRANSFORM_PARAMETERS))
    return;
  auto setup = std::make_shared<CaptureMaskSetup>(CaptureMaskSetup{
      this->SystemStructureHandle(), {},
      this->Modes().Project().rmc,
      configure.printedOnce});
  const SystemOfCompoundMap &map = setup->structure->map;
  for (int p = 1; p <= this->NumPairs(); p++) {
    const azure2::EntrancePathways &P = this->Pathways().Entrance(p);
    for (const azure2::ExternalRow &ec : P.external) {
      if (!ec.channel_capture || !ec.photon_channel) continue;
      const int group = P.internal[ec.cc_row].group, channel = ec.photon_channel;
      for (std::size_t b = 0; b < map.groupOfBlock.size(); b++) {
        if (map.groupOfBlock[b] != group || map.levelOfBlockLevel[b].size() < 2) continue;
        bool known = false;
        for (const CaptureMaskSlot &s : setup->slots) known = known || (s.group == group && s.channel == channel);
        if (!known) setup->slots.push_back({b, group, channel, map.levelOfBlockLevel[b]});
      }
    }
  }
  if (setup->slots.empty()) return;
  captureMaskSetup_ = setup;
  state.ShapeCaptureProjectors(setup->slots.size());
}

/*!
 * The projector Pi = T^-1 P T of each slot at the current fit parameters (physics/ capture_mask, Eq. 5), T from
 * brune_from_formal (EvaluationIteration) as for the final states; empty when no level of the block is masked.
 */
void CompoundSystem::FormalCaptureMasksFromParams(LevelState &state) const {
  const CaptureMaskSetup &r = *captureMaskSetup_;
  const phys::ChannelFunctions cf = EngineChannelFunctions(*this, r.structure->map, r.rmc);
  const phys::FormalToBruneOptions options = EvaluationIteration(true);
  for (std::size_t i = 0; i < r.slots.size(); i++) {
    const CaptureMaskSlot &mask = r.slots[i];
    const JGroup *group = this->GetJGroup(mask.group);
    const std::size_t n = mask.levels.size(), nc = group->NumChannels();
    std::vector<unsigned char> masked(n, 0);
    bool any = false;
    for (std::size_t lb = 0; lb < n; lb++) {
      masked[lb] = state.ZeroInputWidth(mask.group, mask.levels[lb], mask.channel) ? 1 : 0;
      any = any || masked[lb];
    }
    state.SetCaptureProjector((int)i, std::vector<double>());
    if (!any) continue;
    // A masked level whose particle amplitudes are all zero is decoupled: no shift-matrix element links it to another
    // level, so T is the identity on its row and column and Pi = P exactly (external_capture.md section 7).
    bool coupled = false;
    for (std::size_t lb = 0; lb < n && !coupled; lb++)
      if (masked[lb]) coupled = MaskedLevelCoupled(state, mask.group, mask.levels[lb]);
    if (!coupled) continue;
    std::vector<double> E, gamma, B(nc);
    for (int la : mask.levels) {
      E.push_back(state.E(mask.group, la));
      for (std::size_t k = 0; k < nc; k++) gamma.push_back(state.Gamma(mask.group, la, (int)k + 1));
    }
    for (std::size_t k = 0; k < nc; k++) B[k] = group->GetChannel((int)k + 1)->GetBoundaryCondition();
    const phys::LevelSet brune = phys::brune_from_formal(r.structure->system, mask.block, E, gamma, B, cf, options);
    WarnOnce(brune, r.printedOnce);
    state.SetCaptureProjector((int)i, phys::capture_mask(brune.transform, n, masked));
  }
}

/*!
 * Does the adjoint miss a dependence of a formal-basis capture mask on the fit parameters?  It does when a slot has a
 * projector (T depends on the parameters), or when a masked level is decoupled now but one of its particle amplitudes
 * is free: P is exact at the point, but dPi = [P, dT] is not zero there (external_capture.md section 7).
 */
bool CompoundSystem::FormalCaptureMasksOutsideAdjoint(const LevelState &state,
                                             const std::function<bool(int, int, int)> &freeGamma) const {
  if (!captureMaskSetup_) return false;
  for (std::size_t i = 0; i < captureMaskSetup_->slots.size(); i++) {
    const CaptureMaskSlot &mask = captureMaskSetup_->slots[i];
    if (!state.CaptureProjector((int)i).empty()) return true;
    const JGroup *group = this->GetJGroup(mask.group);
    for (int la : mask.levels) {
      if (!state.ZeroInputWidth(mask.group, la, mask.channel)) continue;
      for (int ch = 1; ch <= group->NumChannels(); ch++)
        if (group->GetChannel(ch)->GetRadType() == 'P' && freeGamma(mask.group, la, ch)) return true;
    }
  }
  return false;
}

/// Has level `la` of J-group `j` a particle amplitude other than zero (current fit values)?
bool CompoundSystem::MaskedLevelCoupled(const LevelState &state, int j, int la) const {
  const JGroup *group = this->GetJGroup(j);
  for (int ch = 1; ch <= group->NumChannels(); ch++)
    if (group->GetChannel(ch)->GetRadType() == 'P' && state.Gamma(j, la, ch) != 0.0) return true;
  return false;
}

int CompoundSystem::FormalCaptureMaskSlot(int group, int channel) const {
  RefuseUnfinished("CompoundSystem::FormalCaptureMaskSlot");
  if (!captureMaskSetup_) return -1;
  for (std::size_t i = 0; i < captureMaskSetup_->slots.size(); i++)
    if (captureMaskSetup_->slots[i].group == group && captureMaskSetup_->slots[i].channel == channel) return (int)i;
  return -1;
}

const CompoundSystem::CaptureMaskSlot &CompoundSystem::FormalCaptureMaskOf(int slot) const {
  RefuseUnfinished("CompoundSystem::FormalCaptureMaskOf");
  return captureMaskSetup_->slots[slot];
}
