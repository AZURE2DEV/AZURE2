#ifndef AZURE2_BREITWIGNER_H
#define AZURE2_BREITWIGNER_H

class CompoundSystem;
class Config;
class LevelInputs;
class LevelState;
class Site;
namespace azure2 {
struct Results;
}

/*!
 * The Breit-Wigner calculation mode of a compound nucleus (use_mlbw=1 or use_slbw=1; ENDF-102 Appendix D.1.1-D.1.2, the physics in
 * azure2/physics/BreitWigner.h; docs/source/theory/conventions.rst, "Breit-Wigner calculation mode").  The levels of
 * the project are read as ENDF's resolved resonances: E_lambda the formal level energy, gamma_lambda c the formal
 * amplitude, Gamma_lambda c(E) = 2 P_c(E) gamma^2 for a particle channel (P from the point's channel row, at the
 * channel's radius; the hard-sphere phase at its phase radius) and Gamma = 2 gamma^2 for a photon or fission channel
 * (constant in E, as GG and GF, eqs. D.4 and D.6; a photon channel above the point's energy is closed).  The level
 * energy is shifted by the entrance pair's channel as eq. D.9, E' = E_lambda + gamma^2 (S(|E_lambda c|) - S(E)), with
 * use_shift=1, and not with use_shift=0 (SAMMY's MLBW, which leaves the shift out).  Every level and channel of the
 * point's compound nucleus enters; the level matrix is not built.
 */

/// The angle-integrated cross section or the total cross section (elastic plus every reaction) of the site `point`
/// in the Breit-Wigner mode of its entrance pair's nucleus (MLBW or SLBW), written to its record as the level matrix's
/// would be.
void BreitWignerCrossSection(const CompoundSystem *compound, const LevelState &state, Site *point,
                             azure2::Results &results);

/// What the Breit-Wigner mode cannot compute, refused when the compound's structure is filled (CompoundSystem::Fill):
/// a charged or beta pair, a level that is a final state of external capture, external_r, gamma_decay, model-data
/// and isospin records, a level with nonzero amplitudes on two channels of one particle pair, observables other than the
/// angle-integrated and total cross sections (differential, angular distributions, A_y and spin observables, phase
/// shifts, THM, capture into a broad final state), and the reaction rate.  0, or -1 after an error on the output
/// stream.  Nothing is refused when the mode is off.  The mode is a compound nucleus's (NucleusModes.h): pairs, levels,
/// channels with an external_r record and observables are refused for the nuclei in the mode (an observable: a
/// reaction with a term whose entrance pair forms one); the gamma_decay, model-data and isospin records and the
/// reaction rate with any nucleus in the mode.
int RefuseOutsideBreitWigner(const CompoundSystem &compound, const LevelInputs &inputs, const Config &configure);

#endif  // AZURE2_BREITWIGNER_H
