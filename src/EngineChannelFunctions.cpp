#include "EngineChannelFunctions.h"

#include <cmath>

#include "CompoundSystem.h"
#include "ExternalCaptureAmplitudes.h"
#include "ChannelFunc.h"
#include "Config.h"
#include "Constants.h"
#include "WhitFunc.h"
#include "azure2/physics/Widths.h"

namespace phys = azure2::physics;

phys::ChannelValues ParticleChannelValues(const PPair &pair, int l, int twoJ, double radius, double Ec) {
  phys::ChannelValues v;
  ChannelFunc cf(&pair, radius);
  v.S = cf.Shift(l, twoJ, Ec);
  if (Ec > 0.0) {
    v.P = cf.Penetrability(l, twoJ, Ec);
  } else if (Ec < 0.0) {
    // The ANC conversion factor mu a / (hbar^2 W_l(2 kappa a)^2) (level_parameters.md section 1).
    WhitFunc whit(&pair);
    double W = whit(l, twoJ, radius, std::fabs(Ec));
    // a partial wave with an interior background: W~ at a_c dressed as the waves above threshold (potential_background.md
    // Eq. (9) continued below threshold; v.S is already the dressed S~)
    if (pair.GetHybridPotential())
      W *= phys::BackgroundWFactor(*pair.GetHybridPotential(), pair.GetZ(1), pair.GetZ(2), pair.GetRedMass() * uconv, l,
                                   twoJ, pair.SpinOrbitFactor(l, twoJ), radius, Ec);
    v.P = pair.GetRedMass() * radius * uconv / std::pow(hbarc, 2.0) / std::pow(W, 2.0);
  }
  v.dS_dE = cf.ShiftDerivative(l, twoJ, Ec);
  return v;
}

phys::ChannelFunctions EngineChannelFunctions(const CompoundSystem &compound, const SystemOfCompoundMap &map) {
  // use_rmc and use_shift are those of the block's compound nucleus (CompoundSystem::ModeOfGroup).
  const phys::ChannelFunctions plain = EngineChannelFunctions(compound, map, false);
  const phys::ChannelFunctions reichMoore = EngineChannelFunctions(compound, map, true);
  const CompoundSystem *cn = &compound;
  const std::vector<int> groupOfBlock = map.groupOfBlock;
  return [cn, groupOfBlock, plain, reichMoore](std::size_t b, std::size_t k, double E) {
    const NucleusMode &mode = cn->ModeOfGroup(groupOfBlock.at(b));
    phys::ChannelValues v = (mode.rmc ? reichMoore : plain)(b, k, E);
    if (mode.shift) return v;
    // use_shift=0: S_c - B_c = 0 at every energy (SAMMY, ENDF Reich-Moore): S and dS/dE of every channel are 0, so the
    // boundary conditions are 0 and the transformations reduce to Gamma = 2 P gamma^2 at E_lambda (P unchanged: the
    // penetrability, or the ANC factor below threshold).  Photon and beta channels have neither.
    v.S = 0.0;
    v.dS_dE = 0.0;
    return v;
  };
}

phys::ChannelFunctions EngineChannelFunctions(const CompoundSystem &compound, const SystemOfCompoundMap &map, bool rmc) {
  const CompoundSystem *cn = &compound;
  const SystemOfCompoundMap m = map;
  return [cn, rmc, m](std::size_t b, std::size_t k, double E) {
    const JGroup *group = cn->GetJGroup(m.groupOfBlock.at(b));
    const AChannel *channel = group->GetChannel(m.channelOfBlockChannel.at(b).at(k));
    const PPair *pair = cn->GetPair(channel->GetPairNum());
    const double Ec = E - pair->GetSepE() - pair->GetExE();  // (E_x - S) - e, as at a data point
    const int l = channel->GetL();
    const int twoJ = pair->SpinOrbitTwoJ(group->GetJ());
    phys::ChannelValues v;
    const char type = channel->GetRadType();
    if (type == 'P') {
      v = ParticleChannelValues(*pair, l, twoJ, channel->GetRadius(), Ec);
    } else if (type == 'E' || type == 'M') {
      if (std::fabs(E - pair->GetHeavyExE()) < 1.e-3 && group->GetJ() == pair->GetJ(2) && group->GetPi() == pair->GetPi(2)) {
        // A static moment (LevelTransforms.cpp TransformIn, "Static moments" in conventions.rst).
        const double J = group->GetJ();
        v.static_moment = true;
        v.P = 1e-10;
        if (type == 'M' && l == 1) {
          v.P = 3.0 * J / 4.0 / (J + 1.) / nuclearMagneton / nuclearMagneton;
        } else if (type == 'E' && l == 2) {
          v.P = 60.0 * J * (2. * J - 1.) / (J + 1.) / (2. * J + 3.);
          v.input_scale = 100 * std::sqrt(fstruc * hbarc);
        }
      } else {
        v.P = rmc ? 1.0 : azure2::physics::photon_penetrability(Ec, l);  // physics/Widths.h
      }
    } else {
      v.P = 1.0;
    }
    return v;
  };
}

phys::ProjectLevels ProjectLevelsOfInputs(const CompoundSystem &filled, const LevelInputs &inputs, const SystemOfCompoundMap &map,
                                          std::size_t b) {
  const int j = map.groupOfBlock.at(b);
  const JGroup *group = filled.GetJGroup(j);
  const std::vector<int> &levels = map.levelOfBlockLevel.at(b);
  const std::vector<int> &channels = map.channelOfBlockChannel.at(b);
  phys::ProjectLevels out;
  out.form = phys::ProjectLevels::Form::Observed;
  for (int la : levels) {
    const ALevel *level = group->GetLevel(la);
    out.E.push_back(inputs.E(j, la));
    for (int ch : channels) {
      out.value.push_back(inputs.Gamma(j, la, ch));
      out.is_amplitude.push_back(level->GammaIsRWA(ch) ? 1 : 0);
    }
  }
  return out;
}

std::vector<phys::ExternalWidth> ExternalWidthsOfInputs(const CompoundSystem &compound, const LevelState &state,
                                                        const LevelInputs &inputs, const SystemOfCompoundMap &map, std::size_t b,
                                                        const Config &configure) {
  const int j = map.groupOfBlock.at(b);
  const JGroup *group = compound.GetJGroup(j);
  const std::vector<int> &levels = map.levelOfBlockLevel.at(b);
  const std::vector<int> &channels = map.channelOfBlockChannel.at(b);
  std::vector<phys::ExternalWidth> out(levels.size() * channels.size());
  if (!(configure.paramMask & Config::USE_EXTERNAL_CAPTURE)) return out;
  for (std::size_t la = 0; la < levels.size(); la++)
    for (std::size_t k = 0; k < channels.size(); k++) {
      const AChannel *channel = group->GetChannel(channels[k]);
      if (channel->GetRadType() != 'E' && channel->GetRadType() != 'M') continue;
      // --ignore-externals: a channel whose input width is zero has no external part (external_capture.md
      // section 3); gamma^ext is not evaluated.
      if ((configure.paramMask & Config::IGNORE_ZERO_WIDTHS) &&
          state.ZeroInputWidth(j, levels[la], channels[k]))
        continue;
      out[la * channels.size() + k].present = true;
      out[la * channels.size() + k].value =
          ExternalReducedWidthOfInputs(compound, state, inputs, j, levels[la], channel, configure);
    }
  return out;
}
