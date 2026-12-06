// The formal parameters of a J-group at B_c = -l_c from Brune values, with their derivatives (IsospinFormal.h).
#include "IsospinFormal.h"

#include <cmath>
#include <cstring>
#include <stdexcept>

#include "CompoundSystem.h"
#include "EngineChannelFunctions.h"
#include "LevelState.h"
#include "SystemOfCompound.h"
#include "azure2/physics/LevelParameters.h"

namespace phys = azure2::physics;

namespace {

/// The block of J-group `group`, or -1.
int BlockOf(const SystemOfCompoundMap &map, int group) {
  for (std::size_t b = 0; b < map.groupOfBlock.size(); b++)
    if (map.groupOfBlock[b] == group) return (int)b;
  return -1;
}

/// The engine's channel functions, memoized on (block channel, energy): an amplitude step of the derivatives reuses
/// the values at the level energies.
class MemoChannelFunctions {
 public:
  explicit MemoChannelFunctions(phys::ChannelFunctions cf) : cf_(std::move(cf)) {}
  phys::ChannelFunctions Function() {
    return [this](std::size_t b, std::size_t k, double E) {
      std::uint64_t bits;
      std::memcpy(&bits, &E, sizeof bits);
      const auto key = std::make_pair(k, bits);
      auto it = memo_.find(key);
      if (it != memo_.end()) return it->second;
      const phys::ChannelValues v = cf_(b, k, E);
      memo_.emplace(key, v);
      return v;
    };
  }

 private:
  phys::ChannelFunctions cf_;
  std::map<std::pair<std::size_t, std::uint64_t>, phys::ChannelValues> memo_;
};

}  // namespace

std::vector<int> FormalGroupLevels(const CompoundSystem &compound, int group) {
  const SystemOfCompoundMap &map = compound.SystemStructure().map;
  const int b = BlockOf(map, group);
  return b < 0 ? std::vector<int>() : map.levelOfBlockLevel[b];
}

FormalGroupValues FormalOfGroup(const CompoundSystem &compound, int group, const std::vector<double> &E,
                                const std::vector<double> &gammaByChannel, bool withJacobian) {
  FormalGroupValues out;
  const SystemOfCompound &structure = compound.SystemStructure();
  const phys::System &system = structure.system;
  const int bi = BlockOf(structure.map, group);
  if (bi < 0) {
    out.error = "J-group " + std::to_string(group) + " is not in the R-matrix";
    return out;
  }
  const std::size_t b = (std::size_t)bi;
  const std::vector<int> &levels = structure.map.levelOfBlockLevel[b];
  const std::vector<int> &channels = structure.map.channelOfBlockChannel[b];
  const std::size_t n = levels.size(), nc = channels.size();
  const std::size_t ncGroup = n ? gammaByChannel.size() / n : 0;
  if (E.size() != n) throw std::invalid_argument("FormalOfGroup: one energy per R-matrix level of the group");
  // Block order, B_c = -l_c on the particle channels (Hale), the value of block channel 0 elsewhere (it does not enter).
  std::vector<double> gamma(n * nc, 0.0), B(nc, 0.0);
  std::vector<bool> particle(nc);
  for (std::size_t k = 0; k < nc; k++) {
    const phys::Channel &ch = system.channel(system.block(b).channel(k));
    particle[k] = ch.kind == phys::ChannelKind::Particle;
    B[k] = particle[k] ? -(double)ch.l : 0.0;
    for (std::size_t lb = 0; lb < n; lb++) gamma[lb * nc + k] = gammaByChannel[lb * ncGroup + (std::size_t)(channels[k] - 1)];
  }
  for (std::size_t k = 0; k < nc; k++)
    if (!particle[k]) B[k] = particle[0] ? B[0] : 0.0;

  MemoChannelFunctions memo(EngineChannelFunctions(compound, structure.map, false));
  const phys::ChannelFunctions cf = memo.Function();
  const LevelParameterLayout &layout = compound.ParameterLayout();
  // The level-block indices of the formal values the ties read: energies and particle amplitudes.
  std::vector<int> outIndex;  // (lb, 0) then (lb, k + 1) for particle k, flattened
  std::vector<std::pair<std::size_t, int>> outWhat;  // (lb, block channel k or -1 for the energy)
  for (std::size_t lb = 0; lb < n; lb++) {
    outIndex.push_back(layout.IndexOf(group, levels[lb], 0));
    outWhat.push_back({lb, -1});
    for (std::size_t k = 0; k < nc; k++)
      if (particle[k]) {
        outIndex.push_back(layout.IndexOf(group, levels[lb], channels[k]));
        outWhat.push_back({lb, (int)k});
      }
  }
  auto values = [&](const phys::LevelSet &f) {
    std::vector<double> v(outWhat.size());
    for (std::size_t i = 0; i < outWhat.size(); i++)
      v[i] = outWhat[i].second < 0 ? f.E[outWhat[i].first] : f.gamma[outWhat[i].first * nc + (std::size_t)outWhat[i].second];
    return v;
  };
  std::vector<double> base;
  try {
    base = values(phys::formal_from_brune(system, b, E, gamma, B, cf));
  } catch (const std::domain_error &) {
    out.error = "no formal parameters at B_c = -l_c correspond to the Brune levels of J-group " + std::to_string(group) +
                " (the matrix 1 - sum gamma gamma' dS/dE is not positive definite)";
    return out;
  }
  out.ok = true;
  for (std::size_t i = 0; i < outIndex.size(); i++) out.value[outIndex[i]] = base[i];
  if (!withJacobian) return out;

  // Central differences over every input the formal particle values depend on: the level energies and the particle
  // amplitudes, stepped in working copies.  A side that leaves the region where formal parameters exist falls back to
  // the one-sided difference.
  std::vector<double> Ework(E);
  auto differentiate = [&](int inIndex, double &x, double h) {
    const double x0 = x;
    std::vector<double> plus, minus;
    x = x0 + h;
    try { plus = values(phys::formal_from_brune(system, b, Ework, gamma, B, cf)); } catch (const std::domain_error &) {}
    x = x0 - h;
    try { minus = values(phys::formal_from_brune(system, b, Ework, gamma, B, cf)); } catch (const std::domain_error &) {}
    x = x0;
    for (std::size_t i = 0; i < outIndex.size(); i++) {
      double d = 0.0;
      if (!plus.empty() && !minus.empty())
        d = (plus[i] - minus[i]) / (2.0 * h);
      else if (!plus.empty())
        d = (plus[i] - base[i]) / h;
      else if (!minus.empty())
        d = (base[i] - minus[i]) / h;
      if (d != 0.0) out.jacobian[outIndex[i]].push_back({inIndex, d});
    }
  };
  for (std::size_t lb = 0; lb < n; lb++)
    differentiate(layout.IndexOf(group, levels[lb], 0), Ework[lb], 1e-5 * std::max(1.0, std::fabs(Ework[lb])));
  for (std::size_t lb = 0; lb < n; lb++)
    for (std::size_t k = 0; k < nc; k++)
      if (particle[k]) {
        double &g = gamma[lb * nc + k];
        differentiate(layout.IndexOf(group, levels[lb], channels[k]), g, 1e-6 * std::max(1e-2, std::fabs(g)));
      }
  return out;
}

FormalGroupValues FormalOfGroup(const CompoundSystem &compound, const LevelState &state, int group, bool withJacobian) {
  const std::vector<int> levels = FormalGroupLevels(compound, group);
  const int nc = compound.GetJGroup(group)->NumChannels();
  std::vector<double> E, gamma;
  for (int la : levels) {
    E.push_back(state.E(group, la));
    for (int ch = 1; ch <= nc; ch++) gamma.push_back(state.Gamma(group, la, ch));
  }
  return FormalOfGroup(compound, group, E, gamma, withJacobian);
}
