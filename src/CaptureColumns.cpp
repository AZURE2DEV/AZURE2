// The stored columns of external-capture amplitudes (CaptureColumns.h): their keys, their file, and the reading and
// keeping of the columns of one segment during a set-up.
#include "CaptureColumns.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>

#include "CompoundSystem.h"
#include "Config.h"
#include "ECSignatureHash.h"
#include "PathwayTable.h"
#include "WorkingCopy.h"

namespace {

const char kMagic[] = "AZURE2-EC-COLUMNS 1\n";

/// FNV-1a of the bytes written or read: the last word of the file, so that a damaged one is not used.
class Checksum {
 public:
  void Add(const void *data, std::size_t size) {
    const unsigned char *c = static_cast<const unsigned char *>(data);
    for (std::size_t i = 0; i < size; ++i) {
      hash_ ^= c[i];
      hash_ *= 1099511628211ULL;
    }
  }
  uint64_t Value() const { return hash_; }

 private:
  uint64_t hash_ = 14695981039346656037ULL;
};

struct ColumnHeader {
  uint32_t block, column;
  uint64_t key, size;
};

/// A partial wave a column reads, and whether as channel functions, which its interior background and the terms on it
/// dress, or as a bound state, which takes the depth and the geometry alone (WhitFunc, InteriorCaptureIntegral).
struct WaveRead {
  int l, two_j;
  bool dressed;
};

/*!
 * The potential with the entries of `waves` that `reads` take, and no others.  Every function of an amplitude takes its
 * partial wave through physics::FindWave (ForPartialWave, BackgroundOf, BoundStateOnly), so the other entries cannot
 * enter it.  The 2J keys themselves (PPair::SpinOrbitTwoJ, which depends on whether any entry names a J) are hashed
 * beside it.
 */
std::optional<azure2::physics::HybridPotential> PotentialOfWaves(const PPair &pair,
                                                                 const std::vector<WaveRead> &reads) {
  const std::optional<azure2::physics::HybridPotential> &whole = pair.GetHybridPotential();
  if (!whole) return std::nullopt;
  azure2::physics::HybridPotential part = *whole;
  part.waves.clear();
  for (const azure2::physics::PartialWave &w : whole->waves) {
    bool read = false, dressed = false;
    for (const WaveRead &r : reads)
      if (azure2::physics::FindWave(*whole, r.l, r.two_j) == &w) {
        read = true;
        dressed = dressed || r.dressed;
      }
    if (!read) continue;
    part.waves.push_back(w);
    if (!dressed) {
      part.waves.back().background.reset();
      part.waves.back().interior_terms.reset();
    }
  }
  return part;
}

void AddPairOfWaves(ECSignatureHash &hash, const PPair &pair, const std::vector<WaveRead> &reads) {
  for (const WaveRead &r : reads) {
    hash.Add(r.l);
    hash.Add(r.two_j);
  }
  HashECPair(hash, pair, PotentialOfWaves(pair, reads));
}

}  // namespace

std::shared_ptr<CaptureColumnStore> CaptureColumnStore::ForRun(const CompoundSystem &compound, const Config &configure,
                                                               const std::string &file) {
  // Not in the rate mode (its energies never recur), nor with --no-ec-table, where an amplitude may be replaced by one
  // interpolated between its neighbours (Site::AddECAmplitude).
  if (!configure.useECTable || (configure.paramMask & Config::CALCULATE_REACTION_RATE)) return nullptr;
  // A pyazr session without integrals to read, or told to recompute them, takes no columns but leaves its own.
  const bool reuse = (configure.paramMask & Config::USE_PREVIOUS_INTEGRALS) != 0;
  if (!reuse && !(configure.paramMask & Config::USE_API)) return nullptr;
  bool waves = false;
  for (int i = 1; i <= compound.NumPairs(); i++) {
    const std::optional<azure2::physics::HybridPotential> &potential = compound.GetPair(i)->GetHybridPotential();
    waves = waves || (potential && !potential->waves.empty());
  }
  if (!waves) return nullptr;
  auto store = std::make_shared<CaptureColumnStore>();
  if (reuse) store->Load(file);
  return store;
}

void CaptureColumnStore::Load(const std::string &file) {
  std::ifstream in(file.c_str(), std::ios::binary | std::ios::ate);
  if (!in) return;
  uint64_t left = static_cast<uint64_t>(in.tellg());
  in.seekg(0);
  Checksum sum;
  const auto read = [&](void *data, std::size_t size) {
    if (left < size || !in.read(static_cast<char *>(data), static_cast<std::streamsize>(size))) return false;
    left -= size;
    sum.Add(data, size);
    return true;
  };
  char magic[sizeof(kMagic) - 1];
  uint64_t count = 0;
  std::map<Position, Slot> slots;
  if (!read(magic, sizeof(magic)) || std::memcmp(magic, kMagic, sizeof(magic)) != 0) return;
  if (!read(&count, sizeof(count))) return;
  for (uint64_t c = 0; c < count; ++c) {
    ColumnHeader h;
    if (!read(&h, sizeof(h)) || h.size > left / sizeof(complex)) return;
    Column column{h.key, std::vector<complex>(h.size)};
    if (h.size && !read(column.values.data(), h.size * sizeof(complex))) return;
    slots[{h.block, h.column}].versions.push_back(std::move(column));
  }
  const uint64_t expected = sum.Value();
  uint64_t recorded = 0;
  if (!read(&recorded, sizeof(recorded)) || recorded != expected || left != 0) return;
  slots_ = std::move(slots);
  loaded_ = !slots_.empty();
}

bool CaptureColumnStore::Save(const std::string &file) const {
  const std::string temporary = WorkingCopy::ECTemporaryPath(file);
  std::ofstream out(temporary.c_str(), std::ios::binary);
  Checksum sum;
  const auto write = [&](const void *data, std::size_t size) {
    out.write(static_cast<const char *>(data), static_cast<std::streamsize>(size));
    sum.Add(data, size);
  };
  uint64_t count = 0;
  for (const auto &slot : slots_)
    if (slot.second.used) count += slot.second.versions.size();
  write(kMagic, sizeof(kMagic) - 1);
  write(&count, sizeof(count));
  for (const auto &slot : slots_) {
    if (!slot.second.used) continue;
    for (const Column &column : slot.second.versions) {
      const ColumnHeader h{slot.first.first, slot.first.second, column.key, column.values.size()};
      write(&h, sizeof(h));
      write(column.values.data(), column.values.size() * sizeof(complex));
    }
  }
  const uint64_t value = sum.Value();
  out.write(reinterpret_cast<const char *>(&value), sizeof(value));
  out.close();
  if (out.fail()) {
    std::remove(temporary.c_str());
    return false;
  }
  return WorkingCopy::ECReplaceFile(temporary, file);
}

const std::vector<complex> *CaptureColumnStore::Find(const Position &position, uint64_t key, std::size_t size) {
  Slot &slot = slots_[position];
  slot.used = true;
  for (auto it = slot.versions.begin(); it != slot.versions.end(); ++it)
    if (it->key == key && it->values.size() == size) {
      slot.versions.splice(slot.versions.begin(), slot.versions, it);
      ++reused_;
      return &slot.versions.front().values;
    }
  return nullptr;
}

void CaptureColumnStore::Put(const Position &position, uint64_t key, std::vector<complex> values) {
  ++computed_;
  Slot &slot = slots_[position];
  slot.used = true;
  for (const complex &v : values)
    if (!std::isfinite(v.real()) || !std::isfinite(v.imag())) return;  // tried again by the next set-up
  slot.versions.push_front({key, std::move(values)});
  if (slot.versions.size() > kVersions) slot.versions.pop_back();
}

CaptureColumnBlock::CaptureColumnBlock(CaptureColumnStore *store, uint32_t block, WorkingCopy &data,
                                       const CompoundSystem &compound, const Config &configure, int entrance,
                                       int final_group, int final_level, const azure2::ExitRow &exit,
                                       std::vector<Unit *> points)
    : store_(store), block_(block), data_(data), points_(std::move(points)) {
  if (!store_) return;
  // The energies of the amplitudes, in the order of a column, and which slots the points write (SlotGroup.h).
  ECSignatureHash energies(true);
  for (const Unit *point : points_) {
    offsets_.push_back(size_);
    size_ += 1 + point->NumSubPoints();
    energies.Add(point->GetCMEnergy());
    energies.Add(point->NumSubPoints());
    for (int j = 1; j <= point->NumSubPoints(); j++) {
      const bool writes = data_.WritesSlot(*point, j);
      energies.Add(writes ? 1 : 0);
      if (writes) energies.Add(point->GetSubPoint(data_, j)->GetCMEnergy());
    }
  }
  const std::string energies_hex = energies.Hex();
  const azure2::EntrancePathways &pathways = compound.Pathways().Entrance(entrance);
  const JGroup *group = compound.GetJGroup(final_group);
  const double level_energy = group->GetLevel(final_level)->GetECEnergy();
  for (int k = 1; k <= exit.num_groups; k++) {
    const azure2::SpinGroupRow &spin = pathways.Group(exit, k);
    for (int m = 1; m <= spin.num_external; m++) {
      const azure2::ExternalRow &pathway = pathways.External(spin, m);
      const AChannel *final_channel = group->GetChannel(pathway.final_channel);
      const PPair &entrance_pair = *compound.GetPair(entrance);
      const PPair &final_pair = *compound.GetPair(final_channel->GetPairNum());
      int initial_l = pathway.l;
      if (pathway.channel_capture) {
        const azure2::InternalRow &through = pathways.internal[pathway.cc_row];
        initial_l = compound.GetJGroup(through.group)->GetChannel(through.chp)->GetL();
      }
      ECSignatureHash hash(true);
      hash.Add("AZURE2 EC column v1");
      HashECOptions(hash, configure);
      hash.Add(configure.environment.ecTableNodes);
      hash.Add(configure.ecTableNodesPerDecade);
      hash.Add(group->GetJ());
      hash.Add(level_energy);
      hash.Add(spin.s);
      HashECPathway(hash, compound, pathways, pathway, level_energy);
      // The entrance pair gives the phases of its own wave; the final pair the wave the capture starts from and the
      // final state's (ECPathwayAmplitude, ECIntegral::CalculateDirect).
      AddPairOfWaves(hash, entrance_pair, {{pathway.l, entrance_pair.SpinOrbitTwoJ(pathway.J), true}});
      const bool unbound = level_energy > final_pair.GetSepE() + final_pair.GetExE();  // ECIntegral::IntegrateUnbound
      AddPairOfWaves(hash, final_pair, {{initial_l, final_pair.SpinOrbitTwoJ(pathway.J), true},
                                        {final_channel->GetL(), final_pair.SpinOrbitTwoJ(group->GetJ()), unbound}});
      hash.Add(energies_hex.c_str());
      columns_.push_back({k, m, hash.Value()});
      known_.push_back(store_->Find({block_, static_cast<uint32_t>(columns_.size() - 1)}, hash.Value(), size_));
    }
  }
}

void CaptureColumnBlock::Keep() {
  if (!store_) return;
  for (std::size_t c = 0; c < columns_.size(); c++) {
    if (known_[c]) continue;
    std::vector<complex> values;
    values.reserve(size_);
    for (const Unit *point : points_) {
      values.push_back(point->GetECAmplitude(columns_[c].k, columns_[c].m));
      for (int j = 1; j <= point->NumSubPoints(); j++)
        values.push_back(data_.WritesSlot(*point, j)
                             ? point->GetSubPoint(data_, j)->GetECAmplitude(columns_[c].k, columns_[c].m)
                             : complex(0.0, 0.0));
    }
    store_->Put({block_, static_cast<uint32_t>(c)}, columns_[c].key, std::move(values));
  }
}
