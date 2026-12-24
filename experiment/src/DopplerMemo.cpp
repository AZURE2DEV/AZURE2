// The free-gas Doppler weights already computed (DopplerMemo.h).
#include "azure2/experiment/DopplerMemo.h"

#include <cstring>

namespace azure2 {
namespace experiment {

namespace {
std::uint64_t Bits(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  return b;
}
std::uint64_t Mix(std::uint64_t h, std::uint64_t x) {
  h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
  return h;
}
}  // namespace

std::uint64_t DopplerMemo::Hash(const Key &key, std::uint64_t (&bits)[5]) {
  bits[0] = Bits(key.energy);
  bits[1] = Bits(key.cmFactor);
  bits[2] = Bits(key.temperature);
  bits[3] = Bits(key.layout);
  bits[4] = Bits(key.layoutBase);
  std::uint64_t h = static_cast<std::uint64_t>(key.count);
  for (std::uint64_t b : bits) h = Mix(h, b);
  // the run's two ends: a different run of nodes almost always differs there (the lookup compares every node)
  if (key.count > 0) h = Mix(Mix(h, Bits(key.nodes[0])), Bits(key.nodes[key.count - 1]));
  return h;
}

std::unordered_multimap<std::uint64_t, DopplerMemo::Entry>::iterator DopplerMemo::Lookup(
    Table &t, std::uint64_t hash, const Key &key, const std::uint64_t (&bits)[5]) {
  const auto range = t.entries.equal_range(hash);
  for (auto it = range.first; it != range.second; ++it) {
    const Entry &e = it->second;
    if (e.count == key.count && std::memcmp(e.bits, bits, sizeof bits) == 0 &&
        (key.count == 0 || std::memcmp(t.nodes.data() + e.nodes, key.nodes, sizeof(double) * key.count) == 0))
      return it;
  }
  return t.entries.end();
}

bool DopplerMemo::Find(const Key &key, int first, Weights &w, Weights *dw) {
  std::uint64_t bits[5];
  const std::uint64_t hash = Hash(key, bits);
  Shard &s = shards_[hash % kShards];
  std::lock_guard<std::mutex> lock(s.mutex);
  for (int g : {s.newer, 1 - s.newer}) {
    Table &t = s.generation[g];
    const auto it = Lookup(t, hash, key, bits);
    if (it == t.entries.end()) continue;
    const Entry &e = it->second;
    if (dw && e.numDw < 0) break;
    hits_++;
    w.resize(static_cast<std::size_t>(e.numW));
    for (int i = 0; i < e.numW; i++) w[i] = {first + t.offsets[e.w + i], t.weights[e.w + i]};
    if (dw) {
      const std::size_t at = e.w + static_cast<std::size_t>(e.numW);
      dw->resize(static_cast<std::size_t>(e.numDw));
      for (int i = 0; i < e.numDw; i++) (*dw)[i] = {first + t.offsets[at + i], t.weights[at + i]};
    }
    return true;
  }
  misses_++;
  return false;
}

void DopplerMemo::Store(const Key &key, int first, const Weights &w, const Weights *dw) {
  const std::size_t added = static_cast<std::size_t>(key.count) + 2 * (w.size() + (dw ? dw->size() : 0));
  const std::size_t half = capacity_ / kShards / 2;
  if (added > half) return;
  std::uint64_t bits[5];
  const std::uint64_t hash = Hash(key, bits);
  Shard &s = shards_[hash % kShards];
  std::lock_guard<std::mutex> lock(s.mutex);
  for (Table &t : s.generation) {
    const auto it = Lookup(t, hash, key, bits);
    if (it == t.entries.end()) continue;
    if (!dw || it->second.numDw >= 0) return;  // another thread kept it meanwhile
    t.entries.erase(it);  // kept without dw/dT: replaced (its numbers stay until the generation is dropped)
  }
  if (s.generation[s.newer].Numbers() + added > half) {
    s.newer = 1 - s.newer;
    Table &old = s.generation[s.newer];
    old.entries.clear();
    old.nodes.clear();
    old.weights.clear();
    old.offsets.clear();
  }
  Table &t = s.generation[s.newer];
  Entry e;
  std::memcpy(e.bits, bits, sizeof bits);
  e.nodes = t.nodes.size();
  e.count = key.count;
  t.nodes.insert(t.nodes.end(), key.nodes, key.nodes + key.count);
  e.w = t.weights.size();
  e.numW = static_cast<int>(w.size());
  e.numDw = dw ? static_cast<int>(dw->size()) : -1;
  for (const auto &x : w) {
    t.offsets.push_back(x.first - first);
    t.weights.push_back(x.second);
  }
  if (dw)
    for (const auto &x : *dw) {
      t.offsets.push_back(x.first - first);
      t.weights.push_back(x.second);
    }
  t.entries.emplace(hash, e);
}

std::size_t DopplerMemo::Entries() {
  std::size_t n = 0;
  for (Shard &s : shards_) {
    std::lock_guard<std::mutex> lock(s.mutex);
    n += s.generation[0].entries.size() + s.generation[1].entries.size();
  }
  return n;
}

}  // namespace experiment
}  // namespace azure2
