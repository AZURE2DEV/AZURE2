// The free-gas Doppler weights already computed (DopplerMemo.h).
#include "azure2/experiment/DopplerMemo.h"

#include <cstring>
#include <iterator>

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
/// Where the run `run` (`count` energies, falling; a node may repeat) starts inside `nodes` (`n` of them), node for
/// node and bit for bit, or -1.
int Locate(const double *nodes, int n, const double *run, int count) {
  if (count < 1 || count > n) return -1;
  int a = 0, b = n;  // the first node not above the run's first
  while (a < b) {
    const int m = (a + b) / 2;
    if (nodes[m] > run[0])
      a = m + 1;
    else
      b = m;
  }
  for (int o = a; o + count <= n && Bits(nodes[o]) == Bits(run[0]); o++)
    if (std::memcmp(nodes + o, run, sizeof(double) * static_cast<std::size_t>(count)) == 0) return o;
  return -1;
}
}  // namespace

std::uint64_t DopplerMemo::Hash(const Key &key, std::uint64_t (&bits)[5]) {
  bits[0] = Bits(key.energy);
  bits[1] = Bits(key.cmFactor);
  bits[2] = Bits(key.temperature);
  bits[3] = Bits(key.layout);
  bits[4] = Bits(key.layoutBase);
  // not the run: a window cut short and the whole one are found in the same place
  std::uint64_t h = 0;
  for (std::uint64_t b : bits) h = Mix(h, b);
  // MurmurHash3's finalizer: the energies of a mesh are round in binary (their low bits 0), and Mix carries high bits
  // down only two places a step, so without it every window fell in one shard (hash % kShards), a 64th of the memo
  h ^= h >> 33;
  h *= 0xff51afd7ed558ccdULL;
  h ^= h >> 33;
  h *= 0xc4ceb9fe1a85ec53ULL;
  h ^= h >> 33;
  return h;
}

int DopplerMemo::Inside(const Table &t, const Entry &e, const Key &key) {
  return Locate(t.nodes.data() + e.nodes, e.count, key.nodes, key.count);
}

bool DopplerMemo::Find(const Key &key, bool withDT, Run &run) {
  std::uint64_t bits[5];
  const std::uint64_t hash = Hash(key, bits);
  Shard &s = shards_[hash % kShards];
  std::lock_guard<std::mutex> lock(s.mutex);
  for (int g : {s.newer, 1 - s.newer}) {
    const Table &t = s.generation[g];
    const auto range = t.entries.equal_range(hash);
    for (auto it = range.first; it != range.second; ++it) {
      const Entry &e = it->second;
      if ((withDT && !e.withDT) || std::memcmp(e.bits, bits, sizeof bits) != 0) continue;
      const int o = Inside(t, e, key);
      if (o < 0) continue;
      hits_++;
      const std::size_t n = static_cast<std::size_t>(key.count), c = static_cast<std::size_t>(e.count);
      const double *x = t.shares.data() + e.shares + static_cast<std::size_t>(o);
      run.up.assign(x, x + n);
      run.down.assign(x + c, x + c + n);
      if (withDT) {
        run.dUp.assign(x + 2 * c, x + 2 * c + n);
        run.dDown.assign(x + 3 * c, x + 3 * c + n);
      } else {
        run.dUp.clear();
        run.dDown.clear();
      }
      const char *f = t.flags.data() + e.flags + o;
      run.reaches.assign(f, f + n);
      return true;
    }
  }
  misses_++;
  return false;
}

void DopplerMemo::Store(const Key &key, const Run &run) {
  const bool withDT = !run.dUp.empty();
  const std::size_t n = static_cast<std::size_t>(key.count);
  if (key.count < 1 || run.up.size() != n || run.down.size() != n || run.reaches.size() != n ||
      (withDT && (run.dUp.size() != n || run.dDown.size() != n)))
    return;
  const std::size_t added = n * (withDT ? 5 : 3) + n / 8;
  const std::size_t half = capacity_ / kShards / 2;
  if (added > half) return;
  std::uint64_t bits[5];
  const std::uint64_t hash = Hash(key, bits);
  Shard &s = shards_[hash % kShards];
  std::lock_guard<std::mutex> lock(s.mutex);
  for (Table &t : s.generation) {
    const auto range = t.entries.equal_range(hash);
    for (auto it = range.first; it != range.second;) {
      const Entry &e = it->second;
      const bool sameBits = std::memcmp(e.bits, bits, sizeof bits) == 0;
      if (sameBits && (e.withDT || !withDT) && Inside(t, e, key) >= 0) return;  // kept already (or meanwhile)
      // an entry whose run lies inside this one, with no more than it: replaced (its numbers stay until the
      // generation is dropped)
      const bool contained = sameBits && (withDT || !e.withDT) &&
                             Locate(key.nodes, key.count, t.nodes.data() + e.nodes, e.count) >= 0;
      it = contained ? t.entries.erase(it) : std::next(it);
    }
  }
  if (s.generation[s.newer].Numbers() + added > half) {
    s.newer = 1 - s.newer;
    Table &old = s.generation[s.newer];
    old.entries.clear();
    old.nodes.clear();
    old.shares.clear();
    old.flags.clear();
  }
  Table &t = s.generation[s.newer];
  Entry e;
  std::memcpy(e.bits, bits, sizeof bits);
  e.count = key.count;
  e.withDT = withDT;
  e.nodes = t.nodes.size();
  t.nodes.insert(t.nodes.end(), key.nodes, key.nodes + n);
  e.shares = t.shares.size();
  t.shares.insert(t.shares.end(), run.up.begin(), run.up.end());
  t.shares.insert(t.shares.end(), run.down.begin(), run.down.end());
  if (withDT) {
    t.shares.insert(t.shares.end(), run.dUp.begin(), run.dUp.end());
    t.shares.insert(t.shares.end(), run.dDown.begin(), run.dDown.end());
  }
  e.flags = t.flags.size();
  t.flags.insert(t.flags.end(), run.reaches.begin(), run.reaches.end());
  t.entries.emplace(hash, e);
}

std::size_t DopplerMemo::ShardsInUse() {
  std::size_t n = 0;
  for (Shard &s : shards_) {
    std::lock_guard<std::mutex> lock(s.mutex);
    n += !s.generation[0].entries.empty() || !s.generation[1].entries.empty();
  }
  return n;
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
