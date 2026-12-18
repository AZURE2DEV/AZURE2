// The free-gas Doppler weights already computed, for the folds of neighbouring points that read the same nodes.
#ifndef AZURE2_EXPERIMENT_DOPPLERMEMO_H
#define AZURE2_EXPERIMENT_DOPPLERMEMO_H

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <unordered_map>
#include <utility>
#include <vector>

namespace azure2 {
namespace experiment {

/*!
 * The Doppler weights of KernelDoppler.cpp (DopplerWeights) already computed.  A point's fold broadens the cross
 * section at every node its resolution kernel reads, the points of a data set share the mesh, and the model pass
 * asks for the same weights again, so without it the same quadrature is done many times over (238U+n transmission:
 * about 80 % of a calculation).  One memo per run, shared by its threads (RunScratch.h), handed to the kernel in
 * KernelParameters::dopplerMemo; none (null) computes every time.
 *
 * An entry is keyed by every input of the weights: the energy, the c.m. factor, the temperature, the two layout
 * temperatures and the energies of the run of nodes the quadrature reads (from the first node above the window to
 * the first at or below it).  A lookup compares them all, bit for bit, so a changed input misses, and a window cut
 * short by a point's support is a different run of nodes and its own entry: what is found is what would be computed,
 * whichever thread computed it first.  The entries are spread over kShards shards by their hash, each behind its own
 * lock; a shard keeps two generations, and when the newer holds half the shard's share of the capacity (in numbers)
 * the older is dropped and a new one started, so what the folds of the last points used stays.
 */
class DopplerMemo {
 public:
  using Weights = std::vector<std::pair<int, double>>;
  /// The inputs of one set of weights; `nodes` points at the energies of the run, `count` of them.
  struct Key {
    double energy = 0.0, cmFactor = 0.0, temperature = 0.0, layout = 0.0, layoutBase = 0.0;
    const double *nodes = nullptr;
    int count = 0;
  };
  static constexpr int kShards = 64;

  /// The weights of `key` into `w` (and dw/dT into `dw` if asked), node numbers counted from `first` (the number of
  /// the run's first node); false, with `w` and `dw` untouched, if the memo does not have them.
  bool Find(const Key &key, int first, Weights &w, Weights *dw);
  /// Keeps `w` (and `dw` if not null) for `key`, node numbers counted from `first`.
  void Store(const Key &key, int first, const Weights &w, const Weights *dw);

  std::size_t Hits() const { return hits_; }
  std::size_t Misses() const { return misses_; }
  std::size_t Entries();
  /// The most numbers kept (node energies, weights, node offsets), kShards tables sharing it.
  void SetCapacity(std::size_t numbers) { capacity_ = numbers; }

 private:
  struct Entry {
    std::uint64_t bits[5];
    std::size_t nodes;  ///< offset of the run's energies in Table::nodes
    int count;
    std::size_t w;      ///< offset in Table::offsets / Table::weights
    int numW;
    int numDw;          ///< -1: dw/dT not kept
  };
  struct Table {
    std::unordered_multimap<std::uint64_t, Entry> entries;
    std::vector<double> nodes, weights;
    std::vector<int> offsets;
    std::size_t Numbers() const { return nodes.size() + weights.size() + offsets.size(); }
  };
  struct Shard {
    std::mutex mutex;
    Table generation[2];
    int newer = 0;
  };
  static std::uint64_t Hash(const Key &key, std::uint64_t (&bits)[5]);
  /// The entry of `key` in `t` (end() if none).
  static std::unordered_multimap<std::uint64_t, Entry>::iterator Lookup(Table &t, std::uint64_t hash, const Key &key,
                                                                         const std::uint64_t (&bits)[5]);

  Shard shards_[kShards];
  std::size_t capacity_ = std::size_t(1) << 24;
  std::atomic<std::size_t> hits_{0}, misses_{0};
};

}  // namespace experiment
}  // namespace azure2

#endif
