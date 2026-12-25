// The free-gas Doppler quadratures already computed, for the folds of neighbouring points that read the same nodes.
#ifndef AZURE2_EXPERIMENT_DOPPLERMEMO_H
#define AZURE2_EXPERIMENT_DOPPLERMEMO_H

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <unordered_map>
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
 * What is kept is the quadrature's own unit: for each interval of a run of nodes, what it gives its upper and its
 * lower node (Run).  An interval's share depends on its two nodes and on the window, never on where the run ends, so
 * the weights of a window cut short by a point's support are those of the intervals the point has, and a run found
 * inside a longer one kept for the same window is read from it: the windows of neighbouring points, cut or whole,
 * share one entry.  A node's weight is then summed from its two intervals in the order the quadrature sums them, so
 * the weights are the ones computed without the memo, bit for bit.
 *
 * An entry is keyed by the energy, the c.m. factor, the temperature and the two layout temperatures, and holds the
 * energies of its run (from the first node above the window to the first at or below it); a lookup compares them all
 * bit for bit, and the caller's run must lie inside the entry's, node for node, so a changed input misses and what is
 * found is what would be computed, whichever thread computed it first.  The entries are spread over kShards shards by
 * their hash, each behind its own lock; a shard keeps two generations, and when the newer holds half the shard's share
 * of the capacity (in numbers) the older is dropped and a new one started, so what the folds of the last points used
 * stays.
 */
class DopplerMemo {
 public:
  /// The inputs of one window; `nodes` points at the energies of the run, `count` of them.
  struct Key {
    double energy = 0.0, cmFactor = 0.0, temperature = 0.0, layout = 0.0, layoutBase = 0.0;
    const double *nodes = nullptr;
    int count = 0;
  };
  /// The shares of the intervals of a run of `count` nodes (counted from 0): interval i lies between nodes i and i + 1,
  /// gives up[i] to node i and down[i + 1] to node i + 1, and reaches them only if reaches[i] (an interval outside the
  /// window, or of zero width, gives nothing); dUp and dDown are their d/dT, empty when not kept.
  struct Run {
    std::vector<double> up, down, dUp, dDown;
    std::vector<char> reaches;
  };
  static constexpr int kShards = 64;
  /// The run of `key` into `run` (with its d/dT if `withDT`); false, `run` untouched, if the memo does not have it.
  bool Find(const Key &key, bool withDT, Run &run);
  /// Keeps `run` for `key` (its d/dT too if it has them).
  void Store(const Key &key, const Run &run);
  std::size_t Hits() const { return hits_; }
  std::size_t Misses() const { return misses_; }
  std::size_t Entries();
  /// The shards that hold an entry.
  std::size_t ShardsInUse();
  /// The most numbers kept (node energies, shares, flags), kShards tables sharing it.
  void SetCapacity(std::size_t numbers) { capacity_ = numbers; }

 private:
  struct Entry {
    std::uint64_t bits[5];
    std::size_t nodes;   ///< offset of the run's energies in Table::nodes, `count` of them
    std::size_t shares;  ///< offset in Table::shares: up, down (and dUp, dDown if withDT), `count` each
    std::size_t flags;   ///< offset of reaches in Table::flags
    int count;
    bool withDT;
  };
  struct Table {
    std::unordered_multimap<std::uint64_t, Entry> entries;
    std::vector<double> nodes, shares;
    std::vector<char> flags;
    std::size_t Numbers() const { return nodes.size() + shares.size() + flags.size() / 8; }
  };
  struct Shard {
    std::mutex mutex;
    Table generation[2];
    int newer = 0;
  };
  static std::uint64_t Hash(const Key &key, std::uint64_t (&bits)[5]);
  /// Where the run of `key` starts inside entry `e` of `t`, or -1 if it is not a run of the entry's nodes.
  static int Inside(const Table &t, const Entry &e, const Key &key);
  Shard shards_[kShards];
  /// 2^26 numbers (0.5 GB of doubles, about 0.6-1.4 GB more resident than 2^24 on the 238U+n inputs): the knee of a scan
  /// of 2^24..2^27 on seven samples x 400 points, where 2^24 kept too few windows between two uses (589 s; 2^26 292 s,
  /// 2^27 332 s), with identical results at every capacity.
  std::size_t capacity_ = std::size_t(1) << 26;
  std::atomic<std::size_t> hits_{0}, misses_{0};
};

}  // namespace experiment
}  // namespace azure2

#endif
