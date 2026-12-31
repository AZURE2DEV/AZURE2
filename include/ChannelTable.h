#ifndef CHANNELTABLE_H
#define CHANNELTABLE_H

#include <complex>
#include <cstddef>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

class CompoundSystem;
class PPair;
class Config;

/*!
 * The per-stage table of channel functions (docs/upgrade/channel_table.md): for each key (pair alpha, l, 2J, channel
 * energy E_c in MeV c.m.; 2J = PPair::SpinOrbitTwoJ, kNoSpinOrbit for every channel of a pair without a spin-orbit term) the penetrability P, the shift function S, the hard-sphere phase factor exp(-i phi) and the
 * Coulomb phase factor exp(i(sigma_l - sigma_0)), all dimensionless.  E_c is compared exactly (no tolerance).  The
 * table is built once, before the threads that read it start, and is never written afterwards; a new set of
 * energies gets a new table (Build with the previous one), never a modified one.
 */
class ChannelTable {
 public:
  struct Key {
    int pair;       ///< the engine's pair number alpha (1-based)
    int l;          ///< orbital angular momentum
    int two_j;      ///< 2J of the channel (PPair::SpinOrbitTwoJ): kNoSpinOrbit unless the pair has a spin-orbit term
    double radius;        ///< the channel's radius a_c in fm (AChannel::GetRadius), compared exactly
    double phase_radius;  ///< the radius of its hard-sphere phase in fm (AChannel::GetPhaseRadius; = radius unless set)
    double energy;        ///< E_c = (E_x - S_alpha) - e_alpha, MeV c.m.
    /// Every member, in order: a key written with one member short does not compile (it would otherwise take the
    /// energy for the radius).
    Key(int pair, int l, int two_j, double radius, double phase_radius, double energy)
        : pair(pair), l(l), two_j(two_j), radius(radius), phase_radius(phase_radius), energy(energy) {}
    bool operator<(const Key &o) const {
      if (pair != o.pair) return pair < o.pair;
      if (l != o.l) return l < o.l;
      if (two_j != o.two_j) return two_j < o.two_j;
      if (radius != o.radius) return radius < o.radius;
      if (phase_radius != o.phase_radius) return phase_radius < o.phase_radius;
      return energy < o.energy;
    }
    bool operator==(const Key &o) const {
      return pair == o.pair && l == o.l && two_j == o.two_j && radius == o.radius && phase_radius == o.phase_radius &&
             energy == o.energy;
    }
  };
  struct Row {
    double P;                        ///< penetrability (0 for a closed channel)
    double S;                        ///< shift function
    std::complex<double> expHSP;     ///< exp(-i phi), 1 for a closed channel
    std::complex<double> expCP;      ///< exp(i(sigma_l - sigma_0)), 1 for a closed channel
    /// Delta R of the wave's interior terms (InteriorTermsRow.h); 0 for a wave without them
    std::complex<double> deltaR{0.0, 0.0};
    /// True when deltaR is not +0 in both parts: the rows the table keeps a deltaR for.
    bool HasDeltaR() const;
  };

  /// The one formula of a row: an open channel from CoulFunc, a closed one (ChannelFunc::IsClosed) from
  /// ChannelFunc::Shift with P = 0.  Not for a channel at its threshold (ScatteringLength::AtThreshold; Unit's own case).
  /// P, S and the Coulomb phase at `radius`; the hard-sphere phase at `phase_radius` (= radius unless the channel has
  /// a phase radius of its own).
  static Row Compute(const PPair *pair, int l, int two_j, double radius, double phase_radius, double energy,
                     const Config &configure);

  /// The table of the given keys (any order, duplicates allowed).  Rows of keys held by `previous` are copied from
  /// it when it was built for the same pairs (charges, masses, radii, thresholds, Coulomb route); the others are
  /// computed in parallel, each row by one thread.  Errors of the Coulomb routines are rethrown here.
  static std::shared_ptr<const ChannelTable> Build(const CompoundSystem *compound, const Config &configure, std::vector<Key> keys,
                                                   const ChannelTable *previous = nullptr);

  /// The table of rows already computed (a free-shift refill records the rows its points used): sorted, duplicates
  /// removed (a row is a pure function of its key, so duplicates are equal).
  static std::shared_ptr<const ChannelTable> FromRows(const CompoundSystem *compound, const Config &configure,
                                                      std::vector<std::pair<Key, Row>> rows);

  /// True when the table was built for the present pairs (charges, masses, radii, thresholds, Coulomb route).
  bool SameSystem(const CompoundSystem *compound, const Config &configure) const;

  /// The row of a key, or nothing when the table does not hold it.
  std::optional<Row> Find(const Key &key) const;

  std::size_t Size() const { return keys_.size(); }
  std::size_t Computed() const { return computed_; }  ///< rows computed (not copied) by Build

 private:
  /// A row as the table keeps it: without deltaR, which most rows do not have (16 bytes of 64 per row).
  struct Stored {
    double P, S;
    std::complex<double> expHSP, expCP;
  };
  void Set(std::size_t i, const Row &row);  ///< rows_[i]; the deltaR is the caller's to keep (Build, FromRows)
  std::vector<Key> keys_;  // sorted, unique
  std::vector<Stored> rows_;
  /// deltaR of the rows that have one (Row::HasDeltaR), by row index, ascending
  std::vector<std::pair<std::size_t, std::complex<double>>> deltaR_;
  std::vector<std::vector<double>> pairSignatures_;
  std::size_t computed_ = 0;
};

/// Where a point takes its rows from (Unit::CalcEDependentValues): the tables, searched in order by exact key, then
/// ChannelTable::Compute once per (pair, l, 2J, E_c) of the point; `used`, when set, receives every row the point used.
struct ChannelRowSource {
  std::vector<const ChannelTable *> tables;
  std::vector<std::pair<ChannelTable::Key, ChannelTable::Row>> *used = nullptr;
  std::optional<ChannelTable::Row> Find(const ChannelTable::Key &key) const {
    for (const ChannelTable *t : tables)
      if (std::optional<ChannelTable::Row> r = t->Find(key)) return r;
    return std::nullopt;
  }
};

#endif
