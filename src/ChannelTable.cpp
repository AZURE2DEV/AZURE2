#include "ChannelTable.h"

#include <algorithm>
#include <cmath>
#include <exception>

#include "CompoundSystem.h"
#include "ChannelFunc.h"
#include "Config.h"
#include "CoulFunc.h"
#include "InteriorTermsRow.h"
#include "Kinematics.h"
#include "PPair.h"
#include "azure2/support/FloatingPointPrecision.h"

#ifdef _OPENMP
#include <omp.h>
#endif

ChannelTable::Row ChannelTable::Compute(const PPair *pair, int l, int two_j, double radius, double phase_radius,
                                        double energy, const Config &configure) {
  ChannelFunc channelFunc(pair, radius);
  if (channelFunc.IsClosed(energy)) {
    // At and below threshold, and just above it where the Coulomb barrier makes P = 0 to double precision: the
    // shift function continued through E = 0 (ChannelFunc).  The Coulomb-wave routines are not usable there.
    Row closed{0.0, channelFunc.RealShift(l, two_j, energy), 1.0, 1.0};
    closed.deltaR = InteriorTermsDeltaR(pair, l, two_j, radius, energy);
    return closed;
  }
  CoulFunc coulomb(pair);
  Row row;
  row.P = coulomb.Penetrability(l, two_j, radius, energy);
  row.S = coulomb.PEShift(l, two_j, radius, energy);
  // exp(i(sigma_l - sigma_0)) = prod_{l'=1}^{l} (l' + i eta) / |l' + i eta|  (conventions.rst, conv-phases)
  const double eta = Kinematics::Channel(pair).Eta(energy);
  std::complex<double> expCP(1.0, 0.0);
  for (int ll = 1; ll <= l; ll++)
    expCP *= std::complex<double>((double)ll / sqrt(pow(eta, 2.0) + pow((double)ll, 2.0)),
                                  eta / sqrt(pow(eta, 2.0) + pow((double)ll, 2.0)));
  row.expCP = expCP;
  row.expHSP = coulomb.HardSpherePhase(l, two_j, phase_radius, energy);
  row.deltaR = InteriorTermsDeltaR(pair, l, two_j, radius, energy);
  return row;
}

bool ChannelTable::Row::HasDeltaR() const {
  return deltaR != std::complex<double>(0.0, 0.0) || std::signbit(deltaR.real()) || std::signbit(deltaR.imag());
}

void ChannelTable::Set(std::size_t i, const Row &row) { rows_[i] = Stored{row.P, row.S, row.expHSP, row.expCP}; }

namespace {

// Everything a row depends on besides (l, 2J, E_c), per pair: a previous table is reused only when these agree.
std::vector<std::vector<double>> PairSignatures(const CompoundSystem *compound, const Config &configure) {
  std::vector<std::vector<double>> s;
  for (int p = 1; p <= compound->NumPairs(); p++) {
    const PPair *pair = compound->GetPair(p);
    CoulFunc coulomb(pair);
    s.push_back({(double)pair->GetPType(), (double)pair->GetZ(1), (double)pair->GetZ(2), pair->GetM(1), pair->GetM(2),
                 pair->GetRedMass(), pair->GetPairRadius(), pair->GetSepE(), pair->GetExE(),
                 coulomb.UsesTable() ? 1.0 : 0.0,
                 pair->FunctionSettings().relativistic ? 1.0 : 0.0});
    // the pair's hybrid potential, by value
    const std::vector<double> potential = azure2::physics::PotentialKey(pair->GetHybridPotential());
    s.back().insert(s.back().end(), potential.begin(), potential.end());
  }
  return s;
}

}  // namespace

std::shared_ptr<const ChannelTable> ChannelTable::Build(const CompoundSystem *compound, const Config &configure, std::vector<Key> keys,
                                                        const ChannelTable *previous) {
  auto table = std::make_shared<ChannelTable>();
  std::sort(keys.begin(), keys.end());
  keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
  keys.shrink_to_fit();  // the capacity of every key asked for is not kept beside the rows
  table->keys_ = std::move(keys);
  table->rows_.resize(table->keys_.size());
  table->pairSignatures_ = PairSignatures(compound, configure);
  if (previous && previous->pairSignatures_ != table->pairSignatures_) previous = nullptr;

  std::vector<int> todo;
  for (int i = 0; i < (int)table->keys_.size(); i++) {
    const Key &k = table->keys_[i];
    const std::optional<Row> old = previous ? previous->Find(k) : std::nullopt;
    if (old) {
      table->Set(i, *old);
      if (old->HasDeltaR()) table->deltaR_.emplace_back(i, old->deltaR);
    } else {
      todo.push_back(i);
    }
  }
  table->computed_ = todo.size();

  // Each row is written by the one thread that holds its index; a row is a pure function of its key, so the table
  // does not depend on the number of threads or the schedule.
  const int n = (int)todo.size();
  std::exception_ptr error;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if (n > 32 && !omp_in_parallel())
#endif
  for (int t = 0; t < n; t++) {
    const azure2::support::ExtendedPrecisionScope fpPrecision;
    try {
      const Key &k = table->keys_[todo[t]];
      const Row row = Compute(compound->GetPair(k.pair), k.l, k.two_j, k.radius, k.phase_radius, k.energy, configure);
      table->Set(todo[t], row);
      if (row.HasDeltaR()) {
#ifdef _OPENMP
#pragma omp critical(channel_table_delta_r)
#endif
        table->deltaR_.emplace_back(todo[t], row.deltaR);
      }
    } catch (...) {
#ifdef _OPENMP
#pragma omp critical(channel_table_error)
#endif
      if (!error) error = std::current_exception();
    }
  }
  if (error) std::rethrow_exception(error);
  // by row index (one entry per row), whatever order the threads wrote them in
  std::sort(table->deltaR_.begin(), table->deltaR_.end(),
            [](const auto &a, const auto &b) { return a.first < b.first; });
  table->deltaR_.shrink_to_fit();
  return table;
}

std::shared_ptr<const ChannelTable> ChannelTable::FromRows(const CompoundSystem *compound, const Config &configure,
                                                           std::vector<std::pair<Key, Row>> rows) {
  auto table = std::make_shared<ChannelTable>();
  std::sort(rows.begin(), rows.end(), [](const std::pair<Key, Row> &a, const std::pair<Key, Row> &b) { return a.first < b.first; });
  rows.erase(std::unique(rows.begin(), rows.end(), [](const std::pair<Key, Row> &a, const std::pair<Key, Row> &b) { return a.first == b.first; }),
             rows.end());
  table->keys_.reserve(rows.size());
  table->rows_.reserve(rows.size());
  for (const auto &kr : rows) {
    table->keys_.push_back(kr.first);
    table->rows_.emplace_back();
    table->Set(table->rows_.size() - 1, kr.second);
    if (kr.second.HasDeltaR()) table->deltaR_.emplace_back(table->rows_.size() - 1, kr.second.deltaR);
  }
  table->pairSignatures_ = PairSignatures(compound, configure);
  return table;
}

bool ChannelTable::SameSystem(const CompoundSystem *compound, const Config &configure) const {
  return pairSignatures_ == PairSignatures(compound, configure);
}

std::optional<ChannelTable::Row> ChannelTable::Find(const Key &k) const {
  auto it = std::lower_bound(keys_.begin(), keys_.end(), k);
  if (it == keys_.end() || !(*it == k)) return std::nullopt;
  const std::size_t i = it - keys_.begin();
  Row row{rows_[i].P, rows_[i].S, rows_[i].expHSP, rows_[i].expCP};
  if (!deltaR_.empty()) {
    auto d = std::lower_bound(deltaR_.begin(), deltaR_.end(), i,
                              [](const auto &a, std::size_t b) { return a.first < b; });
    if (d != deltaR_.end() && d->first == i) row.deltaR = d->second;
  }
  return row;
}
