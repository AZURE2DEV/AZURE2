// The kernel of a transmission or yield whose terms sit on sub-point grids of their own (include/TermGridFold.h).
#include "TermGridFold.h"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include "Config.h"
#include "DataSet.h"
#include "PointFold.h"
#include "TargetEffect.h"
#include "Unit.h"
#include "WorkingCopy.h"

namespace azure2 {
namespace {

using experiment::Broadening;
using experiment::SparseRows;
using WeightRow = std::vector<std::pair<int, double>>;  // (1-based sub-point of the leaf's point, weight)

/// A sparse map in compressed rows, as experiment::SparseRows reads it.
struct RowMap {
  std::vector<std::size_t> rowStart{0};
  std::vector<int> col;
  std::vector<double> w;
  void Add(const WeightRow &row) {
    for (const auto &t : row) {
      col.push_back(t.first - 1);
      w.push_back(t.second);
    }
    rowStart.push_back(col.size());
  }
  SparseRows View() const { return {rowStart.size() - 1, rowStart.data(), col.data(), w.data()}; }
};

/// The node values of `nodes` interpolated linearly at c.m. energy e (the kernels' rule between nodes,
/// KernelQuadrature.h), the end value held beyond them: the weights on the point's sub-points.
WeightRow InterpolationRow(const FoldNodes &nodes, double e) {
  const std::vector<double> &E = nodes.energy;  // descending
  const int n = static_cast<int>(E.size());
  if (n == 0) return {};
  if (n == 1 || !(e < E[0])) return {{nodes.first + 1, 1.0}};
  if (!(e > E[n - 1])) return {{nodes.first + n, 1.0}};
  // the interval (j, j + 1) with E[j] >= e > E[j + 1]
  const int j = static_cast<int>(std::lower_bound(E.begin(), E.end(), e, [](double a, double b) { return a >= b; }) - E.begin()) - 1;
  const double frac = (E[j] - e) / (E[j] - E[j + 1]);
  return {{nodes.first + j + 1, 1.0 - frac}, {nodes.first + j + 2, frac}};
}

class TermGridKernel : public experiment::SubPointFold {
 public:
  TermGridKernel(const WorkingCopy &data, Unit *base, Unit *const *points, std::size_t nl, const Config &configure,
                 int temperatureSlot)
      : data_(data), base_(base), configure_(configure), maps_(nl), mapsDT_(nl), views_(nl), viewsDT_(nl) {
    const TargetEffect *effect = data.Data().GetTargetEffect(base->GetTargetEffectNum());
    const bool doppler = effect->IsDoppler();
    const bool temperature = doppler && temperatureSlot >= 0 && data.Data().DopplerParamOfEffect(base->GetTargetEffectNum()) > 0;
    stage_.subPoints = true;
    stage_.nsp = static_cast<std::size_t>(base->NumSubPoints());
    stage_.fold = !doppler || effect->HasResolutionStage();
    // Each leaf's nodes, and its frame against the base's: E_leaf = rho E_base at one lab energy.
    std::vector<FoldNodes> nodes(nl);
    std::vector<double> rho(nl, 1.0);
    for (std::size_t k = 0; k < nl; k++) {
      nodes[k] = FoldNodesOf(*points[k], data, configure);
      if (points[k]->GetCMFactor() == base->GetCMFactor()) continue;
      rho[k] = (base->GetCMEnergy() > 0.0 && points[k]->GetCMEnergy() > 0.0)
                   ? points[k]->GetCMEnergy() / base->GetCMEnergy()
                   : points[k]->GetCMFactor() / base->GetCMFactor();
    }
    if (stage_.fold) {
      // The rows: every leaf's nodes at the base frame's energies, descending, near-coincident ones once; the kernel
      // integrates where every leaf's support reaches (each is the resolution kernel's interval widened by its own
      // Doppler window, so the common part still holds the kernel's interval).
      rows_ = FoldNodesOf(*base, data, configure);
      rows_.first = 0;
      rows_.energy.clear();
      for (std::size_t k = 0; k < nl; k++) {
        for (double e : nodes[k].energy) rows_.energy.push_back(e / rho[k]);
        rows_.low = std::max(rows_.low, nodes[k].low / rho[k]);
        rows_.high = std::min(rows_.high, nodes[k].high / rho[k]);
      }
      std::sort(rows_.energy.begin(), rows_.energy.end(), [](double a, double b) { return a > b; });
      std::size_t kept = 0;
      for (double e : rows_.energy)
        if (kept == 0 || rows_.energy[kept - 1] - e > 1.0e-10 * std::fabs(e)) rows_.energy[kept++] = e;
      // beyond the support a row serves only as the outer node of the kernel's interpolation: one on each side
      std::size_t top = 0;
      while (top + 2 < kept && rows_.high > rows_.low && rows_.energy[top + 1] >= rows_.high) top++;
      while (kept > top + 2 && rows_.high > rows_.low && rows_.energy[kept - 2] <= rows_.low) kept--;
      rows_.energy.assign(rows_.energy.begin() + static_cast<std::ptrdiff_t>(top),
                          rows_.energy.begin() + static_cast<std::ptrdiff_t>(kept));
      // doppler_rows: the broadened values are smooth on the scale of the Doppler width, so rows at a spacing of that
      // width (the narrowest of the leaves, at the lowest row) over the number asked, between the same end rows,
      // replace the rows at every node when they are fewer: each row costs a Doppler integral over its window on
      // every leaf (238U with three impurities: 3,000-8,800 rows and 8-47 million weights per point).
      const double perWidth = doppler ? effect->GetDopplerRows() : 0.0;
      if (perWidth > 0.0 && rows_.energy.size() > 2) {
        const double top = rows_.energy.front(), bottom = rows_.energy.back();
        double sigma = 0.0;
        for (std::size_t k = 0; k < nl; k++) {
          const double s = FoldDopplerSigma(*points[k], data, configure, bottom * rho[k]) / rho[k];
          if (s > 0.0 && (sigma == 0.0 || s < sigma)) sigma = s;
        }
        const double steps = sigma > 0.0 ? std::ceil((top - bottom) * perWidth / sigma) : 0.0;
        if (steps >= 1.0 && steps + 1.0 < static_cast<double>(rows_.energy.size())) {
          const std::size_t m = static_cast<std::size_t>(steps);
          rows_.energy.resize(m + 1);
          for (std::size_t i = 1; i < m; i++) rows_.energy[i] = top - (top - bottom) * (static_cast<double>(i) / static_cast<double>(m));
          rows_.energy[m] = bottom;
        }
      }
    } else {
      rows_.energy.assign(1, base->GetCMEnergy());
    }
    std::vector<double> at(rows_.energy.size());
    std::vector<WeightRow> w, dw;
    for (std::size_t k = 0; k < nl; k++) {
      // the rows in the leaf's frame; the one row of a line without a resolution kernel is the leaf's own point
      for (std::size_t r = 0; r < at.size(); r++) at[r] = stage_.fold ? rows_.energy[r] * rho[k] : points[k]->GetCMEnergy();
      if (doppler) {
        FoldBroadeningRows(*points[k], data, configure, at, w, temperature ? &dw : nullptr);
        for (const WeightRow &row : w) maps_[k].Add(row);
        for (const WeightRow &row : dw) mapsDT_[k].Add(row);
      } else {
        for (double e : at) maps_[k].Add(InterpolationRow(nodes[k], e));
      }
      views_[k] = maps_[k].View();
      viewsDT_[k] = mapsDT_[k].View();
    }
    stage_.leafMaps = views_.data();
    if (temperature) {
      stage_.leafMapsDT = viewsDT_.data();
      stage_.dopplerParam = temperatureSlot;
    }
  }
  experiment::TransformStage stage(std::size_t) const override { return stage_; }
  double fold(std::size_t, const double *f, std::size_t n) const override {
    if (n != rows_.energy.size()) return std::nan("");
    return FoldValuesOn(*base_, data_, configure_, rows_, f, Broadening::kAlreadyApplied);
  }
  bool weights(std::size_t, double *c, std::size_t n) const override {
    return n == rows_.energy.size() && FoldWeightsOn(*base_, data_, configure_, rows_, c, Broadening::kAlreadyApplied);
  }

 private:
  const WorkingCopy &data_;
  Unit *base_;
  const Config &configure_;
  experiment::TransformStage stage_;
  FoldNodes rows_;
  std::vector<RowMap> maps_, mapsDT_;
  std::vector<SparseRows> views_, viewsDT_;
};

}  // namespace

bool OnBaseGrid(const WorkingCopy &data, const Unit &base, const Unit &term) {
  if (&term == &base) return true;
  if (term.GetCMFactor() != base.GetCMFactor() || term.NumSubPoints() != base.NumSubPoints()) return false;
  for (int j = 1; j <= base.NumSubPoints(); j++) {
    const double a = base.GetSubPoint(data, j)->GetCMEnergy(), b = term.GetSubPoint(data, j)->GetCMEnergy();
    if (std::fabs(a - b) > 1.0e-9 * std::max(1.0, std::fabs(a))) return false;
  }
  return true;
}

bool TermFoldsWithBase(const WorkingCopy &data, const Unit &base, const Unit *term) {
  if (!term || term->NumSubPoints() <= 0) return false;
  if (OnBaseGrid(data, base, *term)) return true;
  const TargetEffect *effect = data.Data().GetTargetEffect(base.GetTargetEffectNum());
  return effect && !(effect->Kernels().resolution && effect->Kernels().resolution->usesTarget);
}

std::unique_ptr<experiment::SubPointFold> MakeTermGridFold(const WorkingCopy &data, Unit *base, Unit *const *leafPoints,
                                                           std::size_t numLeaves, const Config &configure,
                                                           int temperatureSlot) {
  bool shared = true;
  for (std::size_t k = 0; k < numLeaves && shared; k++) shared = OnBaseGrid(data, *base, *leafPoints[k]);
  // on the base grid the base kernel folds the sub-points themselves, unless the target asks for fewer Doppler rows
  // (doppler_rows), which are the rows of this kernel: then it serves a single grid as well
  const TargetEffect *effect = data.Data().GetTargetEffect(base->GetTargetEffectNum());
  const bool fewerRows = effect && effect->IsDoppler() && effect->HasResolutionStage() && effect->GetDopplerRows() > 0.0;
  if (shared && !fewerRows) return nullptr;
  return std::make_unique<TermGridKernel>(data, base, leafPoints, numLeaves, configure, temperatureSlot);
}

}  // namespace azure2
