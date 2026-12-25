// The model pass and the residual (ModelPass.h; docs/upgrade/data_model.md steps S4 and S10).  A segment's model value
// is its expression tree (Predictions.h, experiment/Expression.h) evaluated on its terms' leaf values; every node
// computes in the order the hand-written combination before S10 did, so every model value keeps its bits.  It goes to
// Results::model, never into a leaf slot.
#include "ModelPass.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "CompoundSystem.h"
#include "Config.h"
#include "CoulombReference.h"
#include "ReferenceTableLeaf.h"
#include "WorkingCopy.h"
#include "Unit.h"
#include "Segment.h"
#include "PPair.h"
#include "PointFold.h"
#include "Predictions.h"
#include "SampleScatter.h"
#include "TargetEffect.h"
#include "TermGridFold.h"
#include "azure2/support/FloatingPointPrecision.h"

namespace {

const double kNaN = std::numeric_limits<double>::quiet_NaN();

/*!
 * Calculate a point; if the calculation throws (a singular matrix, a Coulomb function out of range, ...), mark it
 * failed (Unit::MarkFailed: NaN, reported once) and return false, so that neither the point nor chi^2 can pass for
 * a result.  Before 2026-11-01 a failed base point gave 0, a failed or non-finite component was left out of a SUM and
 * a failed RATIO denominator gave 0, all without a word: the natural SUM segments of tests/natural_neon on the
 * R-matrix route came back 0 at 84 points.
 */
bool CalculatePoint(WorkingCopy &data, Unit *point, const char *role, const CompoundSystem *compound, const LevelState &state, const Config &configure,
                    azure2::Results &results) {
  try {
    point->Calculate(&data, compound, state, configure, results);
    return true;
  } catch (const std::exception &e) {
    point->MarkFailed(results, role, configure, e.what());
  } catch (...) {
    point->MarkFailed(results, role, configure, "unknown exception.");
  }
  return false;
}

// A sample segment's point whose combination fails: its per-nucleus terms are NaN too (written by this evaluation).
double FailedSample(const Segment &segment, Unit *basePoint, const CompoundSystem *compound, azure2::Results &results) {
  if (segment.IsNatural()) basePoint->SetNaturalTerms(results, std::vector<double>(compound->NumNuclei(), kNaN));
  return kNaN;
}


using azure2::experiment::FactorRef;
using azure2::experiment::LeafPart;
using azure2::experiment::ParamRef;
using azure2::experiment::Prediction;

/// Up to N values on the stack, more on the heap: the inputs of a tree at one point, so that an evaluation of a tree
/// of up to N leaves, factors and parameters allocates nothing.
template <class T, std::size_t N>
class LocalArray {
 public:
  explicit LocalArray(std::size_t n) : n_(n) {
    if (n > N) heap_.resize(n);
  }
  T *data() { return n_ > N ? heap_.data() : fixed_; }
  T &operator[](std::size_t k) { return data()[k]; }

 private:
  std::size_t n_;
  T fixed_[N];
  std::vector<T> heap_;
};

/// The point of term t (0: the segment's own, k: its k-th leaf's) at pointIndex; null if it has none.
Unit *TermPoint(WorkingCopy &data, const Segment &segment, int term, int pointIndex) {
  if (term < 0 || term >= segment.NumTerms() || pointIndex >= segment.NumTermPoints(term)) return nullptr;
  return segment.GetTermPoint(data, term, pointIndex + 1);
}

/// The value of site `p` for the leaf's point `reader` (the point itself, or the point whose slot number `slot` `p` is:
/// Site::ValueFor).
double LeafValue(const Site *p, const Site *reader, int slot, LeafPart part, const azure2::Results &results) {
  switch (part) {
    case LeafPart::E1: return p->GetFitE1CrossSection(results);
    case LeafPart::E2: return p->GetFitE2CrossSection(results);
    case LeafPart::Value: break;
  }
  return p == reader ? p->GetFitCrossSection(results) : reader->SlotValue(*p, slot, results);
}

/// What a term is called in a message when its calculation fails.
const char *TermRole(const Prediction &p, const Segment &segment, int term) {
  if (term == 0) return "base term";
  if (p.kind == azure2::experiment::TreeKind::Ratio) return "RATIO denominator";
  return segment.IsYieldTotalLeaf(term) ? "yield total" : "SUM component";
}

/*!
 * The base point's kernel for a transmission or yield (experiment::SubPointFold): the layout of its sub-points, with
 * the free-gas Doppler broadening of the point's target effect as a linear map before the transform (SAMMY's order:
 * every term's sub-point values broadened on the common grid, the broadened values transformed, the kernel applied
 * without its own Doppler step), and FoldValues on a local vector, never on the sub-points.
 * For the backward pass of a fitted temperature, the map's derivative d/dT goes beside it, its cotangent into
 * parameter slot `temperatureSlot`.  For terms that all read the base point's sub-point grid; terms on grids of their
 * own (another compound nucleus) take the kernel of TermGridFold.h.
 */
class BaseKernel : public azure2::experiment::SubPointFold {
 public:
  /// `scatters`: a yield with scattering terms (SampleScatter.h), read from `table` (null in the backward pass, which
  /// then fails: TransformStage::scatter).
  BaseKernel(const WorkingCopy &data, Unit *base, const Config &configure, int temperatureSlot, bool scatters = false,
             const azure2::ScatterTable *table = nullptr)
      : data_(data), base_(base), configure_(configure), table_(table) {
    stage_.scatter = scatters;
    if (scatters) rowEnergy_ = RowEnergies(data, base);
    if (!Segment::HasSubPointIntegration(data, base)) return;
    stage_.subPoints = true;
    stage_.nsp = static_cast<std::size_t>(base->NumSubPoints());
    const TargetEffect *effect = data.Data().GetTargetEffect(base->GetTargetEffectNum());
    if (!effect || !effect->IsDoppler()) return;
    const bool temperature = temperatureSlot >= 0 && data.Data().DopplerParamOfEffect(base->GetTargetEffectNum()) > 0;
    // one row at the point (no kernel after the Doppler step) or one per sub-point (the kernel's grid)
    std::vector<double> energies;
    stage_.fold = effect->HasResolutionStage();
    if (!stage_.fold)
      energies.push_back(base->GetCMEnergy());
    else
      for (int j = 1; j <= base->NumSubPoints(); j++) energies.push_back(base->GetSubPoint(data, j)->GetCMEnergy());
    // rows the kernel never reads (the Doppler margins of the support) are left empty (ResolutionReadRange)
    int readFirst = 1, readLast = static_cast<int>(energies.size());
    if (stage_.fold) FoldReadRange(*base, data, configure, readFirst, readLast);
    std::vector<std::pair<int, double>> dw, dwdT;
    rowStart_.push_back(0);
    rowStartT_.push_back(0);
    for (int row = 1; row <= static_cast<int>(energies.size()); row++) {
      dw.clear();
      dwdT.clear();
      if (row >= readFirst && row <= readLast)
        FoldBroadeningWeights(*base, data, configure, energies[row - 1], dw, temperature ? &dwdT : nullptr);
      for (const auto &t : dw) {
        col_.push_back(t.first - 1);
        w_.push_back(t.second);
      }
      rowStart_.push_back(col_.size());
      for (const auto &t : dwdT) {
        colT_.push_back(t.first - 1);
        wT_.push_back(t.second);
      }
      rowStartT_.push_back(colT_.size());
    }
    stage_.premap = {energies.size(), rowStart_.data(), col_.data(), w_.data()};
    if (temperature) {
      stage_.premapDT = {energies.size(), rowStartT_.data(), colT_.data(), wT_.data()};
      stage_.dopplerParam = temperatureSlot;
    }
  }
  azure2::experiment::TransformStage stage(std::size_t) const override { return stage_; }
  double fold(std::size_t, const double *f, std::size_t n) const override {
    return FoldValues(*base_, data_, configure_, std::vector<double>(f, f + n), azure2::experiment::Broadening::kAlreadyApplied);
  }
  bool weights(std::size_t, double *c, std::size_t n) const override {
    std::vector<double> weights;
    if (!FoldWeights(*base_, data_, configure_, weights, azure2::experiment::Broadening::kAlreadyApplied) || weights.size() != n)
      return false;
    std::copy(weights.begin(), weights.end(), c);
    return true;
  }
  double scattered(std::size_t, std::size_t r, double n, double sigmaT) const override {
    if (!table_ || !table_->failure.empty() || r >= rowEnergy_.size()) return kNaN;
    const azure2::experiment::scattering::Terms y =
        azure2::experiment::scattering::ScatteredYield(table_->table, rowEnergy_[r], sigmaT, n);
    if (table_->table.y.empty() || n == table_->table.yN) return y.y1 + y.y2;
    // y was solved for another thickness (a table made before the thickness moved): solve it for this one
    azure2::experiment::scattering::Table t = table_->table;
    azure2::experiment::scattering::SolveMultiple(t, n, t.yF);
    const azure2::experiment::scattering::Terms z = azure2::experiment::scattering::ScatteredYield(t, rowEnergy_[r], sigmaT, n);
    return z.y1 + z.y2;
  }
  /// The c.m. energies of the rows F is evaluated at: the point, or its sub-points (TransformStage).
  static std::vector<double> RowEnergies(const WorkingCopy &data, Unit *base) {
    std::vector<double> e;
    const TargetEffect *effect = Segment::HasSubPointIntegration(data, base) ? data.Data().GetTargetEffect(base->GetTargetEffectNum()) : nullptr;
    if (!effect || (effect->IsDoppler() && !effect->HasResolutionStage()))
      e.push_back(base->GetCMEnergy());
    else
      for (int j = 1; j <= base->NumSubPoints(); j++) e.push_back(base->GetSubPoint(data, j)->GetCMEnergy());
    return e;
  }

 private:
  const WorkingCopy &data_;
  Unit *base_;
  const Config &configure_;
  const azure2::ScatterTable *table_;
  std::vector<double> rowEnergy_;
  azure2::experiment::TransformStage stage_;
  std::vector<std::size_t> rowStart_, rowStartT_;
  std::vector<int> col_, colT_;
  std::vector<double> w_, wT_;
};

/*!
 * The inputs of a segment's tree at one point, as the model pass and its adjoint read them: the leaf values from the
 * terms' points' records (the E1 / E2 part where the leaf says so), the frame factors, the abundances and thickness at
 * the point, and for a transmission or yield its terms' sub-point values and the base point's kernel.  On the stack
 * up to 16 leaves, factors and parameters (nothing allocated on the plain, SUM, RATIO and sample paths).  Every term
 * point must exist (ComposeModelValue checks).  One parameter slot more than the tree's is kept for the cotangent of a
 * fitted Doppler temperature.
 */
struct PointInputs {
  PointInputs(WorkingCopy &data, const Segment &segment, const Prediction &p, int pointIndex, const CompoundSystem *compound,
              const Config &configure, const azure2::Results &results, const azure2::ScatterTable *scatterTable = nullptr)
      : nl(p.leaves.size()), nf(p.factors.size()), np(p.params.size()), point(nl), leafValue(nl), factorValue(nf),
        paramValue(np + 1), leafArray(nl), factorArray(nf) {
    Unit *basePoint = segment.GetPoint(data, pointIndex + 1);
    for (std::size_t k = 0; k < nl; k++) {
      point[k] = TermPoint(data, segment, p.leaves[k].term, pointIndex);
      const LeafPart part = p.leaves[k].part;
      leafValue[k] = part == LeafPart::Reference
                         ? azure2::ReferenceTableValue(data, point[k], segment.GetReaction().reference, configure)
                     : azure2::experiment::IsCoulombReference(part)
                         ? azure2::CoulombReferenceValue(data, point[k], part, compound, configure)
                         : LeafValue(point[k], point[k], 0, part, results);
      leafArray[k] = {&leafValue[k], 1};
    }
    for (std::size_t f = 0; f < nf; f++) {
      const FactorRef &r = p.factors[f];
      Unit *termPoint = TermPoint(data, segment, r.term, pointIndex);
      switch (r.kind) {
        case FactorRef::Kind::TermFrame:
          factorValue[f] = basePoint && termPoint ? Segment::TermFrameFactor(data.State(segment), r.term, pointIndex) : 1.0;
          break;
        case FactorRef::Kind::RatioFrame: factorValue[f] = segment.RatioTermFrameFactor(r.term, termPoint, compound); break;
        case FactorRef::Kind::SFactor:
          factorValue[f] = azure2::SFactorConversionValue(termPoint, compound, r.shape_perMeV);
          break;
        case FactorRef::Kind::Legendre:
          factorValue[f] = azure2::experiment::LegendreExpansionFactor(r.legendre, termPoint->GetCoefficientOrder());
          break;
      }
      factorArray[f] = {&factorValue[f], 1};
    }
    for (std::size_t q = 0; q < np; q++) {
      const ParamRef &r = p.params[q];
      paramValue[q] = (r.kind == ParamRef::Kind::Abundance) ? data.Abundance(segment.GetNaturalSample(), r.nucleus)
                      : (r.kind == ParamRef::Kind::ThicknessSpread) ? data.State(segment).spread
                                                                    : segment.GetSampleThickness(data.State(segment));
    }
    paramValue[np] = 0.0;
    in.leaves = {leafArray.data(), nl};
    in.factors = {factorArray.data(), nf};
    in.params = paramValue.data();
    if (p.tree.Transforms().empty()) return;
    // terms on sub-point grids of their own (a sample of several compound nuclei): a map per leaf (TermGridFold.h)
    if (Segment::HasSubPointIntegration(data, basePoint))
      kernel = azure2::MakeTermGridFold(data, basePoint, point.data(), nl, configure, static_cast<int>(np));
    // the scattering terms are built on the base point's grid only: not with terms on grids of their own
    scatterOnTermGrids = kernel && azure2::Scatters(segment);
    if (!kernel || scatterOnTermGrids)
      kernel = std::make_unique<BaseKernel>(data, basePoint, configure, static_cast<int>(np), azure2::Scatters(segment),
                                            scatterTable);
    folds[0] = kernel.get();
    in.folds = {folds, 1};
    if (!Segment::HasSubPointIntegration(data, basePoint)) return;
    for (std::size_t k = 0; k < nl; k++) {
      subOffsets.push_back(subValues.size());
      for (int j = 1; j <= point[k]->NumSubPoints(); j++)
        subValues.push_back(LeafValue(point[k]->GetSubPoint(data, j), point[k], j, p.leaves[k].part, results));
      subOffsets.push_back(subValues.size());
    }
    for (std::size_t k = 0; k < nl; k++) subArray.push_back({subValues.data(), &subOffsets[2 * k]});
    in.subLeaves = subArray;
  }

  std::size_t nl, nf, np;
  LocalArray<Unit *, 16> point;
  LocalArray<double, 16> leafValue, factorValue, paramValue;
  LocalArray<azure2::experiment::PointArray, 16> leafArray, factorArray;
  std::vector<double> subValues;
  std::vector<std::size_t> subOffsets;
  std::vector<azure2::experiment::SubPointArray> subArray;
  std::unique_ptr<azure2::experiment::SubPointFold> kernel;
  const azure2::experiment::SubPointFold *folds[1] = {nullptr};
  bool scatterOnTermGrids = false;
  azure2::experiment::Inputs in;
};

const Prediction &PredictionOf(const Segment &segment) {
  const Prediction *p = segment.GetPrediction();
  if (!p) throw std::logic_error("EvaluateModelPoint: segment " + std::to_string(segment.GetSegmentKey()) +
                                 " has no model expression (WorkingCopy::BuildPredictions)");
  return *p;
}

/*!
 * The model value of a segment at a point: its expression tree (Predictions.h) evaluated on its terms' values
 * (PointInputs).  The per-nucleus terms of a sample segment go into the base point's leaf record (the decomposition
 * output).
 */
double ComposeModelValue(WorkingCopy &data, const Segment &segment, int pointIndex, const CompoundSystem *compound, const LevelState &state, const Config &configure,
                         azure2::Results &results, azure2::LeafValues leaves, std::shared_ptr<const azure2::ScatterTable> table) {
  const Prediction &p = PredictionOf(segment);
  Unit *basePoint = segment.GetPoint(data, pointIndex + 1);
  if (!table && azure2::Scatters(segment)) {
    const std::vector<double> rows = BaseKernel::RowEnergies(data, basePoint);
    table = azure2::ScatterTableFor(data, segment, compound, state, configure, results,
                                    *std::min_element(rows.begin(), rows.end()), *std::max_element(rows.begin(), rows.end()));
  }
  if (table && !table->failure.empty() && configure.FirstTime("scatter table " + std::to_string(segment.GetSegmentKey()))) {
#pragma omp critical(azure_failed_point)
    configure.outStream << "WARNING: the scattering terms of segment " << segment.GetSegmentKey()
                        << " could not be calculated (" << table->failure << "): its model values are NaN." << std::endl;
  }
  // The terms' points, calculated here when the leaves are not in yet (in term order, the base first).
  for (const azure2::experiment::LeafSelector &leaf : p.leaves) {
    Unit *termPoint = TermPoint(data, segment, leaf.term, pointIndex);
    if (!termPoint) return FailedSample(segment, basePoint, compound, results);  // a leaf has a point at every row
    if (azure2::experiment::IsReferenceLeaf(leaf.part)) continue;  // not the R-matrix's: nothing to calculate
    if (leaves == azure2::LeafValues::Calculate &&
        !CalculatePoint(data, termPoint, TermRole(p, segment, leaf.term), compound, state, configure, results))
      return FailedSample(segment, basePoint, compound, results);
  }
  PointInputs inputs(data, segment, p, pointIndex, compound, configure, results, table.get());
  if (inputs.scatterOnTermGrids) {
    if (configure.FirstTime("scatter term grids " + std::to_string(segment.GetSegmentKey()))) {
#pragma omp critical(azure_failed_point)
      configure.outStream << "WARNING: segment " << segment.GetSegmentKey()
                          << " asks for scattering terms on a sample of several compound nuclei with sub-point grids of"
                             " their own: not supported, its model values are NaN." << std::endl;
    }
    return FailedSample(segment, basePoint, compound, results);
  }
  azure2::experiment::Workspace ws;
  double m;
  if (segment.IsNatural()) {
    std::vector<double> naturalTerms(compound->NumNuclei(), 0.0);
    m = p.tree.Value(inputs.in, 0, ws, naturalTerms.data());
    basePoint->SetNaturalTerms(results, naturalTerms);
  } else {
    m = p.tree.Value(inputs.in, 0, ws);
  }
  if (p.kind == azure2::experiment::TreeKind::Ratio && inputs.leafValue[1] == 0.0) {
    // No ratio exists (e.g. the denominator's exit channel is closed at this energy): NaN and a warning, once.
    // Before 2026-11-01 the point was 0, which a fit compared with the datum as if it were a calculated ratio.
    if (configure.FirstTime("ratio denominator 0")) {
#pragma omp critical(azure_failed_point)
      configure.outStream << "WARNING: the RATIO denominator of segment " << basePoint->GetSegmentKey()
                          << " is 0 at E_lab " << basePoint->GetLabEnergy() << " MeV, angle "
                          << basePoint->GetLabAngle() << " deg: the ratio is NaN there (further zero"
                          << " denominators are not reported)." << std::endl;
    }
  }
  return m;
}

}  // namespace

namespace azure2 {

double EvaluateModelPoint(WorkingCopy &data, const Segment &segment, int pointIndex, const CompoundSystem *compound, const LevelState &state, const Config &config,
                          Results &results, LeafValues leaves) {
  Unit *point = (pointIndex >= 0 && pointIndex < segment.NumPoints()) ? segment.GetPoint(data, pointIndex + 1) : nullptr;
  if (!point) throw std::logic_error("EvaluateModelPoint: segment " + std::to_string(segment.GetSegmentKey()) +
                                     " has no point " + std::to_string(pointIndex));
  const double m = ComposeModelValue(data, segment, pointIndex, compound, state, config, results, leaves, nullptr);
  point->SetModelValue(results, m);
  point->CopyAngularDistsToModel(results);
  return m;
}

void EvaluateModelSegment(WorkingCopy &data, const Segment &segment, const CompoundSystem *compound, const LevelState &state, const Config &config, Results &results,
                          LeafValues leaves) {
  const int n = segment.NumPoints();
  // A yield with scattering terms: one table for every point (the pass's, or one made here for the segment's rows).
  std::shared_ptr<const ScatterTable> table;
  if (Scatters(segment) && n > 0) {
    double lo = HUGE_VAL, hi = -HUGE_VAL;
    for (int pid = 1; pid <= n; pid++)
      if (Unit *base = segment.GetPoint(data, pid))
        for (double e : BaseKernel::RowEnergies(data, base)) lo = std::min(lo, e), hi = std::max(hi, e);
    table = ScatterTableFor(data, segment, compound, state, config, results, lo, hi);
  }
  if (table) {
    // serial: every point reads the one table
    for (int pid = 0; pid < n; pid++) {
      Unit *point = segment.GetPoint(data, pid + 1);
      if (!point) throw std::logic_error("EvaluateModelSegment: segment " + std::to_string(segment.GetSegmentKey()) +
                                         " has no point " + std::to_string(pid));
      const double m = ComposeModelValue(data, segment, pid, compound, state, config, results, leaves, table);
      point->SetModelValue(results, m);
      point->CopyAngularDistsToModel(results);
    }
    return;
  }
  bool every = leaves == LeafValues::Ready;
  for (int pid = 0; pid < n && every; pid++) every = segment.GetPoint(data, pid + 1) != nullptr;
  if (every) {
    // The records are in: composing a point reads them and writes the point's own values, so the points go in
    // parallel, as in the gradient's pass (GradEnergyTasks.cpp).  What a point costs here is its kernel: for a sample
    // of several compound nuclei the Doppler rows of every nucleus on the common energies (TermGridFold.h), which on
    // one thread took far longer than the R-matrix calculation of the points (238U with three impurities).
#pragma omp parallel for schedule(dynamic, 16)
    for (int pid = 0; pid < n; pid++) {
      const azure2::support::ExtendedPrecisionScope fpPrecision;
      EvaluateModelPoint(data, segment, pid, compound, state, config, results, leaves);
    }
    return;
  }
  for (int pid = 0; pid < n; pid++) EvaluateModelPoint(data, segment, pid, compound, state, config, results, leaves);
}

void EvaluateModel(WorkingCopy &data, const CompoundSystem *compound, const LevelState &state, const Config &config, Results &results, LeafValues leaves) {
  for (int i = 1; i <= data.Data().NumSegments(); i++)
    EvaluateModelSegment(data, *data.Data().GetSegment(i), compound, state, config, results, leaves);
}

bool ModelPointBackward(WorkingCopy &data, const Segment &segment, int pointIndex, const CompoundSystem *compound, const LevelState &state, const Config &config,
                        const Results &results, double g, ModelCotangents &out) {
  const Prediction &p = PredictionOf(segment);
  for (const experiment::LeafSelector &leaf : p.leaves)
    if (!TermPoint(data, segment, leaf.term, pointIndex)) return false;
  PointInputs inputs(data, segment, p, pointIndex, compound, config, results);
  const std::size_t nl = inputs.nl, np = inputs.np;
  out.leaves.assign(nl, ModelCotangents::Leaf());
  out.params.assign(np + 1, 0.0);
  out.subPoints = !inputs.subArray.empty();
  const azure2::experiment::TransformStage stage = out.subPoints ? inputs.kernel->stage(0) : azure2::experiment::TransformStage{};
  out.dopplerOrder = stage.premap.rowStart != nullptr || stage.leafMaps != nullptr;
  out.refs = &p.params;
  // the sub-point cotangents laid out as the inputs' sub-point values (one run per leaf), then handed out per leaf
  std::vector<double> subCotangents(inputs.subValues.size(), 0.0);
  LocalArray<double *, 16> leafCot(nl), subCot(nl);
  for (std::size_t k = 0; k < nl; k++) {
    ModelCotangents::Leaf &l = out.leaves[k];
    l.point = inputs.point[k];
    l.xsComponent = static_cast<int>(p.leaves[k].part);
    leafCot[k] = &l.cotangent;
    subCot[k] = out.subPoints ? subCotangents.data() : nullptr;
  }
  experiment::Cotangents cot;
  cot.leaves = {leafCot.data(), nl};
  cot.subLeaves = {subCot.data(), nl};
  cot.params = out.params.data();
  experiment::Workspace ws;
  const bool ok = p.tree.Backward(inputs.in, 1, &g, cot, ws);
  if (out.subPoints)
    for (std::size_t k = 0; k < nl; k++)
      out.leaves[k].sub.assign(subCotangents.begin() + static_cast<std::ptrdiff_t>(inputs.subOffsets[2 * k]),
                               subCotangents.begin() + static_cast<std::ptrdiff_t>(inputs.subOffsets[2 * k + 1]));
  // A Coulomb or table reference leaf depends on no parameter the caller back-propagates (its energy shift is
  // differentiated by finite differences, as every leaf's): it leaves the list, whose entries go through the R-matrix
  // adjoint.
  for (std::size_t k = nl; k-- > 0;)
    if (experiment::IsReferenceLeaf(p.leaves[k].part))
      out.leaves.erase(out.leaves.begin() + static_cast<std::ptrdiff_t>(k));
  return ok;
}

Residual PointResidual(const WorkingCopy &data, const Segment &segment, int i, const Results &results, double norm) {
  return DataResidual(segment.GetPoints(data)[i].GetModelValue(results), Segment::Jacobian(data.State(segment), 0, i),
                      segment.LabValue(i), segment.FitError(data.State(segment), i), norm);
}

double ModelInDataFrame(const WorkingCopy &data, const Segment &segment, int i, double model) {
  return model / Segment::Jacobian(data.State(segment), 0, i);
}

void AppendInDataFrame(const WorkingCopy &data, const Segment &segment, int i, double f, const double *columns,
                       int nCols, std::vector<double> &modelOut, std::vector<double> &columnsOut) {
  modelOut.push_back(ModelInDataFrame(data, segment, i, f));
  for (int c = 0; c < nCols; c++) columnsOut.push_back(ModelInDataFrame(data, segment, i, columns[c]));
}

}  // namespace azure2

void Unit::NoModelRecord(const azure2::Results &r) const {
  throw std::logic_error(
      "Unit: a model value was read or written on a point without a model record in the buffer it was given "
      "(segment " + std::to_string(segment_key_) + ", E_lab " + std::to_string(values_.lab_energy) + " MeV, offset " +
      (model_slot_ == kNoRecord ? std::string("none") : std::to_string(model_slot_)) + ", " +
      std::to_string(r.model.size()) + " model values): only the points of a data set's own segments have one "
      "(WorkingCopy::LayoutResults), and WorkingCopy::BeginEvaluation sizes the buffer");
}
