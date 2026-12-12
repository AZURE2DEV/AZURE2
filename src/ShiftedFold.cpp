// Folded data with an energy shift on the fixed nodes of the shared mesh (include/ShiftedFold.h).
#include "ShiftedFold.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "CalculationPlan.h"
#include "Config.h"
#include "DiagonalPriors.h"
#include "Segment.h"
#include "ModelPass.h"
#include "SegmentState.h"
#include "TargetEffect.h"
#include "azure2/experiment/Frames.h"
#include "WorkingCopy.h"
#include "azure2/support/FloatingPointPrecision.h"
#ifdef _OPENMP
#include <omp.h>
#endif

namespace azure2 {

namespace {
/// A move of the support beyond the planned nodes smaller than this (MeV) is rounding of the sums that place them.
constexpr double kNodeRounding = 1.0e-9;
/// The reach in prior widths (question 1).
constexpr double kReachWidths = 3.0;
/// The halvings of a shift column's difference step before the column is left to the caller's path (question 5):
/// 40 take 1e-6 MeV to 1e-18 MeV.
constexpr int kStepHalvings = 40;

/// The part of a segment's state TotalEnergyShift reads, copied.
SegmentState ShiftPart(const SegmentState &state) {
  SegmentState s;
  s.energyShift = state.energyShift;
  s.energyShiftSqrt = state.energyShiftSqrt;
  s.shiftFn = state.shiftFn;
  s.shiftFnValues = state.shiftFnValues;
  return s;
}
}  // namespace

bool HasEnergyShift(const Segment &segment) {
  return segment.IsVaryEnergyShift() || segment.StartEnergyShift() != 0.0 || segment.GetShiftLeaderPos() >= 0 ||
         segment.HasShiftFn() || segment.IsVaryEnergyShiftSqrt() || segment.StartEnergyShiftSqrt() != 0.0;
}

double PointShift(const Segment &segment, const SegmentState &state, double labEnergy, const Unit::SubGridSpec &spec) {
  const double shift = segment.TotalEnergyShift(state, labEnergy);
  if (!(spec.relMass1 > 0.0)) return spec.stoppingConversion * shift;
  auto cm = [&](double e) {
    return spec.relDecay ? azure2::experiment::CMFromDecay(spec.relMass1, spec.relMass2, e)
                         : azure2::experiment::CMFromLab(spec.relMass1, spec.relMass2, e);
  };
  return cm(labEnergy + shift) - cm(labEnergy);
}

double ShiftReach(const std::vector<Segment> &segments, const Segment &segment, const SegmentState &start, double labEnergy,
                  const Unit::SubGridSpec &spec, double supportWidth) {
  const Segment &constant = segment.GetShiftLeaderPos() >= 0 ? segments[(size_t)segment.GetShiftLeaderPos()] : segment;
  const Segment &function = (segment.HasShiftFn() && segment.GetShiftFnSourcePos() >= 0)
                                ? segments[(size_t)segment.GetShiftFnSourcePos()]
                                : segment;
  const double at = PointShift(segment, start, labEnergy, spec);
  double sum = 0.0;
  // The move of the point's c.m. shift when one parameter moves by its prior width; the support's width without one.
  auto add = [&](double width, void (*apply)(const Segment &, SegmentState &, int, double), int j) {
    if (width == 0.0) {
      sum += supportWidth;
      return;
    }
    SegmentState s = ShiftPart(start);
    apply(segment, s, j, width);
    sum += std::fabs(PointShift(segment, s, labEnergy, spec) - at);
  };
  if (constant.IsVaryEnergyShift())
    add(constant.GetEnergyShiftError(), [](const Segment &, SegmentState &s, int, double w) { s.energyShift += w; }, 0);
  if (segment.IsVaryEnergyShiftSqrt())
    add(segment.GetEnergyShiftSqrtError(), [](const Segment &, SegmentState &s, int, double w) { s.energyShiftSqrt += w; }, 0);
  if (segment.HasShiftFn())
    for (int j = 0; j < segment.NumShiftFnParams() && j < (int)start.shiftFnValues.size(); j++)
      if (function.IsVaryShiftFn(j))
        add(j < (int)function.GetShiftFnErrors().size() ? function.GetShiftFnErrors()[(size_t)j] : 0.0,
            [](const Segment &seg, SegmentState &s, int k, double w) { seg.SetShiftFnValue(s, k, s.shiftFnValues[(size_t)k] + w); },
            j);
  return kReachWidths * sum;
}

double ShiftCentre(double delta, double startDelta, double reach) {
  if (!(reach > 0.0)) return delta;
  return startDelta + 2.0 * reach * std::round((delta - startDelta) / (2.0 * reach));
}

double SupportThicknessChange(const Unit &point, const Unit::SubGridSpec &spec, const TargetEffect &effect,
                              const Config &configure, double delta) {
  if (!spec.targetIntegration || delta == 0.0) return 0.0;
  const double f = spec.stoppingConversion;
  return effect.SupportThickness(point.GetOriginalEnergy() + delta / f, spec.centreEnergy + delta, f, configure) -
         spec.supportThickness;
}

SupportChange SupportChangeAt(const Unit &point, const Unit::SubGridSpec &spec, double udrMass, const TargetEffect &effect,
                              const Config &configure, double delta) {
  if (delta == 0.0) return SupportChange();
  if (!effect.SupportFollowsEnergy()) return {SupportThicknessChange(point, spec, effect, configure, delta), 0.0};
  double low = 0.0, high = 0.0;
  SupportAtEnergy(point, spec, udrMass, effect, configure, point.GetOriginalEnergy() + delta / spec.stoppingConversion,
                  spec.centreEnergy + delta, delta, low, high);
  return {spec.endEnergy + delta - low, high - (spec.startEnergy + delta)};
}

void SupportAtEnergy(const Unit &point, const Unit::SubGridSpec &spec, double udrMass, const TargetEffect &effect,
                     const Config &configure, double labEnergy, double cmEnergy, double delta, double &low, double &high) {
  // The SupportPoint of the set-up (WorkingCopy::SetUpTargetEffects) at this energy.
  const double f = spec.stoppingConversion;
  azure2::experiment::SupportPoint support;
  support.energy = cmEnergy;
  support.labEnergy = labEnergy;
  support.cmFactor = f;
  support.z1 = point.GetBeamCharge();
  support.z2 = point.GetTargetCharge();
  support.targetThickness = effect.IsTargetIntegration() ? effect.SupportThickness(labEnergy, cmEnergy, f, configure) : 0.0;
  support.minimumEnergy = spec.floorEnergy;
  support.thm = spec.thm;
  // the reconstructed-energy window moves with the shift, as the beam profile's fold moves it (KernelBeamProfile.cpp)
  support.binLow = point.GetBinLowCM() + delta;
  support.binHigh = point.GetBinHighCM() + delta;
  std::shared_ptr<const azure2::experiment::UdrKernel> udr;
  if (effect.IsUdr()) {
    std::string refusal;
    udr = effect.BuildUdrKernel(labEnergy, udrMass, refusal);
    if (!udr)
      throw std::runtime_error("the UDR kernel of segment " + std::to_string(point.GetSegmentKey()) + " at the shifted E_lab " +
                               std::to_string(labEnergy) + " MeV: " + refusal);
    support.udr = udr.get();
    support.udrMass = udrMass;
  }
  azure2::experiment::EffectSupport(effect.Kernels(), effect.KernelParametersFor(configure), support, high, low);
}

MeshSupport PlannedShiftSupport(const MeshSupport &nominal, const Unit::SubGridSpec &spec, double centre,
                                const std::function<SupportChange(double)> &change) {
  // The low edge a_i + Delta - dL(Delta) over the reach |Delta - c_i| <= R_i lies above a_i + c_i - R_i - G (question 1):
  // G the largest dL of the three samples c_i - R_i, c_i, c_i + R_i plus their spread; dL is the target's thickness
  // change, or for a kernel whose support follows the energy the drop of its low edge.  The high edge b_i + Delta +
  // dH(Delta) lies below b_i + c_i + R_i + H, H bound in the same way (0 for a kernel that is a translation above).
  // the reach of a fit's shift and, with x errors, the outer nodes of a refresh (Unit::SubGridSpec::probeReach)
  const double R = spec.shiftReach + spec.probeReach;
  const SupportChange at = change(centre);
  double largestLow = at.low, smallestLow = at.low, largestHigh = at.high, smallestHigh = at.high;
  if (R > 0.0)
    for (double d : {centre - R, centre + R}) {
      const SupportChange t = change(d);
      largestLow = std::max(largestLow, t.low);
      smallestLow = std::min(smallestLow, t.low);
      largestHigh = std::max(largestHigh, t.high);
      smallestHigh = std::min(smallestHigh, t.high);
    }
  const double growth = largestLow + (largestLow - smallestLow);
  const double growthHigh = largestHigh + (largestHigh - smallestHigh);
  MeshSupport s = nominal;
  s.low = nominal.low + centre - R - growth;
  s.high = nominal.high + centre + R + growthHigh;
  const double floor = spec.floorEnergy + spec.frameShift;
  if (s.low <= floor) {
    s.low = floor;
    s.lowHard = true;
  }
  return s;
}

bool IsShiftedOnMesh(const Unit &point, const WorkingCopy &data) {
  const Unit::SubGridSpec &spec = data.Data().GridSpecOf(point);
  return spec.mesh >= 0 && (spec.shifted || data.MeshCentre(spec) != 0.0);
}

namespace {
/// The moved support of a shifted point (r.delta, r.low, r.high, clipped to its planned nodes within rounding); the
/// edge ("upper", "lower") that leaves the planned nodes by more than that, nullptr when none does.
const char *MovedSupport(const Unit &point, const WorkingCopy &data, ShiftedNodes &r) {
  const Unit::SubGridSpec &spec = data.Data().GridSpecOf(point);
  r.delta = point.GetCMEnergy() - spec.centreEnergy;
  r.high = spec.startEnergy + r.delta + point.SupportHighChange();
  r.low = std::max(spec.endEnergy + r.delta - point.SupportLowChange(), spec.floorEnergy);
  const int n = point.NumSubPoints();
  if (n == 0) return nullptr;
  const double top = point.GetSubPoint(data, 1)->GetCMEnergy(), bottom = point.GetSubPoint(data, n)->GetCMEnergy();
  if (n == 1) {
    // A single planned node, the exact upper edge of a planned support narrower than MeshZeroWidth(): the fold is the
    // thin limit at the node whatever the shift (header, "A support narrower than ...").  The moved support lies inside
    // the planned one, so at most MeshZeroWidth() below the node.
    if (r.high - top > kNodeRounding) return "upper";
    return top - r.low > MeshZeroWidth() + kNodeRounding ? "lower" : nullptr;
  }
  if (r.high - top > kNodeRounding) return "upper";
  if (bottom - r.low > kNodeRounding) return "lower";
  r.high = std::min(r.high, top);
  r.low = std::max(r.low, bottom);
  return nullptr;
}
}  // namespace

ShiftedNodes ShiftedFoldNodes(const Unit &point, const WorkingCopy &data) {
  ShiftedNodes r;
  const int n = point.NumSubPoints();
  auto energy = [&](int j) { return point.GetSubPoint(data, j)->GetCMEnergy(); };  // j = 1 .. n, descending
  if (const char *edge = MovedSupport(point, data, r))
    throw std::logic_error(std::string("shifted fold: the ") + edge + " edge of the moved support of segment " +
                           std::to_string(point.GetSegmentKey()) + " at E_cm " +
                           std::to_string(edge[0] == 'u' ? r.high : r.low) + " MeV is outside the point's planned nodes [" +
                           std::to_string(energy(n)) + ", " + std::to_string(energy(1)) + "] (ShiftedFold.h, question 2)");
  if (n == 0) return r;
  if (n == 1) {
    r.count = 1;
    return r;
  }
  int first = 1, last = n;
  while (first < n && energy(first + 1) >= r.high) first++;
  while (last > first && energy(last - 1) <= r.low) last--;
  if (last == first && n >= 2) (last < n) ? last++ : first--;  // at least two nodes: a kernel needs an interval
  r.first = first - 1;
  r.count = last - first + 1;
  return r;
}

bool ShiftedSupportsInside(const WorkingCopy &data, const std::vector<const Segment *> &segments) {
  ShiftedNodes r;
  for (const Segment *segment : segments)
    for (int t = 0; t < segment->NumTerms(); t++)
      for (const Unit &point : segment->TermPoints(data, t))
        if (IsShiftedOnMesh(point, data) && MovedSupport(point, data, r)) return false;
  return true;
}

double InsideShiftStep(const WorkingCopy &data, const std::vector<int> &segmentNumbers, double x0, double h,
                       const std::function<void(double)> &move) {
  std::vector<const Segment *> segments;
  for (int s : segmentNumbers) segments.push_back(data.Data().GetSegment(s));
  double step = 0.0;
  for (int k = 0; k < kStepHalvings && step == 0.0; k++, h *= 0.5) {
    move(x0 + h);
    if (!ShiftedSupportsInside(data, segments)) continue;
    move(x0 - h);
    if (ShiftedSupportsInside(data, segments)) step = h;
  }
  move(x0);
  return step;
}

void MoveKernelsToShift(Unit &point, const WorkingCopy &data, const Config &configure) {
  const Unit::SubGridSpec &spec = data.Data().GridSpecOf(point);
  if (!spec.valid) return;
  const TargetEffect &effect = *data.Data().GetTargetEffect(point.GetTargetEffectNum());
  const double f = spec.stoppingConversion, lab = point.GetLabEnergy(), cm = point.GetCMEnergy();
  double low = 0.0, high = 0.0;
  if (spec.targetIntegration) {
    const TargetEffectValues &values = data.EffectValues(point.GetTargetEffectNum());
    // the lab energy a fitted density or stopping scale recomputes the thickness at (WorkingCopy::FillDensitiesFromParams,
    // FollowStoppingScales)
    point.SetTargetLabEnergy(lab);
    point.SetTargetThickness(effect.KernelThickness(lab, cm, f, configure, values.density, values.stoppingScale));
    low = cm == spec.centreEnergy ? 0.0 : effect.SupportThickness(lab, cm, f, configure) - spec.supportThickness;
  }
  // A kernel whose support is not a translation (a sigma(E), a beam profile, a UDR table, a Doppler window): the
  // support the set-up lays out at the true energy (SupportChangeAt).
  if (effect.SupportFollowsEnergy() && cm != spec.centreEnergy) {
    const DataSet::PointSetUp *setUp = data.Data().SetUpOf(point);
    const double delta = cm - spec.centreEnergy;
    double supportLow = 0.0, supportHigh = 0.0;
    SupportAtEnergy(point, spec, setUp ? setUp->udrMass : 0.0, effect, configure, lab, cm, delta, supportLow, supportHigh);
    low = spec.endEnergy + delta - supportLow;
    high = supportHigh - (spec.startEnergy + delta);
  }
  point.SetSupportChange(low, high);
}

bool FoldOnlyShift(const WorkingCopy &data, const Segment &segment) {
  if (!segment.IsTargetEffect()) return false;
  // The node values do not depend on the shift; neither does the row set of a point given at a lab angle (its c.m.
  // angle at a node is a function of the node's energy and the lab angle, RowSet.h), only the point's own Jacobian.
  for (int t = 0; t < segment.NumTerms(); t++)
    for (const Unit &point : segment.TermPoints(data, t))
      if (!IsShiftedOnMesh(point, data) || !HasSubPointFold(data, point)) return false;
  return true;
}

bool RefoldShiftedSegments(WorkingCopy &data, const std::vector<const Segment *> &segments, const Config &configure,
                           Results &results) {
  for (const Segment *segment : segments)
    if (!FoldOnlyShift(data, *segment)) return false;
  // Each fold writes its own point's records and reads the nodes (as the folds of the point pass, EnergyPass.cpp):
  // one team over the points, none inside a caller's parallel region.  A fold that throws is rethrown after the loop.
  std::vector<Unit *> points;
  for (const Segment *segment : segments)
    for (int t = 0; t < segment->NumTerms(); t++)
      for (Unit &point : segment->TermPoints(data, t)) points.push_back(&point);
#ifdef _OPENMP
  const bool ownTeam = !omp_in_parallel() && points.size() > 1;
#else
  const bool ownTeam = false;
#endif
  (void)ownTeam;
  std::string failure;
#pragma omp parallel for schedule(dynamic, 1) if (ownTeam)
  for (int k = 0; k < (int)points.size(); k++) {
    const azure2::support::ExtendedPrecisionScope fpPrecision;
    try {
      points[k]->FoldSubPoints(data, configure, results);
    } catch (const std::exception &e) {
#pragma omp critical(azure_refold_failure)
      if (failure.empty()) failure = e.what();
    }
  }
  if (!failure.empty()) throw std::runtime_error(failure);
  return true;
}

double SegmentLocalChi2(const Segment &segment, const CompoundSystem *compound, const LevelState &state, const Config &config, WorkingCopy &data,
                        Results &results, double norm, bool withShiftPriors) {
  double chi = 0.0;
  const bool refolded = RefoldShiftedSegments(data, {&segment}, config, results);
  for (int pid = 0; pid < segment.NumPoints(); pid++) {
    EvaluateModelPoint(data, segment, pid, compound, state, config, results,
                       refolded ? LeafValues::Ready : LeafValues::Calculate);
    chi += PointResidual(data, segment, pid, results, norm).Chi2();
  }
  if (!withShiftPriors) return chi;
  // The segment's energy-shift priors, as the objective adds them (AppendShiftPriors).
  DiagonalPriors priors;
  AppendShiftPriors(data, segment.Pos() + 1, nullptr, priors);
  AddPriorsChi2(priors, chi);
  return chi;
}

std::vector<double> HeldNorms(WorkingCopy &data, const std::vector<int> &segments, const CompoundSystem *compound, const LevelState &state, const Config &config,
                              Results &results) {
  std::vector<double> norms;
  for (int s : segments) {
    const Segment &segment = *data.Data().GetSegment(s);
    double norm = data.State(segment).norm;
    if (segment.IsProfiledNorm()) {
      SegmentLocalChi2(segment, compound, state, config, data, results, norm);  // the models at the present shift
      segment.ProfileNormChiSquared(data, results, norm);
    }
    norms.push_back(norm);
  }
  return norms;
}

}  // namespace azure2
