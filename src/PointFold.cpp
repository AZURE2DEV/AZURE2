// The apparatus fold of a point (include/PointFold.h): what the kernels read is gathered from the point, its
// sub-points and the working copy, and the effect's kernels are called once.  The kernels themselves are in
// experiment/ (Kernels.h); nothing here depends on which kernel the effect has.
#include "PointFold.h"

#include <chrono>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>

#include "CalculationPlan.h"
#include "Config.h"
#include "DataSet.h"
#include "Results.h"
#include "RunScratch.h"
#include "RunDiagnostics.h"
#include "ShiftedFold.h"
#include "TargetEffect.h"
#include "Unit.h"
#include "WorkingCopy.h"

using azure2::experiment::Broadening;
using azure2::experiment::LinearForm;

namespace {

/// One point's view for its kernels: the effect's parameters, the point, and its sub-points as nodes: all of them,
/// or for a point with an energy shift on the shared mesh those of its slots [first, first + nodes.n) that enclose
/// its moved support (ShiftedFold.h).  The stopping at a node is the node's own; the point's target thickness and moved
/// support are at its true (shifted) energy.
struct PointKernelInput {
  const TargetEffect *effect;
  azure2::experiment::KernelParameters parameters;
  azure2::experiment::KernelPoint point;
  std::vector<double> energy, stopping;
  azure2::experiment::KernelNodes nodes;
  int first = 0;
  /// A shifted point's UDR kernel, read from the effect's table at its true energy (the set-up's is the nominal one's).
  std::shared_ptr<const azure2::experiment::UdrKernel> shiftedUdr;

  PointKernelInput(const Unit &unit, const WorkingCopy &data, const Config &configure)
      : effect(data.Data().GetTargetEffect(unit.GetTargetEffectNum())), parameters(effect->KernelParametersFor(configure)) {
    const TargetEffectValues &values = data.EffectValues(unit.GetTargetEffectNum());
    if (!values.kernelValues.empty()) parameters.values = values.kernelValues.data();  // a fitted kernel parameter's value
    if (effect->IsDoppler() && configure.scratch) parameters.dopplerMemo = &configure.scratch->doppler;
    const azure2::experiment::Kernel *resolution = effect->Kernels().resolution;
    const bool target = resolution && resolution->usesTarget;
    point.energy = unit.GetCMEnergy();
    point.labEnergy = unit.GetLabEnergy();
    point.nominalLabEnergy = unit.GetOriginalEnergy();
    point.cmFactor = unit.GetCMFactor();
    point.z1 = unit.GetBeamCharge();
    point.z2 = unit.GetTargetCharge();
    point.targetThickness = target ? unit.GetTargetThickness() : 0.0;
    point.density = values.density;
    point.binLow = unit.GetBinLowCM();
    point.binHigh = unit.GetBinHighCM();
    point.photoQ = unit.GetPhotoQ();
    point.photoMass = unit.GetPhotoCompoundMass();
    if (const DataSet::PointSetUp *setUp = data.Data().SetUpOf(unit)) {
      point.udr = setUp->udr.get();
      point.udrMass = setUp->udrMass;
    }
    point.temperature = values.dopplerTemperature;
    const Unit::SubGridSpec &grid = data.Data().GridSpecOf(unit);
    const bool shifted = azure2::IsShiftedOnMesh(unit, data);
    // The rule of ShiftedFold.h: a UDR kernel is the effect's table read at the point's true energy.
    if (shifted && point.udr && unit.GetLabEnergy() != unit.GetOriginalEnergy()) {
      std::string refusal;
      shiftedUdr = effect->BuildUdrKernel(unit.GetLabEnergy(), point.udrMass, refusal);
      if (!shiftedUdr)
        throw std::runtime_error("the UDR kernel of segment " + std::to_string(unit.GetSegmentKey()) +
                                 " at the shifted E_lab " + std::to_string(unit.GetLabEnergy()) + " MeV: " + refusal);
      point.udr = shiftedUdr.get();
    }
    const azure2::ShiftedNodes moved = shifted ? azure2::ShiftedFoldNodes(unit, data) : azure2::ShiftedNodes();
    first = shifted ? moved.first : 0;
    const int n = shifted ? moved.count : unit.NumSubPoints();
    energy.resize(n > 0 ? n : 0);
    for (int j = 1; j <= n; j++) energy[j - 1] = unit.GetSubPoint(data, first + j)->GetCMEnergy();
    if (target) {
      stopping.resize(energy.size());
      for (int j = 1; j <= n; j++) stopping[j - 1] = unit.GetSubPoint(data, first + j)->GetStoppingPower();
    }
    nodes.n = n > 0 ? n : 0;
    nodes.energy = energy.data();
    nodes.stopping = target ? stopping.data() : nullptr;
    // On the shared mesh the outer nodes lie beyond the support: the kernel integrates over the support alone, moved
    // with the point's shift.
    if (shifted) {
      nodes.supportLow = moved.low;
      nodes.supportHigh = moved.high;
    } else if (grid.mesh >= 0) {
      nodes.supportLow = grid.endEnergy;
      nodes.supportHigh = grid.startEnergy;
    }
  }
  /// The same point and kernels on the caller's nodes and support (FoldValuesOn).
  void UseNodes(const FoldNodes &other) {
    if (nodes.stopping)
      throw std::logic_error("PointFold: a kernel that reads the target's stopping folds its point's own nodes only");
    energy = other.energy;
    first = 0;
    nodes.n = static_cast<int>(energy.size());
    nodes.energy = energy.data();
    nodes.supportLow = other.low;
    nodes.supportHigh = other.high;
  }
};

}  // namespace

double FoldValues(const Unit &unit, const WorkingCopy &data, const Config &configure, const std::vector<double> &values,
                  Broadening broadening) {
  const PointKernelInput in(unit, data, configure);
  return azure2::experiment::Fold(in.effect->Kernels(), broadening, in.parameters, in.point, in.nodes,
                                  values.data() + in.first);
}

KeepFoldWeights::KeepFoldWeights(azure2::Results &results, const WorkingCopy &data, const Config &configure)
    : results_(results) {
  if (configure.environment.foldWeightsByDifferences) return;
  results_.foldWeights.weights.assign((std::size_t)data.Plan().NumTasks(), std::vector<double>());
  results_.foldWeights.active = true;
}

KeepFoldWeights::~KeepFoldWeights() {
  results_.foldWeights.active = false;
  std::vector<std::vector<double>>().swap(results_.foldWeights.weights);
}

const std::vector<double> *KeptWeights(const Unit &unit, const azure2::Results &results) {
  const int task = unit.PlanTask();
  if (!results.foldWeights.active || task < 0 || (std::size_t)task >= results.foldWeights.weights.size()) return nullptr;
  const std::vector<double> &c = results.foldWeights.weights[(std::size_t)task];
  return (!c.empty() && c.size() == (std::size_t)unit.NumSubPoints()) ? &c : nullptr;
}

double FoldKept(const Unit &unit, const WorkingCopy &data, const Config &configure, const std::vector<double> &values,
                azure2::Results &results) {
  const int task = unit.PlanTask();
  if (!results.foldWeights.active || task < 0 || (std::size_t)task >= results.foldWeights.weights.size())
    return FoldValues(unit, data, configure, values, Broadening::kApply);
  // Each point is folded by one thread at a time (the point pass, the cotangents), so its entry has one writer.
  std::vector<double> &c = results.foldWeights.weights[(std::size_t)task];
  if (c.empty()) {
    const auto t0 = std::chrono::steady_clock::now();
    if (!FoldWeights(unit, data, configure, c, Broadening::kApply)) c.clear();
    if (configure.diagnostics)
      configure.diagnostics->foldWeightNs +=
          std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count();
  }
  if (c.empty() || c.size() != values.size()) return FoldValues(unit, data, configure, values, Broadening::kApply);
  double sum = 0.0;
  for (std::size_t i = 0; i < c.size(); i++) sum += c[i] * values[i];
  return std::isfinite(sum) ? sum : FoldValues(unit, data, configure, values, Broadening::kApply);
}

void FoldPoint(Unit &unit, const WorkingCopy &data, const Config &configure, azure2::Results &results) {
  const int n = unit.NumSubPoints();
  std::vector<double> values(n > 0 ? n : 0);
  for (int j = 1; j <= n; j++) values[j - 1] = unit.SlotValue(*unit.GetSubPoint(data, j), j, results);
  // read through a lab-frame row set the fold is a lab value; the point's own Jacobian makes it the c.m. value its
  // comparison divides by the same Jacobian (RowSet.h)
  const double fold = FoldKept(unit, data, configure, values, results);
  if (std::isnan(fold) && unit.RowSetOf() && unit.RowSetOf()->labFrame) {
    for (int j = 1; j <= n; j++)
      if (std::isnan(unit.SlotJacobian(j))) {
        unit.MarkFailed(results, "a fold at a lab angle", configure,
                        "the lab angle is beyond the kinematic maximum at an energy its fold reads (an energy shift "
                        "or the window reaches there); give the point at a c.m. angle, or narrow the window or the "
                        "shift's prior.");
        return;
      }
  }
  unit.SetFitCrossSection(results, unit.LabFoldFactor() * fold);
}

bool FoldWeights(const Unit &unit, const WorkingCopy &data, const Config &configure, std::vector<double> &c,
                 Broadening broadening) {
  const PointKernelInput in(unit, data, configure);
  const int n = in.nodes.n;
  c.assign((std::size_t)unit.NumSubPoints(), 0.0);
  std::vector<LinearForm> forms;
  forms.reserve(n);
  for (int j = 1; j <= n; j++) forms.push_back(LinearForm::Unit(j));
  const LinearForm y = azure2::experiment::FoldForm(in.effect->Kernels(), broadening, in.parameters, in.point, in.nodes,
                                                    forms.data());
  if (!y.Valid()) return false;
  for (const auto &t : y.Terms()) {
    if (t.first < 1 || t.first > n) return false;
    c[(std::size_t)(in.first + t.first - 1)] += t.second;
  }
  return true;
}

double FoldTemperatureDerivative(const Unit &unit, const WorkingCopy &data, const Config &configure,
                                 const std::vector<double> &values) {
  const PointKernelInput in(unit, data, configure);
  if (static_cast<int>(values.size()) < in.first + in.nodes.n) return 0.0;
  return azure2::experiment::FoldTemperatureDerivative(in.effect->Kernels(), Broadening::kApply, in.parameters,
                                                       in.point, in.nodes, values.data() + in.first);
}

double FoldDopplerSigma(const Unit &unit, const WorkingCopy &data, const Config &configure, double eCM) {
  const PointKernelInput in(unit, data, configure);
  if (!in.effect->IsDoppler()) return 0.0;
  double lo = eCM, hi = eCM;
  azure2::experiment::DopplerWindow(in.parameters, eCM, in.point.cmFactor, lo, hi);
  return (hi - lo) / (2.0 * azure2::experiment::kConvolutionRange);  // the window is the kernel within +- the range
}

void FoldReadRange(const Unit &unit, const WorkingCopy &data, const Config &configure, int &first, int &last) {
  const PointKernelInput in(unit, data, configure);
  azure2::experiment::ResolutionReadRange(in.effect->Kernels(), in.parameters, in.point, in.nodes, first, last);
  first += in.first;  // the point's slots
  last += in.first;
}

void FoldBroadeningWeights(const Unit &unit, const WorkingCopy &data, const Config &configure, double eCM,
                           std::vector<std::pair<int, double>> &w, std::vector<std::pair<int, double>> *dwdT) {
  const PointKernelInput in(unit, data, configure);
  azure2::experiment::BroadeningWeights(in.effect->Kernels(), in.parameters, in.point, in.nodes, eCM, w, dwdT);
  for (auto &x : w) x.first += in.first;  // node numbers of the point's slots
  if (dwdT)
    for (auto &x : *dwdT) x.first += in.first;
}

void FoldBroadeningRows(const Unit &unit, const WorkingCopy &data, const Config &configure, const std::vector<double> &eCM,
                        std::vector<std::vector<std::pair<int, double>>> &w,
                        std::vector<std::vector<std::pair<int, double>>> *dwdT) {
  const PointKernelInput in(unit, data, configure);
  w.assign(eCM.size(), {});
  if (dwdT) dwdT->assign(eCM.size(), {});
  for (std::size_t r = 0; r < eCM.size(); r++) {
    azure2::experiment::BroadeningWeights(in.effect->Kernels(), in.parameters, in.point, in.nodes, eCM[r], w[r],
                                          dwdT ? &(*dwdT)[r] : nullptr);
    for (auto &x : w[r]) x.first += in.first;  // node numbers of the point's slots
    if (dwdT)
      for (auto &x : (*dwdT)[r]) x.first += in.first;
  }
}

FoldNodes FoldNodesOf(const Unit &unit, const WorkingCopy &data, const Config &configure) {
  const PointKernelInput in(unit, data, configure);
  FoldNodes nodes;
  nodes.first = in.first;
  nodes.energy = in.energy;
  if (in.nodes.n > 0) {
    nodes.low = in.nodes.Low();
    nodes.high = in.nodes.High();
  }
  return nodes;
}

double FoldValuesOn(const Unit &unit, const WorkingCopy &data, const Config &configure, const FoldNodes &nodes,
                    const double *values, Broadening broadening) {
  PointKernelInput in(unit, data, configure);
  in.UseNodes(nodes);
  return azure2::experiment::Fold(in.effect->Kernels(), broadening, in.parameters, in.point, in.nodes, values);
}

bool FoldWeightsOn(const Unit &unit, const WorkingCopy &data, const Config &configure, const FoldNodes &nodes, double *c,
                   Broadening broadening) {
  PointKernelInput in(unit, data, configure);
  in.UseNodes(nodes);
  const int n = in.nodes.n;
  std::vector<LinearForm> forms;
  forms.reserve(n);
  for (int j = 1; j <= n; j++) forms.push_back(LinearForm::Unit(j));
  const LinearForm y = azure2::experiment::FoldForm(in.effect->Kernels(), broadening, in.parameters, in.point, in.nodes,
                                                    forms.data());
  if (!y.Valid()) return false;
  std::fill(c, c + n, 0.0);
  for (const auto &t : y.Terms()) {
    if (t.first < 1 || t.first > n) return false;
    c[t.first - 1] += t.second;
  }
  return true;
}
