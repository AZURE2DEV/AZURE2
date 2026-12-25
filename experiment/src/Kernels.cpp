// The table of apparatus kernels (Kernels.h) and the fold of an effect: its broadening, then its resolution kernel.
// A new kernel is one function in a file of its own (KernelGaussian.cpp is the pattern) and one line below.
#include <algorithm>
#include <limits>
#include <vector>

#include "azure2/experiment/Kernels.h"
#include "azure2/experiment/LinearForm.h"

namespace azure2 {
namespace experiment {

// The rows, one per kernel file.
Kernel TargetKernel();
Kernel GaussianKernel();
Kernel BeamProfileKernel();
Kernel UdrKernelRow();
Kernel DopplerKernel();
Kernel RectangularKernel();
Kernel TriangularKernel();

const std::vector<Kernel> &Kernels() {
  static const std::vector<Kernel> table = {
      TargetKernel(),
      GaussianKernel(),
      BeamProfileKernel(),
      UdrKernelRow(),
      DopplerKernel(),
      RectangularKernel(),
      TriangularKernel(),
  };
  return table;
}

const Kernel *KernelNamed(const std::string &name) {
  for (const Kernel &k : Kernels())
    if (k.name == name) return &k;
  return nullptr;
}

const Kernel *KernelOfForm(const std::string &record, const std::string &field, const std::string &form) {
  const std::string keyword = record + "." + field + " " + form;
  for (const Kernel &k : Kernels())
    if (k.tableForm && k.keyword == keyword) return &k;
  return nullptr;
}

double AverageThinLimit(const KernelParameters &, const KernelPoint &, const KernelNodes &) { return 1.0; }

namespace {

/// The weight of a single node (Kernel::thinLimit): the product over the effect's kernels that apply, NaN when one of
/// them has no thin limit.
double ThinLimit(const EffectKernels &k, Broadening broadening, const KernelParameters &p, const KernelPoint &point,
                 const KernelNodes &nodes) {
  double w = 1.0;
  const bool broadens = k.broadening && broadening == Broadening::kApply;
  for (const Kernel *kernel : {broadens ? k.broadening : nullptr, k.resolution}) {
    if (!kernel) continue;
    if (!kernel->thinLimit) return std::numeric_limits<double>::quiet_NaN();
    w *= kernel->thinLimit(p, point, nodes);
  }
  return w;
}

/*!
 * The first and last node the resolution kernel `k` reads for this point (1-based; last < first: none), from its
 * weights on unit forms: the nodes a fold's broadening must be computed at.  A point's nodes span the support of the
 * whole effect, the resolution interval widened at each end by the broadening's own window (the Doppler support), and
 * the resolution kernel reads only the nodes of its interval (238U+n at a few eV: 15 % of them), so the broadening at
 * the others is never read.  The kernels' fold and weights are one template (the nodes they read do not depend on the
 * values), so a fold of values broadened at these nodes alone, the others 0, is the fold of values broadened at all.
 */
void ResolutionReads(const Kernel &k, const KernelParameters &p, const KernelPoint &point, const KernelNodes &nodes,
                     int &first, int &last) {
  std::vector<LinearForm> unit;
  unit.reserve(nodes.n);
  for (int j = 1; j <= nodes.n; j++) unit.push_back(LinearForm::Unit(j));
  const LinearForm read = k.weights(p, point, nodes, unit.data());
  first = nodes.n + 1;
  last = 0;
  for (const auto &t : read.Terms()) {
    first = std::min(first, t.first);
    last = std::max(last, t.first);
  }
  if (!read.Valid() || first < 1 || last > nodes.n) first = 1, last = nodes.n;  // every node, as before
}

template <class V>
V FoldOf(const Kernel &k, const KernelParameters &p, const KernelPoint &point, const KernelNodes &nodes, const V *values);
template <>
double FoldOf(const Kernel &k, const KernelParameters &p, const KernelPoint &point, const KernelNodes &nodes,
              const double *values) {
  return k.fold(p, point, nodes, values);
}
template <>
LinearForm FoldOf(const Kernel &k, const KernelParameters &p, const KernelPoint &point, const KernelNodes &nodes,
                  const LinearForm *values) {
  return k.weights(p, point, nodes, values);
}
template <class V>
void BroadenOf(const Kernel &k, const KernelParameters &p, const KernelPoint &point, const KernelNodes &nodes,
               const V *values, const double *e, int m, V *out);
template <>
void BroadenOf(const Kernel &k, const KernelParameters &p, const KernelPoint &point, const KernelNodes &nodes,
               const double *values, const double *e, int m, double *out) {
  k.broaden(p, point, nodes, values, e, m, out);
}
template <>
void BroadenOf(const Kernel &k, const KernelParameters &p, const KernelPoint &point, const KernelNodes &nodes,
               const LinearForm *values, const double *e, int m, LinearForm *out) {
  k.broadenForm(p, point, nodes, values, e, m, out);
}

/// The broadening (SAMMY's order: first) at the nodes the resolution kernel reads (ResolutionReads), or at the point
/// without a resolution kernel; then the resolution kernel on the broadened values.  `broaden` is the broadening of V
/// (its value or, d/dT, its derivative).
template <class V, class Broaden>
V Compose(const EffectKernels &k, Broadening broadening, const KernelParameters &p, const KernelPoint &point,
          const KernelNodes &nodes, const V *values, Broaden broaden) {
  if (!k.resolution && (!k.broadening || broadening == Broadening::kAlreadyApplied)) return V(0.0);
  // a single node: the support is narrower than MeshZeroWidth(), the cross section constant across it
  if (nodes.n == 1) return ThinLimit(k, broadening, p, point, nodes) * values[0];
  if (!k.broadening || broadening == Broadening::kAlreadyApplied)
    return FoldOf<V>(*k.resolution, p, point, nodes, values);
  const int n = nodes.n;
  if (n < 2) return V(0.0);
  if (!k.resolution) {
    V at = 0.0;
    broaden(&point.energy, 1, &at);
    return at;
  }
  int first = 1, last = n;
  ResolutionReads(*k.resolution, p, point, nodes, first, last);
  std::vector<V> b(n, V(0.0));
  if (last >= first) broaden(nodes.energy + (first - 1), last - first + 1, b.data() + (first - 1));
  return FoldOf<V>(*k.resolution, p, point, nodes, b.data());
}

}  // namespace

double Fold(const EffectKernels &k, Broadening broadening, const KernelParameters &p, const KernelPoint &point,
            const KernelNodes &nodes, const double *values) {
  return Compose<double>(k, broadening, p, point, nodes, values, [&](const double *e, int m, double *out) {
    BroadenOf<double>(*k.broadening, p, point, nodes, values, e, m, out);
  });
}

LinearForm FoldForm(const EffectKernels &k, Broadening broadening, const KernelParameters &p, const KernelPoint &point,
                    const KernelNodes &nodes, const LinearForm *values) {
  return Compose<LinearForm>(k, broadening, p, point, nodes, values, [&](const double *e, int m, LinearForm *out) {
    BroadenOf<LinearForm>(*k.broadening, p, point, nodes, values, e, m, out);
  });
}

double FoldTemperatureDerivative(const EffectKernels &k, Broadening broadening, const KernelParameters &p,
                                 const KernelPoint &point, const KernelNodes &nodes, const double *values) {
  // The resolution kernel after the broadening is linear in its node values: apply it to d(broadened)/dT.  The thin
  // limit of a single node does not depend on T.
  if (!k.broadening || broadening == Broadening::kAlreadyApplied || nodes.n < 2) return 0.0;
  return Compose<double>(k, broadening, p, point, nodes, values, [&](const double *e, int m, double *out) {
    k.broadening->broadenDT(p, point, nodes, values, e, m, out);
  });
}

void BroadeningWeights(const EffectKernels &k, const KernelParameters &p, const KernelPoint &point,
                       const KernelNodes &nodes, double e, std::vector<std::pair<int, double>> &w,
                       std::vector<std::pair<int, double>> *dwdT) {
  w.clear();
  if (dwdT) dwdT->clear();
  if (!k.broadening) return;
  if (nodes.n == 1) {
    w.emplace_back(1, ThinLimit(EffectKernels{k.broadening, nullptr}, Broadening::kApply, p, point, nodes));
    return;
  }
  k.broadening->broadeningWeights(p, point, nodes, e, w, dwdT);
}

void ResolutionReadRange(const EffectKernels &k, const KernelParameters &p, const KernelPoint &point,
                         const KernelNodes &nodes, int &first, int &last) {
  first = 1;
  last = nodes.n;
  if (k.resolution && nodes.n > 1) ResolutionReads(*k.resolution, p, point, nodes, first, last);
}

void EffectSupport(const EffectKernels &k, const KernelParameters &p, const SupportPoint &s, double &high, double &low) {
  // a neutral, non-THM point (no Coulomb barrier, whose functions the 1 keV floor of the grids keeps away from the
  // threshold): every kernel's support takes a floor relative to the point, so a window at eV energies, or one that
  // reaches under 1 keV from above, is not cut there (a neutron resolution fold in the resolved-resonance range)
  SupportPoint t = s;
  t.belowFloorNeutral = s.z1 * s.z2 == 0 && !s.thm;
  if (t.belowFloorNeutral) t.minimumEnergy = std::min(s.minimumEnergy, 1.0e-6 * s.energy);
  if (k.resolution) {
    // the grid spans the parameters' layout values, so that a fitted width never folds beyond its nodes
    KernelParameters layout = p;
    if (p.layoutValues) layout.values = p.layoutValues;
    k.resolution->support(layout, t, high, low);
  } else {
    high = s.energy;
    low = s.energy;
    // the Doppler window of a neutral point is taken around the point itself, not around the floor
    if (low < t.minimumEnergy) low = t.minimumEnergy;
  }
  if (k.broadening) k.broadening->support(p, t, high, low);
}

}  // namespace experiment
}  // namespace azure2
