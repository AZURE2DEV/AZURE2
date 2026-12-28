// The table of apparatus kernels (azure2/experiment/Kernels.h) on nodes laid out by hand: every row is complete, the
// weights the gradient reads (the kernel on LinearForm) reproduce the forward value, and each kernel against a closed
// form (a constant survives every normalised kernel; a thin target of constant stopping averages a linear cross
// section to its value at the mid-depth; a thick target integrates a constant to 1e-24 sigma dE/epsilon).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <set>
#include <string>
#include <vector>

#include "azure2/experiment/DopplerMemo.h"
#include "azure2/experiment/KernelQuadrature.h"
#include "azure2/experiment/Kernels.h"
#include "azure2/experiment/LinearForm.h"

using namespace azure2::experiment;

namespace {

int failures = 0;

void Check(const std::string &what, bool ok) {
  std::printf("%s %s\n", ok ? "  ok  " : "  FAIL", what.c_str());
  if (!ok) failures++;
}

void Close(const std::string &what, double got, double want, double tolerance) {
  const double scale = std::max(1.0, std::fabs(want));
  const bool ok = std::fabs(got - want) <= tolerance * scale;
  std::printf("%s %s: %.17g (want %.17g)\n", ok ? "  ok  " : "  FAIL", what.c_str(), got, want);
  if (!ok) failures++;
}

/// Nodes from hi down to lo, n intervals, with a stopping per node.
struct Grid {
  std::vector<double> energy, stopping;
  KernelNodes nodes;
  Grid(double hi, double lo, int n, double eps) {
    for (int i = 0; i <= n; i++) energy.push_back(hi - (hi - lo) * i / n);
    stopping.assign(energy.size(), eps);
    nodes.n = static_cast<int>(energy.size());
    nodes.energy = energy.data();
    nodes.stopping = stopping.data();
  }
};

double ConstantSigma(const void *owner, const void *, double, double cmFactor) {
  return cmFactor * *static_cast<const double *>(owner);
}

/// The fold of `values` and the dot product of its LinearForm weights with them.
void FoldBoth(const Kernel &k, const KernelParameters &p, const KernelPoint &point, const Grid &g,
              const std::vector<double> &values, double &value, double &fromWeights) {
  EffectKernels ek;
  ek.resolution = &k;
  value = Fold(ek, Broadening::kApply, p, point, g.nodes, values.data());
  std::vector<LinearForm> unit;
  for (int j = 1; j <= g.nodes.n; j++) unit.push_back(LinearForm::Unit(j));
  const LinearForm form = FoldForm(ek, Broadening::kApply, p, point, g.nodes, unit.data());
  fromWeights = 0.0;
  for (const auto &t : form.Terms()) fromWeights += t.second * values[t.first - 1];
}


/// The value of a form on `values` (node j at values[j - 1]); a node listed twice counts twice.
double Evaluate(const LinearForm &form, const std::vector<double> &values) {
  double sum = 0.0;
  for (const auto &t : form.Terms()) sum += t.second * values[t.first - 1];
  return sum;
}

/// The Doppler weights through the memo (DopplerMemo.h) are the weights computed without it, bit for bit: on a full
/// mesh and on a point's slice of it whose window is cut short, after a changed temperature or node, with dw/dT, and
/// with a memo too small to keep anything for long; and the memo is used (hits) where the inputs repeat.
void DopplerMemoSame() {
  std::printf("Doppler weights through the memo\n");
  const Kernel &k = *KernelNamed("doppler");
  KernelParameters p;
  p.dopplerLayout = p.dopplerLayoutBase = 300.0;
  KernelPoint point;
  point.cmFactor = 238.0 / 239.0;
  point.temperature = 300.0;
  // nodes from 7.2 eV down to 6.2 eV, uneven, one repeated (MeV)
  std::vector<double> energy;
  unsigned state = 777u;
  auto next = [&state]() {
    state = state * 1664525u + 1013904223u;
    return (state >> 8) / 16777216.0;
  };
  for (double e = 7.2e-6; e > 6.2e-6; e -= (0.5 + 4.0 * next()) * 1e-9) {
    energy.push_back(e);
    if (energy.size() == 90) energy.push_back(e);
  }
  KernelNodes full;
  full.n = static_cast<int>(energy.size());
  full.energy = energy.data();
  KernelNodes slice;  // a point's nodes: the mesh from node 120 on, so windows near its top are cut short
  slice.n = full.n - 119;
  slice.energy = energy.data() + 119;
  using W = std::vector<std::pair<int, double>>;
  auto weights = [&](const KernelParameters &q, const KernelPoint &pt, const KernelNodes &nodes, double e, bool dT,
                     W &dw) {
    W w;
    k.broadeningWeights(q, pt, nodes, e, w, dT ? &dw : nullptr);
    return w;
  };
  DopplerMemo memo;
  KernelParameters withMemo = p;
  withMemo.dopplerMemo = &memo;
  bool same = true, sameDT = true, cutDiffers = false;
  int compared = 0;
  for (int pass = 0; pass < 2; pass++)
    for (const KernelNodes *nodes : {&full, &slice})
      for (int r = 1; r <= nodes->n; r++) {
        const int g = r + static_cast<int>(nodes->energy - energy.data());  // the node's number on the mesh
        if (g % 3 != 1) continue;  // the slice meets the mesh's energies
        const double e = energy[g - 1] * (g % 2 ? 1.0 : 1.0 + 3e-5);
        const bool dT = (g / 3) % 2 == 1;
        W dw0, dw1;
        const W w0 = weights(p, point, *nodes, e, dT, dw0), w1 = weights(withMemo, point, *nodes, e, dT, dw1);
        if (w0 != w1 || w0.empty()) same = false;
        if (dT && dw0 != dw1) sameDT = false;
        if (nodes == &slice && r < 20) {
          W unused;
          W onMesh = weights(p, point, full, e, false, unused);
          for (auto &t : onMesh) t.first -= 119;
          if (onMesh != w0) cutDiffers = true;
        }
        compared++;
      }
  Check("the weights are the ones computed without the memo (" + std::to_string(compared) + " energies)", same);
  Check("and their dw/dT", sameDT);
  Check("a window cut short by the point's support has other weights", cutDiffers);
  Check("the second pass and the slice inside the mesh are found (hits " + std::to_string(memo.Hits()) + ", misses " +
            std::to_string(memo.Misses()) + ")",
        memo.Hits() > memo.Misses());
  // A window cut short by the slice is read from the whole window kept for the mesh (one entry per window), and the
  // whole window stored after the cut one replaces it.
  for (int order = 0; order < 2; order++) {  // the energies of the mesh's nodes 120..160 = the slice's 1..41
    DopplerMemo m;
    KernelParameters q = p;
    q.dopplerMemo = &m;
    const KernelNodes *firstNodes = order ? &slice : &full, *secondNodes = order ? &full : &slice;
    bool sameHere = true;
    for (const KernelNodes *nodes : {firstNodes, secondNodes, firstNodes})
      for (int r = 120; r <= 160; r++) {
        W dw0, dw1;
        sameHere = sameHere &&
                   weights(p, point, *nodes, energy[r - 1], r % 2, dw0) ==
                       weights(q, point, *nodes, energy[r - 1], r % 2, dw1) &&
                   dw0 == dw1;
      }
    Check(std::string(order ? "cut windows first, then the whole ones" : "whole windows first, then cut ones") +
              ": the same weights (hits " + std::to_string(m.Hits()) + ", misses " + std::to_string(m.Misses()) + ")",
          sameHere && m.Misses() <= (order ? 82u : 41u));
  }
  {
    DopplerMemo m;
    KernelParameters q = p;
    q.dopplerMemo = &m;
    W dw;
    for (int r = 100; r <= 160; r++) weights(q, point, full, energy[r - 1], true, dw);  // whole windows, with d/dT
    const std::size_t missesBefore = m.Misses();
    bool sameCut = true, anyCut = false;
    for (int r = 1; r <= 41; r++) {  // the slice's nodes 1..41 are the mesh's 120..160
      W dw0, dw1, unused;
      const W w0 = weights(p, point, slice, energy[118 + r], true, dw0);
      W onMesh = weights(p, point, full, energy[118 + r], false, unused);
      for (auto &t : onMesh) t.first -= 119;
      anyCut = anyCut || onMesh != w0;
      sameCut = sameCut && weights(q, point, slice, energy[118 + r], true, dw1) == w0 && dw0 == dw1;
    }
    Check("a cut window is found in the whole window kept (misses " + std::to_string(m.Misses() - missesBefore) +
              " after the mesh's), its weights and dw/dT those computed on the slice",
          sameCut && anyCut && m.Misses() == missesBefore);
  }
  {
    // a mesh's energies are round in binary (low bits 0): its windows still spread over the shards
    std::vector<double> round;
    for (double x : energy) round.push_back(std::ldexp(std::nearbyint(std::ldexp(x, 40)), -40));
    round.erase(std::unique(round.begin(), round.end()), round.end());
    KernelNodes roundNodes;
    roundNodes.n = static_cast<int>(round.size());
    roundNodes.energy = round.data();
    DopplerMemo m;
    KernelParameters q = p;
    q.dopplerMemo = &m;
    W dw;
    for (int r = 1; r <= roundNodes.n; r += 2) weights(q, point, roundNodes, round[r - 1], false, dw);
    Check("windows at energies round in binary spread over the shards (" + std::to_string(m.ShardsInUse()) + " of " +
              std::to_string(DopplerMemo::kShards) + " for " + std::to_string(m.Entries()) + " entries)",
          m.ShardsInUse() >= static_cast<std::size_t>(DopplerMemo::kShards) / 2);
  }
  // a changed temperature, a changed node and a full memo: computed again, never found
  const double e = energy[200];
  W dw0, dw1;
  KernelPoint warmer = point;
  warmer.temperature = 310.0;
  Check("a changed temperature is not found",
        weights(p, warmer, full, e, true, dw0) == weights(withMemo, warmer, full, e, true, dw1) && dw0 == dw1);
  std::vector<double> moved = energy;
  moved[201] = std::nextafter(moved[201], 0.0);
  KernelNodes movedNodes = full;
  movedNodes.energy = moved.data();
  Check("a node moved by one ulp is not found",
        weights(p, point, movedNodes, e, false, dw0) == weights(withMemo, point, movedNodes, e, false, dw1) &&
            weights(p, point, movedNodes, e, false, dw0) != weights(p, point, full, e, false, dw1));
  DopplerMemo small;  // about one entry per generation: generations dropped again and again
  small.SetCapacity(DopplerMemo::kShards * 1000);
  KernelParameters withSmall = p;
  withSmall.dopplerMemo = &small;
  bool smallSame = true;
  for (int pass = 0; pass < 2; pass++)
    for (int r = 1; r <= full.n; r += 5)
      smallSame = smallSame && weights(p, point, full, energy[r - 1], false, dw0) ==
                                   weights(withSmall, point, full, energy[r - 1], false, dw1);
  Check("a memo emptied again and again gives the same weights (" + std::to_string(small.Entries()) + " entries kept)",
        smallSame && small.Entries() < static_cast<std::size_t>(1 + (full.n - 1) / 5));
  // the broadened values on the nodes, as a fold reads them
  std::vector<double> sigma, out0(full.n), out1(full.n);
  for (double x : energy) sigma.push_back(1.0 + 1.0 / (1.0 + std::pow((x - 6.7e-6) / 2e-8, 2)));
  k.broaden(p, point, full, sigma.data(), energy.data(), full.n, out0.data());
  k.broaden(withMemo, point, full, sigma.data(), energy.data(), full.n, out1.data());
  Check("the broadened values are the same bit for bit", out0 == out1);
}

/// Doppler before a resolution kernel: the fold broadens only at the nodes the kernel reads (ResolutionReadRange), and
/// is the fold of values broadened at every node, bit for bit -- on values, on forms and for d/dT.
/// A neutron resolution kernel at eV energies: sigma/E = 1e-6 at 1 eV, so the window is 1e-11 MeV wide and its 200
/// intervals 5e-14 MeV each.  The quadrature must not skip them as intervals of no width (it did while its test was
/// an absolute 1e-12 MeV: every interval dropped, the fold 0); and a spread with no node inside its window gives the
/// value at the point.
void EvWindow() {
  std::printf("Gaussian beam spread at 1 eV, sigma/E = 1e-6\n");
  const double e0 = 1.0e-6, sigma = 1.0e-12;
  KernelParameters p;
  p.sigma.at = ConstantSigma;
  p.sigma.owner = &sigma;
  p.gaussian = true;
  KernelPoint point;
  point.energy = e0;
  point.labEnergy = e0;
  point.nominalLabEnergy = e0;
  point.cmFactor = 1.0;
  const Kernel &k = *KernelNamed("gaussian");
  Grid g(e0 + 5.0 * sigma, e0 - 5.0 * sigma, 200, 1.0);
  double v, w;
  FoldBoth(k, p, point, g, std::vector<double>(g.energy.size(), 0.59), v, w);
  Close("a constant survives", v, 0.59, 1e-13);
  Close("the weights give the same value", w, v, 1e-13);
  std::vector<double> linear;
  for (double e : g.energy) linear.push_back(2.0 + 5.0e9 * (e - e0));
  FoldBoth(k, p, point, g, linear, v, w);
  Close("a linear cross section about the centre is its value there", v, 2.0, 1e-9);
  // two nodes far outside a window 1e-17 MeV wide, which their one interval cannot resolve: the value at the point
  const double tiny = 1.0e-18;
  p.sigma.owner = &tiny;
  Grid wide(2.0e-6, 0.5e-6, 1, 1.0);
  FoldBoth(k, p, point, wide, {4.0, 1.0}, v, w);
  Check("a spread narrower than the nodes can resolve: not 0", v > 1.0 && v < 4.0);
  Close("... and the weights agree", w, v, 1e-13);
}

void DopplerBeforeResolution() {
  std::printf("Doppler before a resolution kernel: broadened only where the kernel reads\n");
  const double sigmaLab = 2e-9;  // MeV: a resolution narrower than the Doppler window (238U+n at a few eV)
  KernelParameters p;
  p.sigma.at = ConstantSigma;
  p.sigma.owner = &sigmaLab;
  p.gaussian = true;
  p.dopplerLayout = p.dopplerLayoutBase = 300.0;
  KernelPoint point;
  point.cmFactor = 238.0 / 239.0;
  point.energy = 6.7e-6;
  point.labEnergy = point.nominalLabEnergy = point.energy / point.cmFactor;
  point.temperature = 300.0;
  Grid g(7.2e-6, 6.2e-6, 600, 1.0);
  EffectKernels ek;
  ek.resolution = KernelNamed("gaussian");
  ek.broadening = KernelNamed("doppler");
  std::vector<double> sigma;
  for (double x : g.energy) sigma.push_back(1.0 + 1.0 / (1.0 + std::pow((x - 6.7e-6) / 2e-8, 2)));
  int first = 0, last = 0;
  ResolutionReadRange(ek, p, point, g.nodes, first, last);
  Check("the kernel reads part of the nodes (" + std::to_string(first) + ".." + std::to_string(last) + " of " +
            std::to_string(g.nodes.n) + ")",
        first > 1 && last < g.nodes.n && first <= last);
  const int n = g.nodes.n;
  std::vector<double> all(n), allDT(n);
  ek.broadening->broaden(p, point, g.nodes, sigma.data(), g.energy.data(), n, all.data());
  ek.broadening->broadenDT(p, point, g.nodes, sigma.data(), g.energy.data(), n, allDT.data());
  Check("the fold = the kernel on values broadened at every node, bit for bit",
        Fold(ek, Broadening::kApply, p, point, g.nodes, sigma.data()) ==
            ek.resolution->fold(p, point, g.nodes, all.data()));
  Check("d/dT likewise", FoldTemperatureDerivative(ek, Broadening::kApply, p, point, g.nodes, sigma.data()) ==
                             ek.resolution->fold(p, point, g.nodes, allDT.data()));
  std::vector<LinearForm> unit, allForms(n);
  for (int j = 1; j <= n; j++) unit.push_back(LinearForm::Unit(j));
  ek.broadening->broadenForm(p, point, g.nodes, unit.data(), g.energy.data(), n, allForms.data());
  const LinearForm want = ek.resolution->weights(p, point, g.nodes, allForms.data());
  const LinearForm got = FoldForm(ek, Broadening::kApply, p, point, g.nodes, unit.data());
  Check("the weights likewise", got.Terms() == want.Terms());
}

/// LinearForm against plain arithmetic: the same expression built on doubles and on forms, in the shapes the
/// kernels use (interpolations of two nodes, scaled, summed over a window that moves up, down and apart).
void LinearFormArithmetic() {
  std::printf("the linear form\n");
  const int n = 400;
  std::vector<double> values(n);
  for (int j = 0; j < n; j++) values[j] = std::sin(0.37 * j) + 0.01 * j;
  auto node = [&](int j) { return values[j - 1]; };
  double want = 0.0;
  LinearForm got = 0.0;
  // windows of interpolated values: upward, downward (the low end grows), disjoint from the sum so far, overlapping
  const int starts[] = {200, 150, 320, 10, 190};
  for (int w = 0; w < 5; w++) {
    double inner = 0.0;
    LinearForm innerForm = 0.0;
    for (int i = 0; i < 40; i++) {
      const int j = (w == 1) ? starts[w] + 40 - i : starts[w] + i;
      const double f = 0.1 + 0.02 * i, weight = 1.0 / (1.0 + i);
      inner += (node(j) * (1.0 - f) + node(j + 1) * f) * weight;
      innerForm += (LinearForm::Unit(j) * (1.0 - f) + LinearForm::Unit(j + 1) * f) * weight;
    }
    inner /= 3.0, innerForm /= 3.0;
    want += inner * (0.5 + w), got += innerForm * (0.5 + w);
  }
  Close("sums of scaled interpolations over moving windows", Evaluate(got, values), want, 1e-13);
  LinearForm two = LinearForm::Unit(7) * 2.0 + LinearForm::Unit(9) * -3.0;
  Check("two terms stay two terms", two.Terms().size() == 2);
  Close("a small form added to a large one, and a large one to a small one",
        Evaluate(got + two, values) + Evaluate(two + got, values), 2.0 * (want + 2.0 * node(7) - 3.0 * node(9)), 1e-13);
  LinearForm same = LinearForm::Unit(5) + LinearForm::Unit(5) + LinearForm::Unit(5);
  Close("one node three times", Evaluate(same, values), 3.0 * node(5), 1e-15);
  // The quadrature's step (AddInterpolated) on unit forms equals the general expression bit for bit, whatever the
  // sum already holds (empty, two inline terms, a dense run on either side).
  {
    bool same = true;
    for (int start = 0; start < 4; start++) {
      LinearForm fast = 0.0, slow = 0.0;
      if (start >= 1) fast += 0.3 * LinearForm::Unit(7), slow += 0.3 * LinearForm::Unit(7);
      if (start >= 2) fast += 0.7 * LinearForm::Unit(8), slow += 0.7 * LinearForm::Unit(8);
      if (start >= 3) fast += 1.1 * LinearForm::Unit(12), slow += 1.1 * LinearForm::Unit(12);
      double c = 0.37, f = 0.123456789;
      for (int j : {7, 8, 9, 5, 4, 20, 8, 7}) {
        const LinearForm a = LinearForm::Unit(j), b = LinearForm::Unit(j + 1);
        AddInterpolated(fast, c, 1.0 - f, a, f, b);
        LinearForm sigma = (1.0 - f) * a + f * b;
        slow += c * sigma;
        c *= 1.7, f = 1.0 - 0.9 * f;
      }
      // a value that is not a unit form takes the general expression
      const LinearForm wide = 0.25 * LinearForm::Unit(3) + 0.75 * LinearForm::Unit(4);
      AddInterpolated(fast, 2.0, 0.4, wide, 0.6, LinearForm::Unit(5));
      LinearForm sigma = 0.4 * wide + 0.6 * LinearForm::Unit(5);
      slow += 2.0 * sigma;
      std::vector<double> cf(32, 0.0), cs(32, 0.0);
      for (const auto &t : fast.Terms()) cf[t.first] += t.second;
      for (const auto &t : slow.Terms()) cs[t.first] += t.second;
      if (cf != cs || fast.Valid() != slow.Valid()) same = false;
    }
    Check("the quadrature's step on unit forms: the general expression, bit for bit", same);
    LinearForm bad = 0.0;
    AddInterpolated(bad, 1.0, 0.5, LinearForm::Unit(1), 0.5, LinearForm(1.0));
    Check("... and an invalid value makes the sum invalid", !bad.Valid());
  }
  Check("a sum of forms is valid; a nonzero constant is not", got.Valid() && !(got + LinearForm(1.0)).Valid());
  Check("zero is the empty form", LinearForm(0.0).Terms().empty() && LinearForm(0.0).Valid());
}

}  // namespace

/// The window search of GridQuadrature against a walk over every interval: the bisection may only leave out
/// intervals the walk's own test skips (nodes descending, some repeated; windows inside, outside, empty, NaN).
void WindowSearch() {
  std::printf("the window of GridQuadrature by bisection\n");
  unsigned state = 12345u;
  auto next = [&state]() {
    state = state * 1664525u + 1013904223u;
    return (state >> 8) / 16777216.0;
  };
  const double nan = std::numeric_limits<double>::quiet_NaN();
  bool same = true, bracket = true;
  int windows = 0;
  for (int n : {0, 1, 2, 3, 7, 64, 501}) {
    std::vector<double> energy;
    double e = 2.0;
    for (int i = 0; i < n; i++) {
      energy.push_back(e);
      if (next() > 0.15) e -= 0.001 + 0.01 * next();  // else: a repeated node
    }
    KernelNodes nodes;
    nodes.n = n;
    nodes.energy = energy.data();
    for (int trial = 0; trial < 400; trial++) {
      double lo = e - 0.05 + (2.05 - e + 0.1) * next(), hi = lo + (trial % 3 == 0 ? 0.004 : 1.0) * next();
      if (trial % 50 == 1) hi = lo;
      if (trial % 50 == 2) std::swap(lo, hi);
      if (trial % 50 == 3) lo = nan;
      if (trial % 50 == 4) hi = nan;
      if (trial % 50 == 5 && n > 2) lo = energy[n / 2], hi = energy[n / 3];  // on nodes
      // the interval that brackets an energy: the first the walk finds
      const double at = trial % 50 == 6 && n > 0 ? energy[(std::size_t)(next() * n) % n] : trial % 50 == 7 ? nan : lo;
      int walkedTo = 0;
      for (int j = 1; j < n && !walkedTo; j++)
        if (at <= nodes.Energy(j) && at >= nodes.Energy(j + 1)) walkedTo = j;
      if (BracketingInterval(nodes, at) != walkedTo) bracket = false;
      const int first = FirstIntervalBelow(nodes, hi), end = EndIntervalAbove(nodes, lo);
      for (int j = 1; j < n; j++) {
        const bool walked = !(nodes.Energy(j + 1) >= hi || nodes.Energy(j) <= lo);
        if (walked && !(j >= first && j < end)) same = false;
      }
      if (first < 1 || end > std::max(n, 1)) same = false;
      windows++;
    }
  }
  Check("every interval the walk integrates is inside the bisected range (" + std::to_string(windows) + " windows)", same);
  Check("the interval that brackets an energy is the first a walk finds (on nodes, repeated nodes, outside, NaN)", bracket);
  // and the quadrature itself: a window of a few intervals of many
  Grid g(2.0, 1.0, 4000, 1.0);
  std::vector<double> sigma;
  for (double x : g.energy) sigma.push_back(1.0 + 2.0 * x);  // linear: its interpolant is exact
  auto one = [](double) { return 1.0; };
  double num = 0.0, den = 0.0;
  GridQuadrature<double>(g.nodes, sigma.data(), 1.49990, 1.50035, false, one, one, num, den);
  Close("a narrow window on 4000 intervals: its width", den, 0.00045, 1e-13);
  Close("... and the integral of 1 + 2 E", num, 0.00045 + (1.50035 * 1.50035 - 1.49990 * 1.49990), 1e-13);
}

namespace {

double NanSigma(const void *, const void *, double, double) { return std::numeric_limits<double>::quiet_NaN(); }

/// The largest |second difference| of a scan, over the largest |first difference|: of order the step over the scale
/// of the function when it is smooth, of order 1 at a jump.
double Roughness(const std::vector<double> &y) {
  double d1 = 0.0, d2 = 0.0;
  for (std::size_t i = 1; i < y.size(); i++) d1 = std::max(d1, std::fabs(y[i] - y[i - 1]));
  for (std::size_t i = 1; i + 1 < y.size(); i++) d2 = std::max(d2, std::fabs(y[i + 1] - 2.0 * y[i] + y[i - 1]));
  return d1 > 0.0 ? d2 / d1 : 0.0;
}

/// The depth integral of the target kernel with a beam spread or straggling on its own panels
/// (KernelParameters::depthStepsPerSigma, docs/upgrade/energy_grid.md section 3.4), against identities that hold
/// whatever the panels are and against the node intervals (depthStepsPerSigma = 0).
void DepthPanels() {
  std::printf("target: the depth integral on its own panels\n");
  const Kernel &k = *KernelNamed("target");
  const double eps = 1e-20;  // c.m. MeV cm^2, constant
  double sigmaLab = 0.004;   // MeV, a beam spread of 4 keV lab (3.3 keV c.m.)
  KernelParameters p;
  p.sigma.at = ConstantSigma;
  p.sigma.owner = &sigmaLab;
  KernelPoint point;
  point.energy = 1.0;
  point.cmFactor = 1.0 / 1.2;
  point.density = 2e18;  // atoms/cm^2: T = 0.02 MeV c.m., 6 sigma
  point.targetThickness = eps * point.density;
  // nodes every 0.25 keV from E0 + 0.03 down to E0 - T - 0.03: 80 intervals per target, 13 per sigma
  Grid g(1.03, 1.0 - point.targetThickness - 0.03, 320, eps);
  auto fold = [&](int steps, const std::vector<double> &values) {
    p.depthStepsPerSigma = steps;
    return k.fold(p, point, g.nodes, values.data());
  };
  const std::vector<double> constant(g.energy.size(), 3.0);
  std::vector<double> linear, resonance;
  for (double e : g.energy) {
    linear.push_back(2.0 + 5.0 * (e - 1.0));
    resonance.push_back(1.0 + 1.0 / (1.0 + std::pow((e - 0.99) / 0.002, 2)));  // a 4 keV wide peak inside the target
  }

  p.gaussian = true;
  for (int steps : {0, 1, 2, 4, 8}) {
    // A constant cross section folds to itself (the Gaussian average is normalised, 1/epsilon constant and the panels
    // tile [E0 - T, E0]), and a linear one to its value at mid-depth (a Gaussian average and 2-point Gauss-Legendre are
    // exact for it), whatever the panels are.
    const std::string what = "k = " + std::to_string(steps) + ": ";
    Close(what + "a constant cross section folds to itself", fold(steps, constant), 3.0, 1e-13);
    Close(what + "a linear one to its value at mid-depth", fold(steps, linear), 2.0 - 5.0 * 0.5 * point.targetThickness,
          1e-13);
    double v, w;
    FoldBoth(k, p, point, g, resonance, v, w);
    Close(what + "the weights give the value", w, v, 1e-13);
  }
  // A resonance inside the target: the panels against the node intervals, the rule of 1e-5 at k = 4 (energy_grid.md
  // section 3.4), and closer as k grows
  const double nodes = fold(0, resonance);
  const double d1 = std::fabs(fold(1, resonance) / nodes - 1.0), d2 = std::fabs(fold(2, resonance) / nodes - 1.0);
  const double d4 = std::fabs(fold(4, resonance) / nodes - 1.0), d8 = std::fabs(fold(8, resonance) / nodes - 1.0);
  std::printf("        resonance, relative to the node intervals: k=1 %.2e, k=2 %.2e, k=4 %.2e, k=8 %.2e\n", d1, d2, d4, d8);
  Check("a resonance: k = 4 within 1e-5 of the node intervals", d4 < 1e-5);
  Check("a resonance: k = 1, 2, 4, 8 move towards the node intervals", d8 < d4 && d4 < d2 && d2 < d1);
  // sigma/k shorter than a node interval everywhere: every panel ends on the next node, the panels are the node
  // intervals bit for bit.  Fails if a panel may end above the next node (the node-interval floor ignored).
  Check("sigma/k below the node spacing (k = 64): the node intervals bit for bit", fold(64, resonance) == nodes);
  // sigma/k exactly the node spacing: every panel ends on a node, by the rounding of a - h or by the floor
  {
    const double spacing = g.energy[0] - g.energy[1];
    sigmaLab = 4.0 * spacing / point.cmFactor;  // c.m. sigma = 4 node intervals, k = 4: one interval
    const double a = fold(0, resonance), b = fold(4, resonance);
    Close("a panel ending exactly on a node (sigma/k = the spacing): the node intervals, to rounding", b / a, 1.0, 1e-12);
  }
  // a Gaussian wider than the whole target: one panel over [E0 - T, E0] at k = 1 (sigma/k > T); the identities hold
  sigmaLab = 0.06;  // 50 keV c.m., the target 20 keV
  {
    Grid wide(1.3, 0.7, 2400, eps);
    p.depthStepsPerSigma = 1;
    const std::vector<double> c(wide.energy.size(), 3.0);
    std::vector<double> l;
    for (double e : wide.energy) l.push_back(2.0 + 5.0 * (e - 1.0));
    Close("sigma > T, k = 1: a constant folds to itself", k.fold(p, point, wide.nodes, c.data()), 3.0, 1e-13);
    Close("sigma > T, k = 1: a linear one to its value at mid-depth", k.fold(p, point, wide.nodes, l.data()),
          2.0 - 5.0 * 0.5 * point.targetThickness, 1e-13);
  }
  sigmaLab = 0.004;
  // The back of the target below the last node: the depth integral ends at the last node, on either rule
  {
    Grid shortGrid(1.03, 1.0 - 0.5 * point.targetThickness, 200, eps);
    const std::vector<double> c(shortGrid.energy.size(), 3.0);
    for (int steps : {0, 4}) {
      p.depthStepsPerSigma = steps;
      Close("back below the last node, k = " + std::to_string(steps) + ": the constant over the half that has nodes",
            k.fold(p, point, shortGrid.nodes, c.data()), 1.5, 1e-13);
    }
  }
  // A NaN beam spread is no spread (the depth's value interpolated) on either rule
  p.sigma.at = NanSigma;
  Check("a NaN sigma: k = 4 is the node intervals bit for bit", fold(4, resonance) == fold(0, resonance));
  p.sigma.at = ConstantSigma;
  // Pure straggling: sigma -> 0 at the surface, where the panels are the node intervals; deeper they widen
  p.gaussian = false;
  p.straggling = true;
  p.stragglingCoefficient = 0.8;  // c.m. keV^1/2: 3.6 keV at the back
  // (A linear cross section is not exact here on either rule: near the surface the Gaussian is narrower than a node
  // interval and its window, split at a node, is averaged by Gauss-Legendre asymmetrically: 1.3e-10 relative.)
  for (int steps : {0, 1, 4}) {
    const std::string what = "straggling, k = " + std::to_string(steps) + ": ";
    Close(what + "a constant cross section folds to itself", fold(steps, constant), 3.0, 1e-13);
    Close(what + "a linear one to its value at mid-depth (1e-9: the inner average, above)", fold(steps, linear),
          2.0 - 5.0 * 0.5 * point.targetThickness, 1e-9);
  }
  const double strag0 = fold(0, resonance), strag4 = fold(4, resonance);
  Close("straggling, a resonance: k = 4 within 1e-5 of the node intervals (relative)", strag4 / strag0, 1.0, 1e-5);
  p.stragglingCoefficient = 0.0;  // Bohr straggling (z1 = 2 on z2 = 7)
  point.z1 = 2;
  point.z2 = 7;
  const double bohr0 = fold(0, resonance), bohr4 = fold(4, resonance);
  Close("Bohr straggling, a resonance: k = 4 within 1e-5 of the node intervals (relative)", bohr4 / bohr0, 1.0, 1e-5);
  Close("Bohr straggling: a constant folds to itself", fold(4, constant), 3.0, 1e-13);
  p.straggling = false;
  p.gaussian = true;

  // Smooth in the point's energy (an energy shift moves E0 across nodes and panel ends) and in the thickness (a
  // fitted density moves the back E0 - T(N)): a scan in steps of 1/40 node interval is no rougher at k = 4 than on
  // the node intervals (where the panel ends are nodes).
  const double spacing = g.energy[0] - g.energy[1];
  for (const bool thickness : {false, true}) {
    std::vector<double> y0, y4;
    const double e0 = point.energy, t0 = point.targetThickness;
    for (int i = 0; i <= 200; i++) {
      const double step = (i - 100) * spacing / 40.0;
      if (thickness) {
        point.targetThickness = t0 + step;
        point.density = point.targetThickness / eps;
      } else {
        point.energy = e0 + step;
      }
      y0.push_back(fold(0, resonance));
      y4.push_back(fold(4, resonance));
    }
    point.energy = e0;
    point.targetThickness = t0;
    point.density = t0 / eps;
    const double r0 = Roughness(y0), r4 = Roughness(y4);
    const std::string what = thickness ? "the thickness (a fitted density)" : "the energy (a shift across nodes)";
    std::printf("        scan in %s: roughness %.3e on the node intervals, %.3e at k = 4\n", what.c_str(), r0, r4);
    Check("a scan in " + what + ": no rougher at k = 4 than on the node intervals", r4 <= 1.5 * r0 + 1e-6);
  }
  // A layer yield: the back of the layer found on the nodes (LayerExit.h), the yield per incident particle 1e-24 N
  // times a constant cross section, on either rule
  p.layerYield = true;
  for (int steps : {0, 4})
    Close("layer yield, k = " + std::to_string(steps) + ": 1e-24 N sigma for a constant", fold(steps, constant),
          1e-24 * point.density * 3.0, 1e-12);
  p.layerYield = false;
  p.depthStepsPerSigma = 0;
}


/// A resonance's core lattice finer than 2e-10 MeV inside the target (tests/convolution_unify/models/tgt_straggle at
/// --refine-quadrature=32: 0.2 eV / 1600 points per width = 1.25e-10 MeV): every node interval counts in the depth
/// integral.  Before, a depth interval with half-width below 1e-10 MeV was skipped: the core dropped out of the
/// node-interval integral (K = 0), 5.6e-4 off at the points whose target covers the resonance, 7 times faster.
void FineCore() {
  std::printf("target: a core lattice finer than 2e-10 MeV in the depth integral\n");
  const Kernel &k = *KernelNamed("target");
  const double eps = 1e-20;
  KernelParameters p;
  p.straggling = true;
  p.stragglingCoefficient = 0.04;  // c.m. keV^1/2, as tgt_straggle
  KernelPoint point;
  point.energy = 1.0;
  point.cmFactor = 1.0 / 1.2;
  point.density = 2e18;
  point.targetThickness = eps * point.density;  // 0.02 MeV
  // 0.25 keV nodes from 1.01 down to 0.97, and 2000 extra intervals of 1e-10 MeV (0.2 eV) at 0.99
  std::vector<double> energy, stopping;
  for (int i = 0; i <= 160; i++) {
    const double e = 1.01 - 0.00025 * i;
    energy.push_back(e);
    if (std::fabs(e - 0.99) < 1e-12)
      for (int j = 1; j <= 2000; j++) energy.push_back(0.99 - 1.0e-10 * j);
  }
  stopping.assign(energy.size(), eps);
  KernelNodes nodes;
  nodes.n = static_cast<int>(energy.size());
  nodes.energy = energy.data();
  nodes.stopping = stopping.data();
  const std::vector<double> constant(energy.size(), 3.0);
  for (int steps : {0, 4}) {
    p.depthStepsPerSigma = steps;
    Close("K = " + std::to_string(steps) + ": a constant folds to itself across the 1e-10 MeV intervals",
          k.fold(p, point, nodes, constant.data()), 3.0, 1e-12);
  }
}

}  // namespace

int main() {
  LinearFormArithmetic();
  std::printf("the table\n");
  std::set<std::string> names;
  for (const Kernel &k : Kernels()) {
    Check(k.name + ": a unique name", names.insert(k.name).second);
    Check(k.name + ": a format-3 keyword", !k.keyword.empty());
    Check(k.name + ": a support", k.support != nullptr);
    if (k.stage == Kernel::Stage::kResolution)
      Check(k.name + ": fold and weights", k.fold && k.weights && !k.broaden);
    else
      Check(k.name + ": the broadening on both value types, d/dT and its weights",
            k.broaden && k.broadenForm && k.broadenDT && k.broadeningWeights && !k.fold);
    Check(k.name + ": KernelNamed finds it", KernelNamed(k.name) == &k);
    if (k.tableForm) {
      const std::string field = k.keyword.substr(0, k.keyword.find(' '));
      const std::string form = k.keyword.substr(k.keyword.find(' ') + 1);
      Check(k.name + ": KernelOfForm finds it", KernelOfForm(field.substr(0, field.find('.')),
                                                             field.substr(field.find('.') + 1), form) == &k);
      for (const KernelParameter &p : k.parameters)
        Check(k.name + "." + p.name + ": a dimension and a unit", !p.dimension.empty() && !p.unit.empty());
    }
  }
  Check("no kernel named 'none'", KernelNamed("none") == nullptr);

  const double sigmaLab = 0.004;  // MeV
  KernelParameters p;
  p.sigma.at = ConstantSigma;
  p.sigma.owner = &sigmaLab;
  KernelPoint point;
  point.energy = 1.0;
  point.labEnergy = 1.2;
  point.nominalLabEnergy = 1.2;
  point.cmFactor = 1.0 / 1.2;

  std::printf("Gaussian beam spread\n");
  {
    const Kernel &k = *KernelNamed("gaussian");
    p.gaussian = true;
    Grid g(1.0 + 5.0 * sigmaLab, 1.0 - 5.0 * sigmaLab, 40, 1.0);
    double v, w;
    FoldBoth(k, p, point, g, std::vector<double>(g.energy.size(), 3.0), v, w);
    Close("a constant survives", v, 3.0, 1e-14);
    Close("the weights give the same value", w, v, 1e-14);
    std::vector<double> linear;
    for (double e : g.energy) linear.push_back(2.0 + 5.0 * (e - 1.0));
    FoldBoth(k, p, point, g, linear, v, w);
    Close("a linear cross section about the centre is its value there", v, 2.0, 1e-13);
    Close("the weights give the same value", w, v, 1e-14);
  }

  std::printf("thin target, constant stopping\n");
  {
    const Kernel &k = *KernelNamed("target");
    p.gaussian = false;
    const double eps = 1e-20;      // c.m. MeV cm^2 (10 eV per 1e15 atoms/cm^2)
    const double density = 1e18;   // atoms/cm^2
    point.density = density;
    point.targetThickness = eps * density;  // 0.01 MeV
    Grid g(1.0, 1.0 - point.targetThickness, 20, eps);
    std::vector<double> linear;
    for (double e : g.energy) linear.push_back(2.0 + 5.0 * (e - 1.0));
    double v, w;
    FoldBoth(k, p, point, g, linear, v, w);
    Close("the depth average of a linear cross section is its value at mid-depth", v, 2.0 - 5.0 * 0.005, 1e-12);
    Close("the weights give the same value", w, v, 1e-14);
    p.thickTarget = true;
    FoldBoth(k, p, point, g, std::vector<double>(g.energy.size(), 3.0), v, w);
    Close("thick: 1e-24 sigma dE / epsilon", v, 1e-24 * 3.0 * point.targetThickness / eps, 1e-12);
    p.thickTarget = false;
  }

  std::printf("rectangular resolution\n");
  {
    // window 20 keV lab about E0 = 1 MeV c.m.; f = 1/1.2, so 1/60 MeV c.m.; nodes every 1/6000 MeV over 3 windows
    const Kernel &k = *KernelNamed("rectangular");
    double width = 0.02;  // MeV, lab
    p.values = &width;
    p.numValues = 1;
    const double f = point.cmFactor, w = f * width;
    Grid g(1.0 + 1.5 * w, 1.0 - 1.5 * w, 300, 1.0);
    auto at = [&](double (*s)(double)) {
      std::vector<double> v;
      for (double e : g.energy) v.push_back(s(e));
      return v;
    };
    double v, wv;
    FoldBoth(k, p, point, g, at([](double e) { return 2.0 + 5.0 * (e - 1.0); }), v, wv);
    Close("sigma linear in E: the average is sigma(E0)", v, 2.0, 1e-13);
    Close("the weights give the same value", wv, v, 1e-14);
    // sigma'' = 2 a: sigma(E0) + sigma'' w^2/24, to the linear interpolation between nodes (h^2 sigma''/12 per
    // interval averaged: h = w/100, a relative 1e-4 of the curvature term)
    const std::vector<double> quad = at([](double e) { return 2.0 + 3.0 * (e - 1.0) + 400.0 * (e - 1.0) * (e - 1.0); });
    FoldBoth(k, p, point, g, quad, v, wv);
    const double h = (g.energy[0] - g.energy[1]);
    Close("sigma quadratic: sigma(E0) + sigma'' w^2/24 (+ sigma'' h^2/12 of the interpolation)", v,
          2.0 + 800.0 * w * w / 24.0 + 800.0 * h * h / 12.0, 1e-12);
    // a step from 0 to 1 between two nodes just below E0 + w/4: the node values ramp across one interval
    Grid s(1.0 + 1.5 * w, 1.0 - 1.5 * w, 300, 1.0);
    const double eStep = s.energy[125];  // a node 0.25 w above E0 (125 intervals of w/100 below the top, 1.5 w)
    std::vector<double> step;
    for (double e : s.energy) step.push_back(e >= eStep ? 1.0 : 0.0);
    FoldBoth(k, p, point, s, step, v, wv);
    // the window [E0 - w/2, E0 + w/2] holds (E0 + w/2 - eStep) of value 1 and half an interval h of the ramp
    Close("a step: the fraction of the window above it", v, (1.0 + 0.5 * w - eStep + 0.5 * h) / w, 1e-12);
    // d/dw against central differences, on the quadratic (window edges between nodes)
    width = 0.0201;
    const double d = k.derivative(p, point, g.nodes, quad.data(), 0);
    double plus, minus;
    width = 0.0201 * (1.0 + 1e-6);
    plus = k.fold(p, point, g.nodes, quad.data());
    width = 0.0201 * (1.0 - 1e-6);
    minus = k.fold(p, point, g.nodes, quad.data());
    Close("dY/dw against central differences", d, (plus - minus) / (2.0 * 0.0201e-6), 1e-6);
    SupportPoint sp;
    sp.energy = 1.0;
    sp.cmFactor = f;
    double hi, lo;
    EffectKernels ek;
    ek.resolution = &k;
    width = 0.02;
    EffectSupport(ek, p, sp, hi, lo);
    Check("support: the window [E0 - f w/2, E0 + f w/2]", hi == 1.0 + 0.5 * w && lo == 1.0 - 0.5 * w);
    // a fitted width: the grid spans the layout value, the fold the present one
    double layout = 0.03;
    p.layoutValues = &layout;
    EffectSupport(ek, p, sp, hi, lo);
    Check("support of a fitted width: the window at its layout value", hi == 1.0 + 0.5 * f * layout && lo == 1.0 - 0.5 * f * layout);
    p.layoutValues = nullptr;
    p.values = nullptr;
    p.numValues = 0;
  }

  std::printf("triangular resolution\n");
  {
    // base 20 keV lab about E0 = 1 MeV c.m.; nodes every w/100 c.m. over 3 bases, E0 a node
    const Kernel &k = *KernelNamed("triangular");
    double width = 0.02;  // MeV, lab
    p.values = &width;
    p.numValues = 1;
    const double f = point.cmFactor, w = f * width, h = 0.5 * w;
    Grid g(1.0 + 1.5 * w, 1.0 - 1.5 * w, 300, 1.0);
    auto at = [&](double (*s)(double)) {
      std::vector<double> v;
      for (double e : g.energy) v.push_back(s(e));
      return v;
    };
    double v, wv;
    FoldBoth(k, p, point, g, at([](double e) { return 2.0 + 5.0 * (e - 1.0); }), v, wv);
    Close("sigma linear in E: the average is sigma(E0)", v, 2.0, 1e-13);
    Close("the weights give the same value", wv, v, 1e-14);
    // sigma = 2 + 3 x + 400 x^2: sigma(E0) + 400 <x^2>, <x^2> = h^2/6 for the triangle, plus the linear interpolation's
    // h_n^2/12 per interval of the curvature (h_n the node spacing)
    const std::vector<double> quad = at([](double e) { return 2.0 + 3.0 * (e - 1.0) + 400.0 * (e - 1.0) * (e - 1.0); });
    FoldBoth(k, p, point, g, quad, v, wv);
    const double hn = g.energy[0] - g.energy[1];
    Close("sigma quadratic: sigma(E0) + sigma'' h^2/12 (+ sigma'' h_n^2/12 of the interpolation)", v,
          2.0 + 800.0 * h * h / 12.0 + 800.0 * hn * hn / 12.0, 1e-12);
    // d/dw against central differences, on the quadratic (edges between nodes)
    width = 0.0201;
    const double d = k.derivative(p, point, g.nodes, quad.data(), 0);
    width = 0.0201 * (1.0 + 1e-6);
    const double plus = k.fold(p, point, g.nodes, quad.data());
    width = 0.0201 * (1.0 - 1e-6);
    const double minus = k.fold(p, point, g.nodes, quad.data());
    Close("dY/dw against central differences", d, (plus - minus) / (2.0 * 0.0201e-6), 1e-6);
    // and against the closed form d/dw [400 h^2/6] = 400 h f/6 (the interpolation term does not depend on w)
    Close("dY/dw: the closed form 400 h f / 6", d, 400.0 * (0.5 * f * 0.0201) * f / 6.0, 1e-6);
    width = 0.02;
    SupportPoint sp;
    sp.energy = 1.0;
    sp.cmFactor = f;
    double hi, lo;
    EffectKernels ek;
    ek.resolution = &k;
    EffectSupport(ek, p, sp, hi, lo);
    Check("support: the base [E0 - f w/2, E0 + f w/2]", hi == 1.0 + h && lo == 1.0 - h);
    p.values = nullptr;
    p.numValues = 0;
  }

  std::printf("support\n");
  {
    SupportPoint s;
    s.energy = 1.0;
    s.cmFactor = 1.0;
    s.minimumEnergy = 0.001;
    double hi, lo;
    EffectKernels ek;
    ek.resolution = KernelNamed("gaussian");
    p.gaussian = true;
    EffectSupport(ek, p, s, hi, lo);
    Close("Gaussian: E0 + 5 sigma", hi, 1.0 + 5.0 * sigmaLab, 1e-15);
    Close("Gaussian: E0 - 5 sigma", lo, 1.0 - 5.0 * sigmaLab, 1e-15);
    ek.resolution = nullptr;
    EffectSupport(ek, p, s, hi, lo);
    Check("no kernel: the point itself", hi == 1.0 && lo == 1.0);
    // the floor: a charged pair's Gaussian support is cut at minimumEnergy; a neutral pair's reaches down to 1e-6 of
    // the point's energy (no Coulomb barrier near the threshold to keep away from)
    ek.resolution = KernelNamed("gaussian");
    s.energy = 0.0011;
    s.z1 = 1, s.z2 = 6;
    EffectSupport(ek, p, s, hi, lo);
    Check("Gaussian, charged pair near the floor: cut at the floor", 0.0011 - 5.0 * sigmaLab < 0.001 && lo == 0.001);
    s.z1 = 0;
    EffectSupport(ek, p, s, hi, lo);
    Check("Gaussian, neutral pair: not cut at the floor",
          lo == std::max(0.0011 - 5.0 * sigmaLab, 1.0e-6 * 0.0011) && lo < 0.001);
    s.thm = true;
    EffectSupport(ek, p, s, hi, lo);
    Check("Gaussian, neutral THM point: cut at the floor", lo >= 0.001);
  }

  // The rule of include/ShiftedFold.h (the owner's answer of 2026-11-18): a point measured at E_n with the shift s
  // folds as the same point without a shift at E_n + s, its reconstructed-energy window moved by s.  With the
  // detailed-balance weight the norm is the weight at the point's own energy, the true one; at the nominal energy (the
  // kernel before) the shifted point came out 7.7e-4 off its twin here (D ~ E / E_gamma^2, s / E = 0.25 %).
  std::printf("beam profile: a shifted point is its twin at the shifted energy\n");
  {
    const Kernel &k = *KernelNamed("beam_profile");
    const std::vector<BeamProfileComponent> profile = {{1.21, 0.02, -1.5, 1.0}};  // lab MeV
    KernelParameters q;
    q.profile = &profile;
    q.tpcSigma = 0.003;
    q.detailedBalance = true;
    const double f = 1.0 / 1.2, s = 0.003;  // the c.m./lab factor, the shift (lab MeV)
    KernelPoint shifted;
    shifted.cmFactor = f;
    shifted.nominalLabEnergy = 1.2;
    shifted.labEnergy = 1.2 + s;
    shifted.energy = f * (1.2 + s);
    shifted.binLow = f * 1.196;  // the window as stored: unshifted, c.m.
    shifted.binHigh = f * 1.204;
    shifted.photoQ = 1.9;          // Q_gamma (MeV)
    shifted.photoMass = 13.0 * 931.494;
    KernelPoint twin = shifted;
    twin.nominalLabEnergy = twin.labEnergy;
    twin.binLow = f * (1.196 + s);
    twin.binHigh = f * (1.204 + s);
    Grid g(f * 1.32, f * 1.08, 480, 1.0);
    for (const bool constant : {true, false}) {
      std::vector<double> sigma;
      for (double e : g.energy) sigma.push_back(constant ? 3.0 : 1.0 + 40.0 * (e - 1.0) * (e - 1.0));
      double vs, ws, vt, wt;
      FoldBoth(k, q, shifted, g, sigma, vs, ws);
      FoldBoth(k, q, twin, g, sigma, vt, wt);
      const std::string what = constant ? "a constant" : "a parabola";
      Close(what + ": the shifted point = its twin (relative)", vs / vt, 1.0, 1e-12);
      Close(what + ": the weights give the same value", ws, vs, 1e-13);
    }
  }

  WindowSearch();
  DepthPanels();
  FineCore();
  DopplerMemoSame();
  DopplerBeforeResolution();
  EvWindow();

  std::printf("%s\n", failures ? "FAILED" : "all passed");
  return failures ? 1 : 0;
}
