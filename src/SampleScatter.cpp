// The table of a yield's single- and multiple-scattering terms (SampleScatter.h).
#include "SampleScatter.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "CalculationPlan.h"
#include "CompoundSystem.h"
#include "Config.h"
#include "JGroup.h"
#include "LevelState.h"
#include "PPair.h"
#include "Results.h"
#include "Segment.h"
#include "SiteObservable.h"
#include "TargetEffect.h"
#include "Unit.h"
#include "WorkingCopy.h"
#include "azure2/experiment/Expression.h"
#include "azure2/experiment/Kernels.h"
#include "azure2/experiment/Prediction.h"
#include "azure2/support/FloatingPointPrecision.h"

namespace azure2 {
namespace {

namespace sc = experiment::scattering;

/// The geometric lattice the nodes start from: relative steps of at least this, at most kLatticeNodes nodes.
constexpr double kLatticeStep = 2e-3;
constexpr int kLatticeNodes = 3000;
/// Bisection stops at this relative width, and at this many nodes (the table then fails: no silent coarse table).
constexpr double kMinWidth = 1e-11;
constexpr std::size_t kMaxNodes = 400000;
/// Rows may move this far (relative) from the energies the table was built for (an energy shift's finite step).
constexpr double kRowMargin = 2e-3;

/// What a node holds before any broadening: sigma_c, sigma_t, then B_0 .. B_{K-1}.
struct NodeValues {
  std::vector<double> v;
};

/// The segment's part of the evaluation a node needs.
struct NodeSetup {
  const Segment *segment = nullptr;
  std::vector<int> reactionTerms;   ///< the segment's terms that make sigma_c
  std::vector<double> reactionScale;  ///< their scaling
  int totalTerm = -1;
  int entranceKey = 0;
  int numL = 0;
};

bool IsDoppler(const WorkingCopy &data, const Unit *base) {
  if (!base || !base->IsTargetEffect()) return false;
  const TargetEffect *effect = data.Data().GetTargetEffect(base->GetTargetEffectNum());
  return effect && effect->IsDoppler();
}

NodeSetup SetupOf(const Segment &segment) {
  NodeSetup s;
  s.segment = &segment;
  s.entranceKey = segment.GetEntranceKey();
  const experiment::Prediction *p = segment.GetPrediction();
  if (!p || p->tree.Transforms().size() != 1)
    throw std::logic_error("scattering terms: segment " + std::to_string(segment.GetSegmentKey()) +
                           " has no yield transform");
  for (const experiment::TransformTerm &t : p->tree.Transforms()[0].terms) {
    const int term = p->leaves[t.input].term;
    if (t.total) {
      s.totalTerm = term;
    } else {
      s.reactionTerms.push_back(term);
      s.reactionScale.push_back(t.c);
    }
  }
  if (s.totalTerm < 0) throw std::logic_error("scattering terms: the yield has no total term");
  s.numL = Config::maxLOrder + 1;
  return s;
}

/// One solve at c.m. energy E: the reaction terms, the total, the elastic Legendre coefficients.
NodeValues EvaluateNode(WorkingCopy &data, const NodeSetup &s, const CompoundSystem *compound, const LevelState &state,
                        const Config &configure, double E) {
  std::vector<std::unique_ptr<Unit>> units;
  for (int term : s.reactionTerms) units.push_back(std::make_unique<Unit>(0.0, E, s.segment, term));
  units.push_back(std::make_unique<Unit>(0.0, E, s.segment, s.totalTerm));
  units.push_back(std::make_unique<Unit>(0.0, E, s.entranceKey, s.entranceKey, false, false, true, 0.0, 0, s.numL - 1));
  Results scratch;
  std::size_t offset = 0;
  for (auto &u : units) {
    const int nAng = u->ResultAngularCapacity(RecordCapacity{s.numL, 0});
    u->SetResultRecord(offset, nAng, 0);
    offset += Results::RecordSize(nAng, 0);
  }
  scratch.slot.assign(offset, 0.0);
  std::vector<Site *> sites;
  for (auto &u : units) {
    u->Initialize(&data, compound, configure);
    sites.push_back(u.get());
  }
  SolveAtOneEnergy(compound, state, data.ThmCoherentValues(), configure, scratch, sites.data(), (int)sites.size());
  NodeValues out;
  out.v.assign(2 + s.numL, 0.0);
  for (std::size_t q = 0; q < s.reactionTerms.size(); q++) out.v[0] += s.reactionScale[q] * units[q]->GetFitCrossSection(scratch);
  out.v[1] = units[s.reactionTerms.size()]->GetFitCrossSection(scratch);
  const Unit &el = *units.back();
  const int K = std::min(el.NumLegendreCoefficients(scratch), s.numL);
  const double *B = el.LegendreCoefficients(scratch);
  for (int L = 0; L < K; L++) out.v[2 + L] = B[L];
  for (double x : out.v)
    if (!std::isfinite(x)) throw std::runtime_error("a non-finite cross section at E_cm " + std::to_string(E) + " MeV");
  return out;
}

/// Evaluate the energies `es` into `vals` (parallel over them with `parallel`); the first failure's reason, or "".
std::string EvaluateAll(WorkingCopy &data, const NodeSetup &s, const CompoundSystem *compound, const LevelState &state,
                        const Config &configure, const std::vector<double> &es, std::vector<NodeValues> &vals, bool parallel) {
  vals.assign(es.size(), NodeValues());
  std::vector<std::string> why(es.size());
  (void)parallel;
#pragma omp parallel for schedule(dynamic, 16) if (parallel)
  for (int k = 0; k < (int)es.size(); k++) {
    const azure2::support::ExtendedPrecisionScope fpPrecision;
    try {
      vals[k] = EvaluateNode(data, s, compound, state, configure, es[k]);
    } catch (const std::exception &e) {
      why[k] = e.what();
    } catch (...) {
      why[k] = "unknown exception";
    }
  }
  for (std::size_t k = 0; k < es.size(); k++)
    if (!why[k].empty()) return "at E_cm " + std::to_string(es[k]) + " MeV: " + why[k];
  return "";
}

/// The c.m. energies of the segment's rows (its points and their sub-points).
void RowRange(WorkingCopy &data, const Segment &segment, double &lo, double &hi) {
  lo = HUGE_VAL;
  hi = -HUGE_VAL;
  for (int p = 1; p <= segment.NumPoints(); p++) {
    Unit *base = segment.GetPoint(data, p);
    if (!base) continue;
    lo = std::min(lo, base->GetCMEnergy());
    hi = std::max(hi, base->GetCMEnergy());
    if (!Segment::HasSubPointIntegration(data, base)) continue;
    for (int j = 1; j <= base->NumSubPoints(); j++) {
      const double e = base->GetSubPoint(data, j)->GetCMEnergy();
      lo = std::min(lo, e);
      hi = std::max(hi, e);
    }
  }
}

/// The nodes before bisection: the lattice and the level anchors in [lo, hi].
std::vector<double> StartNodes(const CompoundSystem *compound, const LevelState &state, const PPair *entrance, double lo,
                               double hi) {
  std::vector<double> e;
  const double span = std::log(hi / lo);
  const int n = std::max(2, std::min(kLatticeNodes, (int)std::ceil(span / kLatticeStep)));
  for (int k = 0; k <= n; k++) e.push_back(lo * std::exp(span * k / n));
  const double threshold = entrance->GetSepE() + entrance->GetExE();
  for (int j = 1; j <= compound->NumJGroups(); j++) {
    const JGroup *g = compound->GetJGroup(j);
    if (g->GetNucleus() != entrance->GetNucleus()) continue;
    for (int la = 1; la <= g->NumLevels(); la++) {
      const double er = state.E(j, la) - threshold;
      if (!(er > lo && er < hi)) continue;
      e.push_back(er);
      for (double x = -9.0; x <= -2.99; x += 0.5)
        for (double sign : {-1.0, 1.0}) {
          const double a = er * (1.0 + sign * std::pow(10.0, x));
          if (a > lo && a < hi) e.push_back(a);
        }
    }
  }
  std::sort(e.begin(), e.end());
  e.erase(std::unique(e.begin(), e.end()), e.end());
  return e;
}

/// The intervals to bisect: around every node whose value departs from the line through its neighbours.
std::vector<double> Midpoints(const std::vector<double> &e, const std::vector<NodeValues> &v) {
  const std::size_t n = e.size();
  // the quantities tested: sigma_c, sigma_t, 4 pi B_0, 4 pi B_1; each with a floor of 1e-4 of its largest value
  const int numQ = std::min<int>(4, (int)v[0].v.size());
  std::vector<double> floor(numQ, 0.0);
  for (const NodeValues &x : v)
    for (int q = 0; q < numQ; q++) floor[q] = std::max(floor[q], std::fabs(x.v[q]));
  for (double &f : floor) f *= 1e-4;
  std::vector<char> mark(n, 0);  // interval k = (e[k], e[k+1])
  for (std::size_t j = 1; j + 1 < n; j++) {
    const double t = (e[j] - e[j - 1]) / (e[j + 1] - e[j - 1]);
    for (int q = 0; q < numQ; q++) {
      const double line = v[j - 1].v[q] + t * (v[j + 1].v[q] - v[j - 1].v[q]);
      if (std::fabs(v[j].v[q] - line) > kScatterTableTolerance * std::max(std::fabs(v[j].v[q]), floor[q])) {
        mark[j - 1] = mark[j] = 1;
        break;
      }
    }
  }
  std::vector<double> mid;
  for (std::size_t k = 0; k + 1 < n; k++)
    if (mark[k] && e[k + 1] - e[k] > kMinWidth * e[k + 1]) mid.push_back(0.5 * (e[k] + e[k + 1]));
  return mid;
}

/// Within tolerance of the line through its neighbours a and b: node j's sigma_c, sigma_t, B_0 and B_1 (the
/// quantities and floors of Midpoints).
bool OnLine(const sc::Table &t, std::size_t a, std::size_t j, std::size_t b, const double *floor) {
  const double f = (t.e[j] - t.e[a]) / (t.e[b] - t.e[a]);
  auto ok = [&](const std::vector<double> &v, std::size_t stride, std::size_t off, double fl) {
    const double x = v[j * stride + off], line = v[a * stride + off] + f * (v[b * stride + off] - v[a * stride + off]);
    return std::fabs(x - line) <= kScatterTableTolerance * std::max(std::fabs(x), fl);
  };
  return ok(t.sigmaC, 1, 0, floor[0]) && ok(t.sigmaT, 1, 0, floor[1]) && ok(t.legendre, t.numL, 0, floor[2]) &&
         (t.numL < 2 || ok(t.legendre, t.numL, 1, floor[3]));
}

/*!
 * The table on fewer nodes: the highest Legendre order any node needs, and the nodes the others interpolate within
 * tolerance dropped (greedy, from the bottom; after a Doppler broadening most of the nodes that resolved the
 * unbroadened resonances are not needed).
 */
void Thin(sc::Table &t) {
  const std::size_t n = t.size();
  if (n < 3) return;
  double b0 = 0.0;
  for (std::size_t k = 0; k < n; k++) b0 = std::max(b0, std::fabs(t.legendre[k * t.numL]));
  int K = 1;
  for (std::size_t k = 0; k < n; k++)
    for (int L = K; L < t.numL; L++)
      if (std::fabs(t.legendre[k * t.numL + L]) > 1e-15 * b0) K = L + 1;
  double floor[4] = {0.0, 0.0, 0.0, 0.0};
  for (std::size_t k = 0; k < n; k++) {
    floor[0] = std::max(floor[0], std::fabs(t.sigmaC[k]));
    floor[1] = std::max(floor[1], std::fabs(t.sigmaT[k]));
    floor[2] = std::max(floor[2], std::fabs(t.legendre[k * t.numL]));
    if (t.numL > 1) floor[3] = std::max(floor[3], std::fabs(t.legendre[k * t.numL + 1]));
  }
  for (double &f : floor) f *= 1e-4;
  // no interval wider than a quarter of the scattering window (SolveMultiple keeps the window's lower edge out of its
  // top interval)
  const double maxWidth = 0.25 * (1.0 - sc::LowestRatio(t.A));
  std::vector<std::size_t> keep{0};
  std::size_t a = 0;
  while (a + 1 < n) {
    // the farthest b with every node between a and b on the line (a, b)
    std::size_t b = a + 1;
    while (b + 1 < n && t.e[b + 1] - t.e[a] <= maxWidth * t.e[a]) {
      bool ok = true;
      for (std::size_t j = a + 1; j <= b && ok; j++) ok = OnLine(t, a, j, b + 1, floor);
      if (!ok) break;
      b++;
    }
    keep.push_back(b);
    a = b;
  }
  sc::Table out;
  out.A = t.A;
  out.disk = t.disk;
  out.numL = K;
  for (std::size_t k : keep) {
    out.e.push_back(t.e[k]);
    out.sigmaC.push_back(t.sigmaC[k]);
    out.sigmaT.push_back(t.sigmaT[k]);
    out.legendre.insert(out.legendre.end(), t.legendre.begin() + k * t.numL, t.legendre.begin() + k * t.numL + K);
  }
  t = std::move(out);
}

std::shared_ptr<ScatterTable> Failed(std::string why) {
  auto t = std::make_shared<ScatterTable>();
  t->failure = std::move(why);
  return t;
}

}  // namespace

bool Scatters(const Segment &segment) {
  return segment.IsYield() && segment.GetReaction().scattering.mode != experiment::SampleScatteringSpec::Mode::None;
}

std::vector<double> ScatterStamp(const WorkingCopy &data, const Segment &segment, const CompoundSystem *compound,
                                 const LevelState &state) {
  std::vector<double> s;
  for (int j = 1; j <= compound->NumJGroups(); j++) {
    const JGroup *g = compound->GetJGroup(j);
    for (int la = 1; la <= g->NumLevels(); la++) {
      s.push_back(state.E(j, la));
      for (int ch = 1; ch <= g->NumChannels(); ch++) s.push_back(state.Gamma(j, la, ch));
    }
  }
  s.push_back(segment.GetSampleThickness(data.State(segment)));
  const Unit *base = segment.NumPoints() > 0 ? segment.GetPoint(data, 1) : nullptr;
  if (base && base->IsTargetEffect()) {
    const TargetEffectValues &v = data.EffectValues(base->GetTargetEffectNum());
    s.push_back(v.dopplerTemperature);
    s.insert(s.end(), v.kernelValues.begin(), v.kernelValues.end());
  }
  return s;
}

std::shared_ptr<const ScatterTable> BuildScatterTable(WorkingCopy &data, const Segment &segment, const CompoundSystem *compound,
                                                      const LevelState &state, const Config &configure, bool parallel) {
  const experiment::SampleScatteringSpec &spec = segment.GetReaction().scattering;
  const bool multiple = spec.mode == experiment::SampleScatteringSpec::Mode::Multiple;
  const PPair *entrance = compound->GetPairFromKey(segment.GetEntranceKey());
  if (!entrance) return Failed("the entrance pair " + std::to_string(segment.GetEntranceKey()) + " does not exist");
  double rowLo, rowHi;
  RowRange(data, segment, rowLo, rowHi);
  if (!(rowLo > 0.0) || !(rowHi >= rowLo)) return Failed("the segment has no point above the entrance threshold");
  rowLo *= 1.0 - kRowMargin;
  rowHi *= 1.0 + kRowMargin;
  const double A = entrance->GetM(2) / entrance->GetM(1);
  const double alpha = sc::LowestRatio(A);
  // the lowest E' of one scattering, alpha E; for two or more, alpha^3 E (SAMMY's Emins, src/dat/mdat1.f90: y below
  // it is 0, so the chain of scatterings is cut after the third)
  const double bottom = (multiple ? alpha * alpha * alpha : alpha) * rowLo, top = rowHi;

  // The nodes span the Doppler kernel's window beyond [bottom, top] (the sample's free-gas temperature).
  Unit *base = segment.GetPoint(data, 1);
  const bool doppler = IsDoppler(data, base);
  const TargetEffect *effect = doppler ? data.Data().GetTargetEffect(base->GetTargetEffectNum()) : nullptr;
  experiment::KernelParameters params;
  experiment::KernelPoint kpoint;
  double lo = bottom, hi = top;
  if (doppler) {
    const TargetEffectValues &values = data.EffectValues(base->GetTargetEffectNum());
    params = effect->KernelParametersFor(configure);
    if (!values.kernelValues.empty()) params.values = values.kernelValues.data();
    kpoint.cmFactor = base->GetCMFactor();
    kpoint.temperature = values.dopplerTemperature;
    double a, b;
    experiment::DopplerWindow(params, bottom, kpoint.cmFactor, lo, b);
    experiment::DopplerWindow(params, top, kpoint.cmFactor, a, hi);
    lo = std::max(lo, 1e-3 * bottom);
  }

  const NodeSetup setup = SetupOf(segment);
  std::vector<double> e = StartNodes(compound, state, entrance, lo, hi);
  std::vector<NodeValues> v;
  std::string why = EvaluateAll(data, setup, compound, state, configure, e, v, parallel);
  if (!why.empty()) return Failed(why);
  for (int round = 0; round < 60; round++) {
    const std::vector<double> mid = Midpoints(e, v);
    if (mid.empty()) break;
    if (e.size() + mid.size() > kMaxNodes)
      return Failed("more than " + std::to_string(kMaxNodes) + " nodes would be needed between E_cm " + std::to_string(lo) +
                    " and " + std::to_string(hi) + " MeV");
    std::vector<NodeValues> mv;
    why = EvaluateAll(data, setup, compound, state, configure, mid, mv, parallel);
    if (!why.empty()) return Failed(why);
    std::vector<std::pair<double, NodeValues>> all;
    all.reserve(e.size() + mid.size());
    for (std::size_t k = 0; k < e.size(); k++) all.emplace_back(e[k], std::move(v[k]));
    for (std::size_t k = 0; k < mid.size(); k++) all.emplace_back(mid[k], std::move(mv[k]));
    std::sort(all.begin(), all.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
    e.clear();
    v.clear();
    for (auto &x : all) {
      e.push_back(x.first);
      v.push_back(std::move(x.second));
    }
  }

  auto out = std::make_shared<ScatterTable>();
  out->rowLo = rowLo;
  out->rowHi = rowHi;
  out->stamp = ScatterStamp(data, segment, compound, state);
  sc::Table &t = out->table;
  t.A = A;
  t.disk.thickness = spec.disk ? spec.thickness : 0.0;
  t.disk.sample = spec.radius;
  t.disk.beam = spec.beamRadius;
  t.numL = setup.numL;
  const int nv = 2 + setup.numL;
  auto store = [&](double energy, const double *x) {
    t.e.push_back(energy);
    t.sigmaC.push_back(x[0]);
    t.sigmaT.push_back(x[1]);
    t.legendre.insert(t.legendre.end(), x + 2, x + nv);
  };
  if (!doppler) {
    for (std::size_t k = 0; k < e.size(); k++) store(e[k], v[k].v.data());
  } else {
    // the broadened values at the nodes in [bottom, top], on the nodes (descending, as the kernels read them)
    std::vector<double> desc(e.rbegin(), e.rend());
    experiment::KernelNodes nodes;
    nodes.n = (int)desc.size();
    nodes.energy = desc.data();
    std::vector<std::size_t> keep;
    for (std::size_t k = 0; k < e.size(); k++)
      if (e[k] >= bottom && e[k] <= top) keep.push_back(k);
    std::vector<std::vector<double>> broad(keep.size(), std::vector<double>(nv, 0.0));
    (void)parallel;
#pragma omp parallel for schedule(dynamic, 64) if (parallel)
    for (int m = 0; m < (int)keep.size(); m++) {
      const azure2::support::ExtendedPrecisionScope fpPrecision;
      std::vector<std::pair<int, double>> w;
      experiment::KernelPoint p = kpoint;
      p.energy = e[keep[m]];
      experiment::BroadeningWeights(effect->Kernels(), params, p, nodes, e[keep[m]], w, nullptr);
      for (const auto &x : w) {
        const NodeValues &node = v[e.size() - x.first];  // node j (1-based, descending) is e[size - j]
        for (int q = 0; q < nv; q++) broad[m][q] += x.second * node.v[q];
      }
    }
    for (std::size_t m = 0; m < keep.size(); m++) store(e[keep[m]], broad[m].data());
  }
  Thin(t);
  if (t.size() < 2) return Failed("fewer than two nodes in [" + std::to_string(bottom) + ", " + std::to_string(top) + "] MeV");
  if (multiple) sc::SolveMultiple(t, segment.GetSampleThickness(data.State(segment)), spec.RadiusFactor());
  return out;
}

void BuildScatterTables(WorkingCopy &data, const std::vector<const Segment *> &segments, const CompoundSystem *compound,
                        const LevelState &state, const Config &configure, Results &results, bool parallel) {
  for (const Segment *segment : segments) {
    if (!segment || !Scatters(*segment)) continue;
    std::shared_ptr<const ScatterTable> table;
    try {
      table = BuildScatterTable(data, *segment, compound, state, configure, parallel);
    } catch (const std::exception &e) {
      table = Failed(e.what());
    }
    results.scatter[segment] = table;
  }
}

std::shared_ptr<const ScatterTable> ScatterTableFor(WorkingCopy &data, const Segment &segment, const CompoundSystem *compound,
                                                    const LevelState &state, const Config &configure,
                                                    const Results &results, double lo, double hi) {
  const auto it = results.scatter.find(&segment);
  if (it != results.scatter.end() && it->second && it->second->failure.empty() && it->second->rowLo <= lo &&
      hi <= it->second->rowHi && it->second->stamp == ScatterStamp(data, segment, compound, state))
    return it->second;
#ifdef _OPENMP
  const bool parallel = !omp_in_parallel();
#else
  const bool parallel = false;
#endif
  try {
    return BuildScatterTable(data, segment, compound, state, configure, parallel);
  } catch (const std::exception &e) {
    return Failed(e.what());
  }
}

}  // namespace azure2
