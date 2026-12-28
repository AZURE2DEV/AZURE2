#include "MeshPlanner.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <limits>
#include <map>
#include <tuple>

namespace azure2 {

namespace {

using Stretch = std::pair<double, double>;  // [low, high], MeV

/// Sorted, disjoint stretches (touching ones merged).
std::vector<Stretch> Merge(std::vector<Stretch> s) {
  std::sort(s.begin(), s.end());
  std::vector<Stretch> merged;
  for (const Stretch &x : s) {
    if (!merged.empty() && x.first <= merged.back().second)
      merged.back().second = std::max(merged.back().second, x.second);
    else
      merged.push_back(x);
  }
  return merged;
}

/// The parts of `all` not covered by `part` (both merged; part inside all).
std::vector<Stretch> Minus(const std::vector<Stretch> &all, const std::vector<Stretch> &part) {
  std::vector<Stretch> out;
  size_t j = 0;
  for (const Stretch &a : all) {
    double from = a.first;
    while (j < part.size() && part[j].second <= from) j++;
    size_t k = j;
    while (k < part.size() && part[k].first < a.second) {
      if (part[k].first > from) out.emplace_back(from, part[k].first);
      from = std::max(from, part[k].second);
      k++;
    }
    if (from < a.second) out.emplace_back(from, a.second);
  }
  return out;
}

/// Whether [lo, hi] shares a stretch of positive length with the merged list s.
bool Meets(const std::vector<Stretch> &s, double lo, double hi) {
  auto it = std::upper_bound(s.begin(), s.end(), lo, [](double e, const Stretch &x) { return e < x.second; });
  return it != s.end() && std::min(hi, it->second) > std::max(lo, it->first);
}

/// The settings of a class of supports, compared bit for bit.
using ClassKey = std::pair<double, double>;  // (points per width, core widths)

/// What a support contributes once its settings and step are worked out.
struct SupportFacts {
  bool exact = false;  // narrower than MeshZeroWidth: one exact node at `high`
  double ladder = 0.0;
  ClassKey key;
};

/// The offsets of an anchor's lattice from its energy, with the length of each interval: the core k * pitch for
/// k = 0 ... nCore, then the tail recurrence while its step is below `longest`.  offsets[0] = 0; step[k] is the
/// length of [offsets[k], offsets[k + 1]].
struct Offsets {
  std::vector<double> offset, step;
  double coreEdge = 0.0;
};

Offsets AnchorOffsets(double pitch, double coreWidths, double pointsPerWidth, double tail, double longest) {
  Offsets o;
  const long nCore = std::max(0L, (long)std::ceil(std::max(0.0, coreWidths) * pointsPerWidth - 1.0e-9));
  for (long k = 0; k <= nCore; k++) o.offset.push_back(k * pitch);
  for (long k = 0; k < nCore; k++) o.step.push_back(pitch);
  o.coreEdge = o.offset.back();
  double at = o.coreEdge;
  // The tail: at most a few hundred steps (log(longest / pitch) / tail); the bound only guards a degenerate input.
  for (int guard = 0; guard < 10000000; guard++) {
    const double step = std::max(pitch, tail * at);
    if (!(step < longest)) break;
    o.step.push_back(step);
    at = at + step;
    o.offset.push_back(at);
  }
  return o;
}

/// One lattice: an anchor's for one class of settings, or the ladder of one smooth step.
struct Lattice {
  bool ladder = false;
  double center = 0.0, pitch = 0.0, tail = 0.0, coreEdge = 0.0, reach = 0.0;  // an anchor's
  double step = 0.0;                                                          // a ladder's
  const std::vector<Stretch> *covered = nullptr;  // where the lattice is active
  const std::vector<Stretch> *gaps = nullptr;     // the parts of the supports' union where it is not

  /// Its step at E: +inf where it has no node (outside an anchor's reach); the ladder's is checked by coverage.
  double StepAt(double e) const {
    if (ladder) return step;
    const double d = std::fabs(e - center);
    if (d > reach) return std::numeric_limits<double>::infinity();
    if (d <= coreEdge) return pitch;
    return std::max(pitch, tail * d);
  }
};

/// One interval of a lattice, a candidate for the mesh.
struct Piece {
  double lo, hi, length;
  int lattice;
};

/// The classes of settings and ladder steps of the supports, with their coverage.
struct Coverage {
  std::vector<SupportFacts> facts;
  std::vector<Stretch> all;  // the union of the supports (zero-width ones excluded)
  std::map<ClassKey, std::vector<Stretch>> classCovered, classGaps;
  std::map<ClassKey, double> classLongest;  // the largest ladder step of the class's supports
  std::map<double, std::vector<Stretch>> ladderCovered, ladderGaps;
  double longest = 0.0;  // the largest ladder step of all
};

Coverage Cover(const std::vector<MeshSupport> &supports) {
  Coverage c;
  std::map<ClassKey, std::vector<Stretch>> byClass;
  std::map<double, std::vector<Stretch>> byLadder;
  for (const MeshSupport &s : supports) {
    SupportFacts f;
    f.key = ClassKey(s.settings.pointsPerWidth, s.settings.coreWidths);
    f.ladder = MeshLadderStep(s);
    f.exact = !(f.ladder > 0.0);
    c.facts.push_back(f);
    if (f.exact) continue;
    const Stretch x(std::min(s.low, s.high), std::max(s.low, s.high));
    c.all.push_back(x);
    byClass[f.key].push_back(x);
    byLadder[f.ladder].push_back(x);
    double &longest = c.classLongest[f.key];
    longest = std::max(longest, f.ladder);
    c.longest = std::max(c.longest, f.ladder);
  }
  c.all = Merge(c.all);
  for (auto &kv : byClass) {
    c.classCovered[kv.first] = Merge(kv.second);
    c.classGaps[kv.first] = Minus(c.all, c.classCovered[kv.first]);
  }
  for (auto &kv : byLadder) {
    c.ladderCovered[kv.first] = Merge(kv.second);
    c.ladderGaps[kv.first] = Minus(c.all, c.ladderCovered[kv.first]);
  }
  return c;
}

/// Bitwise order of anchors for the comparison of two anchor lists (the lattice depends on energy and width only).
bool AnchorLess(const MeshAnchor &a, const MeshAnchor &b) {
  return std::make_tuple(a.energy, a.particleWidth) < std::make_tuple(b.energy, b.particleWidth);
}

}  // namespace

double MeshLadderStep(const MeshSupport &support) {
  const double range = std::fabs(support.high - support.low);
  if (!(range >= support.zeroWidth)) return 0.0;
  // Today's smooth step (AdaptiveIntegrationGrid::GenerateGrid): the window in ceil(window / step) equal parts.
  double base = support.smoothStep;
  if (!(base > 0.0) || base > range) base = range;
  int n = (int)std::ceil(range / base - 1.0e-9);
  if (n < 1) n = 1;
  const double step = range / n;
  int exponent = 0;
  std::frexp(step, &exponent);  // step = f 2^exponent, f in [0.5, 1)
  // Never below the spacing of the doubles at the support (a power of two): the ladder's nodes n * L stay distinct.
  // Out of reach of a support of MeshZeroWidth() or more (1e-6 MeV over at most 1e6 nodes against 1e-15 MeV); a
  // time-of-flight window at a thermal point comes within a few spacings.
  const double top = std::max(std::fabs(support.high), std::fabs(support.low));
  const double spacing = std::nextafter(top, std::numeric_limits<double>::infinity()) - top;
  return std::max(std::ldexp(1.0, exponent - 1), spacing);
}

double MeshTailFactor(const MeshSettings &settings, const MeshTailConstants &tails) {
  const double core = std::max(tails.convolutionCoreWidths, settings.coreWidths);
  return tails.tailRatio / settings.pointsPerWidth * std::sqrt(core / tails.convolutionCoreWidths);
}

namespace {
/// The ladders' intervals (a lower bound of the plan's nodes) against kMeshNodeBudget, before any is made.
void CheckNodeBudget(const Coverage &cover, const std::vector<MeshSupport> &supports) {
  double count = 0.0;
  for (const auto &kv : cover.ladderCovered)
    for (const Stretch &s : kv.second) count += (s.second - s.first) / kv.first;
  if (!(count > kMeshNodeBudget)) return;
  size_t worst = 0;
  double most = 0.0;
  for (size_t i = 0; i < supports.size(); i++)
    if (cover.facts[i].ladder > 0.0 && std::fabs(supports[i].high - supports[i].low) / cover.facts[i].ladder > most) {
      most = std::fabs(supports[i].high - supports[i].low) / cover.facts[i].ladder;
      worst = i;
    }
  const MeshSupport &w = supports[worst];
  char text[600];
  std::snprintf(text, sizeof text,
                "the mesh of a compound nucleus would have more than %.3g nodes (%.3g; budget kMeshNodeBudget, "
                "MeshPlanner.h).  Most of them are asked for by %s: its kernel is %.3g MeV wide, its planned support "
                "%.3g MeV (a shift's reach widens it) at a step of %.3g MeV (%.3g nodes).  Give the energy shift a "
                "narrower prior, or fix it.",
                kMeshNodeBudget, count, w.label.empty() ? "a data set" : w.label.c_str(), w.kernelWidth,
                std::fabs(w.high - w.low), cover.facts[worst].ladder, most);
  throw MeshPlanBudgetError(text);
}
}  // namespace

namespace {
/// Moves the nodes within kMeshAvoidReach of an anchor without a particle width to that distance from it
/// (MeshPlanner.h, kMeshAvoidReach).  `nodes` ascending and distinct, and still so afterwards.
void KeepOffNarrowLevels(const std::vector<MeshAnchor> &anchors, std::vector<double> fixed,
                         std::vector<double> &nodes) {
  std::sort(fixed.begin(), fixed.end());
  for (const MeshAnchor &a : anchors) {
    if (a.particleWidth > 0.0 || nodes.size() < 3) continue;
    const double r = kMeshAvoidReach;
    const size_t from = (size_t)(std::lower_bound(nodes.begin(), nodes.end(), a.energy - r) - nodes.begin());
    for (size_t i = std::max<size_t>(from, 1); i + 1 < nodes.size() && nodes[i] <= a.energy + r; i++) {
      if (std::binary_search(fixed.begin(), fixed.end(), nodes[i])) continue;
      if (nodes[i] - nodes[i - 1] <= 2.0 * r || nodes[i + 1] - nodes[i] <= 2.0 * r) continue;
      nodes[i] = nodes[i] >= a.energy ? a.energy + r : a.energy - r;
    }
  }
}
}  // namespace

MeshPlan PlanMesh(const std::vector<MeshAnchor> &anchors, const std::vector<MeshSupport> &supports,
                  const MeshTailConstants &tails) {
  const Coverage cover = Cover(supports);
  CheckNodeBudget(cover, supports);
  std::vector<Lattice> lattices;
  std::vector<Piece> pieces;
  std::vector<double> nodes;

  // The ladders: n L for the n whose intervals meet a support of that step.
  for (const auto &kv : cover.ladderCovered) {
    Lattice x;
    x.ladder = true;
    x.step = kv.first;
    x.covered = &kv.second;
    x.gaps = &cover.ladderGaps.at(kv.first);
    const int index = (int)lattices.size();
    lattices.push_back(x);
    double last = -std::numeric_limits<double>::infinity();
    for (const Stretch &s : kv.second) {
      double n = std::max(std::floor(s.first / x.step), std::floor(last / x.step));
      const double nEnd = std::ceil(s.second / x.step);
      for (; n < nEnd; n += 1.0) pieces.push_back({n * x.step, (n + 1.0) * x.step, x.step, index});
      last = nEnd * x.step;
    }
  }

  // The anchors' lattices, one per class of settings whose ladder is coarser than the anchor's pitch.
  for (const MeshAnchor &a : anchors) {
    if (!(a.particleWidth > 0.0)) continue;
    for (const auto &kv : cover.classCovered) {
      const ClassKey &key = kv.first;
      const MeshSettings settings{key.first, key.second};
      if (!(settings.pointsPerWidth > 0.0)) continue;
      // An anchor's interval gives way to a ladder only where the ladder is finer than half of it, so the lattice runs
      // up to twice the class's largest smooth step (today's tails run up to the window's smooth step S < 2 L).
      const double longest = 2.0 * cover.classLongest.at(key);
      Lattice x;
      x.center = a.energy;
      x.pitch = a.particleWidth / settings.pointsPerWidth;
      if (!(x.pitch < longest)) continue;
      x.tail = MeshTailFactor(settings, tails);
      const Offsets o = AnchorOffsets(x.pitch, settings.coreWidths, settings.pointsPerWidth, x.tail, longest);
      x.coreEdge = o.coreEdge;
      x.reach = o.offset.back();
      if (!Meets(kv.second, x.center - x.reach, x.center + x.reach)) continue;
      x.covered = &kv.second;
      x.gaps = &cover.classGaps.at(key);
      const int index = (int)lattices.size();
      lattices.push_back(x);
      std::vector<double> above(o.offset.size()), below(o.offset.size());
      for (size_t k = 0; k < o.offset.size(); k++) {
        above[k] = x.center + o.offset[k];
        below[k] = x.center - o.offset[k];
      }
      for (size_t k = 0; k < o.step.size(); k++) {
        pieces.push_back({above[k], above[k + 1], o.step[k], index});
        pieces.push_back({below[k + 1], below[k], o.step[k], index});
      }
    }
  }

  // Keep a piece unless its lattice is inactive on it or a single other lattice, active over all of the piece's part
  // inside the supports, is finer than its length everywhere on it.  A sweep in E finds the anchors' lattices whose
  // reach spans a piece.
  std::vector<int> byStart;
  for (int i = 0; i < (int)lattices.size(); i++)
    if (!lattices[i].ladder) byStart.push_back(i);
  std::sort(byStart.begin(), byStart.end(), [&](int i, int j) {
    return lattices[i].center - lattices[i].reach < lattices[j].center - lattices[j].reach;
  });
  std::vector<int> ladders;
  for (int i = 0; i < (int)lattices.size(); i++)
    if (lattices[i].ladder) ladders.push_back(i);
  std::sort(pieces.begin(), pieces.end(),
            [](const Piece &a, const Piece &b) { return std::tie(a.lo, a.hi, a.length, a.lattice) <
                                                        std::tie(b.lo, b.hi, b.length, b.lattice); });
  std::vector<int> alive;
  size_t next = 0;
  const double margin = 1.0 - 1.0e-12;  // a lattice dominates only if finer beyond rounding
  for (const Piece &p : pieces) {
    while (next < byStart.size() && lattices[byStart[next]].center - lattices[byStart[next]].reach <= p.lo)
      alive.push_back(byStart[next++]);
    alive.erase(std::remove_if(alive.begin(), alive.end(),
                               [&](int i) { return lattices[i].center + lattices[i].reach < p.lo; }),
                alive.end());
    const Lattice &own = lattices[p.lattice];
    if (!(p.hi > p.lo) || !Meets(*own.covered, p.lo, p.hi)) continue;
    bool dominated = false;
    // Between a ladder and an anchor's lattice the finer one must be finer than half of the other's interval: today's
    // grid keeps its smooth nodes where no lattice is finer than half the smooth step, and a tail up to the smooth
    // step, so in that band it has both (AdaptiveIntegrationGrid::GenerateGrid); the mesh keeps both there too.
    auto check = [&](int y) {
      if (dominated || y == p.lattice) return;
      const Lattice &other = lattices[y];
      const double threshold = (own.ladder != other.ladder ? 0.5 : 1.0) * p.length * margin;
      // the other lattice's coarsest step on the piece (its step is quasi-convex in E, so at an end)
      const double otherCoarsest = std::max(other.StepAt(p.lo), other.StepAt(p.hi));
      if (!(otherCoarsest < threshold)) return;
      if (Meets(*other.gaps, p.lo, p.hi)) return;
      dominated = true;
    };
    for (int y : ladders) check(y);
    for (int y : alive)
      if (lattices[y].center + lattices[y].reach >= p.hi) check(y);
    if (dominated) continue;
    nodes.push_back(p.lo);
    nodes.push_back(p.hi);
  }

  // Supports narrower than MeshZeroWidth: their exact high edge.
  std::vector<double> fixed;  // nodes a support names itself: never moved
  for (size_t i = 0; i < supports.size(); i++) {
    const double low = std::min(supports[i].low, supports[i].high), high = std::max(supports[i].low, supports[i].high);
    if (cover.facts[i].exact) {
      fixed.push_back(high);
      continue;
    }
    // A hard edge is a node; the range below then starts (ends) at it (the last node <= low is low itself).
    if (supports[i].lowHard) fixed.push_back(low);
    if (supports[i].highHard) fixed.push_back(high);
  }
  nodes.insert(nodes.end(), fixed.begin(), fixed.end());

  std::sort(nodes.begin(), nodes.end());
  nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
  KeepOffNarrowLevels(anchors, fixed, nodes);

  MeshPlan plan;
  plan.nodes = std::move(nodes);
  for (size_t i = 0; i < supports.size(); i++) {
    const double low = std::min(supports[i].low, supports[i].high), high = std::max(supports[i].low, supports[i].high);
    MeshNodeRange r;
    if (cover.facts[i].exact) {
      r.first = r.last = (size_t)(std::lower_bound(plan.nodes.begin(), plan.nodes.end(), high) - plan.nodes.begin());
    } else {
      const auto above = std::upper_bound(plan.nodes.begin(), plan.nodes.end(), low);
      r.first = above == plan.nodes.begin() ? 0 : (size_t)(above - plan.nodes.begin()) - 1;
      r.last = (size_t)(std::lower_bound(plan.nodes.begin(), plan.nodes.end(), high) - plan.nodes.begin());
      if (r.last >= plan.nodes.size() && !plan.nodes.empty()) r.last = plan.nodes.size() - 1;
    }
    plan.ranges.push_back(r);
  }
  return plan;
}

std::vector<std::pair<double, double>> MeshChangedRegion(const std::vector<MeshAnchor> &before,
                                                         const std::vector<MeshAnchor> &after,
                                                         const std::vector<MeshSupport> &supports,
                                                         const MeshTailConstants &tails) {
  std::vector<MeshAnchor> a = before, b = after, changed;
  std::sort(a.begin(), a.end(), AnchorLess);
  std::sort(b.begin(), b.end(), AnchorLess);
  std::set_symmetric_difference(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(changed), AnchorLess);
  const Coverage cover = Cover(supports);
  std::vector<Stretch> region;
  for (const MeshAnchor &r : changed) {
    if (!(r.particleWidth > 0.0)) {  // a level too narrow for a lattice: the nodes it keeps off its energy
      region.emplace_back(r.energy - 2.0 * kMeshAvoidReach, r.energy + 2.0 * kMeshAvoidReach);
      continue;
    }
    for (const auto &kv : cover.classLongest) {
      const MeshSettings settings{kv.first.first, kv.first.second};
      if (!(settings.pointsPerWidth > 0.0)) continue;
      const double pitch = r.particleWidth / settings.pointsPerWidth;
      if (!(pitch < 2.0 * kv.second)) continue;
      const Offsets o = AnchorOffsets(pitch, settings.coreWidths, settings.pointsPerWidth,
                                      MeshTailFactor(settings, tails), 2.0 * kv.second);
      const double reach = o.offset.back() + 2.0 * cover.longest;
      region.emplace_back(r.energy - reach, r.energy + reach);
    }
  }
  return Merge(region);
}

}  // namespace azure2
