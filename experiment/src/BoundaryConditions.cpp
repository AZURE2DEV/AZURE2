// The `boundary_condition` records of <boundaryConditions> (BoundaryConditionEntry.h; BuildContext.h,
// BuildBoundaryConditions): each names a particle pair of <levels> by its label, an l and optionally a channel spin s
// and a total J, and gives those channels a fixed boundary value B_c of the formal level matrix
// (docs/source/theory/conventions.rst, "Fixed boundary values").
#include "azure2/experiment/BoundaryConditionEntry.h"

#include "azure2/experiment/BuildContext.h"

namespace azure2 {
namespace experiment {

const BoundaryConditionEntry *BoundaryConditionFor(const std::vector<BoundaryConditionEntry> &entries, int key, int l,
                                                   int twoS, int twoJ, bool *ambiguous) {
  std::vector<ChannelRadiusEntry> selections;
  for (const BoundaryConditionEntry &e : entries) selections.push_back(e.channel);
  const ChannelRadiusEntry *best = ChannelRadiusFor(selections, key, l, twoS, twoJ, ambiguous);
  return best ? &entries[best - selections.data()] : nullptr;
}

namespace build {

void BuildBoundaryConditions(Context &c) {
  for (const ValidatedRecord &r : c.v_.records) {
    if (r.kind != "boundary_condition") continue;
    const Value *pair = r.Get("pair");
    const Value *l = r.Get("l");
    const Value *value = r.Get("value");
    if (!pair || !l || !value) continue;  // reported by the validator
    const ParticlePair &p = pair->pair;
    std::string text = p.light.text + (p.light.excited ? "[" + p.light.excitation.text + "]" : "") + "+" + p.heavy.text;
    if (p.state.kind == ResidualState::Excited) text += "[" + p.state.energy.text + "]";
    int key = 0;
    if (!ResolvePair(c, r, "pair", "the pair " + text, p.light, p.heavy, p.state, text, "pair_key", key)) continue;
    const PairInfo *info = c.Pair(key);
    if (info && info->kind != 0) {
      c.Error(codes::kBoundaryConditionPairKind, r, "pair",
              "pair " + std::to_string(key) + " (" + PairLabel(*info) + ") is a " + PairKindWord(info->kind) +
                  " pair; a boundary value belongs to a channel of a particle pair");
      continue;
    }
    BoundaryConditionEntry e;
    e.channel.pair_key = key;
    e.channel.l = (int)l->integer;
    if (const Value *s = r.Get("s")) e.channel.has_s = true, e.channel.two_s = s->spin.twice;
    if (const Value *J = r.Get("J")) e.channel.has_J = true, e.channel.two_J = J->spin.twice;
    e.channel.record = r.name;
    e.channel.line = r.line;
    e.value = value->number.value;
    const BoundaryConditionEntry *first = nullptr;
    for (const BoundaryConditionEntry &o : c.out_.boundaryConditions)
      if (o.channel.SameSelection(e.channel)) first = &o;
    if (first) {
      c.Error(codes::kBoundaryConditionTwice, r, "l",
              e.channel.Text() + " has a boundary value already (boundary_condition " + first->channel.record +
                  ", line " + std::to_string(first->channel.line) + "); one record per selection of channels");
      continue;
    }
    c.out_.boundaryConditions.push_back(e);
  }
  // The THM vertex takes its boundary from the shift at a level (ThmVertexBoundary), not from a record.
  if (c.out_.boundaryConditions.empty()) return;
  for (const std::vector<Member> *members : {&c.data_, &c.extrapolations_})
    for (const Member &m : *members) {
      if (!m.record->Has("thm")) continue;
      const BoundaryConditionEntry &e = c.out_.boundaryConditions.front();
      c.Error(codes::kBoundaryConditionThm, *m.record, "thm",
              "the project fixes boundary values (boundary_condition " + e.channel.record + ", line " +
                  std::to_string(e.channel.line) + "); a THM data set with them is not implemented");
    }
}

}  // namespace build
}  // namespace experiment
}  // namespace azure2
