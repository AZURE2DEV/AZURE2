// The `external_r` records of <externalR> (ExternalREntry.h; BuildContext.h, BuildExternalR): each names a particle
// pair of <levels> by its label, an l and optionally a channel spin s and a total J, and gives those channels an
// external R-function (ENDF-102 eq. D.77; docs/source/theory/conventions.rst, "External R-function").
#include "azure2/experiment/ExternalREntry.h"

#include "azure2/experiment/BuildContext.h"

namespace azure2 {
namespace experiment {

const ExternalREntry *ExternalRFor(const std::vector<ExternalREntry> &entries, int key, int l, int twoS, int twoJ,
                                   bool *ambiguous) {
  std::vector<ChannelRadiusEntry> selections;
  for (const ExternalREntry &e : entries) selections.push_back(e.channel);
  const ChannelRadiusEntry *best = ChannelRadiusFor(selections, key, l, twoS, twoJ, ambiguous);
  return best ? &entries[best - selections.data()] : nullptr;
}

namespace build {

void BuildExternalR(Context &c) {
  for (const ValidatedRecord &r : c.v_.records) {
    if (r.kind != "external_r") continue;
    const Value *pair = r.Get("pair");
    const Value *l = r.Get("l");
    if (!pair || !l || !r.Get("frame") || !r.Get("unit") || !r.Get("e_down") || !r.Get("e_up")) continue;  // validator
    const ParticlePair &p = pair->pair;
    std::string text = p.light.text + (p.light.excited ? "[" + p.light.excitation.text + "]" : "") + "+" + p.heavy.text;
    if (p.state.kind == ResidualState::Excited) text += "[" + p.state.energy.text + "]";
    int key = 0;
    if (!ResolvePair(c, r, "pair", "the pair " + text, p.light, p.heavy, p.state, text, "pair_key", key)) continue;
    const PairInfo *info = c.Pair(key);
    if (info && info->kind != 0) {
      c.Error(codes::kExternalRPairKind, r, "pair",
              "pair " + std::to_string(key) + " (" + PairLabel(*info) + ") is a " + PairKindWord(info->kind) +
                  " pair; an external R-function belongs to a channel of a particle pair");
      continue;
    }
    ExternalREntry e;
    e.channel.pair_key = key;
    e.channel.l = (int)l->integer;
    if (const Value *s = r.Get("s")) e.channel.has_s = true, e.channel.two_s = s->spin.twice;
    if (const Value *J = r.Get("J")) e.channel.has_J = true, e.channel.two_J = J->spin.twice;
    e.channel.record = r.name;
    e.channel.line = r.line;
    e.lab = r.Get("frame")->word == "lab";
    const std::string &unit = r.Get("unit")->word;
    e.unit_MeV = unit == "eV" ? 1e-6 : unit == "keV" ? 1e-3 : 1.0;
    auto number = [&](const char *name) { const Value *v = r.Get(name); return v ? v->number.value : 0.0; };
    e.e_down = number("e_down"), e.e_up = number("e_up");
    e.r_con = number("r_con"), e.r_lin = number("r_lin"), e.r_q = number("r_q");
    e.s_con = number("s_con"), e.s_lin = number("s_lin");
    if (!(e.e_down < e.e_up)) {
      c.Error(codes::kExternalRRange, r, "e_up",
              "e_up must lie above e_down (" + std::to_string(e.e_down) + " " + unit + "): the logarithm of the "
              "external R-function is defined between them");
      continue;
    }
    const ExternalREntry *first = nullptr;
    for (const ExternalREntry &o : c.out_.externalR)
      if (o.channel.SameSelection(e.channel)) first = &o;
    if (first) {
      c.Error(codes::kExternalRTwice, r, "l",
              e.channel.Text() + " has an external R-function already (external_r " + first->channel.record + ", line " +
                  std::to_string(first->channel.line) + "); one record per selection of channels");
      continue;
    }
    c.out_.externalR.push_back(e);
  }
  // The THM vertex reads the entrance channels' L^0 on the shell (THMMatrixFunc): not with R_ext folded into it.
  for (const std::vector<Member> *members : {&c.data_, &c.extrapolations_})
    for (const Member &m : *members) {
      if (!m.record->Has("thm")) continue;
      for (const ExternalREntry &e : c.out_.externalR) {
        if (e.channel.pair_key != m.entranceKey) continue;
        c.Error(codes::kExternalRThm, *m.record, "thm",
                "the entrance pair " + std::to_string(m.entranceKey) + " has an external R-function (external_r " +
                    e.channel.record + ", line " + std::to_string(e.channel.line) + "); a THM data set with it is not "
                    "implemented");
        break;
      }
    }
}

}  // namespace build
}  // namespace experiment
}  // namespace azure2
