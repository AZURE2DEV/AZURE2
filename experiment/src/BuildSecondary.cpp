// The secondary decay of a data set (the fields secondary_gamma and secondary_particle): the observed radiation of the
// residual nucleus after an unobserved primary.  A sum or ratio may give each term its own secondary gamma ray.
#include <map>
#include <string>
#include <vector>

#include "azure2/experiment/BuildContext.h"
#include "azure2/experiment/Diagnostics.h"

namespace azure2 {
namespace experiment {
namespace build {

namespace {
struct Gamma {
  int L = 0;
  double Ic = 0.0, delta = 0.0;
  SecondaryFeeding via;
};
/// The line's numbers; false (after an error) when via_J, via_L and via_delta are not all or none of J and L.
bool GammaOf(Context &c, const ValidatedRecord &r, const Value &g, Gamma &x) {
  if (const Value *L = g.Get("L")) x.L = (int)L->integer;
  if (const Value *Ic = g.Get("Ic")) x.Ic = Ic->spin.twice / 2.0;
  if (const Value *delta = g.Get("delta")) x.delta = delta->number.value;
  const Value *J = g.Get("via_J"), *viaL = g.Get("via_L"), *viaDelta = g.Get("via_delta");
  if (!J != !viaL || (viaDelta && viaDelta->number.value != 0.0 && !viaL)) {
    c.Error(codes::kPartMissing, r, "secondary_gamma",
            "via_J and via_L go together (the spin of the lower state that emits the gamma ray, and the multipolarity "
            "of the unobserved gamma ray into it); via_delta only with them");
    return false;
  }
  if (J) {
    x.via.J = J->spin.twice / 2.0;
    x.via.L = (int)viaL->integer;
    if (viaDelta) x.via.delta = viaDelta->number.value;
  }
  return true;
}
}  // namespace

bool SecondaryInto(Context &c, const ValidatedRecord &r, DatasetSpec &d) {
  const std::vector<const Value *> gammas = r.GetAll("secondary_gamma");
  const Value *sp = r.Get("secondary_particle");
  if (!gammas.empty() && sp) {
    c.Error(codes::kFieldTwice, r, "secondary_particle",
            "secondary_gamma and secondary_particle together; a data set has one secondary");
    return false;
  }
  if (sp) {  // l, channel spin s, delta of l + 2 in the slots of L, Ic, delta
    d.upos = true;
    d.secondaryParticle = true;
    if (const Value *l = sp->Get("l")) d.secondaryDecayL = (int)l->integer;
    if (const Value *s = sp->Get("s")) d.secondaryFinalSpin = s->spin.twice / 2.0;
    if (const Value *delta = sp->Get("delta")) d.secondaryMixingRatio = delta->number.value;
    return true;
  }
  if (gammas.empty()) return true;
  const int numTerms = 1 + (int)d.reaction.components.size();
  const Value *all = nullptr;         // the line without `term`
  std::map<int, const Value *> own;   // term number (1 = the first) -> its line
  bool ok = true;
  for (const Value *g : gammas) {
    if (g->word != "term") {
      if (all) {
        c.Error(codes::kFieldTwice, r, "secondary_gamma",
                "two secondary_gamma lines without `term`; write `secondary_gamma term <n> ...` for a term of its own");
        ok = false;
      }
      all = g;
      continue;
    }
    const Value *number = g->Get("number");
    if (!number) continue;  // did not parse: its diagnostic says why
    const int n = (int)number->integer;
    if (n > numTerms) {
      c.Error(codes::kOutOfRange, r, "secondary_gamma",
              "term " + std::to_string(n) + ": the reaction has " + std::to_string(numTerms) +
                  (numTerms == 1 ? " term" : " terms"));
      ok = false;
    } else if (!own.emplace(n, g).second) {
      c.Error(codes::kFieldTwice, r, "secondary_gamma", "two secondary_gamma lines for term " + std::to_string(n));
      ok = false;
    }
  }
  if (!all) {
    for (int n = 1; n <= numTerms; n++) {
      if (own.count(n)) continue;
      c.Error(codes::kNotBuilt, r, "secondary_gamma",
              "term " + std::to_string(n) + " has no secondary gamma ray: this engine takes one on every term of the "
              "reaction or on none; add `secondary_gamma term " + std::to_string(n) + " L .. Ic .. delta ..`, or a "
              "line without `term` for the terms that share one");
      ok = false;
    }
  }
  if (!ok) return false;
  d.upos = true;
  Gamma first;
  ok = GammaOf(c, r, own.count(1) ? *own[1] : *all, first);
  d.secondaryDecayL = first.L;
  d.secondaryFinalSpin = first.Ic;
  d.secondaryMixingRatio = first.delta;
  d.secondaryVia = first.via;
  for (int n = 2; n <= numTerms; n++) {
    if (!own.count(n)) continue;
    Gamma x;
    ok = GammaOf(c, r, *own[n], x) && ok;
    ComponentSpec &t = d.reaction.components[n - 2];
    t.ownSecondary = true;
    t.secondaryDecayL = x.L;
    t.secondaryFinalSpin = x.Ic;
    t.secondaryMixingRatio = x.delta;
    t.secondaryVia = x.via;
  }
  return ok;
}

}  // namespace build
}  // namespace experiment
}  // namespace azure2
