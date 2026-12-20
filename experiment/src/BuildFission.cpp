// The rule of a fission pair (pair type 30) in a data set or an extrapolation (BuildContext.h, FissionObservable): a
// fission pair is an exit of angle-integrated cross sections only.  It has no two-body partner, so it is no entrance,
// and its channels carry no angular momentum (their l is a label), so it has no angular distribution, no analyzing
// power and no phase shift.  docs/source/theory/conventions.rst, "Fission channels".
#include "azure2/experiment/BuildContext.h"

namespace azure2 {
namespace experiment {
namespace build {

bool FissionObservable(Context &c, const ValidatedRecord &r, const ReactionSpec &spec) {
  std::vector<std::pair<int, int>> terms = {{spec.entranceKey, spec.exitKey}};
  for (const ComponentSpec &t : spec.components) terms.push_back({t.entranceKey, t.exitKey});
  for (const std::pair<int, int> &t : terms) {
    const PairInfo *in = c.Pair(t.first), *out = t.second >= 0 ? c.Pair(t.second) : nullptr;
    if (in && in->kind == 30) {
      c.Error(codes::kReactionNotAllowed, r, "reaction",
              "pair " + std::to_string(t.first) + " (" + PairLabel(*in) + ") is a fission pair, which is no entrance");
      return false;
    }
    if (out && out->kind == 30 && (spec.observable != Observable::CrossSection || spec.total || spec.thm)) {
      c.Error(codes::kReactionNotAllowed, r, "quantity",
              "the exit pair " + std::to_string(t.second) + " (" + PairLabel(*out) + ") is a fission pair: its "
              "channels carry no angular momentum (their l is a label), so only an angle-integrated cross section "
              "(sigma, or a yield without angles) is defined for it");
      return false;
    }
  }
  return true;
}

}  // namespace build
}  // namespace experiment
}  // namespace azure2
