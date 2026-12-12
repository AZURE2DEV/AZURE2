// The angle_scale records and the angle_shift field of the data sets (docs/upgrade/parameter_kinds.md, kind
// angle_shift): one offset of the detection angle, in deg, shared by the data sets that name the record, and the data
// sets it cannot be applied to.
#include <string>

#include "azure2/experiment/BuildContext.h"
#include "azure2/experiment/Diagnostics.h"

namespace azure2 {
namespace experiment {
namespace build {

void BuildAngleScales(Context &c) {
  for (const ValidatedRecord &r : c.v_.records) {
    if (r.kind != "angle_scale") continue;
    AngleScaleSpec s;
    s.name = r.name;
    const Value *frame = r.Get("frame");
    s.cm = frame && frame->word == "cm";
    if (const Value *o = r.Get("offset")) {
      const Nuisance &n = o->nuisance;
      s.offset = Context::InBase(n.value, n.unit);
      s.vary = n.mode == NuisanceMode::Fit;
      if (n.hasPrior && n.priorPercent) {
        // A percentage of the centre: an offset is centred on 0 (no offset), where a percentage is no width.
        c.Error(codes::kAngleShift, r, "offset", "a prior width in per cent on an angle offset; give the width in deg "
                                                 "(prior <centre> <width> deg)");
      } else if (n.hasPrior) {
        s.priorWidth = Context::InBase(n.priorWidth, n.unit);
        s.centre = PriorCentreOf(n, Context::InBase(n.priorCentre, n.unit), "angle_scale offset");
      }
    }
    c.out_.data.angleScales.push_back(s);
    c.out_.parameterSources[s.name + ".offset"] = {s.name, "offset", 0, "", ""};
  }
}

bool AngleShiftInto(Context &c, const ValidatedRecord &r, const std::string &angleFrame, DatasetSpec &d) {
  const Value *v = r.Get("angle_shift");
  if (!v) return true;
  const ValidatedRecord *scale = c.Record(v->word, "angle_scale");
  if (!scale) return true;  // the reference is validation's
  d.angleScale = scale->name;
  const Value *frame = scale->Get("frame");
  const bool lab = !frame || frame->word != "cm";
  std::string why;
  for (const char *field : {"target", "beam", "detector"})
    if (why.empty() && r.Has(field))
      why = std::string("the data set names a ") + field + " record; the angle rows of its apparatus (the fold's c.m. " +
            "angle and Jacobian of each sub-point, the detector's Q coefficients) are built once from the angles as " +
            "given, and an offset would not reach them";
  if (why.empty() && d.reaction.combination != ReactionSpec::Combination::None)
    why = "a sum or ratio of terms (their fixed angles and leaves are not offset); offset a data set of one reaction";
  if (why.empty() && lab && angleFrame == "cm") {
    const PairInfo *exit = d.reaction.exitKey > 0 ? c.Pair(d.reaction.exitKey) : nullptr;
    if (!exit || exit->kind != 0)
      why = "a lab offset (frame lab) on c.m. angles with a photon exit: the c.m. -> lab map of a photon has no inverse "
            "here; give the angle_scale frame cm, or the data at lab angles";
    else if (c.opt_.relativistic)
      why = "a lab offset (frame lab) on c.m. angles with relativistic=1: the c.m. -> lab map is non-relativistic; give "
            "the angle_scale frame cm, or the data at lab angles";
  }
  if (why.empty()) return true;
  c.Error(codes::kAngleShift, r, "angle_shift", "angle_shift " + scale->name + ": " + why);
  return false;
}

}  // namespace build
}  // namespace experiment
}  // namespace azure2
