// The quantity gamma_profile (BuildContext.h, GammaProfileObservable): the Doppler-broadened profile of the gamma ray
// of a recoiling residual nucleus, from the record's field gamma_line and the pairs of <levels>
// (docs/upgrade/gamma_profile.md).
#include <cmath>
#include <cstdlib>
#include <sstream>

#include "azure2/experiment/BuildContext.h"

namespace azure2 {
namespace experiment {
namespace build {

bool GammaProfileObservable(Context &c, const ValidatedRecord &r, ReactionSpec &spec) {
  spec.observable = Observable::GammaProfile;
  const Value *g = r.Get("gamma_line");
  if (!g) return false;  // the validator refused it
  physics::GammaLine &line = spec.gammaLine;
  auto number = [&](const char *part) {
    const Value *v = g->Get(part);
    return v ? ToBase(v->number.value, v->unit) : 0.0;
  };
  const Value *L = g->Get("L"), *Ic = g->Get("Ic");
  line.multipole = L ? (int)L->integer : 0;
  line.finalSpin = Ic ? Ic->spin.twice / 2.0 : 0.0;
  line.mixing = number("delta");
  line.energy_MeV = number("energy");
  line.detector_deg = number("detector");
  line.fwhm_MeV = number("resolution");
  auto refuse = [&](const char *code, const char *field, const std::string &why) {
    c.Error(code, r, field, why);
    return false;
  };
  const PairInfo *in = c.Pair(spec.entranceKey), *out = c.Pair(spec.exitKey);
  if (!in || !out) return false;  // the pairs were refused already
  if (in->kind != 0 || out->kind != 0)
    return refuse(codes::kReactionNotAllowed, "reaction",
                  "a gamma-ray profile is that of the nucleus recoiling from a particle: entrance and exit are particle pairs");
  if (spec.entranceKey == spec.exitKey)
    return refuse(codes::kReactionNotAllowed, "reaction",
                  "a gamma-ray profile needs a reaction to an excited residual nucleus; elastic scattering leaves none");
  std::ostringstream m;
  if (line.energy_MeV > 1.01 * out->heavyExcitation) {
    m << "the gamma-ray energy " << line.energy_MeV << " MeV is not that of a decay of " << PairLabel(*out)
      << ", whose residual nucleus is excited by " << out->heavyExcitation << " MeV";
    return refuse(codes::kOutOfRange, "gamma_line", m.str());
  }
  if (line.detector_deg < 0.0 || line.detector_deg > 180.0)
    return refuse(codes::kOutOfRange, "gamma_line", "the detector's angle to the beam is 0 to 180 deg");
  const int twoJ = out->twoJHeavy, twoF = (int)std::lround(2.0 * line.finalSpin);
  auto couples = [&](int multipole) {
    return (twoJ + twoF) % 2 == 0 && std::abs(twoJ - twoF) <= 2 * multipole && 2 * multipole <= twoJ + twoF;
  };
  if (!couples(line.multipole) || (line.mixing != 0.0 && !couples(line.multipole + 1))) {
    m << "a photon of L = " << line.multipole << (line.mixing != 0.0 ? " mixed with L + 1" : "") << " does not lead from the spin "
      << 0.5 * twoJ << " of the residual nucleus of " << PairLabel(*out) << " to the spin Ic = " << line.finalSpin;
    return refuse(codes::kReactionNotAllowed, "gamma_line", m.str());
  }
  return true;
}

}  // namespace build
}  // namespace experiment
}  // namespace azure2
