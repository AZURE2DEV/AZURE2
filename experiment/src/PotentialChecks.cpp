// The validation's diagnostic of a level on a state of a background potential (PotentialChecks.h).
#include "azure2/experiment/PotentialChecks.h"

#include <sstream>

namespace azure2 {
namespace experiment {

Diagnostic LevelDoublesPotential(const std::string &potential, const std::string &level, int pairKey, int l, double stateEx,
                                 bool resonance, double stateWidth) {
  Diagnostic d;
  d.severity = Severity::Warning;
  d.code = codes::kLevelDoublesPotential;
  d.section = "potentials";
  d.recordKind = "potential";
  d.record = potential;
  d.field = "wave";
  std::ostringstream s;
  s.precision(6);
  s << level << " lies within one width of a " << (resonance ? "resonance" : "bound state") << " of this potential (pair "
    << pairKey << ", l = " << l << ", E_x = " << stateEx << " MeV";
  if (resonance) s << ", width " << stateWidth * 1e3 << " keV";
  s << ") whose interior is the background: counted twice; `subtract <n>` on the wave takes the state out";
  d.message = s.str();
  return d;
}

}  // namespace experiment
}  // namespace azure2
