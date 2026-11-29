// The validation's words for a level whose widths no reduced width reproduces (LevelChecks.h).
#include "azure2/experiment/LevelChecks.h"

#include <sstream>

namespace azure2 {
namespace experiment {

Diagnostic WidthsOutOfReach(const std::string &level, int line, const std::string &channel, double value, bool park) {
  Diagnostic d;
  d.severity = Severity::Warning;
  d.code = codes::kWidthsOutOfReach;
  d.section = "levels";
  d.line = line;
  std::ostringstream s;
  s.precision(4);
  s << level << ": no reduced width gives these widths (";
  if (park)
    s << "Park's J = " << value << " <= 0";
  else
    s << "1 - sum Gamma dS/dE / 2P = " << value << " < 0";
  if (!channel.empty()) s << "; largest: " << channel;
  s << "); the run uses |gamma^2|, a width the file does not state";
  d.message = s.str();
  return d;
}

}  // namespace experiment
}  // namespace azure2
