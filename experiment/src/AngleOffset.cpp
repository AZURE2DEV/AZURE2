// An offset of a measurement's detection angle (AngleOffset.h): the c.m. <-> lab map of the detected particle with
// the speed ratio g, for rows given at c.m. angles with an offset in the lab.
#include "azure2/experiment/AngleOffset.h"

#include <cmath>
#include <sstream>

namespace azure2 {
namespace experiment {

bool EjectileSpeedRatio(const FrameRule &rule, double eLab, double &g) {
  const Partition &in = rule.entrance, &out = rule.exit;
  if (rule.elastic) {
    g = in.m1 / in.m2;
    return true;
  }
  // a13 and a24 as ReactionLabToCM (Frames.cpp) forms them
  const double qValue = in.sepE + in.exE - out.sepE - out.exE;
  if (!(eLab + qValue > 0.0)) return false;
  const double a13 = (in.m1 * out.m1) * eLab / (eLab + qValue) / (in.m1 + in.m2) / (out.m1 + out.m2);
  const double a24 = (in.m2 * out.m2) * (1 + in.m1 / in.m2 * qValue / (eLab + qValue)) / (in.m1 + in.m2) / (out.m1 + out.m2);
  if (!(a24 > 0.0) || !(a13 >= 0.0)) return false;
  g = std::sqrt(a13 / a24);
  return true;
}

double LabAngleOfCM(double g, double thetaCM) {
  const double t = thetaCM * kPi / 180.0;
  return std::atan2(std::sin(t), std::cos(t) + g) * 180.0 / kPi;
}

bool CMAngleOfLab(double g, double thetaLab, double nearCM, double &thetaCM) {
  if (!(thetaLab >= 0.0 && thetaLab <= 180.0)) return false;
  const double psi = thetaLab * kPi / 180.0;
  const double x = g * std::sin(psi);
  if (!(std::fabs(x) <= 1.0)) return false;  // beyond the cone
  const double a = std::asin(x);
  // sin(theta - psi) = g sin psi: theta = psi + asin(x), or psi + pi - asin(x); each kept where Eq. (1) gives psi back
  const double candidates[2] = {(psi + a) * 180.0 / kPi, (psi + kPi - a) * 180.0 / kPi};
  bool found = false;
  for (double c : candidates) {
    if (!(c >= 0.0 && c <= 180.0) || std::fabs(LabAngleOfCM(g, c) - thetaLab) > 1e-9) continue;
    if (!found || std::fabs(c - nearCM) < std::fabs(thetaCM - nearCM)) thetaCM = c;
    found = true;
  }
  return found;
}

bool OffsetCMAngleInLab(const FrameRule &rule, double eLab, double thetaCM, double dLab, double &out, std::string &why) {
  out = thetaCM;
  double g = 0.0;
  if (!EjectileSpeedRatio(rule, eLab, g)) {
    std::ostringstream w;
    w << "E_lab = " << eLab << " MeV is below the threshold of the exit pair: the c.m. angle " << thetaCM
      << " deg has no lab angle to offset";
    why = w.str();
    return false;
  }
  const double lab = LabAngleOfCM(g, thetaCM) + dLab;
  if (!CMAngleOfLab(g, lab, thetaCM, out)) {
    std::ostringstream w;
    w << "the c.m. angle " << thetaCM << " deg at E_lab = " << eLab << " MeV is at lab angle " << lab - dLab
      << " deg; offset by " << dLab << " deg no c.m. angle reaches it (g = " << g << ")";
    why = w.str();
    return false;
  }
  return true;
}

}  // namespace experiment
}  // namespace azure2
