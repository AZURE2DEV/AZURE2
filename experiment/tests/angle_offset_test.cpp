// Unit test of the angle offset of a measurement (azure2/experiment/AngleOffset.h), experiment/ alone.
//
// 1. g = v_cm / v'_3 against the velocities formed here from the masses, E_lab and Q (non-relativistic, exit masses
//    summing to the entrance masses, as Marion and Young's a13, a24 assume), to 1e-12 relative; elastic g = m1/m2.
// 2. The c.m. -> lab map, Eq. (1) of the header, against the engine's own lab -> c.m. maps (ElasticLabToCM,
//    ReactionLabToCM of Frames.h), both ways, on 20000 random settings each, to 1e-9 deg; equal masses theta_cm =
//    2 theta_lab.
// 3. g > 1 (12C on p): both branches reach a lab angle inside the cone; the one nearest the row's angle is taken; none
//    beyond the cone.
// 4. OffsetCMAngleInLab: an offset 0 gives the angle back, an offset d moves the lab angle by d exactly, below the
//    threshold it refuses.
// An error in the branch choice, in g (a mass ratio inverted, Q with the wrong sign) or in the direction of the map
// fails 1-3 at the 1e-2 level or worse.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>

#include "azure2/experiment/AngleOffset.h"

using namespace azure2::experiment;

namespace {

int failures = 0;

void check(const std::string &name, bool ok, const std::string &detail = "") {
  std::printf("  %s  %s%s%s\n", ok ? "ok  " : "FAIL", name.c_str(), detail.empty() ? "" : "  ", detail.c_str());
  if (!ok) failures++;
}

std::string worst(const char *what, double w) {
  char b[96];
  std::snprintf(b, sizeof b, "worst %s %.2e", what, w);
  return b;
}

std::mt19937_64 rng(12122026);
double uni(double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(rng); }

FrameRule Rule(const Partition &in, const Partition &out, bool elastic) {
  FrameRule r;
  r.entrance = in;
  r.exit = out;
  r.exitKind = ExitKind::Particle;
  r.elastic = elastic;
  r.labDifferential = false;
  return r;
}

void TestSpeedRatio() {
  double w = 0.0;
  bool ok = true;
  for (int k = 0; k < 20000; k++) {
    Partition in, out;
    in.m1 = uni(1.0, 4.0);
    in.m2 = uni(4.0, 30.0);
    out.m1 = uni(1.0, 4.0);
    out.m2 = in.m1 + in.m2 - out.m1;  // the masses a13, a24 conserve
    in.sepE = uni(0.0, 10.0);
    out.sepE = uni(0.0, 10.0);
    out.exE = uni(0.0, 5.0);
    const double q = in.sepE + in.exE - out.sepE - out.exE;
    const double e = uni(0.01, 20.0) + std::max(0.0, -q) * (in.m1 + in.m2) / in.m2;  // above the threshold
    const double vcm = std::sqrt(2.0 * in.m1 * e) / (in.m1 + in.m2);
    const double e3 = (e * in.m2 / (in.m1 + in.m2) + q) * out.m2 / (out.m1 + out.m2);
    const double v3 = std::sqrt(2.0 * e3 / out.m1);
    double g = 0.0;
    ok = ok && EjectileSpeedRatio(Rule(in, out, false), e, g);
    w = std::max(w, std::fabs(g / (vcm / v3) - 1.0));
  }
  check("g of a reaction is v_cm / v'_3 from the velocities", ok && w < 1e-12, worst("relative difference", w));
  Partition p;
  p.m1 = 1.007825031898;
  p.m2 = 12.0;
  double g = 0.0;
  check("g of elastic scattering is m1/m2", EjectileSpeedRatio(Rule(p, p, true), 5.0, g) && g == p.m1 / p.m2);
  Partition out = p;
  out.exE = 4.43891;
  check("below the exit's threshold: no g", !EjectileSpeedRatio(Rule(p, out, false), 4.0, g));
}

void TestAgainstEngineMaps() {
  double wE = 0.0, wR = 0.0;
  bool ok = true;
  for (int k = 0; k < 20000; k++) {
    Partition p;
    p.m1 = uni(1.0, 4.0);
    p.m2 = uni(4.5, 60.0);  // m1 < m2: every lab angle reached once
    const double lab = uni(0.5, 179.5);
    double cm = 0.0, back = 0.0;
    AngleLimit lim;
    ok = ok && ElasticLabToCM(p, lab, cm, lim);
    const double g = p.m1 / p.m2;
    ok = ok && CMAngleOfLab(g, lab, cm, back);
    wE = std::max({wE, std::fabs(LabAngleOfCM(g, cm) - lab), std::fabs(back - cm)});
  }
  check("elastic: Eq. (1) both ways equals ElasticLabToCM", ok && wE < 1e-9, worst("|difference| (deg)", wE));
  ok = true;
  int n = 0;
  for (int k = 0; k < 20000; k++) {
    Partition in, out;
    in.m1 = uni(1.0, 2.0);
    in.m2 = uni(9.0, 30.0);
    out.m1 = uni(1.0, 2.0);
    out.m2 = in.m1 + in.m2 - out.m1;
    in.sepE = uni(0.0, 8.0);
    out.sepE = uni(0.0, 8.0);
    out.exE = uni(0.0, 4.0);
    const double q = in.sepE + in.exE - out.sepE - out.exE;
    const double e = uni(0.2, 15.0) + std::max(0.0, -q) * (in.m1 + in.m2) / in.m2;
    const FrameRule rule = Rule(in, out, false);
    double g = 0.0;
    if (!EjectileSpeedRatio(rule, e, g) || g >= 0.95) continue;  // single-valued maps (ReactionLabToCM: forward branch)
    const double lab = uni(0.5, 179.5);
    double cm = 0.0, back = 0.0;
    AngleLimit lim;
    if (!ReactionLabToCM(in, out, e, lab, cm, lim)) continue;
    n++;
    ok = ok && CMAngleOfLab(g, lab, cm, back);
    wR = std::max({wR, std::fabs(LabAngleOfCM(g, cm) - lab), std::fabs(back - cm)});
  }
  char d[96];
  std::snprintf(d, sizeof d, "%d settings, ", n);
  check("reaction: Eq. (1) with g both ways equals ReactionLabToCM", ok && n > 10000 && wR < 1e-9,
        d + worst("|difference| (deg)", wR));
  double cm = 0.0;
  check("equal masses: theta_cm = 2 theta_lab", CMAngleOfLab(1.0, 30.0, 60.0, cm) && std::fabs(cm - 60.0) < 1e-12 &&
                                                     std::fabs(LabAngleOfCM(1.0, 60.0) - 30.0) < 1e-12);
}

void TestTwoBranches() {
  const double g = 12.0 / 1.007825031898;  // 12C on p
  const double cone = std::asin(1.0 / g) * 180.0 / kPi;
  const double lab = 0.5 * cone;
  const double psi = lab * kPi / 180.0, a = std::asin(g * std::sin(psi));
  const double forward = (psi + a) * 180.0 / kPi, backward = (psi + kPi - a) * 180.0 / kPi;
  double near1 = 0.0, near2 = 0.0, beyond = 0.0;
  const bool ok1 = CMAngleOfLab(g, lab, forward - 1.0, near1), ok2 = CMAngleOfLab(g, lab, backward + 1.0, near2);
  check("g > 1: the branch nearest the row's angle (forward)", ok1 && std::fabs(near1 - forward) < 1e-12);
  check("g > 1: the branch nearest the row's angle (backward)", ok2 && std::fabs(near2 - backward) < 1e-12);
  check("g > 1: both branches reach the lab angle",
        std::fabs(LabAngleOfCM(g, forward) - lab) < 1e-9 && std::fabs(LabAngleOfCM(g, backward) - lab) < 1e-9);
  check("g > 1: beyond the cone no c.m. angle", !CMAngleOfLab(g, 1.5 * cone, 90.0, beyond));
  check("outside [0, 180] deg no c.m. angle", !CMAngleOfLab(0.1, 181.0, 170.0, beyond) && !CMAngleOfLab(0.1, -1.0, 1.0, beyond));
}

void TestOffset() {
  Partition p;
  p.m1 = 1.007825031898;
  p.m2 = 12.0;
  p.sepE = 1.94351;
  Partition out = p;
  out.exE = 4.43891;
  const FrameRule elastic = Rule(p, p, true), inelastic = Rule(p, out, false);
  double wZero = 0.0, wMove = 0.0;
  bool ok = true;
  std::string why;
  for (const FrameRule *r : {&elastic, &inelastic}) {
    for (double cm = 10.0; cm <= 170.0; cm += 5.0) {
      const double e = 6.5;
      double g = 0.0, out0 = 0.0, outD = 0.0;
      ok = ok && EjectileSpeedRatio(*r, e, g) && OffsetCMAngleInLab(*r, e, cm, 0.0, out0, why) &&
           OffsetCMAngleInLab(*r, e, cm, 0.7, outD, why);
      wZero = std::max(wZero, std::fabs(out0 - cm));
      wMove = std::max(wMove, std::fabs(LabAngleOfCM(g, outD) - LabAngleOfCM(g, cm) - 0.7));
    }
  }
  check("offset 0 gives the c.m. angle back", ok && wZero < 1e-12, worst("|difference| (deg)", wZero));
  check("offset d moves the lab angle by d", ok && wMove < 1e-12, worst("|difference| (deg)", wMove));
  double o = 0.0;
  check("below the exit's threshold: refused with a reason", !OffsetCMAngleInLab(inelastic, 4.0, 90.0, 0.5, o, why) &&
                                                                why.find("threshold") != std::string::npos && o == 90.0);
}

}  // namespace

int main() {
  TestSpeedRatio();
  TestAgainstEngineMaps();
  TestTwoBranches();
  TestOffset();
  if (failures) {
    std::printf("%d FAILURE(S)\n", failures);
    return 1;
  }
  std::printf("all passed\n");
  return 0;
}
