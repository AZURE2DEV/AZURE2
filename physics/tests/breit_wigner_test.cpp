// BreitWigner.h against ENDF-102 (2023) Appendix D written out here:
//  - one level at its peak with phi = 0: elastic Gamma_c^2 / D = 1.44, reaction Gamma_c Gamma_c' / D, by hand;
//  - one level: the MLBW amplitude form (D.20)-(D.21) and the SLBW form (D.2) are the same number (any phi);
//  - two levels in one channel: MLBW - SLBW is the resonance-resonance term (D.15),
//    2 G1 G2 [(E - E1')(E - E2') + T1 T2 / 4] / (D1 D2), at 41 energies and a nonzero phi;
//  - levels with Gamma_c = 0 add nothing; no level: 4 sin^2 phi in both forms (hard-sphere scattering);
//  - the primed energy of (D.9): E + gamma^2 (S(|E_r|) - S(E)).
//   physics_breit_wigner_test
#include <cmath>
#include <complex>
#include <cstdio>
#include <string>
#include <vector>

#include "azure2/physics/BreitWigner.h"

using namespace azure2::physics;

namespace {
int failures = 0;
void check(const std::string &what, bool ok, double got = 0.0, double want = 0.0) {
  std::printf("  %s  %s", ok ? "ok  " : "FAIL", what.c_str());
  if (!ok) std::printf("  (got %.17g, want %.17g)", got, want);
  std::printf("\n");
  if (!ok) failures++;
}
bool close(double a, double b, double rel) { return std::fabs(a - b) <= rel * std::fabs(b); }
BreitWignerLevel Level(double e_prime, double total, double width_c) {
  BreitWignerLevel l;
  l.e_prime = e_prime, l.width_total = total, l.width_c = width_c;
  return l;
}
}  // namespace

int main() {
  const std::complex<double> phi0(1.0, 0.0);
  const BreitWignerLevel one = Level(1.0, 0.1, 0.06);
  check("one level at its peak, phi = 0: elastic Gamma_c^2 / (Gamma^2 / 4) = 1.44 (MLBW)",
        close(mlbw_elastic(1.0, phi0, {one}), 1.44, 1e-14), mlbw_elastic(1.0, phi0, {one}), 1.44);
  check("... and SLBW", close(slbw_elastic(1.0, phi0, {one}), 1.44, 1e-14), slbw_elastic(1.0, phi0, {one}), 1.44);
  check("one level at its peak: reaction Gamma_c Gamma_c' / D = 0.06 x 0.04 / 0.0025 = 0.96",
        close(bw_reaction_term(1.0, one, 0.04), 0.96, 1e-14), bw_reaction_term(1.0, one, 0.04), 0.96);

  const double phi = 0.37;
  const std::complex<double> eph = std::exp(std::complex<double>(0.0, -phi));
  double worstOne = 0.0, worstTwo = 0.0;
  const BreitWignerLevel a = Level(1.0, 0.1, 0.06), b = Level(1.3, 0.25, 0.15);
  for (int k = 0; k <= 40; k++) {
    const double e = 0.5 + 0.03 * k;
    const double m1 = mlbw_elastic(e, eph, {a}), s1 = slbw_elastic(e, eph, {a});
    worstOne = std::fmax(worstOne, std::fabs(m1 - s1) / s1);
    const double da = bw_denominator(e, a), db = bw_denominator(e, b);
    const double rr = 2.0 * a.width_c * b.width_c *
                      ((e - a.e_prime) * (e - b.e_prime) + 0.25 * a.width_total * b.width_total) / (da * db);
    const double m2 = mlbw_elastic(e, eph, {a, b}), s2 = slbw_elastic(e, eph, {a, b});
    worstTwo = std::fmax(worstTwo, std::fabs(m2 - (s2 + rr)) / m2);
  }
  check("one level, phi = 0.37: MLBW (D.20) = SLBW (D.2) to 1e-13 at 41 energies", worstOne < 1e-13, worstOne, 1e-13);
  check("two levels, phi = 0.37: MLBW = SLBW + the term of (D.15) to 1e-13 at 41 energies", worstTwo < 1e-13, worstTwo,
        1e-13);
  const BreitWignerLevel closed = Level(1.1, 0.2, 0.0);
  check("a level with Gamma_c = 0 adds nothing (MLBW, SLBW, reaction)",
        mlbw_elastic(1.05, eph, {a, closed}) == mlbw_elastic(1.05, eph, {a}) &&
            slbw_elastic(1.05, eph, {a, closed}) == slbw_elastic(1.05, eph, {a}) &&
            bw_reaction_term(1.05, closed, 0.3) == 0.0);
  const double hs = 4.0 * std::sin(phi) * std::sin(phi);
  check("no level: 4 sin^2 phi (MLBW)", close(mlbw_elastic(1.0, eph, {}), hs, 1e-14), mlbw_elastic(1.0, eph, {}), hs);
  check("no level: 4 sin^2 phi (SLBW)", close(slbw_elastic(1.0, eph, {}), hs, 1e-14), slbw_elastic(1.0, eph, {}), hs);
  check("primed energy (D.9): 2 + 0.5 (-0.2 - -0.7) = 2.25", bw_primed_energy(2.0, 0.5, -0.2, -0.7) == 2.25,
        bw_primed_energy(2.0, 0.5, -0.2, -0.7), 2.25);

  std::printf("%s: %d failure(s)\n", failures ? "FAIL" : "ok", failures);
  return failures ? 1 : 0;
}
