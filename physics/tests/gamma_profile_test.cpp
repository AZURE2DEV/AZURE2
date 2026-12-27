// The Doppler-broadened gamma-ray profile (GammaProfile.h), against things that do not use the code under test:
//  1. the photon kernel: its average over directions is the unit matrix; the 2+ -> 0+ E2 patterns of M = 0, 1, 2;
//  2. a detector on the axis with a narrow Gaussian: the profile is the correlation itself, here |Y_l'^M|^2 by hand;
//  3. any detector angle: the value against a two-dimensional sum over b's directions with F, W and the Gaussian
//     written out at each (theta, phi), and the energy integral of the profile;
//  4. the cotangent against central differences of the value;
//  5. zero below the threshold, and the velocities by hand.
#include <cmath>
#include <complex>
#include <cstdio>
#include <string>
#include <vector>

#include "azure2/physics/GammaProfile.h"

using namespace azure2::physics;
using complex = std::complex<double>;

namespace {

const double kPi = std::acos(-1.0);
int failures = 0, checks = 0;

void close(const std::string &what, double got, double want, double tol) {
  checks++;
  if (std::fabs(got - want) <= tol) return;
  std::printf("  FAIL  %s: got %.15g, want %.15g (diff %.3g)\n", what.c_str(), got, want, got - want);
  failures++;
}

/// Y_l^m(theta, 0) for l <= 3, written out (Condon and Shortley).
double Y(int l, int m, double t) {
  if (std::abs(m) > l) return 0.0;
  if (m < 0) return (m % 2 == 0 ? 1.0 : -1.0) * Y(l, -m, t);
  const double c = std::cos(t), s = std::sin(t);
  switch (10 * l + m) {
    case 0: return std::sqrt(1 / (4 * kPi));
    case 10: return std::sqrt(3 / (4 * kPi)) * c;
    case 11: return -std::sqrt(3 / (8 * kPi)) * s;
    case 20: return std::sqrt(5 / (16 * kPi)) * (3 * c * c - 1);
    case 21: return -std::sqrt(15 / (8 * kPi)) * s * c;
    case 22: return std::sqrt(15 / (32 * kPi)) * s * s;
    case 30: return std::sqrt(7 / (16 * kPi)) * (5 * c * c * c - 3 * c);
    case 31: return -std::sqrt(21 / (64 * kPi)) * s * (5 * c * c - 1);
    case 32: return std::sqrt(105 / (32 * kPi)) * s * s * c;
    case 33: return -std::sqrt(35 / (64 * kPi)) * s * s * s;
  }
  return 0.0;
}

GammaLine Line(double angle, double fwhm) {
  GammaLine line;
  line.energy_MeV = 4.43982;
  line.multipole = 2;
  line.detector_deg = angle;
  line.fwhm_MeV = fwhm;
  return line;
}

// 12C(a, a')12C*(2+): one entrance substate, M = 2 .. -2, mu = -M
struct Case {
  std::vector<int> mu{-2, -1, 0, 1, 2};
  std::vector<ProductTerm> terms;
  GammaRecoil recoil;
  Case() {
    for (int a = 0; a < 5; a++) terms.push_back({a, a, 0, 1.0});
    recoil.ma = recoil.mb = 4.002603;
    recoil.mA = recoil.mB = 12.0;
    recoil.q_MeV = -4.43982;
  }
  GammaProfileTable Table(const GammaLine &line) const { return GammaProfileTable(line, recoil, 2.0, 4, mu, terms, 5, 1); }
};

}  // namespace

int main() {
  // 1. the kernel
  {
    std::vector<double> mean(25, 0.0);
    const int n = 200;
    for (int i = 0; i < n; i++) {
      const double t = kPi * (i + 0.5) / n;
      GammaLine line = Line(t * 180 / kPi, 0.01);
      const std::vector<double> k = photon_kernel(2.0, line);
      const double c2 = std::cos(t) * std::cos(t), s2 = 1 - c2;
      close("E2 M=0", k[12], 7.5 * s2 * c2, 1e-13);
      close("E2 M=1", k[6], 1.25 * (1 - 3 * c2 + 4 * c2 * c2), 1e-13);
      close("E2 M=2", k[0], 1.25 * (1 - c2 * c2), 1e-13);
      line.multipole = 1, line.finalSpin = 2.0, line.mixing = 0.7;
      const std::vector<double> m = photon_kernel(2.0, line);
      for (int d = 0; d < 5; d++) mean[6 * d] += m[6 * d] * 0.5 * std::sin(t) * kPi / n;
    }
    for (int d = 0; d < 5; d++) close("mixed kernel's average", mean[6 * d], 1.0, 1e-4);
  }

  const Case c;
  const double ecm = 6.7;
  // 5. velocities: v_cm = m_a v_a/(m_a + m_A), and equal and opposite momenta of b and B*
  {
    const double u = 931.49410242, m = 4.002603, big = 12.0, elab = ecm * (m + big) / big;
    close("beta_cm", centre_of_mass_beta(c.recoil, ecm), m / (m + big) * std::sqrt(2 * elab / (m * u)), 1e-16);
    const double p = std::sqrt(2 * (ecm - 4.43982) * u * m * big / (m + big));
    close("beta_B", recoil_beta(c.recoil, ecm), p / (big * u), 1e-16);
    const GammaProfileTable t = c.Table(Line(0, 0.003));
    std::vector<double> row(t.rowLength(), 1.0);
    t.row(4.4, 4.44, row.data());
    for (double w : row) close("below threshold", w, 0.0, 0.0);
  }

  // coefficients with every l' and an arbitrary phase
  std::vector<complex> C(5 * 4, 0.0);
  for (int a = 0; a < 5; a++)
    for (int l = std::abs(c.mu[a]); l < 4; l++)
      C[a * 4 + l] = complex(std::sin(1.0 + 2.3 * a + 1.7 * l), std::cos(0.4 + 1.1 * a - 2.9 * l));

  // 2. on the axis only M = +-1 radiates at 0 deg: |M_1|^2 + |M_-1|^2 = 2 |Y_3^1|^2 for one l'
  {
    std::vector<complex> one(20, 0.0);
    for (int a = 0; a < 5; a++) one[a * 4 + 3] = 1.0;
    const GammaLine line = Line(0, 1e-4);
    const GammaProfileTable t = c.Table(line);
    std::vector<double> row(t.rowLength());
    const double betaB = recoil_beta(c.recoil, ecm), centre = line.energy_MeV * (1 + centre_of_mass_beta(c.recoil, ecm));
    for (double x : {-0.8, -0.3, 0.1, 0.6}) {
      t.row(ecm, centre - line.energy_MeV * betaB * x, row.data());
      const double y = Y(3, 1, std::acos(x)), want = 2 * 2.5 * y * y * 2 * kPi / (4 * kPi) / (line.energy_MeV * betaB);
      close("0 deg, narrow", t.value(row.data(), one.data(), 4) / want, 1.0, 1e-4);
    }
  }

  // 3. against the sum written out; 4. the cotangent
  for (double angle : {0.0, 37.0, 90.0, 180.0}) {
    const GammaLine line = Line(angle, 0.006);
    const GammaProfileTable t = c.Table(line);
    const std::vector<double> k = photon_kernel(2.0, line);
    const double sigma = 0.006 / 2.3548200450309493, td = angle * kPi / 180;
    const double betaB = recoil_beta(c.recoil, ecm), betaC = centre_of_mass_beta(c.recoil, ecm);
    std::vector<double> row(t.rowLength());
    double integral = 0.0, total = 0.0;
    const int nt = 400, np = 200;
    for (int e = -2; e <= 2; e++) {
      const double E = 4.43982 * (1 + betaC * std::cos(td)) + 0.011 * e + 0.001;
      double sum = 0.0;
      for (int i = 0; i < nt; i++) {
        const double th = kPi * (i + 0.5) / nt;
        for (int j = 0; j < np; j++) {
          const double ph = 2 * kPi * (j + 0.5) / np;
          complex F[5] = {}, W = 0.0;
          for (int a = 0; a < 5; a++)
            for (int l = 0; l < 4; l++) F[a] += C[a * 4 + l] * Y(l, c.mu[a], th) * std::polar(1.0, c.mu[a] * ph);
          // the amplitudes carry exp(i mu phi_b), the detector at phi = 0
          for (int r = 0; r < 5; r++)
            for (int s = 0; s < 5; s++) W += F[r] * std::conj(F[s]) * k[r * 5 + s];
          const double along = std::cos(th) * std::cos(td) + std::sin(th) * std::cos(ph) * std::sin(td);
          const double z = (E - 4.43982 * (1 + betaC * std::cos(td) - betaB * along)) / sigma;
          const double dOmega = std::sin(th) * (kPi / nt) * (2 * kPi / np);
          sum += W.real() * std::exp(-0.5 * z * z) / (sigma * std::sqrt(2 * kPi)) * dOmega / (4 * kPi);
          if (e == 0) total += W.real() * dOmega / (4 * kPi);
        }
      }
      t.row(ecm, E, row.data());
      const double v = t.value(row.data(), C.data(), 4);
      close("2-D sum at " + std::to_string(angle), v / sum, 1.0, 2e-4);

      std::vector<complex> bar(20, 0.0);
      t.value(row.data(), C.data(), 4, 1.0, bar.data());
      for (int i = 0; i < 20; i++)
        for (complex step : {complex(1e-4, 0), complex(0, 1e-4)}) {
          std::vector<complex> up = C, down = C;
          up[i] += step, down[i] -= step;
          const double fd = (t.value(row.data(), up.data(), 4) - t.value(row.data(), down.data(), 4)) / 2e-4;
          close("cotangent", std::real(std::conj(bar[i]) * step) / 1e-4, fd, 1e-8 * (1 + std::fabs(v)));
        }
    }
    const int ne = 600;
    for (int i = 0; i < ne; i++) {
      const double E = 4.43982 * (1 + betaC * std::cos(td)) - 0.08 + 0.16 * (i + 0.5) / ne;
      t.row(ecm, E, row.data());
      integral += t.value(row.data(), C.data(), 4) * 0.16 / ne;
    }
    close("energy integral at " + std::to_string(angle), integral / total, 1.0, 2e-4);
  }
  std::printf("gamma_profile: %d checks, %d failures\n", checks, failures);
  return failures ? 1 : 0;
}
