#ifndef AZURE2_EXPERIMENT_SAMPLESCATTERING_H
#define AZURE2_EXPERIMENT_SAMPLESCATTERING_H

// The single- and multiple-scattering terms of a neutron capture (or reaction) yield from an infinite slab, after
// SAMMY's analytic method (SAMMY manual section III.D, Eqs. (III D.1)-(III D.8) and (III D.13)-(III D.16); the Fortran
// src/ssm: Mulsca_1il, Getggg, Xsect, Finds_2, Hmez3x).  Y = Y0 + Y1 + Y2: Y0 = (sigma_c / sigma_t)(1 - e^{-n sigma_t})
// is the engine's self-shielded yield (Expression.h, node::YieldY0); this file gives Y1 (one elastic scattering, then
// the reaction) and Y2 (two or more scatterings), on the cross sections of a table the caller fills with the model's
// values (Doppler-broadened if the sample's target has a temperature).  Plain functions of plain data: no engine
// header, no state.
//
// Energies are c.m. MeV of the entrance pair (E'/E is the same in either frame), cross sections b, n atoms/b.
//   E' = E eps(mu),  eps(mu) = [(mu + sqrt(A^2 - 1 + mu^2)) / (1 + A)]^2,  A = M / m      (III D.5)
//   dsigma/dOmega_lab(E, mu) = sum_L B_L(E) P_L(cos alpha) d(cos alpha)/d mu,  the c.m. B_L (b/sr) of elastic
//       scattering, cos alpha = (mu sqrt(A^2 - sin^2) - sin^2) / A  (SAMMY Xsect)
//   Y1(E) = 2 pi int_{-1}^{1} dmu dsigma/dOmega_lab(E, mu) sigma_c(E') / sigma_t(E') G(mu)   (III D.7, D.8)
//   G = (1 - e^{-n s})/s + (e^{-n s} - e^{-n s'/mu})/(s - s'/mu)  for mu > 0                (III D.7)
//     = (1 - e^{-n s})/s - (1 - e^{-n (s - s'/mu)})/(s - s'/mu)   for mu < 0                (III D.8)
//       s = sigma_t(E), s' = sigma_t(E'); evaluated as n [phi(-n s) - e^{-n s'/mu} phi(-n d)] (or, d < 0,
//       n [phi(-n s) - e^{-n s} phi(n d)]) and n [phi(-n s) - phi(-n d)], d = s - s'/mu, phi(x) = (e^x - 1)/x
//   y(E) = 2 pi int dmu dsigma/dOmega_lab(E, mu) b(E') [sigma_c(E') + y(E')] / sigma_t(E')     (III D.15, D.16)
//   b = 1 - p_esc,  p_esc(E) = [1/2 - E_3(n sigma_t)] / (n sigma_t) (1/2 + n sigma_t) / (1/2 + n sigma_t / F),
//       F = 1 + Z/R (thickness over radius; 1 for an infinite slab)                         (III D.13, D.14)
//   Y2(E) = Y1(E) with sigma_c(E') replaced by y(E').
// y is solved upward on the table (a Volterra equation: E' <= E), y = 0 and no contribution below the table's lowest
// energy (the truncation SAMMY makes at the bottom of its auxiliary grid).

#include <cstddef>
#include <vector>

namespace azure2 {
namespace experiment {
namespace scattering {

/// E'/E of a neutron scattered elastically into lab cosine mu by a nucleus of mass ratio A = M/m (III D.5).
double EnergyRatio(double mu, double A);
/// The lab cosine with E'/E = ratio, ratio in [alpha, 1], alpha = ((A - 1)/(A + 1))^2.
double CosineOfRatio(double ratio, double A);
/// ((A - 1)/(A + 1))^2, the lowest E'/E.
double LowestRatio(double A);
/// dsigma/dOmega in the lab at lab cosine mu (b/sr) from the c.m. coefficients B_0 .. B_{K-1} (SAMMY Xsect).
double LabElastic(const double *B, int K, double mu, double A);
/// G(mu) of the infinite slab, 1/b (III D.7 for mu > 0, III D.8 for mu < 0); s = sigma_t(E), sp = sigma_t(E').
double SlabKernel(double n, double s, double sp, double mu);
/// E_3(x), x >= 0.
double ExponentialIntegral3(double x);
/// 1 - p_esc at n sigma_t = x (III D.13), F = 1 + Z/R.
double InteractionProbability(double x, double F);

/// The cross sections the corrections read, on an ascending c.m. energy grid, linear between nodes.
struct Table {
  double A = 0.0;                    ///< M/m of the entrance pair
  std::vector<double> e;             ///< c.m. MeV, ascending
  std::vector<double> sigmaC;        ///< the yield's reaction cross section (b): the sum of its terms
  std::vector<double> sigmaT;        ///< the total cross section of the entrance pair (b)
  int numL = 0;                      ///< Legendre coefficients per node
  std::vector<double> legendre;      ///< B_0 .. B_{numL-1} of elastic scattering, c.m. b/sr, node after node
  /// Two or more scatterings: y at the nodes (b), solved for thickness yN and F = yF (SolveMultiple); empty for one.
  std::vector<double> y;
  double yN = 0.0, yF = 1.0;
  std::size_t size() const { return e.size(); }
};

/// Fill t.y for thickness n and F = 1 + Z/R (III D.15, D.16).
void SolveMultiple(Table &t, double n, double F);

/// Y1 and Y2 at c.m. energy E (Y2 = 0 when t.y is empty).  sigmaT is the total cross section at E (the caller's own
/// value at its row; the table's interpolation is used for every E' < E and for the elastic coefficients at E).  NaN
/// when [alpha E, E] is not inside the table.
struct Terms {
  double y1 = 0.0, y2 = 0.0;
};
Terms ScatteredYield(const Table &t, double E, double sigmaT, double n);

}  // namespace scattering
}  // namespace experiment
}  // namespace azure2

#endif
