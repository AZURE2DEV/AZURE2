#ifndef SECONDARY_CORRELATION_REPORT_H
#define SECONDARY_CORRELATION_REPORT_H

#include <complex>
#include <vector>

/*!
 * The joint correlation of an unobserved-primary reaction A(a,b)B and the decay of B (AZUREAPI::
 * SecondaryCorrelationAllRWA; pyazr's Session.secondary_correlation): on a grid of excitation energies E_x and
 * primary c.m. angles theta_b, the primary's dsigma/dOmega_b and the spin density matrix and statistical tensors of B.
 * The frame: z along the beam, b emitted in the xz plane (phi_b = 0); B's tensors in the same axes.  A decay of B
 * into a particle of orbital angular momentum l and channel spin s is then distributed, in B's rest frame, as
 *   W(Omega_c) = sum_kq t_kq R_k (4 pi/(2k+1))^(1/2) Y_kq(Omega_c)     (angle average 1;
 * R_k physics::secondary_particle_rk), so d^2 sigma / dOmega_b dOmega_c = dsigma/dOmega_b W / (4 pi); a primary at
 * azimuth phi_b turns W about z by phi_b.  Plain data: the engine's arrays.
 */
struct SecondaryCorrelationReport {
  int entranceKey = 0, exitKey = 0;
  double J = 0.0;                 ///< spin of B, the exit pair's heavy particle
  std::vector<double> ex;         ///< E_x (MeV), ne values
  std::vector<double> theta;      ///< theta_b (deg, c.m.), nt values
  std::vector<double> ecm;        ///< the entrance pair's c.m. energy at each E_x (MeV)
  std::vector<double> ecmExit;    ///< the exit pair's c.m. energy at each E_x (MeV)
  std::vector<double> dsdo;       ///< dsigma/dOmega_b (b/sr, c.m.), [e][t]; NaN where a pair is closed
  /// rho(M, M') / tr rho, [e][t][M][M'] with M = J, J-1, ..., -J; (2J+1)^2 per point.
  std::vector<std::complex<double>> rho;
  /// t_kq, [e][t][k^2 + q + k], k = 0 .. 2J (physics::statistical_tensors); t_00 = 1.
  std::vector<std::complex<double>> tensors;
};

#endif
