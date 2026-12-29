#ifndef AZURE2_PHYSICS_OBSERVABLECOUPLING_H
#define AZURE2_PHYSICS_OBSERVABLECOUPLING_H

#include <complex>
#include <vector>

namespace azure2 {
namespace physics {

/*!
 * Coupling coefficients of the observables: the Legendre coefficients of angular distributions and of capture
 * analyzing powers, per pair of pathways (docs/upgrade/cnuc_split.md section 9).  All angular momenta are passed
 * doubled (two_j = 2j) except orbital angular momenta and multipolarities (l, L) and the Legendre order (k), which
 * are integers and passed as they are.  The coefficients use AngularCoupling's 3j, 6j and 9j; x^ = (2x + 1)^(1/2).
 * The channel spin couples the light particle first, (I_1 I_2 | s), as everywhere in AZURE2.
 */

/// Blatt-Biedenharn Zbar(l1 j1 l2 j2; s k) = l1^ l2^ j1^ j2^ (l1 0 l2 0 | k 0) W(l1 j1 l2 j2; s k)   (9.1).
double z_bar(int l1, int two_j1, int l2, int two_j2, int two_s, int k);

/// The photon form, Zbar(L1 j1 L2 j2; jf k) = L1^ L2^ j1^ j2^ (L1 1 L2 -1 | k 0) W(L1 j1 L2 j2; jf k)   (9.2).
double z_bar_photon(int L1, int two_j1, int L2, int two_j2, int two_jf, int k);

/*!
 * Interference coefficient of two pathways (l1, j1 -> l1') and (l2, j2 -> l2') of a particle exit, entrance channel
 * spin s and exit s': (-1)^(s' - s) / 4 Zbar(l1 j1 l2 j2; s k) Zbar(l1' j1 l2' j2; s' k).
 */
double particle_interference(int l1, int l1p, int two_j1, int l2, int l2p, int two_j2, int two_s, int two_sp, int k);

/*!
 * Interference coefficient of two pathways (l1, j1 -> photon L1) and (l2, j2 -> L2) to a final state of spin jf,
 * entrance channel spin s: (-1)^(1 + s - jf) / 4 Zbar(l1 j1 l2 j2; s k) Zbar_photon(L1 j1 L2 j2; jf k).
 */
double photon_interference(int l1, int L1, int two_j1, int l2, int L2, int two_j2, int two_s, int two_jf, int k);

/*!
 * Secondary-particle coefficient of an unobserved primary (Brune and deBoer, PRC 102, 024628 (2020), Eq. 22) for
 * the exit channel spins s' (first amplitude) and s2' (second), in the light-first channel-spin order, which
 * multiplies each amplitude by (-1)^(I_b + I_B - s') and the product by (-1)^(s' - s2'); I_b, I_B are the spins
 * two_jb (light) and two_jB (heavy) of the exit pair.  l1' is the exit orbital angular momentum of the first pathway.
 */
double upos_interference(int l1, int l1p, int two_j1, int l2, int two_j2, int two_s, int two_sp, int two_sp2,
                         int two_jb, int two_jB, int k);

/*!
 * Radiation parameter R_k of a secondary PARTICLE emitted by a state of spin J in orbital angular momentum l (and l',
 * for the interference of l with l' = l + 2) and channel spin s of the particle and its daughter: the analogue of the
 * gamma-ray R_k of Brune and deBoer (2020), Eq. (4), with (l' 0 l 0 | k 0) in place of (L' 1 L -1 | k 0),
 *   R_k = [(2J+1)(2l+1)(2l'+1)]^(1/2) (-1)^(J - s + l - l' + k) (l' 0 l 0 | k 0) W(l l' J J; k s),
 * so that R_0 = 1 for l = l'.  The distribution of the decay of a state with statistical tensors rho_k is then
 * sum_k rho_k R_k P_k, as for a gamma ray; with mixing, (R_ll + 2 delta R_ll' + delta^2 R_l'l') / (1 + delta^2) for
 * delta = a_l'/a_l, the ratio of the amplitudes that multiply (l m s sigma | J M) Y_lm.  Zero for odd k.  Checked
 * against a substate sum (tests/secondary_particle).  two_J, two_s doubled.
 */
double secondary_particle_rk(int two_J, int l, int lp, int two_s, int k);

/*!
 * Deorientation coefficient U_k of an unobserved gamma ray of multipolarity L from a state of spin J1 to one of spin
 * J2 (Rose and Brink, Rev. Mod. Phys. 39 (1967) 306; Krane, Steffen and Wheeler, Nucl. Data Tables 11 (1973) 351):
 *   U_k = (-1)^(J1 + J2 + L + k) [(2J1+1)(2J2+1)]^(1/2) {J1 J1 k; J2 J2 L},     U_0 = 1.
 * The statistical tensors t_k of the state fed are U_k times those of the state that feeds it, so the gamma ray of
 * the state fed is distributed as sum_k t_k(J1) U_k R_k(J2 -> I_c) P_k.  A mixture of L and L + 1 with amplitude ratio
 * delta adds incoherently (the photon is summed over its direction): (U_k^L + delta^2 U_k^(L+1)) / (1 + delta^2).
 * 0 where L does not couple J1 to J2.  Checked against a substate sum (observable_coupling_test).  Spins doubled.
 */
double gamma_deorientation_uk(int two_J1, int two_J2, int L, int k);

/*!
 * Statistical tensors of a state of spin J from its density matrix rho (row M, column M', both ordered J, J-1, ...,
 * -J; (2J+1)^2 values):
 *   t_kq = (2J+1)^(1/2) sum_{M M'} (-1)^(J - M') (J M J -M' | k q) rho(M, M') / tr rho,   t_00 = 1,
 * for k = 0 .. 2J, q = -k .. k, at index k^2 + q + k.  With them the decay of the state into a particle of orbital
 * angular momentum l and channel spin s is distributed as
 *   W(Omega) = sum_kq t_kq R_k (4 pi / (2k+1))^(1/2) Y_kq(Omega)      (angle average 1),
 * R_k = secondary_particle_rk (checked against a substate sum for a general rho, tests/pyazr/
 * secondary_correlation_test.py).  For a diagonal rho only q = 0 remains and t_k0 is the t_k of Brune and deBoer
 * (2020).  An empty result for a zero trace.  two_J doubled.
 */
std::vector<std::complex<double>> statistical_tensors(int two_J, const std::vector<std::complex<double>> &rho);

/// One capture pathway t = {p L b l s} of Seyler and Weller: photon mode p (1 electric, 0 magnetic), multipolarity
/// L, compound spin b, entrance orbital angular momentum l, channel spin s.
struct CapturePathway {
  int l;
  int L;
  int two_b;
  int two_s;
  int p;
};

/// The pair (a_k, b_k) of one pair of capture pathways at Legendre order k.
struct CaptureAyCoefficients {
  double a = 0.0;
  double b = 0.0;
};

/*!
 * a_k and b_k of R. G. Seyler and H. R. Weller, Phys. Rev. C 20 (1979) 453, Eqs. (20) and (21), for pathways t1, t2,
 * projectile spin x, target spin a, residual spin c; b_k carries the (-1)^(s1 - s2) of the light-first channel spin.
 * a_k needs s1 = s2, b_k does not; b_0 = 0.  Both are 0 when the parity bracket of Eq. (15) vanishes, when any of
 * (l1 0 l2 0 | k 0), (L1 1 L2 -1 | k 0), W(L1 b1 L2 b2; c k) or (b_k only) W(x s1 x s2; a 1) is below 1e-12 in
 * magnitude, or (b_k only) when the 9j is below 1e-14.  The 9j is the bare symbol, which Seyler and Weller call
 * X(l s b; l' s' b'; k 1 k), not the [prod (2j+1)]^(1/2)-normalized Fano X, as their worked example on p. 458 shows.
 */
CaptureAyCoefficients capture_ay_coefficients(const CapturePathway &t1, const CapturePathway &t2, int k, int two_x,
                                              int two_a, int two_c);

/// The rank-2 coefficients (c_k, d_k, e_k) of one pair of capture pathways at Legendre order k.
struct CaptureTensorCoefficients {
  double c = 0.0;
  double d = 0.0;
  double e = 0.0;
};

/*!
 * c_k, d_k and e_k of Seyler and Weller, Phys. Rev. C 20 (1979) 453, Eqs. (22)-(25): the coefficients of P_k t_20,
 * P_k^1 Re t_21 and P_k^2 Re t_22 in their Eq. (11), so that the tensor analysing powers of capture (Madison
 * convention, their Eq. (5)) are
 *   T_20 = sum c_k P_k / sum a_k P_k,   T_21 = sum d_k P_k^1 / (2 sum a_k P_k),   T_22 = sum e_k P_k^2 / (2 sum a_k P_k),
 * each term times Re(T1 T2*), with P_k^M without the Condon-Shortley phase.  F(k, k_l) of Eq. (22) is summed over
 * k_l = k - 2, k, k + 2; X(l s b; l' s' b'; k_l 2 k) is the bare 9-j as in b_k, and the product carries the
 * (-1)^(s1 - s2) of the light-first channel spin as b_k does.  All zero for a projectile of spin below 1 (W(x s x s';
 * a 2) vanishes), when the parity bracket of Eq. (15) vanishes, and for d_k below k = 1 and e_k below k = 2.
 * Checked against the trace of the m-scheme amplitude (physics/tests/capture_spin_test.cpp).
 */
CaptureTensorCoefficients capture_tensor_coefficients(const CapturePathway &t1, const CapturePathway &t2, int k,
                                                      int two_x, int two_a, int two_c);

}  // namespace physics
}  // namespace azure2

#endif
