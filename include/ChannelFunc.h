#ifndef CHANNELFUNC_H
#define CHANNELFUNC_H

#include <memory>

class PPair;
class CoulFunc;
class ShftFunc;

/*!
 * Shift function, penetrability and dS/dE of a particle channel at a channel
 * energy e (MeV, measured from the pair's threshold, sepE + exE), continuous
 * through threshold.  Every place that evaluates them at a level energy, or at
 * any energy that may sit at or near threshold, goes through here, so the
 * threshold handling is written once:
 *
 *   e < 0             S from the Whittaker function (ShftFunc), P = 0
 *   e = 0             S = S_l(0), the exact zero-energy limit, P = 0
 *   e > 0, eta > 100  "Coulomb threshold": P < exp(-2 pi 100) ~ 1e-273 is zero
 *                     in double precision and the Coulomb-wave routines fail
 *                     (NaN, garbage or seconds per call), so P = 0 and
 *                     S = 2 S(0) - S(-e), exact to O(e^2)
 *   otherwise         the Coulomb functions (CoulFunc)
 *
 * dS/dE is a central difference (gsl_deriv_central) of the branch the stencil
 * lies in, started from DerivativeStep(e): a quarter of the distance to
 * threshold, at most 1 keV and at least 1 eV.  (It was always 1 eV, where the
 * difference is round-off dominated: the Coulomb and Whittaker functions are
 * good to ~1e-12, which left dS/dE uncertain at ~1e-5 relative -- different
 * with and without FMA, or from one libm to the next -- and the Brune
 * transformation of a level near its limit, 1 - sum Gamma dS/dE / 2P ~ 1e-3,
 * amplifies that to 1e-3 in chi2.  GSL shrinks the step further where the
 * truncation error calls for it.)  A stencil that crosses threshold differences the
 * continuous S above instead of calling a routine outside its domain (the
 * Coulomb functions at e <= 0, or ShftFunc, which takes |E - threshold| and so
 * mirrored the probe above threshold back below it: dS/dE came out 0 for a level
 * exactly at threshold).
 *
 * Neutral pairs never reach the Coulomb-threshold branch.  The radius is the
 * channel's (AChannel::GetRadius), given at construction.
 */
class ChannelFunc {
 public:
  /// \p radius: the channel's radius a_c in fm (AChannel::GetRadius).
  ChannelFunc(const PPair *pair, double radius);
  ~ChannelFunc();

  /// e > 0 and a charged pair with Sommerfeld parameter eta above kEtaClosed.
  static bool IsCoulombThreshold(const PPair *pair, double e);
  /// Closed to double precision: e <= 0, or a Coulomb threshold.  P = 0 there.
  bool IsClosed(double e) const;

  /// The functions below are of a channel (l, two_j), two_j the key PPair::SpinOrbitTwoJ makes from its J.
  /// Shift function S_l(e), continuous through threshold.  For a wave with interior terms (InteriorTermsRow.h) this
  /// and Penetrability are what the levels read: Re and Im of the element the level matrix holds, L_b/D + B_bg.
  double Shift(int l, int two_j, double e);
  /// The shift function without the interior terms (dressed by the real background alone): what a channel row is
  /// made from before Delta R is folded into it.  Equal to Shift for a wave without terms.
  double RealShift(int l, int two_j, double e);
  /// Penetrability P_l(e); 0 wherever IsClosed(e).
  double Penetrability(int l, int two_j, double e);
  /// dS_l/dE at e (MeV^-1).
  double ShiftDerivative(int l, int two_j, double e);

  /// Sommerfeld parameter above which a positive-energy channel counts as closed.
  static constexpr double kEtaClosed = 100.0;
  /// Smallest starting step of the dS/dE central difference (MeV), and the
  /// step of one that crosses threshold.
  static constexpr double kStep = 1.0e-6;
  /// Largest starting step of the dS/dE central difference (MeV).
  static constexpr double kMaxStep = 1.0e-3;
  /// Starting step of the dS/dE central difference at e: |e|/4 within
  /// [kStep, kMaxStep], so the stencil stays on its side of threshold.
  static double DerivativeStep(double e);

 private:
  CoulFunc &coul();
  ShftFunc &shft();

  const PPair *pair_;
  double threshold_;
  double radius_;
  std::unique_ptr<CoulFunc> coul_;
  std::unique_ptr<ShftFunc> shft_;
};

#endif
