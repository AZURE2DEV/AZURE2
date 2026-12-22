#ifndef AZURE2_EXPERIMENT_THICKNESSSPREAD_H
#define AZURE2_EXPERIMENT_THICKNESSSPREAD_H

/**
 * The distribution of a neutron sample's areal density over the beam spot, and the transmission averaged over it
 * (the field areal_density_spread of a target of kind sample; docs/upgrade/energy_grid.md section 15).
 *
 * Every neutron crosses one areal density n', so at one energy the measured transmission is
 *   <T> = int p(n') exp(-n' s) dn',
 * s (b) the Doppler-broadened, abundance-weighted total cross section there and p the distribution of n' (atoms/b)
 * around the sample's areal density n.  The average is local in energy: it is the function the transform applies at
 * each of its rows, after the Doppler maps and before the resolution kernel.
 *
 *   Gaussian, rms d, truncated at n' >= 0 and renormalised:
 *     <T> = exp(-n s + (d s)^2 / 2) Phi(z) / Phi(a),   a = n / d,  z = a - d s,  Phi the normal cumulative.
 *     n and d are the parameters of the untruncated Gaussian.  While d s << n / d this is exp(-n s + (d s)^2 / 2) to
 *     1 - Phi(z); the untruncated form alone grows without bound once d^2 s > n (the tail at negative thickness).
 *   Uniform on n - h .. n + h (h <= n; rms h / sqrt 3):
 *     <T> = exp(-n s) sinh(h s) / (h s).
 */
namespace azure2 {
namespace experiment {

struct ThicknessSpread {
  enum class Shape { None, Gaussian, Uniform };
  Shape shape = Shape::None;
  double value = 0.0;     ///< the rms d (Gaussian) or the half-width h (Uniform): atoms/b, or a fraction of n
  bool relative = false;  ///< `value` is a fraction of the areal density in use (written in per cent)
  /// The width is a parameter of the tree (ParamRef::Kind::ThicknessSpread: the field written with `fit` or a prior);
  /// `value` is then its start, and the transform reads the parameter (TransformSpec::spreadWidth).
  bool fitted = false;
  /// Whether the transform averages at all: a value of 0 is no spread (the plain exp(-n s), bit for bit).
  bool Active() const { return shape != Shape::None && value != 0.0; }
  /// The rms or half-width (atoms/b) at areal density n (atoms/b).
  double Width(double n) const { return relative ? value * n : value; }
};

/// The largest rms of a Gaussian spread over the areal density that is accepted (the validator's limit): beyond it
/// the part cut off at n' = 0 is no longer small (1.3e-3 of the area at 1/3, the mean 1.5e-3 n above n).
constexpr double kMaxGaussianSpread = 1.0 / 3.0;

namespace node {
/**
 * <T> of an active spread at areal density n (atoms/b) and cross section s (b), and its partial derivatives:
 * dTds, dTdn (the total derivative with respect to n: a relative width moves with n) and dTdw, with respect to
 * ThicknessSpread::value (the width in atoms/b, or the fraction).  NaN for a uniform distribution wider than n
 * (part of it at negative thickness), for n <= 0 and for a width < 0.
 */
double SpreadTransmission(const ThicknessSpread &spread, double n, double s, double *dTds = nullptr, double *dTdn = nullptr,
                          double *dTdw = nullptr);
}  // namespace node

}  // namespace experiment
}  // namespace azure2

#endif
