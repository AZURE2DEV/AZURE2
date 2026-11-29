#ifndef AZURE2_EXPERIMENT_XERRORS_H
#define AZURE2_EXPERIMENT_XERRORS_H

// The x errors of a data set's rows (the field energy_error of a dataset record; docs/source/user_guide/x_errors.rst):
// an uncertainty sigma_E of each point's energy, point to point and uncorrelated, in the frame of the data set's
// energy column (lab or c.m.).  Here only what the rows say: sigma_E of a row in MeV; the engine turns it into the
// effective variance of the point (inference/EffectiveVariance.h, src/EffectiveVariance.cpp).  The same record could
// later carry an angle uncertainty (an angle_error field, a theta column's sigma) through the same rule.

#include <string>
#include <vector>

#include "azure2/experiment/SetupSpecs.h"

namespace azure2 {
namespace experiment {

struct Diagnostic;

/*!
 * sigma_E of one row in MeV, in the frame of the energy column: the column's value times its unit (the column is
 * `rawExtra[spec.extraColumn]`, a column after the fourth, as written), the constant, or the fraction times
 * `energyMeV` (the row's energy in MeV in the column's frame).  NaN when the row has no such column.
 */
double RowXError(const XErrorSpec &spec, double energyMeV, const std::vector<double> &rawExtra);

/// Why a row's sigma_E is refused ("" when it is accepted): not a number, infinite, or negative.
std::string XErrorRefusal(double sigma);

/// The warning W_ENERGY_ERROR_COARSE: `count` points (the first at `where`) whose sigma_E is not small against the
/// local structure of the prediction (largest ratio max|f(E +- sqrt3 sigma) - f(E)| / |f(E)| = `ratio`).
Diagnostic EnergyErrorCoarse(const std::string &where, int count, double ratio);

}  // namespace experiment
}  // namespace azure2

#endif
