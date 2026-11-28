#ifndef AZURE2_EFFECTIVEVARIANCE_H
#define AZURE2_EFFECTIVEVARIANCE_H

#include <string>
#include <vector>

#include "Constants.h"

class CompoundSystem;
class Config;
class DataSet;
class LevelInputs;
class LevelState;
class WorkingCopy;

/*!
 * The x errors of the data (an energy uncertainty sigma_E per point; docs/source/user_guide/x_errors.rst): the
 * objective divides each residual of such a data set by sqrt(dy^2 + W_i), W_i the variance of the prediction (in the
 * datum's units, frame and normalisation) over a Gaussian of width sigma_E in the point's energy, by the three-point
 * rule of inference/EffectiveVariance.h.  W_i is held in the working copy's segment state (SegmentState::xVariance)
 * and is FROZEN: it changes only here, never inside an evaluation, so the gradient of a fit pass is the gradient of a
 * chi^2 with fixed errors.  RunFitter repeats the minimisation with W refreshed at its end point (Fitters.cpp), the
 * calculation refreshes once at its parameters, the sampler once at its start.
 *
 * A refresh evaluates the model three times on a copy of the working copy: at the parameters, and with every point of
 * the x-error data sets moved to E_lab(E -+ sqrt(3) sigma_E) (SegmentState::energyProbe, the energy-shift path:
 * Segment::UpdatePointEnergyWithShift, a folded point's kernel on the nodes its mesh planned with the probe's reach).
 * The copy is discarded; the caller's working copy gets W and the vector it was taken at.
 */
struct XVarianceRefresh {
  int dataSets = 0;          ///< data sets with x errors
  int points = 0;            ///< their points
  int coarse = 0;            ///< points whose StructureRatio exceeds kCoarseRatio (W_ENERGY_ERROR_COARSE)
  double largestRatio = 0.0; ///< the largest StructureRatio
  std::string firstCoarse;   ///< where the first coarse point is (data set and energy), for the warning
  double largestContribution = 0.0;  ///< the largest sqrt(W_i)/dy_i
};

/// Does any data set of `data` carry x errors?
bool HasXErrors(const DataSet &data);

/// Were the frozen W of every x-error data set of `data` taken at `p` (true without x errors)?
bool XVariancesAt(const WorkingCopy &data, const vector_r &p);

/// W of every point of the x-error data sets of `data` at the full parameter vector `p` (fit basis, Minuit order),
/// written into `data`'s segment states.  `state` and `inputs` are the caller's levels (copied, not written).
XVarianceRefresh RefreshXVariances(WorkingCopy &data, const CompoundSystem *compound, const LevelState &state,
                                   const LevelInputs &inputs, const Config &config, const vector_r &p);

/// The run's lines on a refresh: the coarse points (the named warning W_ENERGY_ERROR_COARSE, once per run and data set
/// set), nothing when there are none.
void ReportXVarianceRefresh(const XVarianceRefresh &r, const Config &config);

#endif
