// The offset of the detection angle of data sets: the parameter kind `angle_shift` (ParamKind::AngleShift,
// docs/upgrade/parameter_kinds.md), one parameter per angle_scale record that a loaded data set names, shared by every
// data set that names it.  The offset d (deg) moves the lab angle of the detected particle (frame lab) or the c.m. angle
// (frame cm) of every row of those data sets; the rows are re-converted where an energy shift re-converts them
// (Segment::UpdatePointEnergyWithShift), at the row's shifted lab energy (azure2/experiment/AngleOffset.h).  The rows a
// data set uses (angle_window) are chosen once, at set-up, on the angles as given.
#ifndef ANGLESCALES_H
#define ANGLESCALES_H

#include <string>
#include <vector>

#include "Constants.h"
#include "InferenceTypes.h"

class AZUREParams;
class DataSet;
class Segment;
class WorkingCopy;

/// One angle-offset parameter: the record's settings and the data sets (segments) that take it.
struct AngleScaleParam {
  std::string record;        ///< the angle_scale record
  bool cm = false;           ///< frame cm (else lab)
  double start = 0.0;        ///< deg
  bool vary = false;
  double sigma = 0.0;        ///< prior width (deg), 0 = none
  double centre = 0.0;       ///< prior centre (deg): as written, else 0
  bool priorReplaced = false;  ///< the prior covariance holds its prior (Objective, ReplacedPriors)
  std::vector<int> segments;   ///< the segments (1-based positions) that name it
  /// The parameter's name, <record>.offset.
  std::string Name() const { return record + ".offset"; }
};

/// The angle-offset parameters' slots of the vector (WorkingCopy::FillMnParams), after every other kind.
void AddAngleScaleParams(const WorkingCopy &data, AZUREParams &params);
/// The offset (deg) segment `segment` takes from the vector p (its parameter's start where p has no angle block).
double AngleOffsetFromParams(const WorkingCopy &data, const Segment &segment, const vector_r &p);
/// The covariance files' label of angle-offset parameter k (ParameterLabel.cpp).
std::string AngleScaleLabel(const DataSet &data, int k);
/// The angle-offset block of the index map, appended to it (the vector's last block); no analytic derivative: the
/// parameters are differenced on the whole chi^2, as a density.
void AppendAngleScaleParams(ParamIndexMap &map, const WorkingCopy *data);
/// Whether any angle-offset parameter is free with a prior (chiSquared.out writes its total then).
bool AnyAngleScalePrior(const DataSet &data);

#endif
