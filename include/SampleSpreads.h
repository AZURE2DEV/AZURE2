// The width of the distribution of a neutron sample's areal density as a fit parameter: the parameter kind
// `thickness_spread` (ParamKind::ThicknessSpread, docs/upgrade/parameter_kinds.md; the physics in
// docs/upgrade/energy_grid.md sections 15 and 17).  One parameter per sample target whose field areal_density_spread is
// written with `fit` or a prior, shared by the transmission data sets on the sample: the rms d of the Gaussian or the
// half-width h of the uniform distribution of n' that each of their transforms averages exp(-n' s) over
// (azure2/experiment/ThicknessSpread.h), in atoms/b, or as a fraction of the areal density in use where the field is
// written in per cent.  The value reaches the transform as a parameter of the segment's tree
// (experiment::ParamRef::Kind::ThicknessSpread, SegmentState::spread) and its derivative comes back through the tree's
// backward pass, as the sample thickness's.
#ifndef SAMPLESPREADS_H
#define SAMPLESPREADS_H

#include <string>
#include <vector>

#include "InferenceTypes.h"

class AZUREParams;
class DataSet;
class WorkingCopy;

/// One thickness-spread parameter: the sample's settings and the data sets (segments) whose transforms read it.
struct SampleSpreadParam {
  std::string target;        ///< the sample target
  std::string name;          ///< the parameter's name, <target>.areal_density_spread (given by the spec's producer)
  bool uniform = false;      ///< the half-width of a uniform distribution (else the rms of a Gaussian)
  bool relative = false;     ///< a fraction of the areal density in use (else atoms/b)
  double start = 0.0;
  bool vary = false;
  double sigma = 0.0;        ///< prior width (the value's unit), 0 = none
  double centre = 0.0;       ///< prior centre: as written, else the start
  double highest = 0.0;      ///< the upper limit (the lower is 0): 1/3 of n (Gaussian) or n (uniform), n as written
  bool priorReplaced = false;  ///< the prior covariance holds its prior (Objective, ReplacedPriors)
  std::vector<int> segments;   ///< the segments (1-based positions) on the sample
};

/// The thickness-spread parameters' slots of the vector (WorkingCopy::FillMnParams), after every other kind: the
/// working copy's present values, limits 0 and SampleSpreadParam::highest.
void AddSampleSpreadParams(const WorkingCopy &data, AZUREParams &params);
/// The covariance files' label of thickness-spread parameter k (ParameterLabel.cpp).
std::string SampleSpreadLabel(const DataSet &data, int k);
/// The thickness-spread block of the index map, appended to it (the vector's last block).  Analytic: d/dw of the
/// transform (the tree's backward pass, AddParamCotangents), GradAccum::AddThicknessSpread.
void AppendSampleSpreadParams(ParamIndexMap &map, const WorkingCopy *data);
/// Whether any thickness-spread parameter is free with a prior (chiSquared.out writes its total then).
bool AnySampleSpreadPrior(const DataSet &data);

#endif
