// The parameters of kind `thickness_spread` (SampleSpreads.h, docs/upgrade/parameter_kinds.md): the set-up (one per
// sample target with a fitted areal_density_spread), their slots in the vector, the hand-over of the vector's values
// to the segments, the labels and the index map.  The transform reads the value as a parameter of the segment's tree
// (src/ModelPass.cpp) and the gradient collects its cotangent there (src/AZUREGrad.cpp, AddParamCotangents).
#include "SampleSpreads.h"

#include <algorithm>
#include <sstream>

#include "AZUREParams.h"
#include "Config.h"
#include "Segment.h"
#include "WorkingCopy.h"

// ---------------------------------------------------------------- the set-up
int WorkingCopy::SetUpSampleSpreads(const Config &configure, const azure2::experiment::DataSpecs &specs) {
  DataSet &d = Draft();
  d.sampleSpreadParams_.clear();
  for (const azure2::experiment::SampleSpreadSpec &spec : specs.sampleSpreads) {
    SampleSpreadParam a;
    a.target = spec.target;
    a.name = azure2::experiment::SampleSpreadSpec::Name(spec.target);
    a.uniform = spec.uniform;
    a.relative = spec.relative;
    a.start = spec.start;
    a.vary = spec.vary;
    a.sigma = spec.priorWidth;
    a.centre = spec.centre.Or(spec.start);
    a.highest = spec.highest;
    for (const auto &item : specs.datasets.items)
      for (int s = 1; s <= d.NumSegments(); s++)
        if (item.spec.active && item.spec.sampleSpread == spec.target && d.GetSegment(s)->GetSegmentKey() == item.spec.key)
          a.segments.push_back(s);
    if (a.segments.empty()) {
      configure.Note("Note: the spread of the areal density of sample '" + spec.target +
                     "' is read by no data set of the run; it has no parameter.");
      continue;
    }
    d.sampleSpreadParams_.push_back(a);
    const int k = (int)d.sampleSpreadParams_.size();
    std::ostringstream members;
    for (int s : a.segments) {
      Segment &segment = *d.GetSegment(s);
      if (!segment.IsTransmission() || !segment.GetReaction().thicknessSpread.fitted) {
        configure.outStream << "ERROR: segment #" << segment.GetSegmentKey() << ": the fitted spread of sample '" << spec.target
                            << "' needs a transmission whose transform reads it." << std::endl;
        return -1;
      }
      segment.SetSampleSpread(k);
      State(segment).spread = a.start;
      members << " #" << segment.GetSegmentKey();
    }
    configure.Note("Note: sample '" + spec.target + "': the transmissions of data sets" + members.str() + " are averaged over a " +
                   (a.uniform ? "uniform distribution of the areal density, half-width " : "Gaussian distribution of the areal density, rms ") +
                   a.name + " (" + (a.vary ? "free" : "fixed") + (a.relative ? ", a fraction of the areal density" : ", atoms/b") + ").");
  }
  return 0;
}

void AddSampleSpreadParams(const WorkingCopy &data, AZUREParams &params) {
  ROOT::Minuit2::MnUserParameters &p = params.GetMinuitParams();
  for (int k = 1; k <= data.Data().NumSampleSpreadParams(); k++) {
    const SampleSpreadParam &a = data.Data().GetSampleSpreadParam(k);
    const Segment &first = *data.Data().GetSegment(a.segments.front());
    const double w = data.State(first).spread;
    params.Add(a.name, w, a.sigma > 0.0 ? 0.1 * a.sigma : 0.01 * a.start,
               ParameterRecord::OfSegment(ParamKind::ThicknessSpread, a.segments.front(), first.GetSegmentKey()));
    // the validity of the shape (ThicknessSpread.h): 0 <= rms <= n/3, 0 <= half-width <= n
    p.SetLimits(a.name, 0.0, a.highest);
    if (!a.vary) p.Fix(a.name);
  }
}

// ---------------------------------------------------------------- the hand-over
void WorkingCopy::FillSampleSpreadsFromParams(const vector_r &p) {
  const int offset = Data().SampleSpreadParamOffset();
  for (int k = 1; k <= Data().NumSampleSpreadParams() && offset >= 0; k++) {
    const int idx = offset + k - 1;
    if (idx >= (int)p.size()) return;  // a vector without the block
    for (int s : Data().GetSampleSpreadParam(k).segments) State(*Data().GetSegment(s)).spread = std::max(0.0, p[idx]);
  }
}

// ---------------------------------------------------------------- labels, the index map, the prior
std::string SampleSpreadLabel(const DataSet &data, int k) {
  const SampleSpreadParam &a = data.GetSampleSpreadParam(k);
  return std::string(a.uniform ? "half-width of the uniform" : "rms of the Gaussian") + " distribution of the areal density (" +
         (a.relative ? "fraction of it" : "atoms/barn") + ") " + a.name + " (" + std::to_string(a.segments.size()) +
         " transmission data set" + (a.segments.size() == 1 ? "" : "s") + ")";
}

void AppendSampleSpreadParams(ParamIndexMap &map, const WorkingCopy *data) {
  if (!data) return;
  for (int k = 1; k <= data->Data().NumSampleSpreadParams(); k++)
    map.AppendThicknessSpread(k, data->Data().GetSampleSpreadParam(k).segments.front());
}

bool AnySampleSpreadPrior(const DataSet &data) {
  for (int k = 1; k <= data.NumSampleSpreadParams(); k++) {
    const SampleSpreadParam &a = data.GetSampleSpreadParam(k);
    if (a.vary && a.sigma > 0.0) return true;
  }
  return false;
}
