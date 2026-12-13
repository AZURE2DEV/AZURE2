// The parameters of kind `angle_shift` (AngleScales.h, docs/upgrade/parameter_kinds.md): the set-up of the groups
// (one per angle_scale record that a loaded data set names), their slots in the vector, the value a segment takes, the
// offset of a row's angle, the labels and the index map.  The one engine file an angle offset passes through; the
// hand-over (HandOver.cpp) and the re-conversion of the rows (ShiftFrames.cpp) call it.
#include "AngleScales.h"

#include <cmath>
#include <sstream>

#include "AZUREParams.h"
#include "Config.h"
#include "PPair.h"
#include "Segment.h"
#include "WorkingCopy.h"
#include "azure2/experiment/AngleOffset.h"

// ---------------------------------------------------------------- the groups
int WorkingCopy::SetUpAngleScales(const Config &configure, const azure2::experiment::DataSpecs &specs) {
  DataSet &d = Draft();
  d.angleScaleParams_.clear();
  for (const azure2::experiment::AngleScaleSpec &spec : specs.angleScales) {
    AngleScaleParam a;
    a.record = spec.name;
    a.cm = spec.cm;
    a.start = spec.offset;
    a.vary = spec.vary;
    a.sigma = spec.priorWidth;
    a.centre = spec.centre.Or(0.0);
    for (int s = 1; s <= d.NumSegments(); s++)
      if (d.GetSegment(s)->GetAngleScaleName() == spec.name) a.segments.push_back(s);
    if (a.segments.empty()) {
      configure.Note("Note: angle_scale '" + spec.name + "' is named by no data set of the run; it has no parameter.");
      continue;
    }
    d.angleScaleParams_.push_back(a);
    const int k = (int)d.angleScaleParams_.size();
    std::ostringstream members;
    for (int s : a.segments) {
      d.GetSegment(s)->SetAngleScale(k);
      members << " #" << d.GetSegment(s)->GetSegmentKey();
    }
    configure.Note("Note: angle_scale '" + spec.name + "': data sets" + members.str() + " share one offset of the " +
                   (a.cm ? "c.m." : "lab") + " angle (" + (a.vary ? "free" : "fixed") + ").");
  }
  // A data set that names a record the specs do not hold is the build's error; one left here is a bug.
  for (int s = 1; s <= d.NumSegments(); s++)
    if (!d.GetSegment(s)->GetAngleScaleName().empty() && !d.GetSegment(s)->HasAngleScale()) {
      configure.outStream << "ERROR: segment #" << d.GetSegment(s)->GetSegmentKey() << " names angle_scale '"
                          << d.GetSegment(s)->GetAngleScaleName() << "', which the project does not hold." << std::endl;
      return -1;
    }
  return 0;
}

void AddAngleScaleParams(const WorkingCopy &data, AZUREParams &params) {
  ROOT::Minuit2::MnUserParameters &p = params.GetMinuitParams();
  for (int k = 1; k <= data.Data().NumAngleScaleParams(); k++) {
    const AngleScaleParam &a = data.Data().GetAngleScaleParam(k);
    params.Add(a.Name(), a.start, a.sigma > 0.0 ? 0.1 * a.sigma : 0.01,
               ParameterRecord::AngleScale(a.record, a.cm ? "cm" : "lab"));
    if (!a.vary) p.Fix(a.Name());
  }
}

// ---------------------------------------------------------------- the hand-over and the rows
double AngleOffsetFromParams(const WorkingCopy &data, const Segment &segment, const vector_r &p) {
  const int k = segment.GetAngleScale();
  if (k <= 0) return 0.0;
  const int offset = data.Data().AngleScaleParamOffset(), idx = offset + k - 1;
  return (offset >= 0 && idx < (int)p.size()) ? p[idx] : data.Data().GetAngleScaleParam(k).start;
}

double Segment::LabAngleOffsetOf(const WorkingCopy &data, int t, const PPair *entrancePair, const PPair *exitPair) const {
  if (!HasAngleScale() || data.Data().GetAngleScaleParam(angleScale_).cm) return 0.0;
  return azure2::experiment::AngleIsLab(TermFrameRule(t, entrancePair, exitPair)) ? data.State(*this).angleOffset : 0.0;
}

bool Segment::OffsetRowAngle(WorkingCopy &data, int t, int i, const PPair *entrancePair, const PPair *exitPair,
                             std::string &why) const {
  if (!HasAngleScale()) return true;
  SegmentState &state = data.State(*this);
  const double d = state.angleOffset;
  if (d == 0.0) return true;
  const azure2::experiment::FrameRule rule = TermFrameRule(t, entrancePair, exitPair);
  const bool cm = data.Data().GetAngleScaleParam(angleScale_).cm;
  if (!cm && azure2::experiment::AngleIsLab(rule)) return true;  // ConvertRowToCM converted the row at theta_lab + d
  TermState &u = state.terms[t];
  azure2::experiment::FrameRow &row = u.frame.rows[i];
  Unit &point = data.UnitAt(u.first + i);
  double angle = row.thetaCM + d;
  if (!cm && !azure2::experiment::OffsetCMAngleInLab(rule, point.GetLabEnergy(), row.thetaCM, d, angle, why))
    return false;
  if (!(angle >= 0.0 && angle <= 180.0)) {
    std::ostringstream w;
    w << "the c.m. angle " << row.thetaCM << " deg offset by " << d << " deg leaves [0, 180] deg";
    why = w.str();
    return false;
  }
  row.thetaCM = angle;
  point.SetFrame(row);
  return true;
}

// ---------------------------------------------------------------- labels, the index map, the prior
std::string AngleScaleLabel(const DataSet &data, int k) {
  const AngleScaleParam &a = data.GetAngleScaleParam(k);
  return "angle offset (deg) " + a.Name() + " (" + (a.cm ? "c.m." : "lab") + " angle of " +
         std::to_string(a.segments.size()) + " data set" + (a.segments.size() == 1 ? "" : "s") + ")";
}

void AppendAngleScaleParams(ParamIndexMap &map, const WorkingCopy *data) {
  if (!data) return;
  for (int k = 1; k <= data->Data().NumAngleScaleParams(); k++) map.AppendAngleScale(k);
}

bool AnyAngleScalePrior(const DataSet &data) {
  for (int k = 1; k <= data.NumAngleScaleParams(); k++) {
    const AngleScaleParam &a = data.GetAngleScaleParam(k);
    if (a.vary && a.sigma > 0.0) return true;
  }
  return false;
}
