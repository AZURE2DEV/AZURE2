// The x errors of the data: the frozen effective variances of the points and their refresh (EffectiveVariance.h).
#include "EffectiveVariance.h"

#include <cmath>
#include <limits>
#include <memory>
#include <sstream>

#include "AZURECalc.h"
#include "CompoundSystem.h"
#include "Config.h"
#include "DataSet.h"
#include "LevelState.h"
#include "ModelPass.h"
#include "Segment.h"
#include "WorkingCopy.h"
#include "azure2/experiment/Diagnostics.h"
#include "azure2/experiment/Frames.h"
#include "azure2/experiment/XErrors.h"
#include "azure2/inference/EffectiveVariance.h"

void Segment::SetXErrorProbes(const azure2::experiment::MeasurementRows &rowsRead) {
  const azure2::experiment::MeasurementRows *rows = &rowsRead;
  // The outer nodes of the effective variance (EffectiveVariance.h), E +- sqrt3 sigma_E in the energy column's frame,
  // as lab-energy offsets of each point: for an E_cm column the node is taken to the lab by the map of the rows.
  xProbeLow_.assign(this->NumPoints(), 0.0);
  xProbeHigh_.assign(this->NumPoints(), 0.0);
  azure2::experiment::Partition entrance;
  entrance.m1 = columns_.lightMass;
  entrance.m2 = columns_.heavyMass;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (int i = 0; i < this->NumPoints(); i++) {
    const double eLab = rows->energy[i], d = azure2::inference::kNodeFactor * rows->energyError[i];
    if (columns_.energyCM) {
      const double eCM = azure2::experiment::BeamToCM(entrance, eLab, nan, nan, columns_.relativistic).eCM;
      xProbeLow_[i] = azure2::experiment::BeamLabFromCM(entrance, eCM - d, columns_.relativistic) - eLab;
      xProbeHigh_[i] = azure2::experiment::BeamLabFromCM(entrance, eCM + d, columns_.relativistic) - eLab;
    } else {
      xProbeLow_[i] = -d;
      xProbeHigh_[i] = d;
    }
  }
}

bool HasXErrors(const DataSet &data) {
  for (const Segment &s : data.GetSegments())
    if (s.HasXError()) return true;
  return false;
}

bool XVariancesAt(const WorkingCopy &data, const vector_r &p) {
  for (const Segment &s : data.Data().GetSegments())
    if (s.HasXError() && data.State(s).xVarianceAt != p) return false;
  return true;
}

XVarianceRefresh RefreshXVariances(WorkingCopy &data, const CompoundSystem *compound, const LevelState &state,
                                   const LevelInputs &inputs, const Config &config, const vector_r &p) {
  using namespace azure2::inference;
  XVarianceRefresh r;
  std::vector<const Segment *> segments;
  for (const Segment &s : data.Data().GetSegments())
    if (s.HasXError()) segments.push_back(&s);
  if (segments.empty()) return r;
  // The model on a copy: the caller's working copy is not moved, and its frozen W stay in force until written below.
  std::unique_ptr<WorkingCopy> copy(data.Clone());
  LevelState levels = state;
  FitterStates states;
  azure2::Results results;
  AZURECalc calc(copy.get(), results, compound, levels, inputs, states, config);
  // f[k][s][i]: the prediction of point i of x-error data set s in the datum's frame and normalisation (f/J/n), at the
  // node k = 0 (E), 1 (E - sqrt3 sigma), 2 (E + sqrt3 sigma).
  std::vector<std::vector<double>> f[3];
  auto collect = [&](int k) {
    calc.Chi2On(levels, copy.get(), results, p);
    f[k].assign(segments.size(), {});
    for (std::size_t s = 0; s < segments.size(); s++) {
      const Segment &seg = *segments[s];
      const double norm = copy->State(seg).norm;
      for (int i = 0; i < seg.NumPoints(); i++) {
        const double m = azure2::ModelInDataFrame(*copy, seg, i, seg.GetPoints(*copy)[i].GetModelValue(results));
        f[k][s].push_back(norm != 0.0 ? m / norm : 0.0);
      }
    }
  };
  collect(0);
  for (int side : {-1, 1}) {
    for (const Segment *seg : segments) copy->State(*seg).energyProbe = side;
    copy->MoveSegmentsToShift(segments, compound, config);
    collect(side < 0 ? 1 : 2);
  }
  r.dataSets = (int)segments.size();
  for (std::size_t s = 0; s < segments.size(); s++) {
    const Segment &seg = *segments[s];
    std::vector<double> w(seg.NumPoints(), 0.0);
    bool coarseHere = false;
    for (int i = 0; i < seg.NumPoints(); i++) {
      const double c = f[0][s][i], lo = f[1][s][i], hi = f[2][s][i];
      const double v = ThreePointVariance(c, lo, hi);
      // A point whose model failed (NaN) keeps W = 0: its residual is NaN already and the run says so there.
      w[i] = std::isfinite(v) ? v : 0.0;
      r.points++;
      const double ratio = StructureRatio(c, lo, hi);
      if (std::isfinite(ratio) && ratio > r.largestRatio) r.largestRatio = ratio;
      if (seg.LabError(i) > 0.0) r.largestContribution = std::fmax(r.largestContribution, std::sqrt(w[i]) / seg.LabError(i));
      if (ratio > kCoarseRatio) {
        r.coarse++;
        if (!coarseHere && r.firstCoarse.empty()) {
          std::ostringstream where;
          where.precision(6);
          where << "data set #" << seg.GetSegmentKey() << " (" << seg.GetDataFile() << ") at E_lab = "
                << seg.GetPoints(data)[i].GetOriginalEnergy() << " MeV";
          r.firstCoarse = where.str();
        }
        coarseHere = true;
      }
    }
    data.State(seg).xVariance = std::move(w);
    data.State(seg).xVarianceAt = p;
  }
  return r;
}

void ReportXVarianceRefresh(const XVarianceRefresh &r, const Config &config) {
  if (r.coarse == 0 || !config.FirstTime("x errors coarse")) return;
  config.outStream << azure2::experiment::EnergyErrorCoarse(r.firstCoarse, r.coarse, r.largestRatio).ToText()
                   << std::endl;
}
