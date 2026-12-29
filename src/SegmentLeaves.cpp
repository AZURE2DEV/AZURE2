// The leaves of a segment (Segment.h): the terms after its own of a SUM, RATIO, sample, total capture or yield.
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>

#include "Segment.h"
#include "TermSettings.h"
#include "WorkingCopy.h"

int Segment::AddLeaf(WorkingCopy &data, int entranceKey, int exitKey, std::optional<double> fixedAngle, double scaling,
                      int key) {
  Leaf leaf;
  leaf.key = key;
  leaf.entranceKey = entranceKey;
  leaf.exitKey = exitKey;
  leaf.fixedAngle = fixedAngle;
  leaf.scaling = scaling;
  // the leaf's points: copies of the segment's, a new range at the end of the working copy's units
  SegmentState &state = data.State(*this);
  TermState term;
  term.first = data.NumUnits();
  const int ownFirst = state.terms[0].first;
  for (int i = 0; i < NumPoints(); i++) {
    if (data.UnitAt(ownFirst + i).NumSubPoints())
      throw std::logic_error("Segment::AddLeaf: a leaf is added after the sub-points of its segment");
    data.AppendUnit(Unit(data.UnitAt(ownFirst + i)));
  }
  term.frame = state.terms[0].frame;
  leaf.fixed.loadFrame = own_.loadFrame;
  for (int i = 0; i < NumPoints(); i++) {
    Unit &point = data.UnitAt(term.first + i);
    if (fixedAngle) {
      point.SetCMAngle(*fixedAngle);
      point.SetLabAngle(*fixedAngle);
      term.frame.rows[i].thetaCM = *fixedAngle;
    }
  }
  state.terms.push_back(std::move(term));
  leaves_.push_back(std::move(leaf));
  const int t = (int)leaves_.size();
  SetLeafSettings(data, t);
  return t;
}

void Segment::MakeYieldTotalLeaf(WorkingCopy &data, int t) {
  leaves_[t - 1].yieldTotal = true;
  SetLeafSettings(data, t);
}

void Segment::SetLeafSettings(WorkingCopy &data, int t) {
  // The segment's settings as they stand when the leaf is made, with the leaf's pairs and role.
  auto settings = std::make_shared<TermSettings>(*own_.settings);
  settings->entranceKey = leaves_[t - 1].entranceKey;
  settings->exitKey = leaves_[t - 1].exitKey;
  settings->total = IsTermTotal(t);
  if (const std::optional<azure2::experiment::ComponentSpec> &own = leaves_[t - 1].secondary) {
    settings->secondaryDecayL = own->secondaryDecayL;
    settings->ic = own->secondaryFinalSpin;
    settings->delta = own->secondaryMixingRatio;
    settings->viaL = own->secondaryVia.L;
    settings->viaJ = own->secondaryVia.J;
    settings->viaDelta = own->secondaryVia.delta;
  }
  SetTermSettings(data, t, std::move(settings));
}

void Segment::SetLeafSecondary(WorkingCopy &data, int t, const azure2::experiment::ComponentSpec &term) {
  leaves_[t - 1].secondary = term;
  SetLeafSettings(data, t);
}
