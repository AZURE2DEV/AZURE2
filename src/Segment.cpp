#include <exception>
#include <functional>
#include <cmath>
#include <limits>
#include "InputFiles.h"
#include "CompoundSystem.h"
#include "Config.h"
#include "Kinematics.h"
#include "DataCovariance.h"
#include "WorkingCopy.h"
#include "Segment.h"

#include <stdexcept>
#include <string>
#include "TargetEffect.h"
#include "ModelPass.h"
#include "InferenceTypes.h"
#include "azure2/experiment/Expression.h"
#include "ExperimentAdapter.h"

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include "ThmLineshape.h"
#include "ThmDistortion.h"
#include "ThmAngular.h"
#include "ThmDwVertex.h"
#include "ThmFormFactor.h"

/*!
 * The observable flags and the model-side options of a data set or an extrapolation (ReactionSpec).  A THM segment
 * (modified R-matrix / half-off-shell; docs/THM_IMPLEMENTATION.md) computes the same observables with the THM
 * amplitude.  The vector analyzing power is differential in the c.m. frame, so it takes the angular machinery of a
 * differential cross section although it is a dimensionless ratio.
 */

void Segment::SetReaction(const azure2::experiment::ReactionSpec &r) {
  using azure2::experiment::Observable;
  entrancekey_ = r.entranceKey;
  exitkey_ = r.exitKey;
  isTHM_ = r.thm;
  isAnalyzingPower_ = (r.observable == Observable::AnalyzingPower);
  // A general spin observable is an analysing power with an operator token (physics/SpinObservable.h): A_y's route,
  // the token's trace in place of A_y's.  The build has parsed the token; one that does not parse here is a spec made
  // by hand.
  spinObservable_.reset();
  if (isAnalyzingPower_ && !r.spinObservable.empty()) {
    auto observable = std::make_shared<azure2::physics::SpinObservable>();
    std::string error;
    if (!observable->Parse(r.spinObservable, error))
      throw std::invalid_argument("spin observable \"" + r.spinObservable + "\": " + error);
    spinObservable_ = observable;
  }
  lineWindow_ = r.lineWindow_keV;
  lineGroup_ = r.lineGroup;
  iscmdifferential_ = (r.observable == Observable::DifferentialCM || r.observable == Observable::AnalyzingPower ||
                       r.observable == Observable::GammaProfile);  // a profile's "angle" is its gamma-ray energy (MeV)
  isdifferential_ = iscmdifferential_ || r.observable == Observable::DifferentialLab;
  isphase_ = (r.observable == Observable::PhaseShift);
  if (isphase_) {
    j_ = r.phaseJ;
    l_ = r.phaseL;
    phaseS_ = r.phaseS;
  } else {
    j_ = 0.0;
    l_ = 0;
  }
  isTotalCapture_ = (r.observable == Observable::TotalCapture) ? 1 : 0;
  // E1 / E2 data are angle-integrated capture compared only with that multipole's part of the cross section.
  if (r.observable == Observable::CrossSectionE1)
    crossSectionComponent_ = 1;
  else if (r.observable == Observable::CrossSectionE2)
    crossSectionComponent_ = 2;
  else
    crossSectionComponent_ = 0;
  isAngDist_ = false;
  maxAngDistOrder_ = 0;
  // Legendre coefficients of the angular distribution as data: the points are angular-distribution points, and
  // every order the compound allows is computed.
  isCoefficients_ = (r.observable == Observable::AngularCoefficients);
  if (isCoefficients_) maxAngDistOrder_ = 20;
  isAdvanced_ = (r.combination != azure2::experiment::ReactionSpec::Combination::None);
  operationType_ = (r.combination == azure2::experiment::ReactionSpec::Combination::Ratio) ? 1 : 0;
  reaction_ = r;
  naturalToken_ = r.sample;
  isTotal_ = r.total;
  transmission_ = r.transmission;
  yield_ = r.yieldThickness;
  startThickness_ = GetNominalThickness();
}

/*!
 * A data segment: points read from a file (Fill) and compared with the model.
 */

Segment::Segment(const azure2::experiment::DatasetSpec &spec) : parameterNames_(spec.names) {
  SetReaction(spec.reaction);
  min_e_ = spec.minE;
  max_e_ = spec.maxE;
  min_a_ = spec.minA;
  max_a_ = spec.maxA;
  coefficientsAbsolute_ = spec.absolute;
  datafile_ = spec.dataFile;
  columns_ = spec.columns;
  startNorm_ = dataNormNominal_ = spec.norm;
  dataNormError_ = spec.normError;
  startEnergyShift_ = spec.energyShift;
  // The shift prior is centred on no shift (the spec's value is only the start), unless the spec gives a centre
  // (applied by WorkingCopy::Fill once the groups are resolved, as is the normalization's).
  energyShiftNominal_ = 0.0;
  energyShiftError_ = spec.energyShiftError;
  varyEnergyShift_ = spec.varyEnergyShift;
  startEnergyShiftSqrt_ = spec.energyShiftSqrt;
  energyShiftSqrtError_ = spec.energyShiftSqrtError;
  energyShiftSqrtCentre_ = spec.shiftSqrtCentre.Or(0.0);
  varyEnergyShiftSqrt_ = spec.varyEnergyShiftSqrt;
  shiftGroup_ = spec.shiftGroup;
  shiftLeaderPos_ = -1;
  shiftFnGroup_ = spec.shiftFunctionGroup;
  normGroup_ = spec.normGroup;
  covarianceFile_ = spec.covarianceFile;
  normLeaderPos_ = -1;
  hasSqrtShiftBlock_ = spec.hasSqrtShift;
  shiftFnDeclared_ = spec.shiftFunction;
  shiftFnNominal_ = spec.shiftFunctionValues;
  shiftFnError_ = spec.shiftFunctionErrors;
  shiftFnCentre_.assign(spec.shiftFunctionValues.size(), 0.0);
  for (size_t j = 0; j < spec.shiftFunctionCentres.size() && j < shiftFnCentre_.size(); j++)
    shiftFnCentre_[j] = spec.shiftFunctionCentres[j].Or(0.0);
  shiftFnVary_ = spec.shiftFunctionVary;
  hasShiftFn_ = false;
  shiftFnConfig_ = nullptr;
  shiftFnSourcePos_ = -1;
  shiftFnParamStart_ = -1;
  varyNorm_ = spec.varyNorm;
  thicknessFit_ = spec.thicknessFit;
  thicknessVary_ = spec.thicknessVary ? 1 : 0;
  thicknessSigma_ = spec.thicknessSigma;
  thicknessCentre_ = spec.thicknessCentre.Or(GetNominalThickness());
  thicknessGroup_ = spec.thicknessGroup;
  angleScaleName_ = spec.angleScale;
  isUPOS_ = spec.upos;
  secondaryParticle_ = spec.secondaryParticle;
  secondaryDecayL_ = spec.secondaryDecayL;
  Ic_ = spec.secondaryFinalSpin;
  delta_ = spec.secondaryMixingRatio;
  targetEffectNum_ = 0;
  isTargetEffect_ = false;

  // Initialize advanced segment composition
  segmentOperationType_ = SUM;  // Default to SUM operation
}

/*!
 * An extrapolation segment: no data, the points are made on a grid (WorkingCopy::MakePoints).
 */

Segment::Segment(const azure2::experiment::ExtrapolationSpec &spec) : parameterNames_(spec.names) {
  SetReaction(spec.reaction);
  min_e_ = spec.minE;
  max_e_ = spec.maxE;
  min_a_ = spec.minA;
  max_a_ = spec.maxA;
  if (spec.reaction.observable == azure2::experiment::Observable::AngularDistribution) {
    isAngDist_ = true;
    maxAngDistOrder_ = spec.maxAngDistOrder;
  }
  datafile_ = "";
  startNorm_ = dataNormNominal_ = 1.;
  dataNormError_ = 0.;
  startEnergyShift_ = energyShiftNominal_ = 0.0;
  energyShiftError_ = 0.0;
  varyEnergyShift_ = false;
  startEnergyShiftSqrt_ = 0.0;
  energyShiftSqrtError_ = 0.0;
  shiftGroup_ = "";
  shiftLeaderPos_ = -1;
  shiftFnGroup_ = "";
  normGroup_ = "";
  normLeaderPos_ = -1;
  hasSqrtShiftBlock_ = false;
  hasShiftFn_ = false;
  shiftFnConfig_ = nullptr;
  shiftFnSourcePos_ = -1;
  shiftFnParamStart_ = -1;
  varyEnergyShiftSqrt_ = false;
  varyNorm_ = false;
  // a test segment has no thickness parameter: it uses its own sample thickness (SetReaction)

  isUPOS_ = false;
  secondaryParticle_ = false;
  secondaryDecayL_ = 0;
  Ic_ = 0.0;
  delta_ = 0.0;
  targetEffectNum_ = 0;
  isTargetEffect_ = false;

  segmentOperationType_ = (operationType_ == 1) ? RATIO : SUM;
}

/*!
 * Returns true if a point is with the specified angle and energy ranges of a segment, otherwise
 * returns false.
 */

/*!
 * Returns true if the segment is differential cross section, otherwise returns false.
 */

bool Segment::IsDifferential() const {
  return isdifferential_;
}

/*!
 * Returns true if the segment is differential C.M. cross section, otherwise returns false.
 */

bool Segment::IsCMDifferential() const {
  return iscmdifferential_;
}

/*!
 * Returns true if the segment is phase shift, otherwise returns false.
 */

bool Segment::IsPhase() const {
  return isphase_;
}

/*!
 * Returns true if this is a THM (modified R-matrix, half-off-shell) segment,
 * whose entrance vertex uses the transfer form factor instead of the
 * penetrability and whose cross section is the HOES formula (arbitrary units).
 */

bool Segment::IsTHM() const {
  return isTHM_;
}

double Segment::IntegrationFloor(const PPair *entrance) const {
  if (!IsTHM()) return TargetEffect::minIntegrationEnergy;
  return TargetEffect::minIntegrationEnergy - (entrance->GetSepE() + entrance->GetExE());
}

/*!
 * A THM segment's overall scale is arbitrary (Typel & Baur, Ann. Phys. 305
 * (2003) 228, Sec. 6.3), so when its norm is declared free it is profiled out
 * analytically rather than carried as a Minuit parameter -- otherwise it would
 * trade against the direct-data normalizations and the joint fit could collapse
 * the direct norm.
 */

bool Segment::IsProfiledNorm() const {
  return isTHM_ && IsVaryNorm();
}

/*!
 * T1a's gather: per point the model in the frame of the datum, f/J, the datum and its error as read (the points'
 * model values must be in `results`, azure2::EvaluateModelPoint); the profile is inference/'s ProfiledNormChi2
 * (LinearProfile.h), n* returned in `profiledNorm`.  A point with e = 0 has no weight: its model is not read.
 */
double Segment::ProfileNormChiSquared(const WorkingCopy &data, const azure2::Results &results, double &profiledNorm) const {
  const UnitRange<const Unit> points = GetPoints(data);
  const SegmentState &state = data.State(*this);
  std::vector<double> m, d, e;
  for (int i = 0; i < points.size(); i++) {
    e.push_back(LabError(i));
    d.push_back(LabValue(i));
    m.push_back(e.back() == 0.0 ? 0.0 : points[i].GetModelValue(results) / Jacobian(state, 0, i));
  }
  return ProfiledNormChi2(m, d, e, profiledNorm);
}

/*!
 * Returns which cross section component the segment is compared against:
 * 0 for the full cross section, 1 for the E1 component only, and 2 for the
 * E2 component only.
 */

int Segment::GetCrossSectionComponent() const {
  return crossSectionComponent_;
}

/*!
 * Returns the number of total capture segments to be summed.  Should be zero if the segment is
 * not total capture, otherwise the parameter should be the number of segments in the sum
 * (inclusive of the current segment).
 */

int Segment::IsTotalCapture() const {
  return isTotalCapture_;
}

/*!
 * Returns true if the segment is angular distribution.
 */

bool Segment::IsAngularDist() const {
  return isAngDist_;
}

/*!
 * Returns true if this segment is an Unobserved Primary, Observed Secondary (UPOS) segment.
 */

bool Segment::IsUPOS() const {
  return isUPOS_;
}

/*!
 * Returns the angular momentum of the secondary decay for a UPOS segment.
 */

int Segment::GetSecondaryDecayL() const {
  return secondaryDecayL_;
}

/*!
 * Returns the spin of the final state for a UPOS segment.
 */

double Segment::GetIc() const {
  return Ic_;
}

/*!
 * Returns the multipole mixing ratio for a UPOS segment.
 */

double Segment::GetDelta() const {
  return delta_;
}

/*!
 * Returns true if the segment has a corresponding TargetEffect object, otherwise
 * returns false.
 */

bool Segment::IsTargetEffect() const {
  return isTargetEffect_;
}

/*!
 * Returns true if the normalization parameter for the segment is to be fit, otherwise
 * returns false.
 */

bool Segment::IsVaryNorm() const {
  return varyNorm_;
}

/*!
 * Returns the number of data point objects in the segment.
 */

int Segment::NumPoints() const {
  return measurement_ ? measurement_->rows->Size() : 0;
}

/*!
 * Returns the entrance particle pair key of the segment.
 */

int Segment::GetEntranceKey() const {
  return entrancekey_;
}

/*!
 * Returns the exit particle pair key of the segment.
 */

int Segment::GetExitKey() const {
  return exitkey_;
}

/*!
 * Fills the segment with points from the specified data file according to the
 * maximum and minimum energy and angle ranges.  If the data
 * in the lab frame, conversions are performed to the center of mass frame.
 */

int Segment::Fill(const CompoundSystem *compound, WorkingCopy *theData, const Config &configure) {
  std::string infile = this->GetDataFile();
  std::unique_ptr<std::istream> inStream = InputFiles::Open(configure.OpenPath(infile), configure.cacheInputFiles);
  std::istream &in = *inStream;
  if (!in) return -1;
  std::shared_ptr<DataCovariance::File> covFile;
  std::string canonicalData;
  if (!covarianceFile_.empty()) {
    covFile = theData->CovarianceFileFor(covarianceFile_, configure);
    if (!covFile) return -1;
    canonicalData = DataCovariance::CanonicalPath(configure.OpenPath(infile));
    if (covFile->FileIndex(canonicalData) < 0) {
      configure.outStream << "ERROR: Data file " << infile << " of segment #" << this->GetSegmentKey()
                          << " is not among the \"file\" lines of its covariance file " << covarianceFile_ << "."
                          << std::endl;
      theData->SetCovarianceError();
      return -1;
    }
  }
  // A row inside the window takes sqrt(C_ii) of a covariance file as its uncertainty (the data value standing in for
  // the model in relvector terms); chi2 itself does not depend on it (DataCovariance.h).
  auto covarianceError = [&](azure2::experiment::DataRow &row) -> bool {
    if (!covFile) return true;
    const int fileRow = covFile->RowOf(canonicalData, row.record);
    const double c = covFile->Variance(fileRow, row.value);
    if (!(c > 0.0)) {
      configure.outStream << "ERROR: Row " << fileRow + 1 << " of covariance file " << covarianceFile_ << " (data row "
                          << row.record << " of " << infile << ") has a variance " << c << " <= 0." << std::endl;
      theData->SetCovarianceError();
      return false;
    }
    const double sigma = std::sqrt(c);
    const double rel = std::fabs(row.error - sigma) / sigma;
    if (rel > 0.01) {
      if (covFile->numSigmaMismatch++ == 0)
        covFile->firstSigmaMismatch = infile + " data row " + std::to_string(row.record) + ": error column " +
                                      std::to_string(row.error) + ", sqrt(C_ii) " + std::to_string(sigma);
      covFile->worstSigmaMismatch = std::max(covFile->worstSigmaMismatch, rel);
    }
    row.error = sigma;
    return true;
  };
  azure2::experiment::RowWindow window;
  window.minEnergy = min_e_;
  window.maxEnergy = max_e_;
  window.angles = this->IsDifferential();
  window.minAngle = min_a_;
  window.maxAngle = max_a_;
  auto rows = std::make_shared<azure2::experiment::MeasurementRows>();
  rows->angleIsLegendreOrder = this->IsCoefficients();
  rows->absolute = this->IsCoefficientAbsolute();
  azure2::experiment::MeasurementProvenance provenance;
  std::string error;
  if (!azure2::experiment::ReadMeasurementRows(in, infile, window, columns_, this->IsCoefficients(), covarianceError,
                                               *rows, provenance, error)) {
    // Not a data row, or a bad order: say exactly where, then let the caller drop the segment with its usual "Could
    // Not Fill" warning.  A covariance refusal has been reported already.
    if (!error.empty()) configure.outStream << error << std::endl;
    return -1;
  }
  this->SetMeasurementRows(*theData, rows, provenance, false);
  if (this->HasXError()) this->SetXErrorProbes(*rows);
  const PPair *entrancePair = compound->GetPair(compound->GetPairNumFromKey(this->GetEntranceKey()));
  const PPair *exitPair = compound->GetPairFromKey(this->GetExitKey());  // nullptr for total capture (-1)
  for (int i = 0; i < this->NumPoints(); i++) {
    // Ratios are dimensionless: no cross-section conversion (decided by the spec: components are not added yet).
    azure2::experiment::AngleLimit lim;
    if (!this->ConvertRowToCM(*theData, 0, i, entrancePair, exitPair, !this->IsDimensionlessRatio(), BeyondRange::Stop,
                              lim)) {
      // Beyond the kinematic maximum lab angle: not a NaN point, not a dropped segment (audit 2026-10-25, 31).
      const Unit *converted = this->GetPoint(*theData, i + 1);
      configure.outStream << "ERROR: " << "segment #" << this->GetSegmentKey() << ": lab angle " << converted->GetLabAngle() << " deg at E_lab = " << converted->GetLabEnergy()
                          << " MeV: " << lim.why << "." << std::endl;
      theData->SetKinematicsError();
      return -1;
    }
    // At the kinematic maximum itself the angle converts but dOmega_lab/dOmega_cm is 0: the lab-frame comparison
    // would divide the model by it (Frames.h, kMinLabJacobian).
    const double jacobian = Segment::Jacobian(theData->State(*this), 0, i);
    if (!(jacobian > azure2::experiment::kMinLabJacobian) || !std::isfinite(jacobian)) {
      const Unit *converted = this->GetPoint(*theData, i + 1);
      const std::string where = "segment #" + std::to_string(this->GetSegmentKey()) + " (" + infile + ")";
      configure.outStream << "ERROR: "
                          << azure2::experiment::LabJacobianAtLimit(where, converted->GetLabEnergy(), converted->GetLabAngle(), jacobian).ToText()
                          << std::endl;
      theData->SetKinematicsError();
      return -1;
    }
  }
  this->KeepLoadFrame(*theData, 0);
  return 0;
}

void Segment::SetMeasurementRows(WorkingCopy &data, std::shared_ptr<const azure2::experiment::MeasurementRows> rows,
                                  const azure2::experiment::MeasurementProvenance &provenance, bool extrapolation) {
  auto m = std::make_shared<azure2::experiment::Measurement>();
  m->key = this->GetSegmentKey();
  m->extrapolation = extrapolation;
  m->rows = std::move(rows);
  m->provenance = provenance;
  measurement_ = m;
  const azure2::experiment::MeasurementRows &r = *measurement_->rows;
  own_.settings = MakeOwnSettings();
  // the points: a new range at the end of the working copy's units (an earlier range is left for the compaction)
  TermState &own = data.State(*this).terms.at(0);
  own.first = data.NumUnits();
  own.frame.rows.clear();
  own.frame.rows.reserve(r.Size());
  for (int i = 0; i < r.Size(); i++) {
    data.AppendUnit(Unit(r, i, this, 0));
    own.frame.rows.push_back(azure2::experiment::UnconvertedRow(r.energy[i], r.angle[i], r.binLow[i], r.binHigh[i]));
  }
}

void Segment::SetGridRows(WorkingCopy &data, const std::vector<double> &energies, const std::vector<double> &angles) {
  auto rows = std::make_shared<azure2::experiment::MeasurementRows>();
  for (double angle : angles)
    for (double energy : energies)
      rows->Add(energy, angle, 0.0, 0.1, std::numeric_limits<double>::quiet_NaN(),
                std::numeric_limits<double>::quiet_NaN(), 0);
  azure2::experiment::MeasurementProvenance provenance;
  provenance.rowsRead = provenance.rowsKept = rows->Size();
  this->SetMeasurementRows(data, rows, provenance, true);
}

void Segment::SetPrediction(std::shared_ptr<const azure2::experiment::Prediction> p) {
  auto m = std::make_shared<azure2::experiment::Measurement>(*measurement_);
  m->prediction = std::move(p);
  measurement_ = m;
}

double Segment::CMEnergyFactor(const PPair *entrancePair, const PPair *exitPair) {
  return (entrancePair->GetPType() == 20 && exitPair) ? azure2::experiment::DecayCMFactor(PartitionOf(exitPair))
                                                      : azure2::experiment::BeamCMFactor(PartitionOf(entrancePair));
}

namespace {

// How the rows of a term with these pairs are converted (experiment::FrameRule).
azure2::experiment::FrameRule RuleOf(const Segment &segment, int t, const PPair *entrancePair, const PPair *exitPair,
                                     bool convertValue) {
  using azure2::experiment::ExitKind;
  azure2::experiment::FrameRule r;
  r.entrance = PartitionOf(entrancePair);
  if (exitPair) {
    r.exit = PartitionOf(exitPair);
    r.exitKind = exitPair->GetPType() == 0 ? ExitKind::Particle : exitPair->GetPType() == 10 ? ExitKind::Photon
                                                                                              : ExitKind::Other;
  }
  r.elastic = segment.TermEntranceKey(t) == segment.TermExitKey(t);
  r.betaDelayed = entrancePair->GetPType() == 20 && exitPair;
  r.relativistic = entrancePair->FunctionSettings().relativistic;
  // Lab-frame differential data only: not c.m. data (isDiff 4 / 5), phase shifts, angular distributions.
  r.labDifferential = segment.IsDifferential() && !segment.IsPhase() && !segment.IsAngularDist() &&
                      !segment.IsCMDifferential();
  r.convertValue = convertValue;
  // A lab angle no particle reaches at the point's energy: kept as a lab row; a point without a fold is refused once
  // the targets are known (WorkingCopy::RefuseUnfoldedNoParticle), a folded one takes the lab cross section at each
  // energy of its fold (experiment::LabBranchesAt, Unit::RowSetOver).
  r.keepNoParticle = r.labDifferential && r.exitKind == ExitKind::Particle && !r.elastic && !r.relativistic && !r.betaDelayed;
  return r;
}

}  // namespace

bool Segment::ConvertRowToCM(WorkingCopy &data, int t, int i, const PPair *entrancePair, const PPair *exitPair, bool convertValue,
                              BeyondRange beyond, azure2::experiment::AngleLimit &lim, double labAngleOffset) const {
  TermState &u = data.State(*this).terms[t];
  Unit *point = &data.UnitAt(u.first + i);
  azure2::experiment::FrameRow &row = u.frame.rows[i];
  // After a shift: from the row as converted at load, so that where the angle cannot be converted the angle and the
  // factor are the load-time ones, whatever this copy converted before (data_model.md section 1.3, H4).
  const TermFixed &fixed = Fixed(t);
  if (beyond == BeyondRange::Convert && fixed.loadFrame) row = fixed.loadFrame->rows[i];
  const azure2::experiment::MeasurementRows &rows = *measurement_->rows;
  lim = azure2::experiment::AngleLimit();
  const bool ok = azure2::experiment::ConvertRow(RuleOf(*this, t, entrancePair, exitPair, convertValue),
                                                 point->GetLabEnergy(), point->GetLabAngle() + labAngleOffset, rows.binLow[i],
                                                 rows.binHigh[i], beyond == BeyondRange::Stop, row, lim);
  point->SetFrame(row);
  return ok;
}

azure2::experiment::FrameRule Segment::TermFrameRule(int t, const PPair *entrancePair, const PPair *exitPair) const {
  return RuleOf(*this, t, entrancePair, exitPair, true);
}

void Segment::ConvertRowEnergyToCM(WorkingCopy &data, int t, int i, const PPair *entrancePair, const PPair *exitPair) const {
  TermState &u = data.State(*this).terms[t];
  Unit &point = data.UnitAt(u.first + i);
  azure2::experiment::FrameRow &row = u.frame.rows[i];
  const azure2::experiment::MeasurementRows &rows = *measurement_->rows;
  azure2::experiment::ConvertRowEnergy(RuleOf(*this, t, entrancePair, exitPair, false), point.GetLabEnergy(),
                                       rows.binLow[i], rows.binHigh[i], row);
  point.SetFrame(row);
}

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
  SetTermSettings(data, t, std::move(settings));
}

bool Segment::IsTermTotal(int t) const {
  return (isTotal_ || IsYieldTotalLeaf(t)) && TermExitKey(t) == TermEntranceKey(t);
}

void Segment::SetTermTargetEffectNum(int t, int n) {
  if (t == 0)
    SetTargetEffectNum(n);
  else
    leaves_[t - 1].targetEffectNum = n;
}

/*!
 * Returns the orbital angular momentum value for the segment.  Applies only if the segment is phase shift.
 */

int Segment::GetL() const {
  return l_;
}

/*!
 * Returns the position of the corresponding TargetEffect object in the vector
 *  of the parent WorkingCopy object.
 */

int Segment::GetTargetEffectNum() const {
  return targetEffectNum_;
}

/*!
 * Returns the segment key for the current Segment object.  The segment key is the order of
 * the segment specified in the input file, INCLUDING non-active segments.
 */

int Segment::GetSegmentKey() const {
  return segmentKey_;
}

/*!
 * Returns the maximum polynomial order if segment is angular distribution.
 */

std::vector<double> Segment::LegendreCoefficients(const Unit &point, const azure2::Results &results) const {
  using azure2::experiment::LegendreExpansion;
  const LegendreExpansion e = reaction_.legendre;
  std::vector<double> c(static_cast<std::size_t>(point.GetNumModelAngularDists(results)));
  const double base = azure2::experiment::LegendreExpansionNormalised(e) ? 1.0 : point.GetAngDistA0(results);
  for (std::size_t k = 0; k < c.size(); k++) {
    c[k] = point.GetModelAngularDist(results, static_cast<int>(k));
    if (e != LegendreExpansion::AOverA0)
      c[k] *= base * azure2::experiment::LegendreExpansionFactor(e, static_cast<int>(k)) * reaction_.scale.factor;
  }
  return c;
}

int Segment::GetMaxAngDistOrder() const {
  return maxAngDistOrder_;
}

/*!
 * Returns the minimum energy of the segment (lab frame).
 */

double Segment::GetMinEnergy() const {
  return min_e_;
}

/*!
 * Returns the maximum energy of the segment (lab frame).
 */

double Segment::GetMaxEnergy() const {
  return max_e_;
}

/*!
 * Returns the minimum angle of the segment (lab frame).
 */

double Segment::GetMinAngle() const {
  return min_a_;
}

/*!
 * Returns the maximum angle of the segment (lab frame).
 */

double Segment::GetMaxAngle() const {
  return max_a_;
}

/*!
 * Returns the chi-squared value due to the normalization for each segment after the fitting process.
 */

// double Segment::GetNormChiSquared() const {
//   return norm_chi_squared_;
// }

/*!
 * Returns the total spin of the segment.  Only applies if the segment is phase shift.
 */

double Segment::GetJ() const {
  return j_;
}

/*!
 * Returns the nominal normalization parameter for the data segment.
 */

double Segment::GetNominalNorm() const {
  return dataNormNominal_;
}

/*!
 * Returns the normalization error for the data segment.
 */

double Segment::GetNormError() const {
  return dataNormError_;
}

/*!
 * Returns the name of the data file from which to read.
 */

std::string Segment::GetDataFile() const {
  return datafile_;
}

/*!
 * Returns true if this is an advanced segment (sum/ratio).
 */

bool Segment::IsAdvanced() const {
  return isAdvanced_;
}

/*!
 * Returns the operation type (0 for sum, 1 for ratio).
 */

int Segment::GetLegacyOperationType() const {
  return operationType_;
}

std::shared_ptr<TermSettings> Segment::MakeOwnSettings() const {
  auto t = std::make_shared<TermSettings>();
  t->entranceKey = entrancekey_;
  t->exitKey = exitkey_;
  t->differential = IsDifferential();
  t->phase = IsPhase();
  t->thm = IsTHM();
  t->angularDist = IsAngularDist() || IsCoefficients();
  t->analyzingPower = IsAnalyzingPower();
  t->spinObservable = GetSpinObservable();
  t->gammaProfile = (t->profileTable = gammaProfile_.get()) != nullptr;
  t->lineWindow = GetLineWindow();
  t->lineGroup = IsLineGroup();
  t->total = IsTotalTerm();
  t->upos = IsUPOS();
  t->secondaryParticle = secondaryParticle_;
  t->coefficientAbsolute = IsCoefficientAbsolute();
  t->maxAngDistOrder = GetMaxAngDistOrder();
  t->j = GetJ();
  t->l = GetL();
  t->phaseS = GetPhaseS();
  t->secondaryDecayL = GetSecondaryDecayL();
  t->ic = GetIc();
  t->delta = GetDelta();
  t->crossSectionComponent = GetCrossSectionComponent();
  t->thmWeight = thmWeight_.get();
  t->thmLineshape = thmLineshape_.get();
  t->thmWindow = thmWindow_.get();
  t->thmDistortion = thmDistortion_.get();
  t->thmDw = thmDwVertex_.get();
  t->thmFf = thmFormFactor_.get();
  t->thmAngle = thmAngle_.get();
  t->thmCoherent = thmCoherent_.get();
  return t;
}

void Segment::SetTermSettings(WorkingCopy &data, int t, std::shared_ptr<const TermSettings> settings) {
  TermFixed &u = Fixed(t);
  u.settings = std::move(settings);
  for (Unit &point : TermPoints(data, t)) {
    point.UseSettings(u.settings.get());
    for (Site &sub : point.GetSubPoints(data)) sub.UseSettings(u.settings.get());
  }
}

void Segment::RefreshOwnSettings(WorkingCopy &data) {
  SetTermSettings(data, 0, MakeOwnSettings());
}

/*!
 * Sets the position of the corresponding TargetEffect object in the vector
 * of the parent WorkingCopy object.
 */

void Segment::SetTargetEffectNum(int targetEffectNum) {
  targetEffectNum_ = targetEffectNum;
  isTargetEffect_ = true;
}

/*!
 * Sets the segment key for the current Segment object.
 */

void Segment::SetSegmentKey(int segmentKey) {
  segmentKey_ = segmentKey;
}

/*!
 * Sets the exit pair key to the given value.
 */

void Segment::SetExitKey(WorkingCopy &data, int key) {
  exitkey_ = key;
  RefreshOwnSettings(data);
}

/*!
 * Sets the entrance key for the segment and all its points
 */
void Segment::SetEntranceKey(WorkingCopy &data, int key) {
  entrancekey_ = key;
  RefreshOwnSettings(data);
}

/*!
 * Sets the number of total capture segments to be summed.  Should be zero if the segment is
 * not total capture, otherwise the parameter should be the number of segments in the sum
 * (inclusive of the current segment).
 */

void Segment::SetIsTotalCapture(int num) {
  isTotalCapture_ = num;
}

/*!
 * Sets the minimum angle for the segment.
 */
void Segment::SetMinAngle(double minAngle) {
  min_a_ = minAngle;
}

/*!
 * Sets the maximum angle for the segment.
 */
void Segment::SetMaxAngle(double maxAngle) {
  max_a_ = maxAngle;
}

UnitRange<Unit> Segment::TermPoints(WorkingCopy &data, int t) const {
  return data.Units(TermFirstUnit(data, t), NumPoints());
}

UnitRange<const Unit> Segment::TermPoints(const WorkingCopy &data, int t) const {
  return data.Units(TermFirstUnit(data, t), NumPoints());
}

int Segment::TermFirstUnit(const WorkingCopy &data, int t) const { return data.State(*this).terms[t].first; }

Unit *Segment::GetTermPoint(WorkingCopy &data, int t, int i) const {
  return &data.UnitAt(TermFirstUnit(data, t) + i - 1);
}

const Unit *Segment::GetTermPoint(const WorkingCopy &data, int t, int i) const {
  return &data.UnitAt(TermFirstUnit(data, t) + i - 1);
}

void Segment::KeepLoadFrame(const WorkingCopy &data, int t) {
  Fixed(t).loadFrame = std::make_shared<const azure2::experiment::MeasurementFrame>(data.State(*this).terms[t].frame);
}

// Advanced segment composition methods

/*!
 * Sets the operation type for combining components (SUM or RATIO)
 */
void Segment::SetOperationType(OperationType operation) {
  segmentOperationType_ = operation;
}

/*!
 * Gets the operation type for combining components
 */
OperationType Segment::GetOperationType() const {
  return segmentOperationType_;
}

/*!
 * The frame factor of a SUM term (Segment.h).  Each point carries the
 * lab-to-c.m. factor of its own conversion (Unit::ConvertCrossSection,
 * ConvertCrossSectionGammas; 1 when none was done), refreshed with the energy
 * shift (UpdatePointEnergyWithShift).  Before 2026-10-26 the terms were added
 * as they were: 13C(a,n1+n2) at 6 MeV, -2.9 % at 0 deg to +5.6 % at 150 deg
 * (audit item 7, tests/sum_lab_frame).
 */
double Segment::TermFrameFactor(const SegmentState &state, int t, int i) {
  return azure2::experiment::TermFrameFactor(Jacobian(state, 0, i), Jacobian(state, t, i));
}

/*!
 * The lab-to-c.m. factor of one RATIO term at a point (Segment.h): the term's own
 * pairs, the photon Jacobian for a gamma exit and the particle one otherwise, and
 * 1 for a ratio that is not a lab-frame differential one (c.m., angle-integrated,
 * phase shift) or a term without a proper exit pair (a total-capture term).
 */
double Segment::RatioTermFrameFactor(int t, Unit *point, const CompoundSystem *compound) const {
  if (!point || !compound) return 1.0;
  if (!IsDifferential() || IsCMDifferential() || IsPhase() || IsAngularDist()) return 1.0;
  if (!compound->IsPairKey(TermEntranceKey(t)) || !compound->IsPairKey(TermExitKey(t))) return 1.0;
  const PPair *entrancePair = compound->GetPair(compound->GetPairNumFromKey(TermEntranceKey(t)));
  const PPair *exitPair = compound->GetPair(compound->GetPairNumFromKey(TermExitKey(t)));
  if (entrancePair->GetPType() == 20) return 1.0;
  // The base term of a dimensionless ratio, folded through a lab-frame row set (RowSet.h, decision D5), already holds a
  // lab value: its fold is sum_n w_n sigma_cm,n / J_n, and Unit::LabFoldFactor, which makes that the c.m. value of a
  // plain point, is 1 for it because its rows carry no Jacobian (convertValue false for term 0 of a dimensionless ratio:
  // Segment::Fill, WorkingCopy::Fill, ShiftFrames; the other terms keep theirs, so their folds are c.m. values and are
  // converted here as before).  Converting it again multiplied a folded lab-angle ratio by the base term's
  // dOmega_cm/dOmega_lab (tests/ratio_lab_fold).
  if (t == 0 && IsDimensionlessRatio() && point->IsTargetEffect() && point->NumSubPoints() > 0 && point->RowSetOf() &&
      point->RowSetOf()->labFrame)
    return 1.0;
  if (exitPair->GetPType() == 10) return point->CalculateCrossSectionGammaConversionFactor(entrancePair);
  if (exitPair->GetPType() != 0) return 1.0;
  return point->CalculateCrossSectionConversionFactor(entrancePair, exitPair);
}

bool Segment::HasSubPointIntegration(const WorkingCopy &data, const Unit *point) {
  if (!point || !point->IsTargetEffect() || point->NumSubPoints() <= 0) return false;
  const TargetEffect *te = data.Data().GetTargetEffect(point->GetTargetEffectNum());
  return te && te->IsSubPointEffect();
}

void Segment::SetThmLineshape(WorkingCopy &data, std::shared_ptr<const ThmLineshape> l) {
  thmLineshape_ = l;
  RefreshOwnSettings(data);
}

void Segment::SetThmDistortion(WorkingCopy &data, std::shared_ptr<const ThmDistortion> d) {
  thmDistortion_ = d;
  RefreshOwnSettings(data);
}

void Segment::SetThmDwVertex(WorkingCopy &data, std::shared_ptr<const ThmDwVertex> v) {
  thmDwVertex_ = v;
  RefreshOwnSettings(data);
}

void Segment::SetThmFormFactor(WorkingCopy &data, std::shared_ptr<const ThmFormFactorTable> f) {
  thmFormFactor_ = f;
  RefreshOwnSettings(data);
}

void Segment::SetThmCoherent(WorkingCopy &data, std::shared_ptr<const ThmCoherentBackground> c) {
  thmCoherent_ = c;
  RefreshOwnSettings(data);
}

void Segment::SetThmAngleWindow(WorkingCopy &data, std::shared_ptr<const ThmAngleWindow> w) {
  thmAngle_ = w;
  RefreshOwnSettings(data);
}

void Segment::SetThmSpectatorWindow(WorkingCopy &data, std::shared_ptr<const ThmSpectatorWindow> w) {
  thmWindow_ = w;
  RefreshOwnSettings(data);
}
