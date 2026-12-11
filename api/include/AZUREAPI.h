#ifndef AZUREAPI_H
#define AZUREAPI_H

#include "azure2/physics/HybridPotential.h"
#include "azure2/physics/PotentialTuning.h"
#include "azure2/physics/PotentialWaveFunction.h"
#include "AZUREMain.h"
#include "CompoundSystemSetUp.h"
#include "EffectiveVariance.h"

#include "Constants.h"
#include "AZUREGrad.h"
#include "Objective.h"
#include "ParameterLimitsManager.h"
#include "PosteriorSupport.h"
#include "FitControl.h"
#include <atomic>
#include <string>
#include <memory>
#include <map>
#include <vector>
#include "ThmExperiment.h"
#include "ThmReports.h"
#include "JpiBlockReport.h"
#include "SecondaryCorrelationReport.h"

class Config;
class WorkingCopy;
class CompoundSystem;
class Unit;
struct GradAccum;
#include "InferenceTypes.h"

/// A function class to perform the calculation of the chi-squared value

/*!
 * The AZUREAPI function class calculates the cross section based on a
 * parameter set for all available data, and returns a chi-squared value.
 * This function class is what Minuit calls repeatedly during the fitting
 * process to perform the minimization.
 */

class AZUREAPI {
 public:
  /*!
   * The AZUREAPI object is created with reference to an WorkingCopy and CompoundSystem object.
   *. The runtime configurations are also passed through a Config structure.
   */
  // Defined in the .cpp (Config is incomplete here).
  AZUREAPI(Config &configure);

  // Defined in the .cpp: WorkingCopy and CompoundSystem are incomplete here, and deleting an
  // incomplete type is undefined.
  ~AZUREAPI();

  // Returns 0 on success, -1 on failure (the model will not build).
  int Initialize();

  // Update data objects, returns number of segments
  int UpdateData();
  // Update segments values
  int UpdateSegments(vector_r &p);
  // Update segments values for RWA
  int UpdateSegmentsRWA(vector_r &p);
  // Update segments values for all RWA parameters
  int UpdateSegmentsAllRWA(vector_r &p);
  // Calculate the external capture for data
  bool CalculateExternalCapture();
  // Reads the parameters values
  bool UpdateParameters();
  // Replace every parameter value, fixed ones included (RWA basis), without
  // calculating anything.  Returns false if p has the wrong length.  `start`:
  // p is the session's start (a parameter file), so isospin tie_basis formal
  // chooses its formal groups again from it (CompoundSystem::ChooseFormalTieGroups).
  bool SetParamsAllRWA(const vector_r &p, bool start = false);
  // Reads the norms values
  void UpdateNorms();
  // Set AZURE2 to calculate data points
  void SetData();
  // Set AZURE2 to calculate extrapolations
  void SetExtrap();
  // Set the channel radius of particle pair idx (1-based) to r fm and rebuild
  // the compound nucleus, data and parameters.  Returns false if the rebuild
  // failed, in which case the instance is no longer usable.  The override is
  // kept for the life of the instance: every later rebuild (another SetRadius,
  // Rebuild after a potential change, Initialize on a mode switch) applies all
  // of them.  Before 2026-11-02 each rebuild applied only its own call's pair.
  bool SetRadius(int idx, double r);
  // The channel-radius overrides in force, pair number -> fm.
  const std::map<int, double> &RadiusOverrides() const { return radiusOverrides_; }
  /*!
   * Rebuild the compound nucleus and the data from the .azr and re-initialize,
   * recomputing the external-capture integrals rather than reading back
   * output/intEC.dat.
   *
   * Initialize() decides whether to reuse those integrals by looking for the
   * file, which is right at startup and wrong afterwards: a model whose
   * Coulomb functions have changed -- a different channel radius, a different
   * hybrid nuclear potential -- would silently reuse integrals belonging to
   * the old one.  SetRadius() is this with a radius override.
   */
  bool Rebuild();
  /*!
   * Write the run's standard output files -- AZUREOut_*, chiSquared.out and
   * the rest -- into the configured output directory.
   *
   * The CLI does this at the end of a calculation; a Python session had no way
   * to, and had to re-run the binary to get them.  The files are written from
   * the cross sections stored on the points, so run a forward pass first or
   * they report whatever parameters were last evaluated.
   */
  bool WriteOutputFiles();
  // Get indeces of normalization parameters
  vector_r GetNormalizationIndices();
  // Get indeces of energy shift parameters
  vector_r GetEnergyShiftIndices();
  /// What each parameter is and what it belongs to (its record, written where it was created), in the order of
  /// params_names(): the kind and the owner fields of ParameterRecord.  The binding's parameter_records().
  const std::vector<ParameterRecord> &GetParameterRecords() const { return records_; }

  /// The fit's limits of each parameter (in the order of params_names()): (lower, upper) in the parameter's unit,
  /// -inf / +inf where it has none.  The limits the parameter is created with, then those of a <parameterSettings>
  /// block, as the program's fit and its sampler have them (ReadFitSettings; PosteriorSupport).
  std::pair<double, double> GetParameterBounds(int index);

  /*!
   * The session's Config, to read.  The session's own set-up and mode switches write it through configure_
   * (Initialize, RebuildImpl, SetData, SetExtrap, CalculateExternalCapture).
   */
  const Config &configure() const { return configure_; };
  /*!
   * Returns a pointer to the WorkingCopy object.
   */
  WorkingCopy *data() { return data_; };
  const WorkingCopy *data() const { return data_; };
  /// The buffer every evaluation of this session writes and every array the session returns reads: the session owns
  /// it (docs/upgrade/data_model.md S3).
  azure2::Results &results() { return results_; }
  const azure2::Results &results() const { return results_; }
  /*!
   * Returns a pointer to the CompoundSystem object.
   */
  const CompoundSystem *compound() const { return compound_.get(); };
  /// The session's levels (LevelState.h, LevelInputs.h): made by the compound's set-up, written by the session's
  /// evaluations and transformations, which are therefore not const; a const method reads them only.
  LevelState &state() { return *state_; }
  const LevelState &state() const { return *state_; }
  LevelInputs &inputs() { return *inputs_; }
  const LevelInputs &inputs() const { return *inputs_; }
  /*!
   * Returns a pointer to the parameter values object.
   */
  vector_r params_values() const { return values_; };
  /*!
   * Returns a pointer to the parameter values object for RWA.
   */
  vector_r params_values_rwa() const { return values_rwa_; };
  /*!
   * Returns a pointer to the parameter names object.
   */
  std::string params_names(int i) const { return names_[i]; };
  /*!
   * Returns a pointer to the parameter names object.
   */
  vector_r params_all() const { return all_; };
  /*!
   * Returns a pointer to the parameter names object for RWA.
   */
  vector_r params_all_rwa() const { return all_rwa_; };
  /*!
   * Returns a pointer to the fixed parameters object.
   */
  std::vector<bool> params_fixed() const { return fixed_; };
  /*!
   * Returns a pointer to the calculated segments object.
   */
  vector_r data_energies(int i) const { return dataEnergies_[i]; };
  /*!
   * Returns a pointer to the calculated segments object.
   */
  vector_r data_angles(int i) const { return dataAngles_[i]; };
  /*!
   * Returns a pointer to the calculated segments object.
   */
  vector_r data_segments(int i) const { return dataSegments_[i]; };
  /*!
   * Returns a pointer to the calculated segments object.
   */
  vector_r data_segments_errors(int i) const { return dataSegmentsErrors_[i]; };
  /*!
   * Returns a pointer to the calculated segments object.
   */
  vector_r calculated_segments(int i) const { return calculatedSegments_[i]; };
  /*!
   * Returns a pointer to the calculated E1 segments object.
   */
  vector_r calculated_segments_e1(int i) const { return calculatedSegmentsE1_[i]; };
  /*!
   * Returns a pointer to the calculated E2 segments object.
   */
  vector_r calculated_segments_e2(int i) const { return calculatedSegmentsE2_[i]; };
  /*!
   * Returns a pointer to the calculated energies object.
   */
  vector_r calculated_energies(int i) const { return calculatedEnergies_[i]; };
  /*!
   * Returns a pointer to the calculated energies object.
   */
  vector_r calculated_angles(int i) const { return calculatedAngles_[i]; };

  /*!
   * Legendre coefficients of the angular distribution for segment \p i, one
   * group per point and each group self-describing, so a segment whose points
   * carry different orders still round-trips:
   *
   *   [ n_0, c_0_0 ... c_0_(n_0-1), n_1, c_1_0 ... c_1_(n_1-1), ... ]
   *
   * Read a count, consume that many coefficients, repeat until the array is
   * exhausted; the number of groups is the number of points.
   *
   * Only points belonging to an angular-distribution segment carry any; every
   * other point contributes a count of zero.
   */
  vector_r calculated_angular_dists(int i) const { return calculatedAngularDists_[i]; };
  /*!
   * Returns a pointer to the data excitation energies.
   */
  vector_r data_excitation_energies(int i) const { return dataExcitationEnergies_[i]; };
  /*!
   * Returns a pointer to the calculated excitation energies.
   */
  vector_r calculated_excitation_energies(int i) const { return calculatedExcitationEnergies_[i]; };
  /*!
   * Returns a pointer to the segments norms.
   */
  vector_r norms() const { return norms_; };
  /*!
   * Returns a pointer to the segments norms errors.
   */
  vector_r norms_errors() const { return normsErrors_; };
  /*!
   * Returns a pointer to the data sfactor conversion.
   */
  vector_r data_conv(int i) const { return dataConv_[i]; };
  /*!
   * Returns a pointer to the calculated sfactor conversion.
   */
  vector_r calculated_conv(int i) const { return calculatedConv_[i]; };
  /*!
   * Transform all RWA parameters to physical values.  Returns the non-fixed
   * ones, or with includeFixed every parameter: a fixed width holds its
   * reduced-width amplitude, so its physical value follows the level's other
   * widths (the Brune denominator 1 + sum gamma^2 dS/dE) and is only known
   * from the whole vector.
   */
  vector_r TransformAllRWAParameters(const vector_r &p, bool includeFixed = false);

  /*!
   * Calculate chi-squared from RWA parameters
   */
  double CalculateChi2RWA(const vector_r &rwaParams);

  /*!
   * Calculate chi-squared from physical parameters
   */
  double CalculateChi2Physical(const vector_r &physicalParams);

  /// Fields per channel in CalculateScatteringLengthsRWA's result.
  static constexpr int kScatLenFields = 6;
  /*!
   * s-wave scattering lengths (ScatteringLength) of every s-wave channel spin of every particle pair,
   * at a free RWA vector as CalculateChi2RWA takes.  Flattened, kScatLenFields per channel: pair key,
   * channel spin, parity, Re a0 (fm), Im a0 (fm), 1 if a level has the channel (else the hard-sphere
   * value, 0).  The measured ones of the <scatteringLengths> block are part of CalculateChi2RWA.
   */
  vector_r CalculateScatteringLengthsRWA(const vector_r &rwaParams);

  /// The model values of the <modelData> data at a free RWA vector (ModelData::SectionValues), one per datum in file
  /// order; values in the unit the datum is written in.  AZUREAPIModelData.cpp.
  struct ModelDatumValue {
    std::string name, quantity, unit, source;
    double model = 0.0, value = 0.0, error = 0.0, residual = 0.0;
    bool hasImag = false;  ///< a scattering length with Im a0 given: the *Imag members
    double modelImag = 0.0, imag = 0.0, imagError = 0.0, residualImag = 0.0;
    double chi2 = 0.0;  ///< the datum's share of the objective's model-data term
  };
  std::vector<ModelDatumValue> ModelDataRWA(const vector_r &rwaParams);

  /*!
   * Park formalism: the overlap J = 1 - sum_c gamma_c^2 dS_c/dE of every
   * R-matrix level at the given non-fixed RWA parameters, in the order of
   * CompoundSystem::FillMnParams (J-groups, then levels).  Every entry is 1 in the Brune
   * formalism.  A fit must keep them positive; CalculateChi2RWA adds
   * Park's wall (the objective's term T6) for any that are not.
   */
  vector_r ParkNorms(const vector_r &rwaParams);

  /*!
   * The observed-level record (CompoundSystem::TransformOut, as TransformAllRWAParameters makes it) at every parameter
   * value of `p` (the params_all_rwa() layout, every value; std::invalid_argument otherwise): 10 numbers per channel of every level,
   * J group, level and channel (1-based), E (MeV, the physical energy), the kind of the observed value
   * (physics::ObservedKind), W (MeV), the reported value, P (the factor W was formed with), mu (u) and a (fm)
   * (docs/upgrade/data_model.md section 10).
   */
  vector_r ObservedLevelRowsAllRWA(const vector_r &p);
  /*!
   * One J^pi block (1-based `jgroup`) at every parameter value of `p` (the params_all_rwa() layout) on the excitation
   * energies `excitation` (E_x, MeV): its channel functions, A, U, T and det A^-1 (JpiBlockReport.h; the levels filled
   * as ObservedLevelRowsAllRWA fills them, the arithmetic physics/CollisionMatrix.h's).  std::invalid_argument for a
   * vector of another length or a group that is not there.  AZUREAPIBlockMatrices.cpp.
   */
  JpiBlockReport JpiBlockAllRWA(const vector_r &p, int jgroup, const vector_r &excitation);
  /*!
   * The joint correlation of the reaction from pair `entranceKey` to pair `exitKey` and the decay of the exit pair's
   * heavy particle B, at every parameter value of `p` (the params_all_rwa() layout), on the excitation energies
   * `excitation` (E_x, MeV) and primary c.m. angles `angles` (deg): dsigma/dOmega_b and B's density matrix and
   * statistical tensors (SecondaryCorrelationReport.h).  std::invalid_argument for a vector of another length, a pair
   * that is not a particle pair, or entrance = exit.  AZUREAPISecondary.cpp.
   */
  SecondaryCorrelationReport SecondaryCorrelationAllRWA(const vector_r &p, int entranceKey, int exitKey,
                                                        const vector_r &excitation, const vector_r &angles);

  /*!
   * Data covariances ("covariance <file>" segments): forget the model frozen for their
   * relvector terms, so the next chi2 evaluation freezes it again at its parameters
   * (iterative refits).  Returns the number of covariance groups with relvector terms.
   */
  int RefreezeCovariance();

  /*!
   * x errors (EffectiveVariance.h): the effective variances of the points refreshed at the free vector `x` (fit basis;
   * empty: the session's values) and frozen there for every later evaluation.  A session takes them at its values when
   * first evaluated (EnsureXVariances); fit_with_engine refreshes them between its passes.  What the refresh found.
   */
  XVarianceRefresh RefreshXVariances(const vector_r &x);
  /// The session's variances taken at its values if they were never taken (after the set-up or a rebuild).
  void EnsureXVariances();

  /*!
   * Prior parameter covariance (<config> priorCovariance=, PriorCovariance.h): the whitened residuals
   * r = L^-1 (p - mu) at the given non-fixed RWA parameters, one per prior parameter (empty without the key, or in
   * extrapolation mode).  r.r is the prior's chi2 term, pyazr's penalties()["prior_covariance"]; it is NOT part of
   * CalculateChi2RWA (pyazr's objective() adds it, as the normalization priors), and CalculateResidualJacobianRWA
   * appends these rows (Jacobian L^-1) after the data and scattering-length rows.
   */
  vector_r PriorCovarianceResidualsRWA(const vector_r &rwaParams) const;
  /// The names of the prior's parameters, in its row order (after the marginalization of fixed ones).
  std::vector<std::string> PriorCovarianceNames() const;

  /*!
   * Value and analytic gradient of the (data) chi-squared with respect to the
   * non-fixed RWA parameters.  Input: the non-fixed RWA parameters (energies,
   * reduced widths, normalizations), as for CalculateChi2RWA.  Returns
   *   [ chi2, d(chi2)/dp_0, ..., d(chi2)/dp_{n-1} ].
   * Energies / reduced widths / normalizations are analytic; energy shifts are
   * finite-differenced, on their own segments' chi^2 where they are local
   * (LocalShiftDerivative), else on the whole chi^2.  (For a log-likelihood use lnL = -0.5*(chi2 + const),
   * grad lnL = -0.5*grad chi2.)
   */
  vector_r CalculateChi2GradRWA(const vector_r &params);

  /*!
   * The objective of the fit (docs/upgrade/objective.md; Objective.h): the data chi-squared and every prior and
   * constraint the CLI's fit minimizes -- normalization, energy-shift, screening, density, Doppler and thickness
   * priors, nuisance priors (<parameterSettings> useAsNuisance), Park's wall, abundances, scattering lengths, the
   * prior covariance -- at the free RWA parameters.  `terms` (optional) gets each term's value in
   * ObjectiveTermNames() order, `segments` (optional) the normalization and shift priors per segment (index =
   * segment number).
   */
  double CalculateObjectiveRWA(const vector_r &params, std::vector<double> *terms = nullptr,
                               ObjectiveContext::SegmentPriors *segments = nullptr);
  /// The objective and its gradient: [ objective, d/dp_0, ..., d/dp_{n-1} ] (CalculateChi2GradRWA plus the priors).
  vector_r CalculateObjectiveGradRWA(const vector_r &params);
  /// The names of the objective's terms, in the order of CalculateObjectiveRWA's `terms`.
  std::vector<std::string> ObjectiveTermNames() const;
  /// Each term's label in chiSquared.out (ObjectiveTerm::TotalLabel; "" when no field holds the whole term), same order.
  std::vector<std::string> ObjectiveTermLabels() const;

  /// What one evaluation of the objective gives (EvaluateObjectiveRWA; AZUREAPIObjective.cpp).
  struct ObjectiveBreakdown {
    double total = 0.0;                        ///< the objective, bit for bit as CalculateObjectiveRWA returns it
    std::vector<double> terms;                 ///< each term, in ObjectiveTermNames() order (summed apart)
    ObjectiveContext::SegmentPriors segments;  ///< normalization and shift priors per segment (index = segment)
    bool excluded = false;  ///< outside the ensemble sampler's support (OutsideSamplerSupport or a term's exclusion)
  };
  /*!
   * One evaluation of the objective at the free RWA parameters: the model of every point once, the objective's sum
   * (as CalculateObjectiveRWA) and its breakdown by term from the same model values.  The results buffer then holds
   * what the output writer reads (model values, profiled norms, per-segment chi^2), until the next evaluation.
   */
  ObjectiveBreakdown EvaluateObjectiveRWA(const vector_r &params);
  /*!
   * The objective as least-squares rows, sum r^2 = the objective (docs/upgrade/pyazr3.md section 7): the rows of
   * CalculateResidualJacobianRWA (data, model data, prior covariance), then AppendModelRows (Park's wall, the
   * gamma_decay priors and wall, the abundance sums), one row (p - c)/sigma per diagonal prior (ForEachDiagonalPrior)
   * and one per nuisance prior.  With \p jacobianOut, their Jacobian over the free parameters, row-major; without,
   * the rows from a forward pass only.  False (nothing written) where the analytic Jacobian is not available
   * (CalculateResidualJacobianRWA's [-1]).  \p skipColumns is handed to CalculateResidualJacobianRWA as it is (free
   * columns whose finite differences are not computed and come back zero).
   */
  bool ObjectiveRowsRWA(const vector_r &params, vector_r &rows, vector_r *jacobianOut,
                        const std::vector<int> &skipColumns = {});
  /// Whether a free value lies outside the fit's limits of its parameter, of any kind (PosteriorSupport, the
  /// ensemble sampler's rule: -infinity there, docs/upgrade/objective.md section 6).
  bool OutsideSamplerSupport(const vector_r &params);
  /// ln P = -1/2 x the objective (no constant), -infinity outside the ensemble sampler's support: outside the
  /// fit's limits of a parameter, or where a term excludes the point (Park's J < 0).
  double LogProbabilityRWA(const vector_r &params);

  /*!
   * Standardized residuals r_i = (fit_i - data_i*n)/(cmErr_i*n) (so sum r_i^2 =
   * chi2) and their analytic Jacobian J_{ij} = d r_i / d theta_j, for
   * Gauss-Newton / Levenberg-Marquardt.  Columns are the non-fixed parameters
   * (input order).  Returns
   *   [ nRes, nCols, r_0..r_{nRes-1}, J row-major (nRes x nCols) ],
   * or [ -1 ] if a point is outside the supported analytic path.  Energy-shift,
   * sqrt(E)-shift, shift-function and target-density columns are central
   * differences, two residual evaluations each; a column listed in
   * \p skipColumns (0-based indices into \p params) is not differenced and
   * comes back zero, for a caller that holds those parameters (rmfit's fixed
   * bounds, 2026-10-30).  The adjoint columns are always filled.
   */
  vector_r CalculateResidualJacobianRWA(const vector_r &params, const std::vector<int> &skipColumns = {});

  /*!
   * Standardized residuals only, from one forward pass: the residual vector
   * of CalculateResidualJacobianRWA (same rows, same order: every point of every
   * segment, in segment order), without the Jacobian.  sum r_i^2 equals
   * CalculateChi2RWA.  Never bails: it uses the forward model, not the adjoint.
   */
  vector_r CalculateResidualsRWA(const vector_r &params);

  /*!
   * The normalization each segment carries now (one per calculated segment,
   * collapsed by segment key like UpdateData), as opposed to norms(), which is
   * the nominal value from the file.  After a chi-squared evaluation a
   * profiled (free THM) norm holds its optimum n* = S_mm/S_md.
   */
  vector_r GetCurrentNorms() const;
  /// The THM experiments (<thm> experiment[...]) as the last chi^2 evaluation
  /// profiled them: shared norm, background and their covariance.
  std::vector<ThmExperimentReport> GetThmExperiments() const;
  /// The Coulomb line shape of THM experiment `name` (lineshape=on) at the
  /// c.m. energies `energies`, with the level poles of the current compound
  /// (the last evaluation's parameters).  False and `why` if unavailable.
  bool GetThmLineshape(const std::string &name, const vector_r &energies, ThmLineshapeReport &out,
                       std::string &why);
  /// The window-averaged THM entrance vertex of experiment `name` (WorkingCopy::ThmVertexTable).
  bool GetThmVertex(const std::string &name, const vector_r &energies, ThmVertexReport &out, std::string &why);
  /// The distortion factor R(E) of experiment `name` (WorkingCopy::ThmDistortionTable).
  bool GetThmDistortion(const std::string &name, const vector_r &energies, ThmDistortionReport &out,
                        std::string &why);

  /*!
   * Per-point sensitivities d(model)/d(theta) of the calculated segments, for
   * covariance uncertainty bands: sigma^2 = g^T C g (SAMMY Eq. IV E4.2).
   *
   * Columns are the free *R-matrix* parameters -- level energies and reduced
   * width amplitudes, in packed order -- which is exactly what
   * output/covariance.dat spans; normalizations and energy shifts are omitted
   * because no calculated observable depends on them.  Rows follow the segment
   * and point order of UpdateSegments / GET_CALCULATED_SEGMENT, so row k of
   * segment s belongs to calculated point k of segment s.
   *
   * Input: the non-fixed RWA parameters, as for UpdateSegmentsRWA.  Returns
   *   [ nSegments, nCols, nPoints_0 .. nPoints_{nSeg-1}, G row-major ],
   * with G holding sum(nPoints) rows of nCols, or [ -1 ] if a point is outside
   * the supported analytic path.
   *
   * One reverse-mode adjoint per point gives that point's whole row, so this
   * costs about two forward evaluations regardless of the parameter count --
   * against the 2*nCols forward passes a finite-difference band would need.
   */
  vector_r CalculateModelGradientsRWA(const vector_r &params);

  /*!
   * Coulomb wave functions on a requested energy grid.
   *
   * Request: [pairKey, l, 2J (< 0: none; required for a pair with a spin-orbit term, refused otherwise), radius,
   * nE, E_1 ... E_nE], energies in MeV (centre of mass), radius in fm.  A radius of zero means "use the pair's own channel
   * radius", which is where a penetrability or a hard-sphere phase is wanted.
   *
   * Response: [nE, then per energy: F, dF, G, dG, P, S, deltaHS], with P the
   * penetrability, S the shift function and deltaHS the hard-sphere phase shift
   * in radians.  Whether the values come from the accurate Coulomb routine,
   * from GSL, or from Numerov integration through a nuclear potential follows
   * the run's own configuration -- so this is also how one sees what the hybrid
   * model does to the external region.
   */
  vector_r GetCoulombFunctions(const vector_r &request) const;

  /*!
   * The box states of the potential of pair `pairKey` in the partial wave (l, 2J) (2J < 0: none; needed when the
   * potential depends on J): the eigenvalues E_p (MeV, c.m.) in [eMin, eMax] of the radial equation inside `radius`
   * (fm; <= 0: the pair's radius) with r u'/u = `boundary` at it, their node numbers and residues gamma_p^2 (MeV), the
   * poles of the interior R-function (physics/ InteriorBoxStates; potential_background.md section 1).  Throws
   * std::invalid_argument for no such pair, no potential, a J needed or impossible.
   */
  std::vector<azure2::physics::BoxState> GetPotentialBoxStates(int pairKey, int l, int twoJ, double radius,
                                                               double boundary, double eMin, double eMax) const;
  /*!
   * The bound state of the potential of pair `pairKey` in (l, 2J) nearest to `energy` (MeV, c.m., < 0) within
   * `window` (MeV): {found (1/0), E (MeV, c.m.), ANC (fm^-1/2, of the normalised state with the potential's own
   * exterior)} (physics/ NearestEigenvalue, PotentialBoundStateANC).  The same throws as GetPotentialBoxStates.
   */
  std::vector<double> GetPotentialBoundState(int pairKey, int l, int twoJ, double energy, double window) const;
  /*!
   * The scattering length and effective range of the potential of pair `pairKey` alone in (l, 2J), from the
   * effective-range expansion of its own phase shifts near threshold (physics/ PotentialEffectiveRange: the
   * Coulomb-modified expansion for a charged pair, l = 0 only; k^(2l+1) cot delta for a neutral one), with the window,
   * the spread of the extrapolation and the number of bound states (potential_background.md section 13.1).  The same
   * throws as GetPotentialBoxStates; a refused expansion has ok = false and its reason.
   */
  azure2::physics::EffectiveRange GetPotentialEffectiveRange(int pairKey, int l, int twoJ) const;
  /*!
   * The depth of the potential of pair `pairKey` in (l, 2J) for the scattering length `a` (physics/
   * DepthForScatteringLength), or, when `r` is finite, its depth and Gaussian width for a and the effective range r
   * (DepthWidthForEffectiveRange), on the branch of the present number of bound states (potential_background.md
   * section 13.2, 13.4).  The answer as DepthWidthForRange (width_fm = the present width for the depth alone); found =
   * false with the reason when there is none.  The same throws as GetPotentialBoxStates.
   */
  azure2::physics::DepthWidthForRange GetPotentialDepthFor(int pairKey, int l, int twoJ, double a, double r) const;
  /*!
   * u(r) of the potential of pair `pairKey` in (l, 2J) (physics/ PotentialWaveFunction.h): `state` 0 the box state at
   * `energy` = E_p (normalised on [0, radius]), 1 the bound state nearest `energy` < 0 within 2 MeV (normalised on
   * [0, inf), to r_max), 2 the scattering wave at `energy` > 0 (cos delta F + sin delta G beyond r_m, to r_max); `radius`
   * <= 0: the pair's (the bound state matched at min(radius, r_m)).  The same throws as GetPotentialBoxStates, and
   * std::invalid_argument for a bound state not found.
   */
  azure2::physics::RadialWave GetPotentialWaveFunction(int pairKey, int l, int twoJ, int state, double energy, double radius,
                                                       double rMax) const;

  /*!
   * External-capture integrals on a requested energy grid.
   *
   * Request: [pairKey, nE, E_1 ... E_nE].  Every external-capture pathway the
   * compound nucleus generates from that entrance pair is evaluated at every
   * energy.
   *
   * Response: [nPathways, nE, then per pathway six descriptors
   * (li, lf, 2*si, 2*sf, multipolarity, radiationType) followed by 2*nE numbers
   * (real, imaginary part of the integral at each energy).
   *
   * These are the integrals the capture cross section is built from, and they
   * are the most expensive thing in a capture calculation --- which is why they
   * are cached.  Exposing them makes both facts checkable from a script.
   */
  vector_r GetECIntegrals(const vector_r &request) const;

  /// What FitWithEngine is asked: a row of the fitter table (Fitters.h) and its controls.
  struct EngineFitRequest {
    std::string method;            ///< a row's name (Fitters())
    bool minos = false;            ///< MINOS after the fit (rows with minos)
    vector_r x0;                   ///< the free start vector (fit basis); empty: the session's values
    unsigned int maxCalls = 0;     ///< MIGRAD's and NLopt's call limit; 0: none
    int xErrorPasses = 3;          ///< with x errors: the most fit passes (FitControl::xErrorPasses)
    FitProgressSink progress;      ///< every progress record (thread-safe); may be empty
    const std::atomic<bool> *stop = nullptr;  ///< the caller's stop request
  };
  /// What it gives: the fitter's record, and the objective at the end point from one evaluation (the program's
  /// "Total Chi-Squared"), the fitter's lines as text.
  struct EngineFit {
    FitResult result;
    double objective = 0.0;
    std::string log;
  };
  /*!
   * The program's fit on this session's objective (docs/upgrade/fit.md; AZUREAPIFit.cpp): the parameter vector as
   * the program makes it, at the session's values (x0 for the free ones), with <parameterSettings> applied as the
   * program applies it; the row's function; HESSE after a MIGRAD row; MINOS when asked; one evaluation at the end
   * point (the session's buffer then holds its model values).  Writes no file.  The session's parameter values are
   * not changed; a MIGRAD row on a relvector data covariance re-freezes its model at the fitted point, as the program
   * does.  Throws std::invalid_argument for an unknown method, MINOS on a row without it, or a wrong x0.
   */
  EngineFit FitWithEngine(const EngineFitRequest &request);

  /*!
   * Coulomb-function cache counters, aggregated over threads.
   *
   * Response: [queries, hits, entries, keys, disabledKeys, threads].
   */
  vector_r GetCacheStats() const;


 private:
  /// The arrays of UpdateSegments* (the model value of every point, its E1 / E2 parts, frame and coefficients) for
  /// the hand-over already made into the session's compound and data.  Returns the number of segments reported.
  int ReportSegments(const CompoundSystem *localCompound, WorkingCopy *localData);
  /// The nuisance priors of <parameterSettings> (useAsNuisance), read once: chi^2 and gradient at the full vector,
  /// without the parameters of the prior covariance (D3).
  double NuisanceChi2(const vector_r &full);
  void AddNuisanceGradient(const vector_r &full, vector_r &gradFull);
  bool NuisancePriorOf(int f, double &nominal, double &sigma);
  /// The list of those priors at the full vector (NuisancePriorsOf, DiagonalPriors.h): index f, value full[f].
  DiagonalPriors NuisancePriors(const vector_r &full);
  /// The fit's settings, read once per model: <parameterSettings> applied to a scratch parameter set (not to the
  /// session's parameters), from which come the nuisance priors, the fit's limits (GetParameterBounds) and the
  /// support of the posterior (OutsideSamplerSupport).
  void ReadFitSettings();
  std::unique_ptr<AZUREParams> nuisanceParams_;
  std::unique_ptr<ParameterLimitsManager> nuisance_;
  bool nuisanceRead_ = false;
  /// Drops compound_, deletes data_ and makes an empty new one, and drops what was derived from the old ones (the
  /// nuisance manager): the one place a model is replaced (Initialize, RebuildImpl).
  void ReplaceModel();
  /// Shared body of SetRadius and Rebuild: refill from the .azr with every radius override in \p radii.
  bool RebuildImpl(const std::map<int, double> &radii);
  /// Which set-up of the session's model SetUpModel makes: the first (Initialize, again after a mode switch) or a
  /// rebuild (RebuildImpl: SetRadius, Rebuild).
  enum class ModelSetUpOccasion { kFirst, kRebuild };
  /// The session's compound system and data, made anew (ReplaceModel) by SetUpCompoundSystem with the session's one
  /// data set-up and the channel-radius overrides \p radii; the levels moved into state_ and inputs_.  Its data
  /// set-up: the data sets, or the extrapolations, or the rate's pairs (Config::CALCULATE_REACTION_RATE), refused as
  /// the program refuses them (a data set-up with no segments and no model data; extrapolations with no point).
  /// What \p occasion changes is named at the top of its body.  The refusing step, or kNone.
  CompoundSetUp::Refusal SetUpModel(ModelSetUpOccasion occasion, const std::map<int, double> &radii);
  /// Read and match the prior parameter covariance onto names_ / fixed_ (data mode only) and hand it to the data
  /// object; false (ERROR printed) when the file is refused.
  bool SetUpPriorCovariance();
  /// Channel-radius overrides set through SetRadius, applied on every (re)build.
  std::map<int, double> radiusOverrides_;


  /*!
   * Analytic reverse-mode gradient of the data chi-squared w.r.t. the energy and
   * reduced-width (gamma) parameters, accumulated into the energy/gamma entries
   * of gradFull; the data-term normalization gradient is accumulated into the
   * norm entries.  Returns false (touching nothing) if any data point is outside
   * the supported analytic path, so the caller falls back to finite differences.
   *
   * On success also returns, via chi2Out, the data chi-squared -- a free
   * byproduct of the forward model the adjoint already evaluates at every point,
   * consistent with the gradient (same per-point residual). Left untouched when
   * the analytic path bails.
   */
  bool Chi2GradEGammaNorm(const vector_r &fullParams, vector_r &gradFull,
                          double &chi2Out);

  /// Fill the canonical compound/data from a full RWA vector (R-matrix
  /// parameters, norms, energy shifts, and the Brune shift functions).
  void FillFromFullRWA(const vector_r &full);

  /*!
   * Forward model and data chi-squared on the already-filled compound/data: every point's model value into the
   * session's Results, then the objective's own data terms (Objective::DataChi2: T1 with the profiled norms and the
   * THM profiles, T2), which store each segment's chi^2 and a profiled norm's optimum in Results::objective.  No
   * penalties.  If res is given it receives the standardized residual (m - n d)/(n e) of every point (0 where
   * e = 0), in the row order of ComputeResidualJacobian -- with the profiled n, so that sum r^2 is the returned
   * chi-squared to rounding (without a data covariance; with one, the caller whitens the rows).
   */
  double EvaluateFilledChi2(vector_r *res);
  /// The model pass of EvaluateFilledChi2 alone: every point's model value into the session's Results, no data term
  /// (for CalculateObjectiveRWA and EvaluateObjectiveRWA, whose Objective::Chi2 walks the data once itself).
  void EvaluateFilledModel();
  /// Park's J > 0 wall, the abundance priors and the scattering-length chi^2 on the filled compound: the terms
  /// both CalculateChi2RWA and CalculateChi2Physical add to EvaluateFilledChi2.
  double FilledModelPenalties();

  /// Residuals and d r/d(packed parameter) of the points of one THM segment.
  /// THM (HOES) rows of the residual Jacobian; see ::ComputeTHMRows (AZUREGrad.h).
  typedef ::THMRows THMRows;
  std::vector<THMRows> ComputeTHMRows(const vector_r &full, const ParamIndexMap &pmap);

  // Configuration
  Config &configure_;
  WorkingCopy *data_;
  /// The session's compound system, made finished and constant by its set-up (Initialize, RebuildImpl:
  /// SetUpCompoundSystem); null before it and after a refused one.
  std::unique_ptr<const CompoundSystem> compound_;
  std::unique_ptr<LevelState> state_;
  std::unique_ptr<LevelInputs> inputs_;
  // The results of this session's evaluations (results()), written by the (non-const) evaluations.
  azure2::Results results_;

  // Parameters
  std::vector<bool> fixed_;
  std::vector<std::string> names_;
  std::vector<ParameterRecord> records_;  ///< what each parameter is (AZUREParams::Records), in the order of names_
  vector_r all_, all_rwa_, values_, values_rwa_, norms_, normsErrors_;

  // Data
  std::vector<vector_r> dataConv_;
  std::vector<vector_r> dataEnergies_;
  std::vector<vector_r> dataAngles_;
  std::vector<vector_r> dataSegments_;
  std::vector<vector_r> dataSegmentsErrors_;
  std::vector<vector_r> dataExcitationEnergies_;

  std::vector<vector_r> calculatedConv_;
  std::vector<vector_r> calculatedEnergies_;
  std::vector<vector_r> calculatedAngles_;
  std::vector<vector_r> calculatedAngularDists_;
  std::vector<vector_r> calculatedSegments_;
  std::vector<vector_r> calculatedSegmentsE1_;
  std::vector<vector_r> calculatedSegmentsE2_;
  std::vector<vector_r> calculatedExcitationEnergies_;
};

#endif