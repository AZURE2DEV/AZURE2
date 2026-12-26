#ifndef AZURECALCMCMC_H
#define AZURECALCMCMC_H

#include "numcmc/mcmc.h"
#include "Constants.h"
#include "LevelInputs.h"
#include "LevelState.h"
#include "ObservedLevelTable.h"
#include "InferenceTypes.h"
#include "PosteriorSupport.h"
#include "StatePool.h"
#include "WorkingData.h"
#include <atomic>
#include <functional>
#include <random>
#include <vector>
#include <memory>
#include <mutex>
#include <stack>
#include <string>

class Config;
class WorkingCopy;
class CompoundSystem;
#include "InferenceTypes.h"

/// A function class to perform MCMC Bayesian calculation of parameters

/*!
 * The AZURECalcMCMC function class calculates the log-likelihood based on a
 * parameter set for all available data, and returns a log-probability value.
 * This function class is what the MCMC sampler calls repeatedly during the
 * Bayesian sampling process to explore the parameter space.
 *
 * The log-probability is -1/2 x the fit's objective (Objective.h), term by term, plus the normalisation of the
 * Gaussian priors it takes as log-priors, and -infinity outside the support (docs/upgrade/objective.md section 6).
 *
 * A run's state (the sample file, the step, the best walker) belongs to the RunMCMCSampling call; the callbacks and
 * the stop request belong to this object.  Two samplers in one process share nothing.
 */

/// A walker's levels: the state an evaluation fills, and the inputs a transformation from the observed basis writes
/// (LevelState.h, LevelInputs.h).  The sampler holds its own; each evaluation and snapshot runs on a copy.
struct WalkerLevels {
  LevelState state;
  LevelInputs inputs;
};

/// What the evaluations of a sampler run on, owned by whoever runs the sampler (the program's run, a session, a
/// test) and lent to it, as the evaluations that take from it are const: the idle levels of the walkers evaluated
/// at the same time, and the idle working copies, each with the buffer it writes.
struct SamplerStates {
  StatePool<WalkerLevels> levels;
  StatePool<WorkingData> data;
};

class AZURECalcMCMC {
 public:
  /*!
   * The AZURECalcMCMC object is created with reference to an WorkingCopy and CompoundSystem object (shared and constant; the
   * caller outlives this object) and the caller's levels, which it copies into its own.  `states` holds what the
   * walkers' evaluations run on: the caller's, as the evaluations that take from it are const.
   * The runtime configurations are also passed through a Config structure.
   */
  AZURECalcMCMC(WorkingCopy *data, const CompoundSystem *compound, const LevelState &state, const LevelInputs &inputs,
                SamplerStates &states, const Config &configure) :
    configure_(configure),
    levels_{state, inputs},
    states_(states),
    parametersInitialized_(false) {
    data_ = data;
    compound_ = compound;
  };

  ~AZURECalcMCMC() {};

  /*!
   * Log-likelihood function for MCMC sampler with physical parameters (no priors).
   * Handles physical parameters like AZUREAPI::UpdateSegments.
   */
  double LogLikelihoodPhysical(const std::vector<double> &physicalParams) const;

  /*!
   * Log-likelihood function for MCMC sampler with RWA parameters (no priors).
   * Handles RWA parameters directly.
   */
  double LogLikelihood(const std::vector<double> &rwaParams) const;

  /*!
   * Log-probability function for MCMC sampler with physical parameters.
   * Handles physical parameters like AZUREAPI::UpdateSegments.
   */
  double LogProbabilityPhysical(const std::vector<double> &physicalParams) const;

  /*!
   * Run MCMC sampling with specified parameters.
   *
   * energySpreadKeV bounds the initial walker spread of the level-energy
   * parameters in keV.  Level energies must not be scattered by a percentage of
   * their value the way widths are: a few tens of keV of scatter puts walkers on
   * completely different resonance structures and the ensemble never contracts.
   *
   * The start is checked before any step: under Park's parametrization a
   * level with J <= 0 at the starting point is named in a warning (the prior
   * excludes J < 0, so walkers near it are rejected), and if no walker of the
   * initial ensemble has a finite posterior probability the run is refused:
   * such an ensemble carries no information on the posterior, every walker
   * stays where it started unless a blind stretch move happens to land inside
   * the support, and the "chain" would be the start repeated with acceptance
   * 0.  A refused run writes no samples (a samples.mcmc it created is
   * removed) and leaves walkers.mcmc alone.
   *
   * Returns false when the run was refused or failed, true when it ran
   * (completed, stopped early on request, or was already complete).
   */
  bool RunMCMCSampling(int nwalkers, int nsteps, const std::vector<double> &initialParams,
                       std::vector<std::vector<double>> &samples, double chainSpreadPercent = 1.0, int nthreads = 1, bool useRWA = false,
                       double energySpreadKeV = 1.0);

  /// What RunMCMCSampling does before its first step: the parameter layout from `initialParams` (the varying
  /// parameters in the basis `useRWA` says), the automatic priors, the prior covariance.  False when the prior
  /// covariance is refused (ERROR printed).
  bool PrepareRun(const std::vector<double> &initialParams, bool useRWA);
  /// C of ln P = -chi^2/2 + C (objective.md section 6): the normalisation of the Gaussian log-priors this sampler
  /// applies, -sum ln(sigma sqrt(2 pi)) - 1/2 ln det(2 pi C_prior).  Valid after PrepareRun.
  double LogPriorNormalisation() const;

  /// The log-posterior at a point of the sampled (varying) parameters, as the sampler evaluates it: the log-prior,
  /// then, inside the support, the log-likelihood.  RunMCMCSampling (or UpdateParameterVectors and BuildAutoPriors)
  /// must have set the parameters up.
  double LogProbability(const std::vector<double> &params, bool useRWA) const;

  /*!
   * Set prior information for parameters.
   *
   * Indexed over the *varying* (non-fixed) parameters, in AZUREParams order.
   * Entries belonging to normalizations and energy shifts are subsequently
   * overwritten by BuildAutoPriors(), which derives them from the data.
   */
  void SetPriors(const std::vector<double> &priorMeans,
                 const std::vector<double> &priorStds,
                 const std::vector<bool> &usePriors);

  /*!
   * Classify every varying parameter and derive the automatic Gaussian priors
   * for normalizations and energy shifts from the experimental errors quoted in
   * the segment definitions.
   *
   * The priors reproduce exactly the chi-squared penalties that AZURECalc adds
   * during a Minuit fit -- ((norm - nominal)/(nominal/100 * normError))^2 and
   * ((shift - nominal)/shiftError)^2 -- so a posterior mode coincides with a
   * fit minimum.  Level energies and widths are left to the user, since no
   * error on them is implied by the data; so are THM coherent backgrounds
   * (uniform unless the caller set a prior for them).
   *
   * Each parameter is classified by its name in the parameter vector
   * (energy_<n>, width_<n>_<c>, segment_<k>_norm, segment_<k>_energy_shift,
   * segment_<k>_energy_shift_sqrt, cbkg_...), so the classification has the
   * vector's length and order whatever blocks it holds: a free THM norm is
   * profiled and has no entry, a coherent background has one.
   *
   * Requires UpdateParameterVectors() to have run first.
   */
  void BuildAutoPriors(bool useRWA = true);

  /*!
   * Parameter kind of each varying parameter; empty until BuildAutoPriors().
   */
  const std::vector<ParamKind> &VaryingParamKinds() const { return freeKinds_; };

  /*!
   * Calculate log-prior contribution for given parameters.
   */
  double CalculateLogPrior(const std::vector<double> &params) const;

  /*!
   * Load existing samples from CSV file for resume capability.
   */
  void LoadExistingSamples(const std::string &filename, std::vector<std::vector<double>> &samples) const;

  /// After every step: (step, steps of this run, best walker's ln P, ln L, ln prior).
  using ProgressCallback = std::function<void(int, int, double, double, double)>;
  /// After every step: (absolute step, samples this run will have written).
  using IterationCallback = std::function<void(int, int)>;
  /// The callbacks of this sampler's runs (the CLI's progress line); empty for none.
  void SetProgressCallback(ProgressCallback callback);
  void SetIterationCallback(IterationCallback callback);
  /// Ends the running RunMCMCSampling after the step in progress (any thread may call it; a run clears it at its
  /// start).  The run writes its walkers, as on completion, and returns true.
  void RequestStop() { stopRequested_ = true; }
  /// Whether RunMCMCSampling returns the chain in `samples` (true, the default) or leaves it empty (false): the
  /// chain is in samples.mcmc either way, and kept in memory it grows with every step (a row per walker and step,
  /// then a copy of the file's rows at the end).  The program and pyazr read the file and do not keep it.
  void SetKeepChain(bool keep) { keepChain_ = keep; }
  /// The rows of samples.mcmc after the last RunMCMCSampling that ran (its steps times the walkers; a continued
  /// chain's earlier steps included).
  long long SampleRows() const { return sampleRows_; }

  /*!
   * Returns a reference to the Config structure.
   */
  const Config &configure() const { return configure_; };
  /*!
   * Returns a pointer to the WorkingCopy object.
   */
  WorkingCopy *data() const { return data_; };
  /*!
   * Returns a pointer to the CompoundSystem object.
   */
  const CompoundSystem *compound() const { return compound_; };

  /*!
   * See Minuit2 documentation for an explanation of this function.
   */
  void SetErrorDef(double def) { theErrorDef = def; };

  /*!
   * Calculate log-likelihood from chi-squared
   */
  double CalculateLogLikelihood(const vector_r &p) const;

  /*!
   * Calculate log-likelihood from physical parameters (like AZUREAPI::UpdateSegments)
   */
  double CalculateLogLikelihoodPhysical(const vector_r &physicalParams) const;

  /*!
   * Update parameter vectors for parameter transformation handling
   */
  void UpdateParameterVectors(const vector_r &initialParams);

  /*!
   * Park's parametrization: the R-matrix levels whose J = 1 - sum gamma^2
   * dS/dE is not positive at the varying-parameter point \p p (RWA or
   * physical, as \p useRWA says), each as its label with its J.  \p filled
   * is false when the point could not be turned into a level matrix at all
   * (a transformation that fails).
   */
  std::vector<std::string> ParkNonPositiveLevels(const std::vector<double> &p, bool useRWA,
                                                 bool &filled) const;

  /*!
   * Reconstruct full parameter array from varying physical parameters (for output file writing)
   */
  vector_r ReconstructFullParametersPhysical(const std::vector<double> &varyingParams) const;

  /*!
   * Reconstruct full parameter array from varying RWA parameters (for output file writing)
   */
  vector_r ReconstructFullParameters(const std::vector<double> &varyingParams) const;

  /// The copies an evaluation runs on (AZURECalc::GetPooledState): an idle one or a new copy of the sampler's levels
  /// (of its working copy), returned after use.
  WalkerLevels *GetPooledLevels() const;
  WorkingData *GetPooledData() const;
  void ReturnPooledLevels(WalkerLevels *walker) const;
  void ReturnPooledData(WorkingData *obj) const;

 private:
  struct Run;  // the state of one RunMCMCSampling call (AZURECalcMCMCRun.h)
  /// The log-likelihood of a filled compound and working copy at the fit's vector p (both returned to the pools).
  double LogLikelihoodOfFilled(WalkerLevels *walker, WorkingData *working, const vector_r &p) const;
  /// The support of the posterior in the parameters (docs/upgrade/objective.md section 6): every varying component of
  /// the fit's vector `fitVector` (all parameters, the fit's order) inside the limits the fit gives it
  /// (PosteriorSupport::Contains, the rule).  Called in both sampling bases.
  bool InsideFitLimits(const vector_r &fitVector) const;
  /// The fit's vector at an observed-basis point: the amplitudes and energies of `transformed` (a compound filled
  /// from the observed vector and transformed in), the data parameters from the tail of `observedFull` (`copy`: the
  /// evaluation's working copy, whose layout gives the tail's start).
  vector_r FitVectorOfObserved(const WalkerLevels &transformed, WorkingCopy *copy, const vector_r &observedFull) const;
  /// A walker's start, drawn in the sampled basis, inside the fit's limits (InsideFitLimits after the conversion of
  /// an observed-basis point; a point whose conversion fails counts as inside: its posterior is zero as before).
  bool StartInsideFitLimits(const std::vector<double> &sampled, bool useRWA) const;
  /// The initial ensemble: `nwalkers` points drawn from Gaussians of widths `spread` about `centre` (the sampled
  /// basis), each drawn again while it lies outside the fit's limits (SamplerSupport.cpp).
  std::vector<std::vector<double>> DrawInitialEnsemble(int nwalkers, const std::vector<double> &centre,
                                                       const std::vector<double> &spread,
                                                       std::default_random_engine &generator, bool useRWA) const;
  /// One completed step into the run's sample file and best walker; after it, the callbacks and snapshot files.
  void RecordStep(Run &run, int step, const std::vector<std::vector<double>> &positions,
                  const std::vector<double> &logps) const;
  void AfterStep(const Run &run, int step, int totalSteps) const;
  /// The observed levels at the start vector (all_rwa_), which a snapshot of a chain sampled in the RWA basis
  /// reports in its parameters.out (the levels of the snapshot's own vector are not transformed there).
  ObservedLevelTable StartObservedLevels() const;

  const Config &configure_;
  WalkerLevels levels_;  ///< the sampler's own: the start vector's (UpdateParameterVectors), the seed of the copies
  SamplerStates &states_;  ///< the caller's
  WorkingCopy *data_;
  const CompoundSystem *compound_;
  double theErrorDef;

  // Parameter vectors for physical parameter handling, set by UpdateParameterVectors
  vector_r all_physical_;
  vector_r physical_;
  vector_r rwa_;
  vector_r all_rwa_;
  vector_r all_indexes;
  std::vector<bool> fixed_;
  // Name and kind (its record's) of every parameter (fixed or not), in the order of fixed_
  std::vector<std::string> paramNames_;
  std::vector<ParamKind> paramKinds_;
  // Which level each level number names (AZUREParams::LevelKeys), for param.mcmc's #levels line
  std::vector<std::string> levelKeys_;
  bool parametersInitialized_;
  // The fit's limits of each varying parameter: the support of the posterior (InsideFitLimits), set by
  // UpdateParameterVectors.
  PosteriorSupport support_;

  ProgressCallback progressCallback_;
  IterationCallback iterationCallback_;
  std::atomic<bool> stopRequested_{false};
  bool keepChain_ = true;
  long long sampleRows_ = 0;

  // Prior information for Bayesian analysis, indexed over varying parameters
  std::vector<double> priorMeans_;
  std::vector<double> priorStds_;
  std::vector<bool> usePriors_;

  // ParamKind of each varying parameter, filled by BuildAutoPriors()
  std::vector<ParamKind> freeKinds_;

  // Prior parameter covariance (<config> priorCovariance=): a multivariate Gaussian on its parameters, which replaces
  // their own diagonal (automatic or user) priors; set up by SetUpPriorCovariance() at the start of a run.
  std::shared_ptr<const PriorCovariance> priorCov_;
  bool useRWA_ = true;
  /// Read and match the prior covariance; false (ERROR printed) when it is refused, or names a level parameter in a
  /// physical-parameter run (the prior is in the param.sav space, the RWA one).
  bool SetUpPriorCovariance(bool useRWA);
};

#endif
