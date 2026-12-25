#include "InputFiles.h"
#include "TargetEffect.h"
#include "ApparatusParameters.h"
#include "AdaptiveIntegrationGrid.h"
#include "azure2/experiment/LayoutBase.h"
#include <sstream>
#include <iostream>
#include <cctype>
#include <cstdlib>
#include <algorithm>
#include <cmath>

/*!
 * Builds the effect from its spec (experiment/'s SetupSpecs.h).  A spec that is not active gives an inactive effect
 * with the defaults; the blocks' consistency (density fit, Doppler fit) is checked here and reported through
 * HasDensityFitError / HasDopplerError.
 */

TargetEffect::TargetEffect(const azure2::experiment::TargetEffectSpec &line, const Config &configure)
    : targetName_(line.targetName) {
  // Straggling off; a coefficient of 0 means Bohr straggling when it is on (0.04 keV^1/2 before 2026-10-27)
  isStraggling_ = false;
  stragglingCoefficient_ = 0.0;

  // Initialize adaptive grid parameters to defaults
  // Same defaults as AdaptiveIntegrationGrid::GridConfig (see there).
  {
    AdaptiveIntegrationGrid::GridConfig defaults;
    resonanceWidthMultiplier_ = defaults.resonanceWidthMultiplier;
    pointsPerWidth_ = defaults.pointsPerWidth;
  }

  // An inactive spec (the old reader's line that ended after the parameter count) keeps every default.
  {
    const int numIntegrationPoints = line.numIntegrationPoints;
    const double sigma = line.sigma;
    const double density = line.density;
    const vector_r &parameters = line.stoppingPowerParameters;
    const int numConvCoefficients = (int)line.convolutionCoefficientValues.size();
    const vector_r &convCoefficients = line.convolutionCoefficientValues;

    isQCoefficients_ = line.qCoefficients;
    qCoefficients_ = line.qCoefficientValues;
    isConvCoefficients_ = line.convolutionCoefficients;
    convCoefficients_ = convCoefficients;

    if (line.hasStragglingFlag) {
      isStraggling_ = line.straggling;
      if (line.hasStragglingCoefficient) stragglingCoefficient_ = line.stragglingCoefficient;
    }
    // The quadrature of the sub-point grid, with or without a target (an old line gives it only after its straggling
    // flag; a format-3 `quadrature` field of a beam-only data set has no straggling)
    if (line.hasResonanceWidthMultiplier) {
      resonanceWidthMultiplier_ = line.resonanceWidthMultiplier;
      explicitResonanceWidthMultiplier_ = true;
    }
    if (line.hasPointsPerWidth) pointsPerWidth_ = line.pointsPerWidth;

    for (const azure2::experiment::TargetEffectSpec::ProfileComponent &p : line.beamProfileComponents) {
      BeamProfileComponent c;
      c.xi = p.xi;
      c.omega = p.omega;
      c.alpha = p.alpha;
      c.weight = p.weight;
      beamProfile_.push_back(c);
    }
    beamTpcSigma_ = line.beamTpcSigma;
    beamTruncation_ = line.beamTruncation;
    beamPhotodissociation_ = line.beamDetailedBalance;
    isBeamProfile_ = line.beamProfile;
    sigmaLab_ = line.sigmaLab;
    screeningNominal_ = line.screeningCentre.Or(line.screeningUe);  // the prior's centre (parameter_kinds.md section 4)
    screeningSigma_ = line.screeningSigma;
    screeningError_ = line.screeningMalformed;
    if (line.screening) {
      hasScreening_ = true;
      screeningVary_ = line.screeningVary;
      screeningUe_ = line.screeningUe;
    }
    const std::string &densitySigmaToken = line.densitySigmaText;
    const bool densityFitRead = line.densityFit;
    const double densityMaxRead = line.densityMax;
    densityVary_ = line.densityVary;
    densityFitError_ = !line.densityReadError.empty();
    densityFitErrorText_ = line.densityReadError;
    densityGroup_ = line.densityGroup;
    dopplerTemperature_ = line.dopplerTemperature;
    dopplerRows_ = line.dopplerRows;
    dopplerGroup_ = line.dopplerGroup;
    dopplerError_ = !line.dopplerReadError.empty();
    dopplerErrorText_ = line.dopplerReadError;
    isDoppler_ = line.doppler;
    const std::string &dopplerVaryToken = line.dopplerVaryText;
    const std::string &dopplerSigmaToken = line.dopplerSigmaText;
    const std::string &dopplerMaxToken = line.dopplerMaxText;
    const bool dopplerFitRead = line.dopplerFit;
    udrFile_ = line.udrFile;
    udrOpenPath_ = configure.OpenPath(line.udrFile);
    udrFlightPath_ = line.udrFlightPath;
    udrBurstFwhm_ = line.udrBurstFwhm;
    udrChannelWidth_ = line.udrChannelWidth;
    udrCentred_ = line.udrCentred;
    isUdr_ = line.udr;

    const std::string &stoppingPowerEq = line.stoppingPowerEquation;
    const std::string &convolutionEq = line.convolutionEquation;

    isActive_ = line.active;
    datasetKeys_ = line.datasetKeys;
    numIntegrationPoints_ = numIntegrationPoints;
    isConvolution_ = line.convolution;
    sigma_ = sigma;
    isTargetIntegration_ = line.targetIntegration;
    density_ = density;
    // density 0 (or negative) with target integration = an infinitely thick target (IsThickTarget)
    isThickTarget_ = isTargetIntegration_ && !(density_ > 0.0);
    isLayerYield_ = line.layerYield && isTargetIntegration_ && !isThickTarget_;
    if (densityFitRead || (!densityGroup_.empty() && !densityFitError_)) {
      if (!isTargetIntegration_ || isThickTarget_) {
        densityFitError_ = true;
        densityFitErrorText_ = "densityfit / densitygroup need target integration with a density > 0 (a thin target)";
      } else if (isBeamProfile_ || isUdr_) {
        densityFitError_ = true;
        densityFitErrorText_ = "densityfit / densitygroup cannot be combined with a beam profile or a UDR kernel";
      }
    }
    if (densityFitRead && !densityFitError_) {
      const bool percent = densitySigmaToken.back() == '%';
      const std::string number = percent ? densitySigmaToken.substr(0, densitySigmaToken.size() - 1) : densitySigmaToken;
      char *end = nullptr;
      const double s = std::strtod(number.c_str(), &end);
      if (number.empty() || end == number.c_str() || *end != '\0' || !(s >= 0.0)) {
        densityFitError_ = true;
        densityFitErrorText_ = "the densityfit sigma \"" + densitySigmaToken + "\" is not a non-negative number or percentage";
      } else {
        hasDensityFit_ = true;
        densityCentre_ = line.densityCentre.Or(density_);
        densitySigma_ = percent ? s / 100.0 * densityCentre_ : s;
        // the grids span the largest density the fit is expected to reach (see HasDensityFit), laid out from the
        // prior's centre or the start (LayoutBase.h)
        const double gridMax = densityMaxRead > 0.0 ? densityMaxRead : 0.0;
        const azure2::experiment::LayoutBase base =
            azure2::experiment::ChooseLayoutBase(azure2::experiment::kDensitySpan, density_, line.densityCentre,
                                                 densityVary_, densitySigma_, gridMax, targetName_ + ".areal_density",
                                                 "atoms/cm2");
        densityLayoutBase_ = base.value;
        layoutDensity_ = azure2::experiment::kDensitySpan.Highest(densityLayoutBase_, densitySigma_, gridMax);
        if (!base.note.empty()) configure.Note(base.note);
        if (densityMaxRead > 0.0 && !(densityMaxRead > density_)) {
          densityFitError_ = true;
          densityFitErrorText_ = "the densityfit maximum must be above the line's density";
        }
      }
    }
    if (dopplerFitRead && !dopplerError_) {
      auto number = [](const std::string &tok, double &v) {
        char *end = nullptr;
        v = std::strtod(tok.c_str(), &end);
        return !tok.empty() && end != tok.c_str() && *end == '\0' && std::isfinite(v);
      };
      const std::string form = "a doppler block is 'doppler T' or 'doppler T vary sigma [Tmax]': ";
      double vary = -1.0, sigma = -1.0, tmax = 0.0;
      if (!number(dopplerVaryToken, vary) || !(vary == 0.0 || vary == 1.0)) {
        dopplerError_ = true;
        dopplerErrorText_ = form + "vary \"" + dopplerVaryToken + "\" is not 0 or 1";
      } else if (!number(dopplerSigmaToken, sigma) || !(sigma >= 0.0)) {
        dopplerError_ = true;
        dopplerErrorText_ = form + "sigma \"" + dopplerSigmaToken + "\" is not a non-negative number (K)";
      } else if (!dopplerMaxToken.empty() && (!number(dopplerMaxToken, tmax) || !(tmax > dopplerTemperature_))) {
        dopplerError_ = true;
        dopplerErrorText_ = form + "Tmax \"" + dopplerMaxToken + "\" must be a temperature above T (K)";
      } else {
        dopplerFit_ = true;
        dopplerVary_ = (vary == 1.0);
        dopplerCentre_ = line.dopplerCentre.Or(dopplerTemperature_);
        dopplerSigma_ = sigma;
        dopplerTmax_ = tmax > 0.0 ? tmax : 0.0;
        // the grids span the largest temperature the fit is expected to reach (see HasDopplerFit), laid out with
        // the pieces from the prior's centre or the start (LayoutBase.h)
        const azure2::experiment::LayoutBase base =
            azure2::experiment::ChooseLayoutBase(azure2::experiment::kDopplerSpan, dopplerTemperature_,
                                                 line.dopplerCentre, dopplerVary_, sigma, dopplerTmax_,
                                                 this->DopplerParameterName(), "K");
        dopplerLayoutBase_ = base.value;
        dopplerLayout_ = azure2::experiment::kDopplerSpan.Highest(dopplerLayoutBase_, sigma, dopplerTmax_);
        if (!base.note.empty()) configure.Note(base.note);
      }
    }
    if (dopplerError_) isDoppler_ = false;
    if (isTargetIntegration_) {
      stopping_ = TargetStopping(line.stopping, stoppingPowerEq, parameters, configure);
      const azure2::experiment::StoppingSpec &st = line.stopping;
      hasStoppingScale_ = st.hasScale;
      stoppingScaleNominal_ = st.scale;
      stoppingScaleVary_ = st.scaleVary;
      stoppingScaleSigma_ = st.scalePriorWidth;
      stoppingScaleCentre_ = st.scaleCentre.Or(st.scale);
      // a fitted evaluation's scale without a written prior: the library's stated uncertainty (energy_grid.md 6.2)
      if (st.scaleVary && !st.scaleHasPrior && stopping_.GetSource() == TargetStopping::Source::Evaluation) {
        stoppingScaleSigma_ = stopping_.StatedRelUncertainty() * st.scale;
        stoppingScaleSigmaDefault_ = true;
      }
      // the grids and the limits of a fitted scale: from the prior's centre or the start (LayoutBase.h)
      const azure2::experiment::LayoutBase base =
          azure2::experiment::ChooseLayoutBase(azure2::experiment::kApparatusSpan, st.scale, st.scaleCentre,
                                               st.scaleVary && st.hasScale, stoppingScaleSigma_, 0.0,
                                               "stopping_scale " + st.scaleName, "1");
      stoppingScaleLayoutBase_ = base.value;
      if (!base.note.empty()) configure.Note(base.note);
      stoppingScaleKey_ = st.scaleKey;
      stoppingScaleName_ = st.scaleName;
      stoppingScaleMaterial_ = st.scaleMaterial;
      stoppingScaleProjectile_ = st.scaleProjectile;
    }
    if (isConvCoefficients_) {
      convolutionEq_.Initialize(convolutionEq, numConvCoefficients, configure);
      for (int i = 0; i < numConvCoefficients; i++) {
        convolutionEq_.SetParameter(i, convCoefficients[i], configure);
      }
    }
  }
  this->SelectKernels(line, configure);
}

/*!
 * The effect's kernels (Kernels): the Doppler broadening when the line has one; the resolution kernel the spec names
 * (a table kernel of a format-3 form), else the one the line's blocks select.  A target integration takes the beam
 * spread and the straggling as its own parameters; a second resolution kernel beside it, or two of the beam spread,
 * the beam profile and the UDR, would leave one of them unapplied: refused (HasKernelError).
 */
void TargetEffect::SelectKernels(const azure2::experiment::TargetEffectSpec &line, const Config &configure) {
  using azure2::experiment::KernelNamed;
  if (isDoppler_) kernels_.broadening = KernelNamed("doppler");
  if (!line.kernel.empty()) {
    kernels_.resolution = KernelNamed(line.kernel);
    kernelValues_ = line.kernelParameters;
    // a fitted parameter's grid spans its layout value (ApparatusParameters.h), the others' their value
    kernelFits_ = line.apparatusParameters;
    kernelLayoutValues_ = kernelValues_;
    kernelLayoutBases_ = kernelValues_;
    for (const azure2::experiment::ApparatusParameterSpec &a : kernelFits_) {
      if (a.slot < 0 || a.slot >= (int)kernelLayoutValues_.size()) continue;
      // from the prior's centre or the start (LayoutBase.h); a fixed parameter's grid spans its value
      std::string name;
      for (const auto &part : a.owner) name += (name.empty() ? "" : ".") + part.second;
      const azure2::experiment::LayoutBase base = azure2::experiment::ChooseLayoutBase(
          azure2::experiment::kApparatusSpan, a.value, a.centre, a.vary, a.priorWidth, a.gridMax, name, a.unit);
      if (!base.note.empty()) configure.Note(base.note);
      kernelLayoutBases_[a.slot] = base.value;
      kernelLayoutValues_[a.slot] =
          (a.vary || a.gridMax > 0.0) ? azure2::experiment::kApparatusSpan.Highest(base.value, a.priorWidth, a.gridMax)
                                      : a.value;
    }
    if (!kernels_.resolution) kernelErrorText_ = "no kernel named \"" + line.kernel + "\"";
    if (isTargetIntegration_ || this->IsGaussian() || isUdr_ || isBeamProfile_)
      kernelErrorText_ = "the " + line.kernel + " kernel cannot be combined with a target, a beam spread, a beam profile or a UDR";
    return;
  }
  std::vector<std::string> named;
  if (isTargetIntegration_) named.push_back("target");
  if (this->IsGaussian() && !isTargetIntegration_) named.push_back("gaussian");
  if (isUdr_) named.push_back("udr");
  if (isBeamProfile_) named.push_back("beam_profile");
  if (named.empty()) return;
  kernels_.resolution = KernelNamed(named.front());
  if (named.size() > 1)
    kernelErrorText_ = "one resolution kernel per data set: " + named[0] + " and " + named[1] + " cannot be combined";
}

azure2::experiment::KernelParameters TargetEffect::KernelParametersFor(const Config &configure) const {
  azure2::experiment::KernelParameters p;
  p.gaussian = this->IsGaussian();
  p.sigma.at = [](const void *effect, const void *config, double eCM, double cmFactor) {
    return static_cast<const TargetEffect *>(effect)->SigmaCM(eCM, *static_cast<const Config *>(config), cmFactor);
  };
  p.sigma.owner = this;
  p.sigma.context = &configure;
  p.thickTarget = isThickTarget_;
  p.layerYield = isLayerYield_;
  p.densityFit = hasDensityFit_;
  p.straggling = isStraggling_;
  p.stragglingCoefficient = stragglingCoefficient_;
  p.layoutDensity = this->GetLayoutDensity();
  p.depthStepsPerSigma = configure.foldDepthSteps;
  p.stopping.at = [](const void *effect, const void *config, double eLab, double) {
    const TargetEffect *te = static_cast<const TargetEffect *>(effect);
    return te->StoppingAt(eLab, *static_cast<const Config *>(config), te->stoppingScaleLayoutBase_);
  };
  p.stopping.owner = this;
  p.stopping.context = &configure;
  p.profile = &beamProfile_;
  p.tpcSigma = beamTpcSigma_;
  p.truncation = beamTruncation_;
  p.detailedBalance = beamPhotodissociation_;
  p.flightPath = udrFlightPath_;
  p.dopplerLayoutBase = this->GetDopplerLayoutBase();
  p.dopplerLayout = this->GetDopplerLayoutTemperature();
  p.values = kernelValues_.data();
  p.numValues = static_cast<int>(kernelValues_.size());
  p.layoutValues = kernelLayoutValues_.empty() ? nullptr : kernelLayoutValues_.data();
  return p;
}

/*!
 * Returns true if the target effect was marked as active in the target effects
 * input file, otherwise returns false.
 */

bool TargetEffect::IsActive() const {
  return isActive_;
}

/*!
 * Returns true if the target effect contains Gaussian beam convolution,
 * otherwise returns false.
 */

bool TargetEffect::IsConvolution() const {
  return isConvolution_;
}

/*!
 * Returns true if the target effect contains target integration, otherwise
 * returns false.
 */

bool TargetEffect::IsTargetIntegration() const {
  return isTargetIntegration_;
}

/*!
 * Returns true if the target effect is a beam-profile kernel.
 */

bool TargetEffect::IsBeamProfile() const {
  return isBeamProfile_;
}

/*!
 * Returns true if the effect integrates the observable over sub-points
 * (Gaussian convolution, target integration, energy-dependent convolution or
 * a beam-profile kernel).
 */

bool TargetEffect::IsSubPointEffect() const {
  return kernels_.resolution != nullptr || kernels_.broadening != nullptr;
}



bool TargetEffect::IsUdr() const { return isUdr_; }
const std::string &TargetEffect::GetUdrFile() const { return udrFile_; }
double TargetEffect::GetUdrFlightPath() const { return udrFlightPath_; }
double TargetEffect::GetUdrBurstFwhm() const { return udrBurstFwhm_; }
double TargetEffect::GetUdrChannelWidth() const { return udrChannelWidth_; }
bool TargetEffect::IsUdrCentred() const { return udrCentred_; }

/*!
 * Reads the SAMMY UDR file: free text up to a line containing "-----", then
 * blocks of an energy line (eV; anything after the number is ignored)
 * followed by (time microseconds, density) pairs, blocks separated by blank
 * lines.  Only the blocks whose energy lies within a decade of the requested
 * range, plus the two that bracket it, are kept: the n_TOF files tabulate
 * 600 energies over twelve decades with 9000 points each.
 */

bool TargetEffect::LoadUdrTable(double eMinLab, double eMaxLab, std::ostream &log, bool cached) {
  if (!isUdr_) return false;
  const double keepMin = eMinLab / 10.0, keepMax = eMaxLab * 10.0;
  if (udrTable_ && udrTable_->file == udrFile_ && !udrTable_->energy.empty() &&
      udrTable_->loadedMin <= keepMin && udrTable_->loadedMax >= keepMax)
    return true;
  std::unique_ptr<std::istream> inStream = InputFiles::Open(udrOpenPath_, cached);
  std::istream &in = *inStream;
  if (!in) {
    log << "ERROR: cannot open the user-defined resolution file " << udrFile_ << std::endl;
    return false;
  }
  std::shared_ptr<UdrTable> table = std::make_shared<UdrTable>();
  table->file = udrFile_;
  table->loadedMin = udrTable_ ? std::min(udrTable_->loadedMin, keepMin) : keepMin;
  table->loadedMax = udrTable_ ? std::max(udrTable_->loadedMax, keepMax) : keepMax;
  std::string line;
  bool pastHeader = false;
  // Keep every block inside the range, and the last one below and the first
  // one above it, so that interpolation at the ends has both brackets.
  std::vector<double> pendingTau, pendingR;
  double pendingEnergy = -1.0, belowEnergy = -1.0;
  std::vector<double> belowTau, belowR;
  bool haveAbove = false;
  auto flush = [&]() {
    if (pendingEnergy < 0.0 || pendingTau.size() < 2) { pendingTau.clear(); pendingR.clear(); pendingEnergy = -1.0; return; }
    if (pendingEnergy < table->loadedMin) {
      belowEnergy = pendingEnergy; belowTau.swap(pendingTau); belowR.swap(pendingR);
    } else if (pendingEnergy <= table->loadedMax || !haveAbove) {
      if (belowEnergy >= 0.0 && table->energy.empty()) {
        table->energy.push_back(belowEnergy); table->tau.push_back(belowTau); table->r.push_back(belowR);
        belowEnergy = -1.0;
      }
      if (pendingEnergy > table->loadedMax) haveAbove = true;
      table->energy.push_back(pendingEnergy);
      table->tau.push_back(std::vector<double>()); table->tau.back().swap(pendingTau);
      table->r.push_back(std::vector<double>()); table->r.back().swap(pendingR);
    }
    pendingTau.clear(); pendingR.clear(); pendingEnergy = -1.0;
  };
  while (std::getline(in, line)) {
    if (!pastHeader) {
      if (line.find("-----") != std::string::npos) pastHeader = true;
      continue;
    }
    size_t first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos) { flush(); if (haveAbove) break; continue; }
    if (line[first] == '#') continue;
    const char *s = line.c_str() + first;
    char *end = nullptr;
    double a = std::strtod(s, &end);
    if (end == s) continue;
    while (*end == ' ' || *end == '\t') end++;
    if (*end == '\0' || *end == '#' || *end == '\r' || *end == '!') {
      flush();
      if (haveAbove) break;
      pendingEnergy = a * 1.0e-6;  // eV -> MeV
      continue;
    }
    char *end2 = nullptr;
    double b = std::strtod(end, &end2);
    if (end2 == end) continue;
    if (pendingEnergy >= 0.0) { pendingTau.push_back(a); pendingR.push_back(b); }
  }
  flush();
  if (table->energy.empty()) {
    log << "ERROR: no resolution functions between " << keepMin << " and " << keepMax
        << " MeV in " << udrFile_ << std::endl;
    return false;
  }
  log << "Read " << table->energy.size() << " user-defined resolution functions from "
      << udrFile_ << " (" << table->energy.front() << " - " << table->energy.back() << " MeV)" << std::endl;
  udrTable_ = table;
  return true;
}

/*!
 * Linear interpolation of the two bracketing tabulated functions (both the
 * delay grid and the density, as SAMMY does), then centring, burst/channel
 * convolution and normalisation.
 */

std::shared_ptr<const azure2::experiment::UdrKernel> TargetEffect::BuildUdrKernel(double eLab, double mass,
                                                                                   std::string &refusal) const {
  std::shared_ptr<azure2::experiment::UdrKernel> k = std::make_shared<azure2::experiment::UdrKernel>();
  if (!udrTable_ || udrTable_->energy.empty()) return k;
  const UdrTable &t = *udrTable_;
  size_t hi = 0;
  while (hi < t.energy.size() && t.energy[hi] < eLab) hi++;
  if (hi == 0 || hi == t.energy.size()) {
    size_t i = (hi == 0) ? 0 : t.energy.size() - 1;
    k->tau = t.tau[i];
    k->r = t.r[i];
  } else {
    size_t lo = hi - 1;
    double f = (eLab - t.energy[lo]) / (t.energy[hi] - t.energy[lo]);
    size_t n = std::min(t.tau[lo].size(), t.tau[hi].size());
    k->tau.resize(n);
    k->r.resize(n);
    for (size_t j = 0; j < n; j++) {
      k->tau[j] = (1.0 - f) * t.tau[lo][j] + f * t.tau[hi][j];
      k->r[j] = (1.0 - f) * t.r[lo][j] + f * t.r[hi][j];
    }
  }
  const size_t n = k->tau.size();
  if (n < 2) return k;
  for (size_t j = 0; j < n; j++) if (k->r[j] < 0.0) k->r[j] = 0.0;
  // Centroid of the tabulated function (trapezoid on the piecewise-linear
  // density); SAMMY realigns the function so that its centroid is at zero,
  // the mean delay being part of the nominal flight path.
  if (udrCentred_) {
    double norm = 0.0, first = 0.0;
    for (size_t j = 0; j + 1 < n; j++) {
      double dt = k->tau[j + 1] - k->tau[j];
      norm += 0.5 * (k->r[j] + k->r[j + 1]) * dt;
      first += dt * (k->r[j] * (2.0 * k->tau[j] + k->tau[j + 1]) + k->r[j + 1] * (k->tau[j] + 2.0 * k->tau[j + 1])) / 6.0;
    }
    if (norm > 0.0) {
      double centroid = first / norm;
      for (size_t j = 0; j < n; j++) k->tau[j] -= centroid;
    }
  }
  // Burst (Gaussian, FWHM) and channel width (rectangular) in time, both in
  // nanoseconds on the line; their convolution has the closed form
  // [erf((x + c/2)/(s sqrt2)) - erf((x - c/2)/(s sqrt2))] / (2c).
  const double sigma = udrBurstFwhm_ * 1.0e-3 / 2.3548200450309493;
  // A negative channel width means |n| bins per decade of energy, the
  // logarithmic binning of n_TOF data: a bin then spans t ln(10)/(2n) in
  // time at this point's flight time t (SAMMY manual eq. III C3 a.14).
  double width = udrChannelWidth_ * 1.0e-3;
  if (udrChannelWidth_ < 0.0)
    width = azure2::experiment::UdrKinematics::TimeOfFlight(eLab, mass, udrFlightPath_) * std::log(10.0) / (2.0 * std::fabs(udrChannelWidth_));
  if (sigma > 0.0 || width > 0.0) {
    double dt = (k->tau.back() - k->tau.front()) / (n - 1);
    double half = 5.0 * sigma + 0.5 * width;
    const double halfNodes = std::ceil(half / dt);
    if (!(halfNodes <= kMaxUdrHalfNodes)) {
      std::ostringstream why;
      why << "the burst and channel response (" << half << " us on each side of zero, the channel "
          << width << " us at a flight time of "
          << azure2::experiment::UdrKinematics::TimeOfFlight(eLab, mass, udrFlightPath_) << " us over "
          << udrFlightPath_ << " m) spans " << halfNodes << " steps of " << dt << " us of the table " << udrFile_
          << ", more than " << kMaxUdrHalfNodes << ": tabulate the delay distribution on a coarser grid, or check "
          << "the flight path and the channel width";
      refusal = why.str();
      return nullptr;
    }
    const int m = static_cast<int>(halfNodes);
    std::vector<double> h(2 * m + 1);
    double hsum = 0.0;
    for (int i = -m; i <= m; i++) {
      double x = i * dt, v;
      if (sigma > 0.0 && width > 0.0)
        v = 0.5 * (std::erf((x + 0.5 * width) / (sigma * std::sqrt(2.0))) - std::erf((x - 0.5 * width) / (sigma * std::sqrt(2.0)))) / width;
      else if (sigma > 0.0)
        v = std::exp(-0.5 * x * x / (sigma * sigma)) / (sigma * std::sqrt(2.0 * pi));
      else
        v = (std::fabs(x) <= 0.5 * width) ? 1.0 / width : 0.0;
      h[i + m] = v;
      hsum += v;
    }
    for (double &v : h) v /= hsum;  // discrete normalisation: the response sums to one
    std::vector<double> tau2(n + 2 * m), r2(n + 2 * m, 0.0);
    for (size_t j = 0; j < tau2.size(); j++) tau2[j] = k->tau.front() + (static_cast<double>(j) - m) * dt;
    for (size_t j = 0; j < n; j++) {
      if (k->r[j] == 0.0) continue;
      for (int i = -m; i <= m; i++) r2[j + m + i] += k->r[j] * h[i + m];
    }
    k->tau.swap(tau2);
    k->r.swap(r2);
  }
  // A delay cannot approach the flight time itself: t0 - tau is the true
  // flight time, and as it goes to zero the true energy diverges.  Drop the
  // part of the tabulation that would put the true energy above 100 times
  // the nominal one (no real resolution function has weight there; a badly
  // scaled or uncentred table can), so the sub-point window stays finite.
  {
    const double t0 = azure2::experiment::UdrKinematics::TimeOfFlight(eLab, mass, udrFlightPath_);
    const double tauCap = t0 - azure2::experiment::UdrKinematics::TimeOfFlight(100.0 * eLab, mass, udrFlightPath_);
    for (size_t j = 0; j < k->tau.size(); j++) if (k->tau[j] > tauCap) k->r[j] = 0.0;
  }
  // Support and normalisation.
  double peak = 0.0;
  for (double v : k->r) peak = std::max(peak, v);
  size_t a = 0, b = k->r.size() - 1;
  while (a < b && k->r[a] <= 1.0e-9 * peak) a++;
  while (b > a && k->r[b] <= 1.0e-9 * peak) b--;
  // The kernel is piecewise linear: it is non-zero up to the zero-valued nodes that bracket the first and the last
  // significant one, so the support includes them.  Without them a narrow tabulated function (a one-node spike) has
  // tauMin == tauMax and the weights are all zero.
  if (a > 0) a--;
  if (b + 1 < k->r.size()) b++;
  k->tauMin = k->tau[a];
  k->tauMax = k->tau[b];
  double norm = 0.0;
  for (size_t j = 0; j + 1 < k->tau.size(); j++) norm += 0.5 * (k->r[j] + k->r[j + 1]) * (k->tau[j + 1] - k->tau[j]);
  if (norm > 0.0) for (double &v : k->r) v /= norm;
  return k;
}

double TargetEffect::GetBeamTpcSigma() const {
  return beamTpcSigma_;
}

double TargetEffect::GetBeamTruncation() const {
  return beamTruncation_;
}

bool TargetEffect::IsBeamPhotodissociation() const {
  return beamPhotodissociation_;
}

/*!
 * The c.m. beam-spread sigma at c.m. energy eCM for a point whose entrance pair has the c.m./lab factor
 * cmFactor.  The sigma and a `sigmalab` expression are kept in the lab frame of the input file and
 * converted here, per point: every data set that names the record, and every component of an
 * advanced (SUM/RATIO or natural-target) segment, points to the same TargetEffect, and up to 2026-10-27
 * the sigma was converted once with the factor of the first segment on the line (and before 2026-10-01
 * once per segment), wrong for the other pairs by the ratio of their mass ratios.
 */

double TargetEffect::SigmaCM(double eCM, const Config &configure, double cmFactor) const {
  if (isConvCoefficients_ && convolutionEq_.GetEquation() != "") {
    if (sigmaLab_) return cmFactor * convolutionEq_.Evaluate(configure, eCM / cmFactor);
    return convolutionEq_.Evaluate(configure, eCM);
  }
  return cmFactor * sigma_;
}

const std::vector<TargetEffect::BeamProfileComponent> &TargetEffect::GetBeamProfile() const {
  return beamProfile_;
}

/*!
 * Returns true if the target effect contains attenuation coefficients, otherwise
 * returns false.
 */

bool TargetEffect::IsQCoefficients() const {
  return isQCoefficients_;
}

/*!
 * Returns true if the target effect contains convolution coefficients, otherwise
 * returns false.
 */

bool TargetEffect::IsConvCoefficients() const {
  return isConvCoefficients_;
}

/*!
 * Returns the number of sub-points specified for the target effect in
 * the input file.
 */

int TargetEffect::NumSubPoints() const {
  return numIntegrationPoints_;
}

/*!
 * Returns the number of attenuation coefficients for the target effect in
 * the input file.
 */

int TargetEffect::NumQCoefficients() const {
  return qCoefficients_.size();
}

/*!
 * Returns the number of convolution coefficients for the target effect in
 * the input file.
 */

int TargetEffect::NumConvCoefficients() const {
  return convCoefficients_.size();
}

/*!
 * Returns the sigma of the Guassian for beam convolution.
 */

double TargetEffect::GetSigma() const {
  return sigma_;
}

/*!
 * Returns the density of the target in atoms/cm^2.  Only needed for
 * target integration, not Gaussian beam convolution.
 */

double TargetEffect::GetDensity() const {
  return density_;
}

/*!
 * The energy loss Delta (lab MeV) of the beam across the target at lab energy E: the solution of
 *   int_{E - Delta}^{E} dE' / epsilon(E') = N,
 * the areal density N (atoms/cm^2) being reached when the beam has crossed the whole target.  Up to
 * 2026-10-27 this was the first-order epsilon(E) N, which with a stopping cross section that rises through
 * the target (every ion above the Bragg peak) misplaces the back edge by 2-8 % for targets of 5-20 % energy
 * loss and, with 1/epsilon in the yield integrand, under-weights a flat cross section by the same amount
 * (audit 2026-10-25, tier 3 entry 2).  Newton on A(Delta) = int - N with A' = 1/epsilon(E - Delta), the
 * integral by Simpson's rule on 16 intervals, from the first-order estimate (exact for a constant epsilon).
 * A non-positive epsilon(E) is returned as epsilon(E) N, i.e. <= 0, so the caller's error check fires as
 * before; a target the beam cannot cross returns E itself (the caller floors the grid at 1 keV).
 */

double TargetEffect::TargetThickness(double energy, const Config &configure) const {
  return this->TargetThickness(energy, configure, this->GetDensity(), stoppingScaleNominal_);
}

double TargetEffect::SupportThickness(double eLab, double eCM, double cmFactor, const Config &configure) const {
  if (IsThickTarget()) return std::max(eCM - minIntegrationEnergy, 0.0);
  double thickness = cmFactor * TargetThickness(eLab, configure, GetLayoutDensity(), GetLayoutStoppingScale());
  if (IsLayerYield()) thickness *= LayerGridMargin();
  return thickness;
}

double TargetEffect::KernelThickness(double eLab, double eCM, double cmFactor, const Config &configure, double density,
                                     double scale) const {
  if (IsThickTarget()) return std::max(eCM - minIntegrationEnergy, 0.0);
  return cmFactor * TargetThickness(eLab, configure, density, scale);
}

double TargetEffect::GetLayoutStoppingScale() const {
  if (!hasStoppingScale_ || !stoppingScaleVary_) return stoppingScaleNominal_;
  // the rule of every fitted apparatus parameter
  return azure2::experiment::kApparatusSpan.Highest(stoppingScaleLayoutBase_, stoppingScaleSigma_, 0.0);
}

double TargetEffect::TargetThickness(double energy, const Config &configure, double density, double scale) const {
  const double eps0 = this->StoppingAt(energy, configure, scale);
  if (!(eps0 > 0.0) || !(density > 0.0) || !(energy > 0.0)) return eps0 * density;
  auto invEps = [&](double e) {
    const double eps = this->StoppingAt(e, configure, scale);
    return (eps > 0.0) ? 1.0 / eps : 0.0;
  };
  double delta = eps0 * density;
  for (int iter = 0; iter < 30; iter++) {
    if (!(delta < energy)) return energy;
    const int n = 16;
    const double h = delta / n;
    double sum = invEps(energy) + invEps(energy - delta);
    for (int k = 1; k < n; k++) sum += ((k % 2) ? 4.0 : 2.0) * invEps(energy - k * h);
    const double residual = sum * h / 3.0 - density;
    const double slope = invEps(energy - delta);
    if (!(slope > 0.0)) break;
    double step = residual / slope;
    // never jump past the beam energy or below a tenth of the current estimate
    if (delta - step > energy) step = delta - energy;
    if (delta - step < 0.1 * delta) step = 0.9 * delta;
    delta -= step;
    if (std::fabs(step) <= 1.0e-7 * delta) break;
  }
  return delta;
}

/*!
 * Makes this line a member of a density group whose first line is \p leader: its density, prior and layout
 * density become the leader's (the group has one parameter, held by the leader).
 */

void TargetEffect::JoinDensityGroup(const TargetEffect &leader) {
  hasDensityFit_ = true;
  densityVary_ = leader.densityVary_;
  density_ = leader.density_;
  densityLayoutBase_ = leader.densityLayoutBase_;
  densityCentre_ = leader.densityCentre_;
  densitySigma_ = leader.densitySigma_;
  layoutDensity_ = leader.layoutDensity_;
}

/*!
 * Returns the attenuation coefficients for the given order specified in by the target effect.
 */

double TargetEffect::GetQCoefficient(int order) const {
  return (qCoefficients_.size() > order) ? qCoefficients_[order] : 1.;
}

/*!
 * Returns the convolution coefficients for the given order specified in by the target effect.
 */

double TargetEffect::GetConvCoefficient(int order) const {
  return (convCoefficients_.size() > order) ? convCoefficients_[order] : 1.;
}

/*!
 * Sets the convolution sigma to a new value.
 */

void TargetEffect::SetSigma(double sigma) {
  sigma_ = sigma;
}

/*!
 * Sets the target density to a new value.
 */

void TargetEffect::SetDensity(double density) {
  density_ = density;
}

/*!
 * Sets the number of sub-points for the TargetEffect object.
 */

void TargetEffect::SetNumSubPoints(int numPoints) {
  numIntegrationPoints_ = numPoints;
}

/*!
 * Parses and returns a vector of integers corresponding to the
 * segment list specified as a string.  The segments list contains the
 * segments for which the target effect is applicable.
 */

std::vector<int> TargetEffect::GetSegmentsList() const {
  return datasetKeys_;
}

/*!
 * Returns the Equation object corresponding to the parametrized stopping
 * cross section.
 */


/*!
 * Returns the Equation object corresponding to the parametrized convolution.
 */

Equation *TargetEffect::GetConvolutionEq() {
  Equation *tempEquation;
  tempEquation = &convolutionEq_;
  return tempEquation;
}

/*!
 * Returns true if the target effect includes energy straggling,
 * otherwise returns false.
 */

bool TargetEffect::IsStraggling() const {
  return isStraggling_;
}

/*!
 * Returns the straggling coefficient c_s (keV^1/2, c.m.): sigma_cm = c_s sqrt(dE_cm [keV]); 0 = Bohr straggling.
 */

double TargetEffect::GetStragglingCoefficient() const {
  return stragglingCoefficient_;
}

/*!
 * Returns the resonance width multiplier for the adaptive integration grid.
 * The half-extent, in widths, of the uniform core of each resonance's lattice
 * (geometric tails continue beyond it; see AdaptiveIntegrationGrid).
 */

double TargetEffect::GetResonanceWidthMultiplier() const {
  // A value given (the data set's quadrature width_multiplier) always wins.  Left out, a pure Gaussian
  // convolution gets the smaller core it needs (see
  // AdaptiveIntegrationGrid::convolutionCoreWidths); every other effect keeps
  // the general default.
  if (!explicitResonanceWidthMultiplier_ && (isConvolution_ || isConvCoefficients_) &&
      !isTargetIntegration_ && !isBeamProfile_)
    return AdaptiveIntegrationGrid::convolutionCoreWidths;
  return resonanceWidthMultiplier_;
}

/*!
 * Returns the number of integration points per resonance width for the adaptive grid.
 */

double TargetEffect::GetPointsPerWidth() const {
  return pointsPerWidth_;
}
