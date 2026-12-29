#ifndef AZURE2_EXPERIMENT_SETUPSPECS_H
#define AZURE2_EXPERIMENT_SETUPSPECS_H

// What the engine's set-up consumes (data_model.md S9, project_format3.md step 3b): one plain struct per thing the
// engine builds -- a data set, an extrapolation, a target / beam / detector effect with the data sets it applies to,
// the abundances of the samples, and a model datum.  A spec is filled once by its producer (today the old-line adaptor of convert/,
// SpecsFromOldLines.h; after step 3b also Schema::Build from format-3 records) and then only read: the engine's
// constructors take it and nothing else.  Plain values, standard library only; energies in MeV, angles in degrees,
// as the members say.  Where the engine needs a number as it was written (a token it checks or quotes in a message),
// the member holds the text.

#include <string>
#include <utility>
#include <vector>

#include "azure2/experiment/LegendreExpansion.h"
#include "azure2/experiment/ModelQuantity.h"
#include "azure2/experiment/ReferenceTable.h"
#include "azure2/experiment/ThicknessSpread.h"
#include "azure2/physics/GammaProfile.h"

namespace azure2 {
namespace experiment {

/// What a data set or an extrapolation computes at each point (the model's observable, before any apparatus).
enum class Observable {
  CrossSection,          ///< angle-integrated cross section (b), or the transformed observable of a sample block
  CrossSectionE1,        ///< angle-integrated capture, compared with the E1 part only
  CrossSectionE2,        ///< angle-integrated capture, compared with the E2 part only
  TotalCapture,          ///< angle-integrated capture summed over every capture pair of the entrance nucleus
  DifferentialLab,       ///< dsigma/dOmega (b/sr) at a lab angle
  DifferentialCM,        ///< dsigma/dOmega (b/sr) at a c.m. angle
  AnalyzingPower,        ///< vector analyzing power A_y at a c.m. angle
  PhaseShift,            ///< the nuclear phase shift (deg) of one partial wave
  GammaProfile,          ///< d2sigma/dOmega dE (b/sr/MeV) of a recoiling nucleus' gamma ray at an energy E (data sets only)
  AngularCoefficients,   ///< Legendre coefficients of the c.m. angular distribution as data (data sets only)
  AngularDistribution,   ///< Legendre coefficients up to an order, computed (extrapolations only)
};

/// The Coulomb cross section a ratio-to-Coulomb data set is divided by (data_kinds.md section 4.3): none, Rutherford
/// (a charged, non-identical elastic pair), or Mott (identical particles, the spin from the pair).
enum class CoulombReference { None, Rutherford, Mott };

/*!
 * A factor on the model value of a data set or an extrapolation (format 3: the quantity and the unit of the values;
 * the tree kind Scaled of experiment/Prediction.h): the value compared with the data is
 *
 *   factor x [E exp(2 pi eta(E) + g E) if sFactor] x (the observable's tree),
 *
 * E the c.m. energy of the entrance pair at the point as the model evaluates it (after an energy shift; MeV) and eta
 * its Sommerfeld parameter (physics/AstrophysicalFactor.h), so that a fitted shift moves the factor; g (1/MeV) is 0
 * for the S factor and the record's 'shape' for the modified S factor of heavy-ion fusion.  The identity
 * (factor 1, no sFactor) is no node at all, and every old line has it.
 */
struct ValueScale {
  double factor = 1.0;   ///< the constant c: 1e-6 C / (q e) for a yield per uC, 1 / (unit factor) for an extrapolation
  bool sFactor = false;  ///< the astrophysical S factor S = E sigma exp(2 pi eta) of an angle-integrated sigma
  double sFactorShape_perMeV = 0.0;  ///< g of the modified S factor S* = E sigma exp(2 pi eta + g E) (1/MeV; 0: S)
  std::string text;      ///< what the factor is, in words, for --describe ("" when factor is 1)
  bool Identity() const { return factor == 1.0 && !sFactor; }
};

/*!
 * The x error of a data set's rows (the field energy_error; XErrors.h): an uncertainty sigma_E of each point's energy
 * in the frame of the energy column, from a column of the data file, a constant or a fraction of the energy.  None
 * (the default, and every project without the field) leaves the objective as it was, bit for bit.
 */
struct XErrorSpec {
  enum class Source { None, Column, Constant, Percent };
  Source source = Source::None;
  /// Column: MeV per unit of the column; Constant: sigma_E in MeV; Percent: sigma_E / E (a fraction, not per cent).
  double value = 0.0;
  int extraColumn = -1;  ///< Column: its place among the columns after the fourth (0 = the fifth column)
};

/*!
 * How a row of a data file becomes a point (format 3: the units of the column roles, the unit of the values, the
 * frame of the energy column; experiment/DataRows.h, RowToEngine, applied where the points are made).  The identity
 * leaves every number's bits as read, and every old line has it.
 */
struct ColumnConversion {
  double energy = 1.0;     ///< MeV per unit of the energy column (and of window_lo, window_hi)
  bool energyCM = false;   ///< the energy column is the entrance pair's E_cm: taken to E_lab (Frames.h BeamLabFromCM)
  double lightMass = 0.0, heavyMass = 0.0;  ///< u, the entrance pair's masses (energyCM)
  bool relativistic = false;                ///< the run's kinematics (energyCM)
  double angle = 1.0;      ///< deg per unit of the angle column (1 for an order column)
  double value = 1.0;      ///< engine units of the quantity per unit of the value and error columns
  XErrorSpec xError;       ///< the rows' energy uncertainty (DataRow::energyError); not part of Identity()
  bool Identity() const { return energy == 1.0 && !energyCM && angle == 1.0 && value == 1.0; }
};

/// A secondary gamma ray emitted not by the residual state of the exit pair but by a lower state it feeds through an
/// unobserved gamma ray (the keywords via_J, via_L, via_delta of secondary_gamma): the spin of that state, and the
/// multipolarity and mixing ratio (L + 1 to L) of the unobserved transition into it.  L = 0: none, the residual
/// state emits the observed gamma ray itself.
struct SecondaryFeeding {
  int L = 0;
  double J = 0.0;
  double delta = 0.0;
};

/// One term of a composite (SUM / RATIO) data set or extrapolation.
struct ComponentSpec {
  int entranceKey = 0;   ///< pair key of <levels>
  int exitKey = 0;       ///< pair key of <levels>
  bool hasAngle = false; ///< false: the term is evaluated at the data set's own angles
  double angle = 0.0;    ///< fixed lab angle (deg) when hasAngle
  double scaling = 1.0;  ///< the term's factor (1 when none is given)
  /// The term's own secondary gamma ray (`secondary_gamma term <n> L .. Ic .. delta ..`): its L, I_c and delta in
  /// place of the data set's (DatasetSpec::secondaryDecayL ...), which every other term takes.
  bool ownSecondary = false;
  int secondaryDecayL = 0;
  double secondaryFinalSpin = 0.0;
  double secondaryMixingRatio = 0.0;
  SecondaryFeeding secondaryVia;  ///< with ownSecondary: the term's (none unless written)
};

/// The scattering corrections of a self-shielded yield (a `kind sample` target's fields scattering, thickness, radius;
/// SampleScattering.h): None = Y0 alone, as before; Single = Y0 + Y1; Multiple = Y0 + Y1 + Y2, infinite slab.
struct SampleScatteringSpec {
  enum class Mode { None, Single, Multiple };
  Mode mode = Mode::None;
  double thickness = 0.0;   ///< Z, cm (> 0 with radius)
  double radius = 0.0;      ///< R, cm; 0: an infinite slab (F = 1)
  bool disk = false;        ///< geometry disk: Y1 with the curved side's correction (III D.9-D.12)
  double beamRadius = 0.0;  ///< the beam's radius, cm (disk; the sample's when not given)
  /// F = 1 + Z/R of the escape probability (III D.13); 1 without a radius; a disk: R = min(sample, beam radius)
  /// (SAMMY Ssm_Initialize: the radius of the beam's area on the sample).
  double RadiusFactor() const {
    const double r = disk && beamRadius < radius ? beamRadius : radius;
    return r > 0.0 ? 1.0 + thickness / r : 1.0;
  }
};

/// The fields an extrapolation and a data set share: the reaction, the observable and the model-side options.
struct ReactionSpec {
  int entranceKey = 0;  ///< pair key of <levels>
  int exitKey = 0;      ///< pair key of <levels>; -1 = every capture pair (TotalCapture)
  Observable observable = Observable::CrossSection;
  bool thm = false;     ///< a THM (half-off-shell) observable of the same kind
  /// AnalyzingPower: "" for A_y of a spin-1/2 projectile, else the operator token of a general spin observable
  /// (azure2/physics/SpinObservable.h: b:y, t:y, b:y*t:y, b:yy, b:iT11, e1:y, b:y>e1:y ...), computed on A_y's route.
  std::string spinObservable;
  /// GammaProfile: the gamma ray and its detector (physics/GammaProfile.h)
  physics::GammaLine gammaLine;
  /// > 0: a capture into a broad unbound final state, integrated over the final state's line shape for E_f within
  /// E_R +- this (keV; the field line_window, the engine's LineWindow.h)
  double lineWindow_keV = 0.0;
  /// The line shape of that final state (the field line_shape): false the final level alone (level), true the level
  /// matrix of its J^pi group, every level of the group fed through a capture pair of its own (group)
  bool lineGroup = false;
  double phaseJ = 0.0;  ///< PhaseShift: total spin J of the partial wave
  int phaseL = 0;       ///< PhaseShift: orbital angular momentum l
  double phaseS = -1.0; ///< PhaseShift: channel spin s, < 0 when not given
  enum class Combination { None, Sum, Ratio };
  Combination combination = Combination::None;  ///< a composite of the leading term and `components`
  std::vector<ComponentSpec> components;
  std::string sample = "0";  ///< "0": no sample; "1": the default sample; else a sample name of the abundances
  bool total = false;        ///< the total cross section of the entrance pair (optical theorem)
  double transmission = 0.0; ///< > 0: transmission exp(-n sigma) of a sample n atoms/b thick
  double yieldThickness = 0.0;  ///< > 0: self-shielded yield of a sample n atoms/b thick
  SampleScatteringSpec scattering;  ///< with yieldThickness: the single- and multiple-scattering terms
  /// Transmission: the distribution of the sample's areal density over the beam spot (the target's field
  /// areal_density_spread); the transform averages exp(-n' sigma) over it at each energy, before the resolution.
  ThicknessSpread thicknessSpread;
  /// Not None: the value is dsigma/dOmega (c.m.) over this Coulomb cross section at the same c.m. energy and angle,
  /// each folded by the point's apparatus (quantities ratio_to_rutherford, ratio_to_mott; observable DifferentialLab
  /// or DifferentialCM, elastic).  The value is the same in both frames: it is not converted at load.
  CoulombReference coulombReference = CoulombReference::None;
  /// Quantity legendre: the normalisation of the coefficients (LegendreExpansion.h).  On data (AngularCoefficients) a
  /// factor of the point's order on the engine's A_L / A_0 or A_L (the tree kind Scaled); on an extrapolation
  /// (AngularDistribution) the map of the written coefficients (Segment::LegendreCoefficients).
  LegendreExpansion legendre = LegendreExpansion::AOverA0;
  /// Quantity ratio_to_reference: the table the value is divided by (empty otherwise).  The value is the reaction's
  /// cross section over this one, each folded by the point's apparatus (tree kind ReferenceRatio; the leaf
  /// LeafPart::Reference); it is the same in both frames and not converted at load.
  ReferenceTable reference;
  /// A factor on the model value (an S factor, a yield per unit charge, an extrapolation in another unit).
  ValueScale scale;
};

/// The names of a data set's or an extrapolation's fit parameters, given by the spec's producer
/// (docs/upgrade/parameter_kinds.md: a parameter's name is given where it is made, never read for its kind).  The
/// old-line adaptor writes the old names (segment_<key>_norm, ...); Schema::Build the format-3 names: of the data set
/// (<name>.norm, <name>.shift.offset, <name>.shift.sqrt), of a shared record for the first active member of its group
/// (<norm record>.value, <energy_scale record>.offset, <energy_scale record>.a<j>, <target>.areal_density), and for a
/// later member, whose parameter the engine keeps fixed, <record>.<field>[<data set name>].
struct ParameterNames {
  std::string norm;             ///< used when the norm varies and is not profiled
  std::string energyShift;      ///< every data set has this parameter (fixed at 0 without a shift)
  std::string energyShiftSqrt;  ///< likewise
  std::vector<std::string> shiftFunction;  ///< a0, a1, ... of the function the data set owns
  std::string thickness;        ///< used with a fitted sample thickness
};

/// A data set: points read from a file and compared with the model.
/// The centre of a nuisance parameter's prior as written (`prior <centre> <width>`), in the engine's unit of the
/// parameter: the penalty is ((p - centre)/width)^2 (docs/upgrade/parameter_kinds.md section 4).  Not written (an old
/// line without one): the kind's default, Or(default) -- the start value, 0 for a shift term, 1 for a sum.
struct PriorCentre {
  bool written = false;
  double value = 0.0;
  std::string source;  ///< the text that set it, for messages ("" when none)
  double Or(double fallback) const { return written ? value : fallback; }
};

struct DatasetSpec {
  int key = 0;              ///< the data set's number, 1, 2, ... in file order (inactive ones counted)
  bool active = true;
  ParameterNames names;
  ReactionSpec reaction;
  double minE = 0.0, maxE = 0.0;  ///< lab energy window of the points used (MeV)
  double minA = 0.0, maxA = 0.0;  ///< lab angle window (deg), differential observables
  std::string dataFile;
  ColumnConversion columns;       ///< the rows of dataFile into the engine's units and frame
  bool absolute = false;          ///< AngularCoefficients: the data are A_k (b/sr), not a_k = A_k / A_0
  // Normalization n: the model is compared with n x data ... (WorkingCopy; value, uncertainty in percent, vary).
  double norm = 1.0;
  double normError = 0.0;          ///< prior width (%), 0 = no prior
  bool varyNorm = false;
  PriorCentre normCentre;          ///< written: the prior is centred on it, not on `norm`
  std::string normGroup;           ///< shared normalization: data sets with one label share the first's norm
  // Energy shift E' = E + shift + b sqrt(E) + f(E) (MeV; E the lab energy in MeV).
  double energyShift = 0.0;
  double energyShiftError = 0.0;   ///< prior width (MeV), 0 = no prior
  bool varyEnergyShift = false;
  PriorCentre shiftCentre;         ///< written: the prior is centred on it, not on 0
  bool hasSqrtShift = false;       ///< a sqrt(E) term is declared
  double energyShiftSqrt = 0.0;    ///< b (MeV^1/2)
  double energyShiftSqrtError = 0.0;
  bool varyEnergyShiftSqrt = false;
  PriorCentre shiftSqrtCentre;     ///< not written: 0
  std::string shiftFunction;       ///< f(x) with x the lab energy (MeV), "" = none; parameters a0, a1, ...
  std::vector<double> shiftFunctionValues, shiftFunctionErrors;
  std::vector<bool> shiftFunctionVary;
  std::vector<PriorCentre> shiftFunctionCentres;  ///< one per parameter (none, or not written: 0)
  std::string shiftGroup;          ///< data sets with one label share the first's constant shift
  std::string shiftFunctionGroup;  ///< data sets with one label share the first's shift function
  std::string covarianceFile;      ///< "" = none; data sets naming one file share its correlations
  bool thicknessFit = false;       ///< the sample thickness is a fit parameter
  bool thicknessVary = false;
  double thicknessSigma = 0.0;     ///< prior width (atoms/b), 0 = none
  PriorCentre thicknessCentre;     ///< atoms/b; not written: the start
  std::string thicknessGroup;      ///< data sets with one label share the first's thickness
  /// The angle_scale record whose offset the rows' detection angles take (angle_shift; "" = none): its entry of
  /// DataSpecs::angleScales.  The rows are selected by angle_window on the angles as given, once at set-up.
  std::string angleScale;
  /// The sample target whose fitted areal-density spread this transmission's transform reads ("" = none, or a constant
  /// spread): its entry of DataSpecs::sampleSpreads (reaction.thicknessSpread.fitted is then set).
  std::string sampleSpread;
  bool sampleSpreadVary = false;  ///< that parameter is free (for the description of the data set)
  // Unobserved primary, observed secondary transition (UPOS).
  bool upos = false;
  int secondaryDecayL = 0;
  double secondaryFinalSpin = 0.0;   ///< I_c
  double secondaryMixingRatio = 0.0; ///< delta
  SecondaryFeeding secondaryVia;     ///< the gamma ray comes from a state the residual state feeds (L = 0: not)
  /// secondary_particle: the secondary is a particle; secondaryDecayL is its l, secondaryFinalSpin the channel spin s of
  /// the decay, secondaryMixingRatio the amplitude ratio delta of l + 2 to l.
  bool secondaryParticle = false;
};

/// An extrapolation: points on a grid, no data.
struct ExtrapolationSpec {
  int key = 0;  ///< 1, 2, ... in file order (inactive ones counted)
  bool active = true;
  ParameterNames names;
  ReactionSpec reaction;
  double minE = 0.0, maxE = 0.0;  ///< the energy grid's bounds (MeV, lab), as the segment reports them
  double minA = 0.0, maxA = 0.0;  ///< the angle grid's bounds (deg)
  std::vector<double> energies;  ///< lab energies of the grid (MeV), in order
  std::vector<double> angles;    ///< angles of the grid (deg; lab, or c.m. for the c.m. observables), in order; the
                                 ///< energies are repeated at each angle
  int maxAngDistOrder = 0;       ///< AngularDistribution: highest Legendre order
  std::string gridFile;          ///< a `file` energy grid: the path as written ("" for the other grids)
  /// An adaptive energy grid (project_format3.md section 3.8): `energies` holds its start grid, the uniform grid of
  /// start_step over [minE, maxE] (lab), which the extrapolation run refines at the run's parameters
  /// (src/AdaptiveExtrapolation.cpp with experiment/AdaptiveGrid.h).
  struct Adaptive {
    bool on = false;
    double tolerance = 0.0;  ///< the relative deviation from linear interpolation that splits an interval
    long maxPoints = 0;      ///< energies of the refined grid at most
  } adaptive;
};

/*!
 * Where a target's stopping comes from, and its stopping-scale nuisance s (docs/upgrade/energy_grid.md section 6,
 * decision D6).  The convention, stated once: the engine's stopping is epsilon_active(E), lab MeV cm^2 per atom of the
 * active element, = 1e-21 x eps_atom(E) / f_active, with eps_atom the material's stopping cross section per atom of the
 * material (eV/(1e15 atoms/cm^2), stopping/'s unit) and f_active = n_active / sum_i n_i the atom fraction of the
 * active nucleus's element in the composition (n_i atoms per formula unit); equivalently the stopping per formula unit
 * divided by n_active.  The isotopic part of the active fraction is the target's `isotope` line, which multiplies the
 * yield (data_kinds.md section 4.6).
 */
struct StoppingSpec {
  enum class Source { Formula, Evaluation, Table };
  Source source = Source::Formula;
  std::vector<std::pair<int, double>> composition;  ///< (Z, atoms per formula unit) as written (evaluation, table)
  std::string material;                             ///< the composition as a formula, "Ta2O5" (names the scale)
  int activeZ = 0;                                  ///< Z of the active nucleus (its element's fraction divides)
  std::string phase;                                ///< "solid", "gas", or "" = stopping/'s DefaultPhase
  double compoundCorrection = 1.0;                  ///< SRIM's compound factor C (1 = Bragg's rule)
  std::string tableFile;                            ///< table: the file, as written (relative to the project)
  std::string tableEnergyUnit, tableStoppingUnit;   ///< table: stopping/'s unit names, "MeV", "eV/1e15atoms/cm2"
  /// The projectile: the light particle of the entrance pair of the data sets the effect folds (one per effect).
  int projectileZ = 0, projectileA = 0;
  double projectileMass = 0.0;  ///< atomic mass, u (the pair's in <levels>)
  /// The stopping scale s, multiplying epsilon wherever this material is crossed by this projectile: one parameter
  /// per scaleKey; a formula has none unless its record gives `scale`.
  bool hasScale = false;
  double scale = 1.0;            ///< start value
  bool scaleVary = false;
  bool scaleHasPrior = false;    ///< a written prior; a fitted scale without one takes stopping/'s uncertainty
  double scalePriorWidth = 0.0;  ///< absolute width (s is dimensionless; a percentage already converted)
  PriorCentre scaleCentre;       ///< not written: the start `scale`
  std::string scaleKey;          ///< what shares one scale: source, material, phase, C, projectile
  std::string scaleMaterial, scaleProjectile;  ///< the two labels of the name: "TiN" (or the target's name), "1H"
  std::string scaleName;         ///< its fit parameter's name, stopping_scale.<material>.<projectile>
};

/*!
 * A number of an apparatus record that a fit may vary (docs/upgrade/apparatus_parameters.md): the engine's parameter of
 * kind `apparatus`, written with the nuisance grammar `<value> [<unit>] fixed|fit [prior <c> <w>[%]] [grid_max <v>]`.
 * Entries of several effects with one `key` are one fit parameter.
 */
struct ApparatusParameterSpec {
  std::string row;        ///< the engine's row (ApparatusRows(): "kernel"), how the value reaches the calculation
  int slot = 0;           ///< kernel: the parameter's place in Kernel::parameters (KernelParameters::values[slot])
  std::string key;        ///< what shares one parameter: "<record>|<field>|<parameter>"
  /// What it belongs to, in the order that makes its name (the values joined by '.'): (field, value) pairs, e.g.
  /// ("record", "det1"), ("field", "energy_resolution"), ("parameter", "width") for det1.energy_resolution.width.
  std::vector<std::pair<std::string, std::string>> owner;
  std::string unit;         ///< the engine unit of the value ("MeV")
  double value = 0.0;       ///< start value, engine unit
  bool vary = false;
  double priorWidth = 0.0;  ///< absolute, engine unit; 0 = no prior
  PriorCentre centre;       ///< engine unit; not written: the start `value`
  double gridMax = 0.0;     ///< the largest value the sub-point grids must span, engine unit; 0 = the default
};

/// An apparatus effect (target integration, beam resolution, beam profile, Doppler, UDR, screening) and the data
/// sets it applies to.  Meaning of every field: docs/source/reference/format3.rst (target, beam, detector).
struct TargetEffectSpec {
  std::string source;  ///< the text it was read from, quoted in messages
  /// The target's name, which names the effect's fit parameters (<target>.areal_density, <target>.doppler,
  /// <target>.screening; a shared temperature: <temperature record>.value, dopplerGroup); "" for old lines
  /// (density_<effect>, doppler_<effect>, screening_<effect>)
  std::string targetName;
  bool active = false;
  std::vector<int> datasetKeys;  ///< DatasetSpec::key / ExtrapolationSpec::key of the data sets it applies to
  int numIntegrationPoints = 0;
  bool convolution = false;      ///< Gaussian beam-energy resolution
  double sigma = 0.0;            ///< its width (MeV; frame: sigmaLab)
  bool targetIntegration = false;
  double density = 0.0;          ///< target thickness (atoms/cm^2); <= 0: an infinitely thick target
  /// A yield on a layer (quantity yield, target kind layer): the fold is reactions per incident particle,
  /// 1e-24 int_{E_out}^{E0} sigma/epsilon dE, not the target-averaged cross section (docs/upgrade/energy_grid.md section 5)
  bool layerYield = false;
  StoppingSpec stopping;  ///< the source of the stopping and its scale (the formula: stoppingPowerEquation)
  std::string stoppingPowerEquation;
  std::vector<double> stoppingPowerParameters;
  bool qCoefficients = false;
  std::vector<double> qCoefficientValues;
  bool convolutionCoefficients = false;  ///< energy-dependent resolution sigma(E) by an equation
  std::string convolutionEquation;
  std::vector<double> convolutionCoefficientValues;
  bool hasStragglingFlag = false;
  bool straggling = false;
  bool hasStragglingCoefficient = false;
  double stragglingCoefficient = 0.0;
  bool hasResonanceWidthMultiplier = false;
  double resonanceWidthMultiplier = 0.0;
  bool hasPointsPerWidth = false;
  double pointsPerWidth = 0.0;
  struct ProfileComponent {
    double xi = 0, omega = 0, alpha = 0, weight = 0;
  };
  bool beamProfile = false;
  std::vector<ProfileComponent> beamProfileComponents;
  double beamTpcSigma = 0.0;
  double beamTruncation = 0.0;
  bool beamDetailedBalance = false;
  bool sigmaLab = false;
  bool screening = false;
  bool screeningMalformed = false;  ///< old-line reader: the screening block could not be read
  double screeningUe = 0.0;         ///< electron-screening potential (eV)
  bool screeningVary = false;
  double screeningSigma = 0.0;      ///< prior width (eV)
  PriorCentre screeningCentre;      ///< eV; not written: the start screeningUe
  bool densityFit = false;          ///< density fit block present
  bool densityVary = false;
  std::string densitySigmaText;     ///< prior width as written: a number (same unit as density) or a percentage
  PriorCentre densityCentre;        ///< atoms/cm^2 (a percentage width is per cent of it); not written: the start
  double densityMax = 0.0;          ///< largest density the grids span (atoms/cm^2), 0 = automatic
  std::string densityReadError;     ///< old-line reader: why the density block could not be read ("" = it could)
  std::string densityGroup;
  bool doppler = false;
  double dopplerTemperature = 0.0;  ///< K
  double dopplerRows = 0.0;         ///< target field doppler_rows: rows per Doppler width; 0 = a row at every node
  bool dopplerFit = false;
  std::string dopplerVaryText, dopplerSigmaText, dopplerMaxText;  ///< as written: 0|1, K, K ("" = none)
  std::string dopplerReadError;     ///< old-line reader: why the Doppler block could not be read
  PriorCentre dopplerCentre;        ///< K; not written: the start dopplerTemperature
  /// The shared temperature record the target names (format 3, 'doppler free_gas <record>'): the effects of one
  /// group have ONE temperature parameter <record>.value, the record's numbers in each of them; "" = its own
  std::string dopplerGroup;
  bool udr = false;
  std::string udrFile;
  double udrFlightPath = 0.0;    ///< m
  double udrBurstFwhm = 0.0;     ///< ns
  double udrChannelWidth = 0.0;  ///< ns
  bool udrCentred = true;
  /// A table kernel (Kernels.h, Kernel::tableForm) selected by its format-3 form, and its parameter values in the
  /// order of its row's parameters, in their engine units; "" = the kernel the fields above select.
  std::string kernel;
  std::vector<double> kernelParameters;
  /// Those of the kernel's parameters a fit may vary (KernelParameter::fittable, written as a nuisance): one entry each
  /// (docs/upgrade/apparatus_parameters.md).
  std::vector<ApparatusParameterSpec> apparatusParameters;
};

/// One row of the abundances of the samples, in the order given: rows are applied in that order (a sample exists from
/// the first row that sets one of its abundances).
struct AbundanceRowSpec {
  std::string sample;   ///< "" = the unnamed sample
  /// The isotope as format 3 writes it ("13C"), which names the parameter <sample>.isotope.<isotope>; "" for old
  /// lines (abundance_[<sample>_]<Z>_<A>)
  std::string isotope;
  bool isSum = false;   ///< true: the width of the sample's sum-to-one prior; false: one nucleus's abundance
  double sumSigma = 0.0;
  PriorCentre sumCentre;  ///< the centre of the sum-to-one prior; not written: 1
  int z = 0, a = 0;     ///< the compound nucleus
  double value = 0.0;   ///< abundance (fraction)
  bool vary = false;
  double sigma = 0.0;   ///< prior width (fraction)
  PriorCentre centre;   ///< not written: the start `value`
};

/// The name of an abundance's fit parameter, made here only (the engine's AbundanceSamples and the build's parameter sources
/// call it): `<sample>.isotope.<isotope>` for a format-3 isotope, else `abundance_[<sample>_]<Z>_<A>` with the Z and A of
/// the compound nucleus (BuildEffects.cpp).
std::string AbundanceParameterName(const std::string &sample, const std::string &isotope, int z, int a);

/// The abundances block: absent (no abundance is a parameter) or present with its rows (possibly none).
struct AbundancesSpec {
  bool present = false;
  std::vector<AbundanceRowSpec> rows;
};

/// What a reader made of one section: the specs in order, each with the reader's messages to print before the engine
/// sets it up, and why the reader stopped after the last item (`failed`; `error` is "" when the old engine stopped
/// without a message).  The engine sets the items up in order and reports `error` after them, so that the messages
/// come in the order of the section.
template <class Spec>
struct SpecList {
  struct Item {
    Spec spec;
    std::string warning;      ///< printed as "WARNING: ..." before the item ("" = none)
    std::string note;         ///< passed to Config::Note before the item ("" = none)
    bool readFailed = false;  ///< the reader could not read all of the item's text (the converter's old lines)
  };
  std::vector<Item> items;
  bool failed = false;
  std::string error;  ///< the whole message, "ERROR: ..." ("" = none)
};

/// A shared offset of the detection angle (an angle_scale record; docs/upgrade/parameter_kinds.md, kind angle_shift):
/// one fit parameter, <name>.offset, for every data set that names it.  The row angle theta becomes theta + offset in
/// the frame `cm` names: the lab angle of the detected particle (frame lab; a row given at a c.m. angle is taken to the
/// lab at the row's shifted lab energy, offset, and taken back), or the c.m. angle (frame cm).
struct AngleScaleSpec {
  std::string name;          ///< the record's name; the parameter is <name>.offset
  bool cm = false;           ///< frame cm (true) or lab (false)
  double offset = 0.0;       ///< start value (deg)
  bool vary = false;
  double priorWidth = 0.0;   ///< deg; 0 = no prior
  PriorCentre centre;        ///< deg; not written: 0
};

/// The spread of a sample's areal density as a fit parameter (the target field areal_density_spread written with `fit`
/// or a prior; kind thickness_spread, docs/upgrade/energy_grid.md section 17): one parameter per sample target, shared
/// by the transmission data sets on it.  The value is the rms (Gaussian) or half-width (uniform) in atoms/b, or as a
/// fraction of the areal density in use where the field is written in per cent.
struct SampleSpreadSpec {
  /// The parameter's name of sample `target`.
  static std::string Name(const std::string &target) { return target + ".areal_density_spread"; }
  std::string target;        ///< the sample's name; the parameter is Name(target)
  bool uniform = false;      ///< the shape: uniform (half-width) or Gaussian (rms)
  bool relative = false;     ///< a fraction of the areal density (else atoms/b)
  double start = 0.0;        ///< > 0
  bool vary = false;
  double priorWidth = 0.0;   ///< the value's unit; 0 = no prior
  PriorCentre centre;        ///< not written: the start
  double highest = 0.0;      ///< the upper limit of the parameter (the lower is 0): the shape's validity limit
};

/// The data sets of a project and what they link to, as WorkingCopy::Fill consumes them.
struct DataSpecs {
  SpecList<DatasetSpec> datasets;
  /// A prior-centre row the old-line reader refused; reported where the old engine reported it (after the groups of
  /// the data sets are resolved).  "" = none.
  std::string priorCentreError;
  SpecList<TargetEffectSpec> targetEffects;
  std::vector<AngleScaleSpec> angleScales;  ///< the angle_scale records, in file order
  std::vector<SampleSpreadSpec> sampleSpreads;  ///< the samples with a fitted spread, in the order of their first data set
};

/// The extrapolations of a project and what they link to, as WorkingCopy::MakePoints consumes them.
struct ExtrapolationSpecs {
  SpecList<ExtrapolationSpec> extrapolations;
  SpecList<TargetEffectSpec> targetEffects;
};

/// THM data sets (docs/upgrade/THM.md): the members of each experiment[<name>] of <thm> and the weight files of
/// single data sets and extrapolations (<thm> weight[k] / weightTest[k] in old files, `thm_weight` in format 3).  The
/// rest of an experiment is read from <thm> by its own parser.
struct ThmMembershipSpec {
  struct Experiment {
    std::string name;
    std::vector<int> datasetKeys;  ///< DatasetSpec::key, ascending
  };
  std::vector<Experiment> experiments;  ///< in the order the data sets name them first
  std::vector<std::pair<int, std::string>> datasetWeights;        ///< (DatasetSpec::key, weight file as written)
  std::vector<std::pair<int, std::string>> extrapolationWeights;  ///< (ExtrapolationSpec::key, weight file)
};

/// The abundances as the engine consumes them (AbundanceSamples.h), and why the reader stopped (`error` printed after the rows are applied).
struct AbundanceSpecs {
  AbundancesSpec abundances;
  bool failed = false;
  std::string error;
};

/// Model data (docs/upgrade/project_format3.md section 3.10, ModelDatum.h): a literature value of a level property or
/// of a scattering length, made by BuildModelData from a `datum` record.  Values are in the engine unit of the
/// quantity's dimension (MeV for energies and widths, 1, fm, fm^-1/2), with the unit and factor as written kept for
/// the output.
/// The quantity of a datum: ModelQuantity.h, the key of its row in the quantity table (Quantity::datum).

struct ModelDatum {
  std::string name;
  std::string source;
  int line = 0;  ///< the record's header line
  ModelQuantity quantity = ModelQuantity::ResonanceStrength;
  std::string quantityName;
  double value = 0.0;  ///< in the engine unit of the quantity's dimension
  double error = 0.0;  ///< > 0, same unit
  bool hasImag = false;  ///< scattering length: Im a_0 given
  double imag = 0.0, imagError = 0.0;
  std::string unit;  ///< the unit as written (for the output)
  double unitFactor = 1.0;  ///< the written unit in engine units
  // Level quantities: the level.
  int levelId = 0;
  int group = 0, level = 0;  ///< the engine's indices (LevelInfo)
  std::string jpi;           ///< as written (3-)
  // Pairs, as <levels> keys (0 when the quantity has none).
  int entrancePair = 0;  ///< resonance_strength: the entrance pair a + A
  int exitPair = 0;      ///< resonance_strength, branching_ratio: the exit pair b + B
  int pair = 0;          ///< resonance_energy (E_cm, E_lab), partial_width, anc, scattering_length
  std::string frame;     ///< resonance_energy: E_x, E_cm or E_lab
  int l = -1;            ///< anc
  int twoS = -1;         ///< anc, scattering_length (2s)
  bool coherent = false; ///< scattering_length: the spin-weighted sum over the channel spins
};

}  // namespace experiment
}  // namespace azure2

#endif
