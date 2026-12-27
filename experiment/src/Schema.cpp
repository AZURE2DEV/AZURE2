// The record kinds of format 3 and their fields (Schema.h; docs/upgrade/project_format3.md sections 3.2-3.10).
// One function per record kind fills its RecordKind member by member; its fields are rows made by the helpers below,
// whose names say what each argument is (no positional flags).  A new field is one row in its kind's list, e.g.
//
//   RequiredWhen("charge_state", "Charge state", IntAtLeast(1), Condition::Dimension({"per_charge"}),
//                "the beam's charge state q; per-charge units need it (F8)"),
//
// its value type one of Values.h's, its structure (if any) a FormSpec of StructuredValues().
#include "azure2/experiment/Schema.h"

#include "azure2/experiment/Kernels.h"

#include <utility>

namespace azure2 {
namespace experiment {

namespace {

// ---------------------------------------------------------------- value specs
ValueSpec Spec(ValueType t, const std::string &dimension = "") { return ValueSpec(t, dimension); }
/// Any real number.
ValueSpec Num() { return Spec(ValueType::Number); }
/// A real number > 0.
ValueSpec PositiveNum() {
  ValueSpec s = Spec(ValueType::Number);
  s.positive = true;
  return s;
}
ValueSpec IntAtLeast(long min) {
  ValueSpec s = Spec(ValueType::Integer);
  s.min = min;
  return s;
}
/// A number and a unit of `dimension`.
ValueSpec WithUnit(const std::string &dimension) { return Spec(ValueType::NumberWithUnit, dimension); }
/// A number > 0 and a unit of `dimension`.
ValueSpec PositiveWithUnit(const std::string &dimension) {
  ValueSpec s = Spec(ValueType::NumberWithUnit, dimension);
  s.positive = true;
  return s;
}
ValueSpec Nuis(const std::string &dimension) { return Spec(ValueType::Nuisance, dimension); }
ValueSpec Words(std::vector<std::string> values) {
  ValueSpec s = Spec(ValueType::Enum);
  s.values = std::move(values);
  return s;
}
/// The name of a record of one of `kinds`.
ValueSpec Ref(std::vector<std::string> kinds) {
  ValueSpec s = Spec(ValueType::Reference);
  s.values = std::move(kinds);
  return s;
}
/// The name of a record of one of `kinds`, optionally followed by @<epoch>.
ValueSpec RefWithEpoch(std::vector<std::string> kinds) {
  ValueSpec s = Ref(std::move(kinds));
  s.epoch = true;
  return s;
}
/// A grid of `dimension` (section 3.8).
ValueSpec GridOf(const std::string &dimension) { return Spec(ValueType::Grid, dimension); }
/// A grid of `dimension`, or the word 'none'.
ValueSpec GridOrNone(const std::string &dimension) {
  ValueSpec s = GridOf(dimension);
  s.none = true;
  return s;
}
ValueSpec Structured(const FormSpec &form) {
  ValueSpec s = Spec(ValueType::Form);
  s.form = &form;
  return s;
}
ValueSpec QuantityEnum(const std::string &recordKind) {
  ValueSpec s = Words(QuantityNames(recordKind));
  for (const Quantity &q : Quantities())
    for (const std::string &a : q.aliases)
      for (const std::string &k : q.recordKinds)
        if (k == recordKind) s.aliases.push_back({a, q.name});
  return s;
}

// ---------------------------------------------------------------- parts and alternatives of structured values
/// A positional part (positional parts come first, in order).
PartSpec Pos(const std::string &name, ValueSpec spec, const std::string &doc = "") {
  PartSpec p;
  p.name = name;
  p.spec = std::move(spec);
  p.doc = doc;
  return p;
}
/// A required part written "<name> <value>".
PartSpec Kw(const std::string &name, ValueSpec spec, const std::string &doc = "") {
  PartSpec p = Pos(name, std::move(spec), doc);
  p.keyword = true;
  return p;
}
/// An optional part written "<name> <value>"; `defaultText` is its value when absent ("" for none).
PartSpec OptionalKw(const std::string &name, ValueSpec spec, const std::string &doc, const std::string &defaultText = "") {
  PartSpec p = Kw(name, std::move(spec), doc);
  p.optional = true;
  p.defaultText = defaultText;
  return p;
}
/// The alternative led by the word `keyword`.
Alternative Keyword(const std::string &keyword, std::vector<PartSpec> parts, const std::string &doc) {
  Alternative a;
  a.keyword = keyword;
  a.parts = std::move(parts);
  a.doc = doc;
  return a;
}
/// The alternative chosen when no keyword of the form matches (or the form's only one).
Alternative Unkeyed(std::vector<PartSpec> parts, const std::string &doc) { return Keyword("", std::move(parts), doc); }

// ---------------------------------------------------------------- fields
const Condition kNever = Condition::Of(Condition::Always, true);

FieldDef Field(const std::string &key, const std::string &title, ValueSpec spec, const std::string &doc) {
  FieldDef f;
  f.key = key;
  f.title = title;
  f.spec = std::move(spec);
  f.doc = doc;
  return f;
}
/// Required in every record of the kind.
FieldDef Req(const std::string &key, const std::string &title, ValueSpec spec, const std::string &doc) {
  return Field(key, title, std::move(spec), doc);
}
/// Optional in every record of the kind.
FieldDef Opt(const std::string &key, const std::string &title, ValueSpec spec, const std::string &doc) {
  FieldDef f = Field(key, title, std::move(spec), doc);
  f.required = kNever;
  return f;
}
/// Where it applies and whether it is required is decided by the record's quantity row (Quantity::fields).
FieldDef ByQ(const std::string &key, const std::string &title, ValueSpec spec, const std::string &doc) {
  FieldDef f = Opt(key, title, std::move(spec), doc);
  f.byQuantity = true;
  return f;
}
/// Applies (and is optional) where `applies` holds; refused elsewhere.
FieldDef OptionalWhen(const std::string &key, const std::string &title, ValueSpec spec, Condition applies,
                      const std::string &doc) {
  FieldDef f = Opt(key, title, std::move(spec), doc);
  f.applies = std::move(applies);
  return f;
}
/// Applies and is required where `applies` holds; refused elsewhere.
FieldDef RequiredWhen(const std::string &key, const std::string &title, ValueSpec spec, Condition applies,
                      const std::string &doc) {
  FieldDef f = Field(key, title, std::move(spec), doc);
  f.applies = std::move(applies);
  return f;
}
/// The field, required (among the records it applies to) where `required` holds.
FieldDef RequiredIf(FieldDef f, Condition required) {
  f.required = std::move(required);
  return f;
}
FieldDef Repeatable(FieldDef f) {
  f.repeatable = true;
  return f;
}
/// A field a user sets rarely (FieldDef::rare): a form shows it one click away unless the record sets it.
FieldDef Rare(FieldDef f) {
  f.rare = true;
  return f;
}
FieldDef Defaulted(FieldDef f, const std::string &defaultText) {
  f.defaultText = defaultText;
  return f;
}

std::vector<FieldDef> Concat(std::vector<std::vector<FieldDef>> lists) {
  std::vector<FieldDef> all;
  for (std::vector<FieldDef> &l : lists) all.insert(all.end(), l.begin(), l.end());
  return all;
}

// ---------------------------------------------------------------- structured values (sections 3.3-3.10)
struct Forms {
  FormSpec shift, quadrature, gammaLine, secondaryGamma, secondaryParticle, orders, function, param, epoch, stopping, straggling,
      isotope, isotopeSum, thicknessSpread, doppler, spread, profile, resolution, udr, channelSpin, central, spinOrbit, wave;
  FormSpec branching, remainder, mixing, decaySign;
  FormSpec reference;
  FormSpec xError;
};

Forms MakeForms() {
  Forms f;
  f.shift = {{Keyword("offset", {Pos("value", Nuis("energy"))}, "E' = E + offset"),
              Keyword("sqrt", {Pos("value", Nuis("sqrt_energy"))}, "E' = E + b sqrt(E), b in MeV^1/2 with E in MeV"),
              Unkeyed({Pos("scale", Ref({"energy_scale"}))}, "the terms of a shared energy_scale record")}};
  f.quadrature = {{Unkeyed({Kw("points", IntAtLeast(1), "sub-points of the fold; no default (every <targetInt> line states it)"),
                            OptionalKw("width_multiplier", PositiveNum(), "resonance-width multiplier of the adaptive grid (left out: 20, a pure Gaussian convolution a smaller core)", "20"),
                            OptionalKw("per_width", PositiveNum(), "points per resonance width", "50")},
                           "")}};
  f.secondaryGamma = {{Unkeyed({Kw("L", IntAtLeast(1), "multipolarity"), Kw("Ic", Spec(ValueType::Spin), "spin of the intermediate state"),
                                Kw("delta", Num(), "mixing ratio")},
                               "unobserved primary, observed secondary photon (UPOS)")}};
  f.gammaLine = {{Unkeyed({Kw("L", IntAtLeast(1), "multipolarity"), Kw("Ic", Spec(ValueType::Spin), "spin of the level fed"),
                           Kw("energy", PositiveWithUnit("energy"), "the transition's energy"),
                           Kw("detector", WithUnit("angle"), "the detector's lab angle to the beam"),
                           Kw("resolution", PositiveWithUnit("energy"), "the detector's Gaussian FWHM at that energy"),
                           OptionalKw("delta", Num(), "amplitude ratio of L + 1 to L", "0")},
                          "the residual nucleus's gamma ray and its detector")}};
  f.secondaryParticle = {{Unkeyed({Kw("l", IntAtLeast(0), "orbital angular momentum of the secondary decay"),
                                   Kw("s", Spec(ValueType::Spin), "channel spin of the secondary decay (particle + daughter)"),
                                   OptionalKw("delta", Num(), "amplitude ratio of l + 2 to l (same s)", "0")},
                                  "unobserved primary, observed secondary particle")}};
  f.orders = {{Unkeyed({Pos("first", IntAtLeast(0)), Pos("last", IntAtLeast(0))}, "the Legendre orders first..last")}};
  f.reference = {{Unkeyed({Pos("file", Spec(ValueType::Path), "two columns: energy (the data set's energy role, frame and "
                                                                  "unit), cross section"),
                           OptionalKw("unit", Spec(ValueType::Unit, "cross_section"), "unit of the cross-section column", "b")},
                          "a tabulated reference cross section (ratio_to_reference)")}};
  f.xError = {{Keyword("column", {}, "sigma_E from the data file's energy_error[<unit>] column (the energy column's frame)"),
               Keyword("constant", {Pos("sigma", PositiveWithUnit("energy"), "sigma_E in the energy column's frame")},
                       "one sigma_E for every point"),
               Keyword("percent", {Pos("value", PositiveNum(), "sigma_E / E in per cent")}, "sigma_E = value/100 x E")}};
  f.function = {{Unkeyed({Pos("expression", Spec(ValueType::Formula), "x = E_lab of the point in MeV"),
                          Pos("unit", Spec(ValueType::Unit, "energy"))},
                         "a shift term function(x) in the stated unit; its parameters are 'param' fields")}};
  f.param = {{Unkeyed({Pos("name", Spec(ValueType::Name)), Pos("value", Nuis(""))}, "")}};
  f.epoch = {{Unkeyed({Pos("name", Spec(ValueType::Name)), Kw("areal_density", Nuis("areal_density"))},
                      "the areal density of the target in one epoch of a campaign (data sets name target@epoch)")}};
  f.stopping = {{Keyword("formula",
                         {Pos("expression", Spec(ValueType::Formula), "x = E_lab/MeV"), Pos("unit", Spec(ValueType::Unit, "stopping")),
                          OptionalKw("scale", Nuis(""), "stopping-scale nuisance s (epsilon -> s epsilon); left out: none")},
                         "stopping cross section per active atom"),
                 Keyword("evaluation", {OptionalKw("scale", Nuis(""), "stopping-scale nuisance s, one per (material, projectile)", "1")},
                         "SRIM-2013's stopping of the composition (stopping/, cite SRIM), per atom of the active element"),
                 Keyword("table",
                         {Pos("file", Spec(ValueType::Path), "two columns: lab energy, stopping per atom of the material"),
                          Pos("energy_unit", Words({"MeV", "keV"})), Pos("stopping_unit", Words({"eV/1e15atoms/cm2", "MeV*cm2/g"})),
                          OptionalKw("scale", Nuis(""), "stopping-scale nuisance s, one per (material, projectile)", "1")},
                         "a measured stopping of the composition (stopping/'s user table), per atom of the material")}};
  f.straggling = {{Keyword("none", {}, "no straggling"),
                   Keyword("bohr", {}, "Bohr straggling from the entrance charges and the stopping"),
                   Keyword("coefficient", {Pos("value", PositiveWithUnit("sqrt_energy")), Pos("frame", Words({"cm"}))},
                           "sigma = c sqrt(dE) with c and dE in the c.m. frame")}};
  ValueSpec spreadWidth = Nuis("areal_density");  // '%': per cent of the areal density in use; no mode: fixed
  spreadWidth.percentOrModeless = true;
  f.thicknessSpread = {{Keyword("gaussian", {Pos("rms", spreadWidth, "the rms of the areal density, at most 1/3 of it")},
                                "a Gaussian distribution of the areal density, truncated at zero thickness"),
                        Keyword("uniform", {Pos("half_width", spreadWidth, "at most the areal density")},
                                "the areal density uniform within +- half_width")}};
  f.isotope = {{Unkeyed({Pos("nucleus", Spec(ValueType::Nucleus)), Pos("abundance", Nuis(""))}, "abundance weight of a target nucleus")}};
  f.isotopeSum = {{Keyword("none", {}, "no constraint on the sum of the abundances"),
                   Keyword("prior", {Pos("centre", Num()), Pos("width", PositiveNum())}, "a Gaussian prior on the sum of the abundances")}};
  ValueSpec temperature = Nuis("temperature");  // its own, or one shared by the targets naming a temperature record
  temperature.refKinds = {"temperature"};
  f.doppler = {{Keyword("free_gas", {Pos("temperature", temperature)}, "free-gas Doppler broadening of the target atoms")}};
  f.spread = {{Unkeyed({Pos("sigma", WithUnit("energy")), Pos("frame", Words({"lab", "cm"}))}, "a constant Gaussian sigma"),
               Keyword("formula",
                       {Pos("expression", Spec(ValueType::Formula), "x = E_lab/MeV"), Pos("unit", Spec(ValueType::Unit, "energy")),
                        Pos("frame", Words({"lab", "cm"}))},
                       "sigma(E_lab); 'cm' is the convention before 2026-10")}};
  f.profile = {{Keyword("skewed_gaussian",
                        {Kw("xi", WithUnit("energy")), Kw("omega", PositiveWithUnit("energy")), Kw("alpha", Num()), Kw("weight", PositiveNum())},
                        "one skewed Gaussian of the beam energy distribution")}};
  f.resolution = {{Unkeyed({Pos("sigma", WithUnit("energy")), Pos("frame", Words({"lab", "cm"}))}, "a Gaussian energy resolution")}};
  // The table kernels of a detector's energy resolution (Kernels.h, Kernel::tableForm): one form per row, named by the
  // last word of its keyword, a keyword part per parameter: a positive value with a unit of its dimension, or, for a
  // parameter a fit may vary (KernelParameter::fittable), the nuisance every fitted number of a record is written with.
  const std::string resolutionField = "detector.energy_resolution ";
  for (const Kernel &k : Kernels()) {
    if (!k.tableForm || k.keyword.compare(0, resolutionField.size(), resolutionField) != 0) continue;
    std::vector<PartSpec> parts;
    for (const KernelParameter &p : k.parameters)
      parts.push_back(Kw(p.name, p.fittable ? Nuis(p.dimension) : PositiveWithUnit(p.dimension), p.doc));
    f.resolution.alternatives.push_back(Keyword(k.keyword.substr(resolutionField.size()), parts, k.doc));
  }
  f.udr = {{Unkeyed({Kw("file", Spec(ValueType::Path)), Kw("flight_path", PositiveWithUnit("length")), Kw("burst", WithUnit("time")),
                     Kw("channel", WithUnit("time")), Kw("centred", Words({"yes", "no"}))},
                    "SAMMY's time-of-flight resolution (UDR)")}};
  f.branching = {{Unkeyed({Pos("final", Spec(ValueType::Pair), "the photon pair of the final state, g+<nucleus>[<E_x>]"),
                           Pos("value", Nuis(""), "b_f = Gamma_f / Gamma_gamma")},
                          "the branching of the level's gamma decay to one final state")}};
  f.remainder = {{Unkeyed({Pos("final", Spec(ValueType::Pair), "the photon pair of the final state"),
                           OptionalKw("prior", Spec(ValueType::NumberList), "a Gaussian prior '<centre> <width>' on 1 - sum b_f")},
                          "the final state whose branching is 1 - the sum of the others (not a parameter)")}};
  f.mixing = {{Unkeyed({Pos("final", Spec(ValueType::Pair), "the photon pair of the final state"),
                        Pos("value", Nuis(""), "delta_f, Krane-Steffen sign: delta^2 = Gamma_{L+1} / Gamma_L")},
                       "the mixing ratio of a final state with two multipolarities")}};
  f.decaySign = {{Unkeyed({Pos("final", Spec(ValueType::Pair), "the photon pair of the final state"), Pos("sign", Words({"+", "-"}))},
                          "the interference sign of the final state's L amplitude (default +)")}};
  f.channelSpin = {{Keyword("coherent", {}, "the coherent scattering length"), Unkeyed({Pos("spin", Spec(ValueType::Spin))}, "the channel spin")}};
  f.central = {{Keyword("woods_saxon",
                        {Kw("depth", PositiveWithUnit("energy"), "V0 > 0, attractive"), Kw("radius", PositiveWithUnit("length"), "R"),
                         Kw("diffuseness", PositiveWithUnit("length"), "a")},
                        "V_N(r) = -V0 / (1 + exp((r - R)/a))"),
                Keyword("gaussian", {Kw("depth", PositiveWithUnit("energy"), "V0 > 0, attractive"), Kw("width", PositiveWithUnit("length"), "r0")},
                        "V_N(r) = -V0 exp(-(r/r0)^2)")}};
  f.spinOrbit = {{Keyword("woods_saxon",
                          {Kw("depth", PositiveWithUnit("energy"), "V_so > 0: lowers j = l + i"), Kw("radius", PositiveWithUnit("length"), "R_so"),
                           Kw("diffuseness", PositiveWithUnit("length"), "a_so"),
                           Kw("on", Words({"light", "heavy"}), "the particle whose spin i the term couples to l (the one particle of the pair with spin)"),
                           Kw("operator", Words({"2l.s"}), "2 l.i = j(j+1) - l(l+1) - i(i+1), FRESCO's convention: a strength quoted for l.s is twice this V_so")},
                          "v_so(r) <2 l.i>, v_so = V_so (2.000 fm^2) (1/r) df/dr, f = 1/(1 + exp((r - R_so)/a_so))")}};
  f.wave = {{Unkeyed({Kw("l", IntAtLeast(0), "the orbital angular momentum of the partial wave"),
                      OptionalKw("J", Spec(ValueType::Spin), "only the channels of this total J (left out: every J of this l)"),
                      OptionalKw("depth", PositiveWithUnit("energy"), "V0 of the central term in this partial wave, in both halves (left out: the central depth)"),
                      OptionalKw("width", PositiveWithUnit("length"), "r0 of a Gaussian central term in this partial wave, in both halves (left out: the central width; refused with a Woods-Saxon term)"),
                      OptionalKw("radius", PositiveWithUnit("length"), "R of a Woods-Saxon central term in this partial wave, in both halves (left out: the central radius; refused with a Gaussian term)"),
                      OptionalKw("diffuseness", PositiveWithUnit("length"), "a of a Woods-Saxon central term in this partial wave (left out: the central diffuseness; refused with a Gaussian term)"),
                      OptionalKw("background", Words({"interior"}), "the R-function of the potential inside the channel radius as the background of the "
                                                                   "channel's diagonal R-matrix element (potential_background.md); left out: none"),
                      OptionalKw("boundary", Num(), "B_bg of the background (dimensionless); required with background"),
                      OptionalKw("subtract", IntAtLeast(0), "the node number of a box state of the potential whose pole is subtracted "
                                                            "from the background (a state a level of the project represents); left out: none"),
                      OptionalKw("capture", Words({"interior"}), "the interior direct capture of the background: the potential's interior wave, "
                                                                "driven by the channel's full wave at a_c, captured into the potential's bound state "
                                                                "inside a_c (potential_background.md section 5); left out: none"),
                      OptionalKw("charge_e1", Num(), "the interior charge of the interior capture: a charge number q (units of e) added to "
                                                     "the pair's own in the E1 operator inside the channel radius, q r "
                                                     "(potential_background.md section 14); needs capture interior; left out: 0"),
                      OptionalKw("charge_e2", Num(), "as charge_e1 for the E2 operator (q r^2); left out: 0"),
                      OptionalKw("only", Words({"bound_state"}), "the depth and width of this wave give the bound-state shape of the "
                                                                 "interior capture only; the wave's channel functions are the point-Coulomb "
                                                                 "ones (potential_background.md section 5.9); left out: they act on both"),
                      OptionalKw("absorption", WithUnit("energy"), "W0 >= 0 of an absorptive (imaginary) term -i W(E) f_I(r) of this wave's "
                                                                   "potential inside the channel radius: flux leaves the wave and appears in no "
                                                                   "channel (potential_background.md section 15); needs background; left out: none"),
                      OptionalKw("absorption_shape", Words({"volume", "surface"}), "f_I: volume, the form of the central term; surface, the "
                                                                                   "derivative Woods-Saxon 4 e^x/(1 + e^x)^2, x = (r - R)/a; "
                                                                                   "left out: volume"),
                      OptionalKw("absorption_radius", PositiveWithUnit("length"), "R of a Woods-Saxon f_I (left out: the wave's radius)"),
                      OptionalKw("absorption_diffuseness", PositiveWithUnit("length"), "a of a Woods-Saxon f_I (left out: the wave's diffuseness)"),
                      OptionalKw("absorption_width", PositiveWithUnit("length"), "r0 of a Gaussian f_I (left out: the wave's width)"),
                      OptionalKw("absorption_above", Spec(ValueType::Pair), "the absorption acts above the threshold of this particle pair of "
                                                                            "<levels> only (its label, section 3.5); left out: at every energy"),
                      OptionalKw("absorption_onset", WithUnit("energy"), "the same by a number: the channel energy of this wave's pair (c.m.) "
                                                                         "above which the absorption acts; not with absorption_above"),
                      OptionalKw("absorption_rise", PositiveWithUnit("energy"), "with an onset: W(E) = W0 x^2/(x^2 + rise^2), x the energy above "
                                                                                "the onset; left out: a step"),
                      OptionalKw("depth_slope", Num(), "V1 (MeV per MeV): inside the channel radius the wave's real depth is "
                                                       "V0 + V1 (E - E0), E the channel energy (c.m.); needs background; left out: 0"),
                      OptionalKw("depth_reference", WithUnit("energy"), "E0 of depth_slope (channel energy, c.m.); left out: 0")},
                     "what one partial wave of the pair has of its own (docs/upgrade/potential_background.md)")}};
  return f;
}

/// The structured values, built once (ValueSpec::form points into this table).
const Forms &StructuredValues() {
  static const Forms forms = MakeForms();
  return forms;
}

// ---------------------------------------------------------------- fields shared by several kinds
/// The pair keys of <levels> for a reaction whose label names two pairs (section 3.5): written labels, as the level
/// ID of a datum (F13 (a)); accepted only where the label alone is ambiguous and required there (step 3 checks both
/// against <levels>).  On a sum or a ratio a key applies to every term whose label names several pairs on that side
/// (a term whose label names one pair keeps it), so the terms that need a key share it.
std::vector<FieldDef> PairKeyFields() {
  return {Rare(Opt("entrance_pair", "Entrance pair key", IntAtLeast(1),
                   "the <levels> pair key of the entrance pair, only where the reaction label names two pairs; on a "
                   "sum or ratio, of every term whose label names two")),
          Rare(Opt("exit_pair", "Exit pair key", IntAtLeast(1),
                   "the <levels> pair key of the exit pair, only where the reaction label names two pairs; on a sum "
                   "or ratio, of every term whose label names two"))};
}

/// Fields of the apparatus that format 3 had and no longer has, with what to do (RecordKind::deleted).
std::vector<std::pair<std::string, std::string>> DeletedApparatusFields() {
  return {{"fold_windows", "remove it; the shared mesh folds every point of the data set, and energy windows, the "
                           "blend at their edges and the automatic tolerance no longer exist"}};
}

std::vector<FieldDef> ApparatusFields() {
  const Forms &f = StructuredValues();
  const Condition fold = Condition::Of(Condition::Fold);
  return {ByQ("target", "Target", RefWithEpoch({"target"}), "the target record (and epoch) the beam passed through"),
          ByQ("beam", "Beam", Ref({"beam"}), "the beam record: energy spread or profile"),
          ByQ("detector", "Detector", Ref({"detector"}), "the detector record: Q_k, resolution, UDR"),
          RequiredWhen("quadrature", "Quadrature", Structured(f.quadrature), fold, "sub-point grid of the fold")};
}

std::vector<FieldDef> QuantityFields() {
  const Forms &f = StructuredValues();
  return {ByQ("J", "J", Spec(ValueType::Spin), "total spin of the phase shift"),
          ByQ("l", "l", IntAtLeast(0), "orbital angular momentum of the phase shift"),
          ByQ("s", "s", Spec(ValueType::Spin), "channel spin of the phase shift"),
          ByQ("operator", "Spin operator", Spec(ValueType::SpinOperator),
              "the operator of the spin observable Re(c Tr(F A F^dagger B))/Tr(F F^dagger) (Madison frame): b:y is A_y, t:y the "
              "target analysing power, b:y*t:y C_yy, b:yy and b:T20 tensor analysing powers, e1:y an outgoing polarization, "
              "b:y>e1:y a polarization transfer"),
          ByQ("expansion", "Legendre expansion", Words({"a_over_a0", "absolute", "rsl", "2l2", "4pi"}),
              "the normalisation of the Legendre coefficients (data_kinds.md section 5.2)"),
          Rare(ByQ("multipole", "Multipole", Words({"E1", "E2"}),
                   "the photon multipole the cross section is filtered to (M8)")),
          Rare(ByQ("line_window", "Final-state line window", PositiveWithUnit("energy"),
                   "capture into a broad unbound final state: the half-width W of the gamma-line window of the analysis; the "
                   "cross section (or the sums of an analysing power of capture) is integrated over the final state's line "
                   "shape for E_f within E_R +- W")),
          Rare(ByQ("line_shape", "Final-state line shape", Words({"level", "group"}),
                   "with line_window: 'level' (the default) the line shape of the final level alone; 'group' that of the "
                   "level matrix of the final level's J^pi group (background poles included), each level of the group fed "
                   "by the photon widths of its own capture pair (a level without one is not fed); Brune parametrization")),
          Rare(ByQ("shape", "Shape constant g", WithUnit("inverse_energy"),
                   "g of the modified S factor E sigma exp(2 pi eta + g E), e.g. 0.46 1/MeV for 12C + 12C")),
          Rare(ByQ("secondary_gamma", "Secondary gamma", Structured(f.secondaryGamma), "UPOS: L, Ic, delta")),
          Rare(ByQ("gamma_line", "Gamma-ray line", Structured(f.gammaLine),
                   "the recoiling nucleus's gamma ray whose Doppler profile was measured: L, Ic, energy, detector, resolution")),
          Rare(ByQ("secondary_particle", "Secondary particle", Structured(f.secondaryParticle),
                   "UPOS with a particle as the secondary: l, channel spin s, delta (l + 2 to l)")),
          ByQ("charge_state", "Charge state", IntAtLeast(1), "the beam's charge state q; per-charge units need it (F8)"),
          ByQ("efficiency", "Efficiency x branching", Nuis(""), "detection efficiency times branching of counted photons (F9)"),
          Rare(ByQ("thm", "THM experiment", Spec(ValueType::Name), "the experiment[<name>] of <thm>, or global")),
          Rare(ByQ("reference", "Reference cross section", Structured(f.reference),
                   "the table sigma_ref(E) the values are divided by: interpolated linearly in log sigma against E")),
          Rare(OptionalWhen("thm_weight", "THM weight file", Spec(ValueType::Path), Condition::Present("thm"),
                            "the weight table of <thm> weight[k]"))};
}

std::vector<FieldDef> TextFields() {
  return {Rare(Opt("source", "Source", Spec(ValueType::Text), "where the numbers come from; never read by the physics")),
          Rare(Opt("exfor", "EXFOR", Spec(ValueType::Text), "the EXFOR entry and subentry")),
          Rare(Opt("doi", "DOI", Spec(ValueType::Text), "the DOI of the publication"))};
}

// ---------------------------------------------------------------- record kinds (section 3.2)
RecordKind DatasetKind() {
  const Forms &f = StructuredValues();
  ValueSpec norm = Nuis("");
  norm.profiled = true;
  norm.refKinds = {"normalization"};
  RecordKind k;
  k.kind = "dataset";
  k.sections = {"data"};
  k.title = "Data set";
  k.doc = "Measured values of one quantity in one data file (section 3.4).";
  k.fields = Concat({{Req("reaction", "Reaction", Spec(ValueType::Reaction), "the reaction expression (section 3.5)")},
                     PairKeyFields(),
                     {Req("quantity", "Quantity", QuantityEnum("dataset"), "what the numbers are (section 7.2)"),
                      Req("unit", "Unit", Spec(ValueType::Unit, "@quantity"), "unit of the value and error columns"),
                      Req("file", "Data file", Spec(ValueType::Path), "the data file, relative to the project"),
                      Req("columns", "Columns", Spec(ValueType::Columns), "role of each column (section 3.4.1)"),
                      Opt("energy_window", "Energy window", Spec(ValueType::Range, "energy"),
                          "rows outside are not used; the frame is the energy column's"),
                      OptionalWhen("angle_window", "Angle window", Spec(ValueType::Range, "angle"),
                                   Condition::Of(Condition::AngleAxis), "rows outside are not used"),
                      Req("norm", "Normalization", norm, "the normalization nuisance, or the name of a shared normalization record"),
                      Repeatable(Opt("shift", "Energy shift", Structured(f.shift), "a term of the energy shift; terms add")),
                      Rare(OptionalWhen("angle_shift", "Angle shift", Ref({"angle_scale"}), Condition::Of(Condition::AngleAxis),
                                        "the angle_scale record whose offset the detection angles of the rows take "
                                        "(angle_window selects on the angles as given)")),
                      Rare(Opt("energy_error", "x error", Structured(f.xError),
                               "point-to-point energy uncertainty sigma_E, added to the y error as the variance of the "
                               "model over it (effective variance; a common offset is a shift, beam spread and target "
                               "thickness are the beam's and target's effects); left out: none")),
                      Opt("covariance", "Covariance file", Spec(ValueType::Path),
                          "the covariance of the points (and of the other data sets the file names), a text file of "
                          "blocks, diagonals and vectors relative to the project (data_formats.rst, Data Covariance "
                          "Files)"),
                      Defaulted(Opt("active", "Active", Words({"yes", "no"}), "an inactive data set is not used"), "yes")},
                     ApparatusFields(), QuantityFields(), TextFields()});
  k.deleted = DeletedApparatusFields();
  return k;
}

RecordKind NormalizationKind() {
  RecordKind k;
  k.kind = "normalization";
  k.sections = {"data"};
  k.title = "Shared normalization";
  k.doc = "One normalization shared by the data sets that name it (F6).";
  k.fields = {Req("value", "Value", Nuis(""), "the normalization nuisance")};
  return k;
}

RecordKind EnergyScaleKind() {
  const Forms &f = StructuredValues();
  RecordKind k;
  k.kind = "energy_scale";
  k.sections = {"data"};
  k.title = "Shared energy scale";
  k.doc = "Energy-shift terms shared by the data sets that name it (F6); summed in the order offset, sqrt, function.";
  k.fields = {Opt("offset", "Offset", Nuis("energy"), "E' = E + offset"),
              Opt("sqrt", "sqrt(E) term", Nuis("sqrt_energy"), "E' = E + b sqrt(E)"),
              Opt("function", "Function", Structured(f.function), "E' = E + f(x), x = E_lab/MeV"),
              Repeatable(OptionalWhen("param", "Parameter", Structured(f.param), Condition::Present("function"),
                                      "a parameter aj of the function: named a0, a1, ... as the expression uses them, each once, in any order"))};
  k.oneOf = {{"offset", "sqrt", "function"}};
  return k;
}

RecordKind AngleScaleKind() {
  RecordKind k;
  k.kind = "angle_scale";
  k.sections = {"data"};
  k.title = "Shared angle offset";
  k.doc = "One offset of the detection angle shared by the data sets that name it (angle_shift): theta' = theta + offset "
          "in the frame of `frame`.";
  k.fields = {Req("offset", "Offset", Nuis("angle"), "the angle offset (deg): theta' = theta + offset"),
              Defaulted(Opt("frame", "Frame", Words({"lab", "cm"}),
                            "the frame of the offset: lab (the detector's angle; rows given at c.m. angles are taken to the "
                            "lab at their shifted lab energy and back) or cm (added to the c.m. angle)"),
                        "lab")};
  return k;
}

RecordKind ExtrapolationKind() {
  const Forms &f = StructuredValues();
  RecordKind k;
  k.kind = "extrapolation";
  k.sections = {"extrapolations"};
  k.title = "Extrapolation";
  k.doc = "Model values on a grid, without data (section 3.8, F20).";
  k.fields = Concat({{Req("reaction", "Reaction", Spec(ValueType::Reaction), "the reaction expression (section 3.5)")},
                     PairKeyFields(),
                     {Req("quantity", "Quantity", QuantityEnum("extrapolation"), "what is computed (section 7.2)"),
                      Req("unit", "Unit", Spec(ValueType::Unit, "@quantity"), "unit of the output values"),
                      Req("energies", "Energies", GridOf("energy"), "the energy grid: range, list, file or adaptive (section 3.8)"),
                      Opt("angles", "Angles", GridOrNone("angle"), "the angle grid; required for quantities with an angle"),
                      Defaulted(Opt("active", "Active", Words({"yes", "no"}), "an inactive extrapolation is not computed"), "yes"),
                      ByQ("orders", "Legendre orders", Structured(f.orders), "the Legendre orders computed")},
                     ApparatusFields(), QuantityFields()});
  k.deleted = DeletedApparatusFields();
  k.refused = {{"file", "an extrapolation has no data file (F20)"},
               {"columns", "an extrapolation has no data file (F20)"},
               {"norm", "an extrapolation has no normalization (F20)"},
               {"shift", "an extrapolation has no energy shift (F20)"},
               {"covariance", "an extrapolation has no data (F20)"},
               {"energy_error", "an extrapolation has no data, hence no x errors (F20)"},
               {"energy_window", "the grid is the extrapolation's energy range (F20)"},
               {"angle_window", "the grid is the extrapolation's angle range (F20)"},
               {"angle_shift", "an extrapolation has no measured angles to offset (F20)"}};
  return k;
}

RecordKind TargetKind() {
  const Forms &f = StructuredValues();
  RecordKind k;
  k.kind = "target";
  k.sections = {"targets"};
  k.title = "Target";
  k.doc = "The target the beam passes through: thickness, stopping, straggling, isotopes, Doppler, screening (F7).";
  k.fields = {Req("kind", "Kind", Words({"layer", "infinite", "sample", "none"}),
                  "layer: finite areal density; infinite: thick target; sample: neutron sample (atoms/b); none: isotopes only"),
              RequiredWhen("active", "Active nucleus", Spec(ValueType::Nucleus), Condition::Is("kind", {"layer", "infinite", "sample"}),
                           "the nucleus the areal density and the stopping count"),
              RequiredIf(OptionalWhen("composition", "Composition", Spec(ValueType::Composition), Condition::Is("kind", {"layer", "infinite"}),
                                      "element stoichiometry; needed by 'stopping evaluation' and 'stopping table'"),
                         Condition::Is("stopping", {"evaluation", "table"})),
              RequiredWhen("areal_density", "Areal density", Nuis("areal_density"), Condition::Is("kind", {"layer", "sample"}),
                           "areal density of the active nucleus"),
              Repeatable(OptionalWhen("epoch", "Epoch", Structured(f.epoch), Condition::Present("areal_density"),
                                      "the areal density in one epoch (K5)")),
              Rare(OptionalWhen("areal_density_spread", "Areal density spread", Structured(f.thicknessSpread),
                                Condition::Is("kind", {"sample"}),
                                "the distribution of the areal density over the beam spot, averaged by a transmission "
                                "at each energy before the resolution; its width fixed (also without a mode) or fit")),
              RequiredWhen("stopping", "Stopping", Structured(f.stopping), Condition::Is("kind", {"layer", "infinite"}),
                           "stopping cross section"),
              RequiredWhen("straggling", "Straggling", Structured(f.straggling), Condition::Is("kind", {"layer", "infinite"}),
                           "energy straggling in the target"),
              Rare(OptionalWhen("phase", "Phase", Words({"solid", "gas"}), Condition::Is("stopping", {"evaluation"}),
                                "solid or gas stopping (left out: gas for one natural-gas element, solid otherwise; a "
                                "gaseous compound must say gas)")),
              Rare(OptionalWhen("compound_correction", "Compound correction", PositiveNum(),
                                Condition::Is("stopping", {"evaluation"}),
                                "SRIM's compound factor C of Bragg's rule (left out: 1)")),
              Repeatable(Opt("isotope", "Isotope", Structured(f.isotope), "abundance weight of a target nucleus")),
              Rare(OptionalWhen("isotope_sum", "Isotope sum", Structured(f.isotopeSum), Condition::Present("isotope"),
                                "constraint on the sum of the abundances")),
              Rare(Opt("doppler", "Doppler", Structured(f.doppler),
                       "free-gas Doppler broadening: free_gas, then the temperature nuisance or the name of a shared "
                       "temperature record")),
              Rare(OptionalWhen("doppler_rows", "Doppler rows", PositiveNum(), Condition::Present("doppler"),
                                "for a transmission or yield under a resolution: the Doppler-broadened values are computed "
                                "at this many energies per Doppler width (the standard deviation of the kernel in energy) "
                                "and taken linearly between them; left out: at every node of the energy grid (exact)")),
              Rare(Defaulted(OptionalWhen("scattering", "Scattering terms", Words({"none", "single", "multiple"}),
                                          Condition::Is("kind", {"sample"}),
                                          "the terms of a neutron_yield beyond the self-shielded Y0 (SAMMY III.D): "
                                          "single adds Y1, multiple Y1 + Y2"),
                             "none")),
              Rare(Defaulted(OptionalWhen("geometry", "Sample geometry", Words({"slab", "disk"}),
                                          Condition::Is("scattering", {"single", "multiple"}),
                                          "slab: the infinite slab; disk: a disk face-on to the beam, Y1 with the "
                                          "correction for the curved side (SAMMY III D.9-D.12; needs thickness and "
                                          "radius)"),
                             "slab")),
              Rare(RequiredIf(OptionalWhen("thickness", "Sample thickness", PositiveWithUnit("length"),
                                           Condition::Is("scattering", {"single", "multiple"}),
                                           "Z: the disk's thickness, or (slab, multiple) Z of the escape "
                                           "probability's 1 + Z/R; with radius"),
                              Condition::Present("radius"))),
              Rare(RequiredIf(OptionalWhen("radius", "Sample radius", PositiveWithUnit("length"),
                                           Condition::Is("scattering", {"single", "multiple"}),
                                           "R: the disk's radius, or (slab, multiple) R of the escape probability's "
                                           "1 + Z/R; with thickness"),
                              Condition::Present("thickness"))),
              Rare(OptionalWhen("beam_radius", "Beam radius", PositiveWithUnit("length"), Condition::Is("geometry", {"disk"}),
                                "the radius of a beam centred on the disk (left out: the sample's radius); a larger "
                                "beam counts as the sample's")),
              Rare(Opt("screening", "Electron screening", Nuis("energy"), "the screening potential U_e"))};
  return k;
}

RecordKind TemperatureKind() {
  RecordKind k;
  k.kind = "temperature";
  k.sections = {"targets"};
  k.title = "Shared temperature";
  k.doc = "One effective temperature of the free-gas Doppler broadening shared by the targets that name it "
          "(doppler free_gas <name>): one parameter <name>.value, one prior.";
  k.fields = {Req("value", "Value", Nuis("temperature"), "the temperature nuisance")};
  return k;
}

RecordKind BeamKind() {
  const Forms &f = StructuredValues();
  RecordKind k;
  k.kind = "beam";
  k.sections = {"targets"};
  k.title = "Beam";
  k.doc = "The beam's energy distribution (F7).";
  k.fields = {Opt("spread", "Energy spread", Structured(f.spread), "Gaussian energy spread"),
              Repeatable(Opt("profile", "Profile", Structured(f.profile), "a component of the beam energy distribution")),
              RequiredWhen("truncation", "Truncation", Num(), Condition::Present("profile"), "truncation of the profile"),
              RequiredWhen("detailed_balance", "Detailed balance", Words({"yes", "no"}), Condition::Present("profile"),
                           "the profile kernel by detailed balance")};
  k.oneOf = {{"spread", "profile"}};
  return k;
}

RecordKind DetectorKind() {
  const Forms &f = StructuredValues();
  RecordKind k;
  k.kind = "detector";
  k.sections = {"targets"};
  k.title = "Detector";
  k.doc = "Finite solid angle, energy resolution, time-of-flight resolution (F7).";
  k.fields = {Opt("attenuation", "Attenuation Q_k", Spec(ValueType::NumberList), "Q_0 ... Q_k, lab"),
              Opt("energy_resolution", "Energy resolution", Structured(f.resolution), "resolution of a reconstructed energy"),
              Opt("udr", "UDR", Structured(f.udr), "time-of-flight resolution")};
  k.oneOf = {{"attenuation", "energy_resolution", "udr"}};
  return k;
}

RecordKind DatumKind() {
  const Forms &f = StructuredValues();
  RecordKind k;
  k.kind = "datum";
  k.sections = {"modelData"};
  k.title = "Model datum";
  k.doc = "A literature value of a level property (section 3.10, M10).";
  k.fields = Concat({{Req("quantity", "Quantity", QuantityEnum("datum"), "what the value is (section 7.2)"),
                      ByQ("level", "Level", IntAtLeast(0), "the level ID of <levels> (column 9)"),
                      ByQ("J", "J^pi", Spec(ValueType::SpinParity), "must equal the level's J^pi (F13)"),
                      Rare(Opt("nucleus", "Compound nucleus", Spec(ValueType::Nucleus),
                               "the compound nucleus of the level, where its ID and J^pi are shared by levels of "
                               "several compound nuclei (an isospin level); the datum's pair, if it has one, names it too")),
                      ByQ("reaction", "Reaction", Spec(ValueType::Reaction), "entrance and exit"),
                      ByQ("frame", "Frame", Words({"E_x", "E_cm", "E_lab"}), "frame of a resonance energy"),
                      ByQ("pair", "Pair", Spec(ValueType::Pair), "the particle pair"),
                      ByQ("l", "l", IntAtLeast(0), "orbital angular momentum"),
                      ByQ("s", "s", Structured(f.channelSpin), "channel spin, or coherent"),
                      Req("value", "Value", WithUnit("@quantity"), "the value"),
                      Req("error", "Error", PositiveWithUnit("@quantity"), "its 1 sigma uncertainty"),
                      ByQ("imag", "Imaginary part", WithUnit("@quantity"), "Im of a scattering length"),
                      ByQ("imag_error", "Imaginary part error", PositiveWithUnit("@quantity"), "its 1 sigma uncertainty")},
                     TextFields()});
  return k;
}

RecordKind GammaDecayKind() {
  const Forms &f = StructuredValues();
  RecordKind k;
  k.kind = "gamma_decay";
  k.sections = {"gammaDecays"};
  k.title = "Radiative decay of a level";
  k.doc = "A level's radiative partial widths written as its total radiative width, branchings and mixing ratios "
          "(docs/upgrade/gamma_parametrisation.md).  Gamma_gamma is the sum of the level's radiative widths; like them it "
          "stays out of the resonance's total width, which is the sum of the particle widths.  The level's photon lines of "
          "<levels> carry 0.";
  k.fields = Concat({{Req("level", "Level", IntAtLeast(0), "the level ID of <levels> (column 9)"),
                      Req("J", "J^pi", Spec(ValueType::SpinParity), "must equal the level's J^pi (F13)"),
                      Req("total_width", "Total radiative width", Nuis("energy"), "Gamma_gamma, the sum of the radiative widths"),
                      Repeatable(Opt("branching", "Branching", Structured(f.branching), "b_f of one final state")),
                      Opt("remainder", "Remainder", Structured(f.remainder), "the final state that takes 1 - sum of the others"),
                      Rare(Repeatable(Opt("mixing", "Mixing ratio", Structured(f.mixing),
                                          "delta_f of a final state with L and L+1 (Krane-Steffen)"))),
                      Rare(Repeatable(Opt("sign", "Interference sign", Structured(f.decaySign),
                                          "the sign of a final state's L amplitude")))},
                     TextFields()});
  return k;
}

RecordKind PotentialKind() {
  const Forms &f = StructuredValues();
  RecordKind k;
  k.kind = "potential";
  k.sections = {"potentials"};
  k.title = "Hybrid potential";
  k.doc = "The nuclear potential of one particle pair: its channel functions come from the radial equation with the Coulomb "
          "potential of a uniformly charged sphere and a central nuclear term, integrated inward from the matching radius to "
          "the channel radius (docs/upgrade/spin_orbit_potential.md section 1.1).  A pair without a record has none.";
  k.fields = {Req("pair", "Pair", Spec(ValueType::Pair), "the particle pair of <levels> by its label (section 3.5)"),
              Rare(Opt("pair_key", "Pair key", IntAtLeast(1), "the <levels> pair key, only where the label names two pairs")),
              Req("coulomb_radius", "Coulomb radius", PositiveWithUnit("length"),
                  "R_C of the uniformly charged sphere of the Coulomb term (the old <potential> block: 3.5 fm)"),
              Req("central", "Central term", Structured(f.central), "the central nuclear term V_N(r)"),
              Opt("spin_orbit", "Spin-orbit term", Structured(f.spinOrbit),
                  "a spin-orbit term for a pair with one spinning particle (spin_orbit_potential.md section 2.1); absent: none"),
              Rare(Repeatable(Opt("wave", "Partial wave", Structured(f.wave),
                                  "a depth of its own and/or the interior background for the partial wave l (J) of the pair "
                                  "(docs/upgrade/potential_background.md); absent: neither"))),
              Rare(Defaulted(Opt("matching_radius", "Matching radius", PositiveWithUnit("length"),
                                 "r_m: beyond it the solution is the point-Coulomb one; above every channel radius of the "
                                 "pair"),
                             "15 fm")),
              Rare(Defaulted(Opt("step", "Numerov step", PositiveWithUnit("length"),
                                 "the step of the inward integration, adjusted so that the channel radius is a node"),
                             "0.0275 fm"))};
  return k;
}

RecordKind ChannelRadiusKind() {
  RecordKind k;
  k.kind = "channel_radius";
  k.sections = {"channelRadii"};
  k.title = "Channel radius";
  k.doc = "A radius of their own for some channels of one particle pair, in place of the pair's radius of <levels>: "
          "every channel of the pair with this l, or only those with the channel spin s or the total J given.  The most "
          "specific record that names a channel gives its radius (l, s and J; then l and one of them; then l alone).  "
          "Everything taken at the channel radius follows: penetrability, shift, hard-sphere phase, boundary condition "
          "and Wigner limit; with phase_radius the hard-sphere phase alone is taken at that radius (ENDF's APE != APT, "
          "SAMMY's effective radius).  A channel no record names keeps its pair's radius.";
  k.fields = {Req("pair", "Pair", Spec(ValueType::Pair), "the particle pair of <levels> by its label (section 3.5)"),
              Rare(Opt("pair_key", "Pair key", IntAtLeast(1), "the <levels> pair key, only where the label names two pairs")),
              Req("l", "Orbital angular momentum", IntAtLeast(0), "the l of the channels"),
              Req("radius", "Radius", PositiveWithUnit("length"), "the channel radius a_c of these channels"),
              Rare(Opt("phase_radius", "Phase radius", PositiveWithUnit("length"),
                       "the radius of their hard-sphere phase alone; absent: radius")),
              Rare(Opt("phase_radius_table", "Phase radius against energy", Spec(ValueType::NumberList),
                       "a phase radius that depends on energy, in place of phase_radius: pairs '<channel energy in MeV, "
                       "c.m.> <radius in fm>', energies ascending; linear between two points, the end values outside "
                       "(ENDF's AP(E) of NRO=1)")),
              Opt("s", "Channel spin", Spec(ValueType::Spin), "only the channels with this channel spin; absent: every s"),
              Opt("J", "Total J", Spec(ValueType::Spin), "only the channels of this total angular momentum; absent: every J")};
  return k;
}

RecordKind ExternalRKind() {
  RecordKind k;
  k.kind = "external_r";
  k.sections = {"externalR"};
  k.title = "External R-function";
  k.doc = "A smooth real function added to the diagonal R-matrix element of some channels of one particle pair, the "
          "levels outside the evaluated range (ENDF-102 eq. D.77, LRF=7 KBK with LBK=2; SAMMY's R-external): R_ext(E) = "
          "r_con + r_lin E + r_q E^2 - s_lin (e_up - e_down) - (s_con + s_lin E) ln[(e_up - E)/(E - e_down)], E the energy "
          "in `unit` and `frame` (lab: the light particle's lab energy on the heavy one at rest), the coefficients in "
          "the matching units.  Outside (e_down, e_up) a nonzero s_con or s_lin gives NaN.  The channels are chosen as "
          "by channel_radius (l, then s and J; the most specific record).  Formal basis only (use_brune=0, transform=0).";
  const std::string per = " (per unit of E, `unit`)";
  k.fields = {Req("pair", "Pair", Spec(ValueType::Pair), "the particle pair of <levels> by its label (section 3.5)"),
              Rare(Opt("pair_key", "Pair key", IntAtLeast(1), "the <levels> pair key, only where the label names two pairs")),
              Req("l", "Orbital angular momentum", IntAtLeast(0), "the l of the channels"),
              Opt("s", "Channel spin", Spec(ValueType::Spin), "only the channels with this channel spin; absent: every s"),
              Opt("J", "Total J", Spec(ValueType::Spin), "only the channels of this total angular momentum; absent: every J"),
              Req("frame", "Frame", Words({"lab", "cm"}), "the frame of E: lab (ENDF) or cm (the channel's c.m. energy)"),
              Req("unit", "Energy unit", Words({"eV", "keV", "MeV"}), "the unit of E, e_down and e_up (ENDF: eV)"),
              Req("e_down", "E_down", Num(), "the lower singularity of the logarithm (in `unit`)"),
              Req("e_up", "E_up", Num(), "the upper singularity of the logarithm (in `unit`), above e_down"),
              Defaulted(Opt("r_con", "R_con", Num(), "the constant term (dimensionless)"), "0"),
              Defaulted(Opt("r_lin", "R_lin", Num(), "the linear term" + per), "0"),
              Defaulted(Opt("r_q", "R_q", Num(), "the quadratic term (per unit of E squared)"), "0"),
              Defaulted(Opt("s_con", "s_con", Num(), "the constant strength of the logarithm (dimensionless)"), "0"),
              Defaulted(Opt("s_lin", "s_lin", Num(), "the linear strength of the logarithm" + per), "0")};
  return k;
}

RecordKind BoundaryConditionKind() {
  RecordKind k;
  k.kind = "boundary_condition";
  k.sections = {"boundaryConditions"};
  k.title = "Boundary condition";
  k.doc = "A fixed boundary value B_c for some channels of one particle pair in the formal level matrix, L_c = S_c(E) - "
          "B_c + i P_c, in place of the default B_c = S_c at the lowest level of the J^pi group (ENDF LRF=7 BND with "
          "SHF=1; SAMMY's and Lane and Thomas's B_c = -l).  The channels are chosen as by channel_radius (l, then s and "
          "J; the most specific record); a channel no record names keeps the default.  Formal basis with formal "
          "amplitudes and the shift function only (use_brune=0, transform=0, use_shift=1).";
  k.fields = ExternalRKind().fields;  // pair, pair_key, l, s, J: the selection of channels, as external_r's
  k.fields.resize(5);
  k.fields.push_back(Req("value", "B_c", Num(), "the boundary value B_c of these channels (dimensionless; -l is the usual choice)"));
  return k;
}

RecordKind NucleusModeKind() {
  RecordKind k;
  k.kind = "nucleus_mode";
  k.sections = {"nucleusModes"};
  k.title = "Calculation mode of a compound nucleus";
  k.doc = "The options of the calculation of one compound nucleus of a project that holds several (the isotopes of an "
          "element): use_rmc, use_shift, use_mlbw and use_slbw for the levels, channels and reactions of that nucleus, "
          "in place of the <config> values.  An option the record does not state is the project's.  The level basis "
          "and the input (use_brune, transform) are the project's for every nucleus, and the nucleus's options must "
          "hold together with them as the <config> options must.  At most one record per nucleus.";
  auto option = [](const char *key, const char *title, const std::string &doc) {
    return Opt(key, title, Words({"0", "1"}), doc + "; absent: the project's " + key);
  };
  k.fields = {Req("nucleus", "Nucleus", Spec(ValueType::Nucleus),
                  "the compound nucleus (target plus projectile), e.g. 59Ni for n + 58Ni"),
              option("use_rmc", "Reich-Moore capture", "the Reich-Moore approximation for capture in this nucleus"),
              option("use_shift", "Shift function", "the shift function in this nucleus's level matrix (0: S - B = 0)"),
              option("use_mlbw", "Multilevel Breit-Wigner", "multilevel Breit-Wigner cross sections (ENDF LRF=2)"),
              option("use_slbw", "Single-level Breit-Wigner", "single-level Breit-Wigner cross sections (ENDF LRF=1)")};
  return k;
}

// The six record kinds of <isospin> (Isospin.h; docs/upgrade/dev_features.md section 5).
const char *const kIsospinDoc =
    "  Isospin-labelled levels across compound nuclei (Hale's charge-independent R-matrix): a level whose <levels> lines "
    "span several compound nuclei under one level ID is one isospin level.";

FieldDef IsospinPairKey() {
  return Rare(Opt("pair_key", "Pair key", IntAtLeast(1), "the <levels> pair key, only where the label names two pairs"));
}

RecordKind IsospinReferenceKind() {
  RecordKind k;
  k.kind = "isospin_reference";
  k.sections = {"isospin"};
  k.title = "Isospin reference nucleus";
  k.doc = std::string("The compound nucleus whose members of the isospin levels carry the free parameters: their energies "
                      "and amplitudes are fitted, those of the other nuclei follow from them.  Exactly one.") + kIsospinDoc;
  k.fields = {Req("nucleus", "Nucleus", Spec(ValueType::Nucleus), "the compound nucleus, e.g. 4Li"),
              Req("threshold", "Threshold pair", Spec(ValueType::Pair),
                  "a particle pair of the nucleus by its label (section 3.5): level energies are measured from its threshold"),
              IsospinPairKey(),
              Rare(Defaulted(Opt("tie_basis", "Tie basis", Words({"fit", "formal"}),
                                 "the parameters the soft ties compare: fit (those of the run's basis) or formal (in a Brune "
                                 "run, each tied J-group's formal parameters at B_c = -l_c; every isospin level soft)"),
                             "fit"))};
  return k;
}

RecordKind IsospinShiftKind() {
  RecordKind k;
  k.kind = "isospin_shift";
  k.sections = {"isospin"};
  k.title = "Isospin Coulomb shift of a nucleus";
  k.doc = std::string("Another compound nucleus of the isospin levels and the internal Coulomb shift of its members: the "
                      "energy of a member above its threshold pair is the reference member's above the reference's "
                      "threshold pair, plus this shift minus the reference's.") + kIsospinDoc;
  k.fields = {Req("nucleus", "Nucleus", Spec(ValueType::Nucleus), "the compound nucleus, e.g. 4H"),
              Req("threshold", "Threshold pair", Spec(ValueType::Pair),
                  "a particle pair of the nucleus by its label (section 3.5): level energies are measured from its threshold"),
              IsospinPairKey(),
              Req("shift", "Shift", Nuis("energy"), "the internal Coulomb energy shift of the nucleus's isospin levels")};
  return k;
}

RecordKind IsospinLevelKind() {
  RecordKind k;
  k.kind = "isospin_level";
  k.sections = {"isospin"};
  k.title = "Isospin level";
  k.doc = std::string("The isospin T of the level with this ID.  Its lines of <levels> may span compound nuclei; in each, "
                      "its particle amplitudes are the Clebsch-Gordan projections of one amplitude per isospin channel, "
                      "and an isospin-forbidden channel is zero.  With the two soft widths the derived energies and "
                      "amplitudes are free parameters instead, each with a penalty ((value - tie)/width)^2.") + kIsospinDoc;
  k.fields = {Req("level", "Level", IntAtLeast(0), "the level ID of <levels> (column 9)"),
              Req("T", "Isospin", Spec(ValueType::Spin), "the isospin T of the level"),
              Rare(Opt("soft_energy", "Soft-tie width of the energies", PositiveWithUnit("energy"),
                       "the width of the penalty on the derived level energies (with soft_amplitude)")),
              Rare(Opt("soft_amplitude", "Soft-tie width of the amplitudes", PositiveNum(),
                       "the width of the penalty on the derived reduced-width amplitudes, MeV^1/2 (with soft_energy)"))};
  return k;
}

RecordKind IsospinMixKind() {
  RecordKind k;
  k.kind = "isospin_mix";
  k.sections = {"isospin"};
  k.title = "Isospin-forbidden amplitude";
  k.doc = std::string("An amplitude of its own for an isospin-forbidden channel (pair, l, s) of an isospin level, in "
                      "place of zero: isospin mixing as a parameter.") + kIsospinDoc;
  k.fields = {Req("level", "Level", IntAtLeast(0), "the level ID of <levels> (column 9)"),
              Req("pair", "Pair", Spec(ValueType::Pair), "the particle pair of the channel by its label (section 3.5)"),
              IsospinPairKey(),
              Req("l", "Orbital angular momentum", IntAtLeast(0), "the l of the channel"),
              Req("s", "Channel spin", Spec(ValueType::Spin), "the channel spin of the channel"),
              Req("amplitude", "Amplitude", Nuis(""), "the reduced-width amplitude of the channel, MeV^1/2")};
  return k;
}

RecordKind IsospinFactorKind() {
  RecordKind k;
  k.kind = "isospin_factor";
  k.sections = {"isospin"};
  k.title = "Isospin factor";
  k.doc = std::string("The factor of the channels of one pair in an isospin level, in place of the Clebsch-Gordan "
                      "coefficient computed from the particles' isospins.") + kIsospinDoc;
  k.fields = {Req("level", "Level", IntAtLeast(0), "the level ID of <levels> (column 9)"),
              Req("pair", "Pair", Spec(ValueType::Pair), "the particle pair by its label (section 3.5)"),
              IsospinPairKey(),
              Req("factor", "Factor", Num(), "the factor; 0 makes the pair's channels isospin-forbidden")};
  return k;
}

RecordKind IsospinPairKind() {
  RecordKind k;
  k.kind = "isospin_pair";
  k.sections = {"isospin"};
  k.title = "Isospins of a pair's particles";
  k.doc = std::string("The isospins of the two particles of a pair where they are not |N - Z|/2 (an excited state of "
                      "another isospin).") + kIsospinDoc;
  k.fields = {Req("pair", "Pair", Spec(ValueType::Pair), "the particle pair by its label (section 3.5)"),
              IsospinPairKey(),
              Req("t_light", "Isospin of the light particle", Spec(ValueType::Spin), "the isospin t of the light particle"),
              Req("t_heavy", "Isospin of the heavy particle", Spec(ValueType::Spin), "the isospin t of the heavy particle")};
  return k;
}

}  // namespace

const FieldDef *RecordKind::Find(const std::string &key) const {
  for (const FieldDef &f : fields)
    if (f.key == key) return &f;
  return nullptr;
}

const std::vector<std::pair<std::string, std::vector<std::string>>> &Schema::Sections() {
  static const std::vector<std::pair<std::string, std::vector<std::string>>> sections = {
      {"data", {"dataset", "normalization", "energy_scale", "angle_scale"}},
      {"targets", {"target", "temperature", "beam", "detector"}},
      {"extrapolations", {"extrapolation"}},
      {"modelData", {"datum"}},
      {"potentials", {"potential"}},
      {"gammaDecays", {"gamma_decay"}},
      {"channelRadii", {"channel_radius"}},
      {"externalR", {"external_r"}},
      {"boundaryConditions", {"boundary_condition"}},
      {"nucleusModes", {"nucleus_mode"}},
      {"isospin", {"isospin_reference", "isospin_shift", "isospin_level", "isospin_mix", "isospin_factor", "isospin_pair"}},
  };
  return sections;
}

const std::vector<GrammarSection> &Schema::GrammarSections() {
  static const std::vector<GrammarSection> sections = {
      {"config", "the options and directories of the run: io::ReadConfigSection (io/src/ConfigSection.cpp)", {}},
      {"levels", "the particle pairs, channels and levels: io::ReadLevelSection (io/src/LevelRows.cpp)", {}},
      {"thm", "the THM experiments: src/ConfigThm.cpp", {}},
      {"parameterSettings", "limits and fixed flags of parameters: src/ParameterLimitsManager.cpp", {}},
      {"mcmc", "the priors of its <parameters> block: src/AZURE2.cpp", {"parameters"}},
  };
  return sections;
}

const std::vector<std::pair<std::string, std::string>> &Schema::NewerSections() {
  static const std::vector<std::pair<std::string, std::string>> sections = {};
  return sections;
}

std::vector<std::string> Schema::KindsOfSection(const std::string &section) {
  for (const auto &s : Sections())
    if (s.first == section) return s.second;
  return {};
}

const RecordKind *Schema::FindKind(const std::string &kind) {
  for (const RecordKind &k : Kinds())
    if (k.kind == kind) return &k;
  return nullptr;
}

const std::vector<RecordKind> &Schema::Kinds() {
  static const std::vector<RecordKind> kinds = {DatasetKind(),       NormalizationKind(), EnergyScaleKind(),
                                                AngleScaleKind(),
                                                ExtrapolationKind(), TargetKind(),        TemperatureKind(),
                                                BeamKind(),
                                                DetectorKind(),      DatumKind(),         PotentialKind(),
                                                GammaDecayKind(),    ChannelRadiusKind(), ExternalRKind(), BoundaryConditionKind(),
                                                NucleusModeKind(),   IsospinReferenceKind(),
                                                IsospinShiftKind(),  IsospinLevelKind(),  IsospinMixKind(),
                                                IsospinFactorKind(), IsospinPairKind()};
  return kinds;
}

bool ValidatedRecord::Has(const std::string &key) const { return Get(key) != nullptr; }

const Value *ValidatedRecord::Get(const std::string &key) const {
  for (const ValidatedField &f : fields)
    if (f.key == key) return &f.value;
  return nullptr;
}

std::vector<const Value *> ValidatedRecord::GetAll(const std::string &key) const {
  std::vector<const Value *> out;
  for (const ValidatedField &f : fields)
    if (f.key == key) out.push_back(&f.value);
  return out;
}

bool ValidationResult::Ok() const {
  for (const Diagnostic &d : diagnostics)
    if (d.severity == Severity::Error) return false;
  return true;
}

const ValidatedRecord *ValidationResult::Find(const std::string &name) const {
  for (const ValidatedRecord &r : records)
    if (r.name == name) return &r;
  return nullptr;
}

}  // namespace experiment
}  // namespace azure2
