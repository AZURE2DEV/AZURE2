// Schema::Build (docs/upgrade/project_format3.md step 3b): one case per check it makes (each project text differs from
// a valid one in one place and gives exactly one diagnostic, with that code; check 24), and the specs of a valid
// project member by member (reaction resolution with states, the pair-key rule, observables, windows, norm and shift,
// a shared normalization, an extrapolation grid by decision F10, the effect of a target and a beam, THM membership).
//   experiment_build_test
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "azure2/experiment/FinalStates.h"
#include "azure2/experiment/ProjectReader.h"
#include "azure2/experiment/SpinOrbitChecks.h"
#include "azure2/io/Document.h"
#include "azure2/io/RecordReader.h"

using namespace azure2::experiment;
using azure2::io::Document;

namespace {

int failures = 0;
int checks = 0;

void check(const std::string &what, bool ok) {
  checks++;
  if (!ok) {
    std::printf("  FAIL  %s\n", what.c_str());
    failures++;
  }
}

// p+15N (1), a+12C (2), a+12C[4.43891] (3), g+16O (4), d+12C twice (5, 6), p+12C (7), a+a (8, identical),
// a+a (9, not identical: a pair whose particles differ in a column the label does not show)
LevelTables Pairs() {
  auto pair = [](int key, int type, int z1, int a1, int z2, int a2, int twoJ1, int twoJ2, double e2) {
    PairInfo p;
    p.key = key;
    p.kind = type;
    p.lightZ = z1;
    p.lightA = a1;
    p.heavyZ = z2;
    p.heavyA = a2;
    p.twoJLight = twoJ1;
    p.twoJHeavy = twoJ2;
    p.heavyExcitation = e2;
    return p;
  };
  LevelTables t;
  t.pairs = {pair(1, 0, 1, 1, 7, 15, 1, 1, 0), pair(2, 0, 2, 4, 6, 12, 0, 0, 0), pair(3, 0, 2, 4, 6, 12, 0, 4, 4.43891),
             pair(4, 10, 0, 0, 8, 16, 2, 0, 0), pair(5, 0, 1, 2, 6, 12, 2, 0, 0), pair(6, 0, 1, 2, 6, 12, 2, 0, 0),
             pair(7, 0, 1, 1, 6, 12, 1, 0, 0), pair(8, 0, 2, 4, 2, 4, 0, 0, 0), pair(9, 0, 2, 4, 2, 4, 0, 0, 0)};
  t.pairs[7].identical = true;
  t.pairs[0].lightMass = 1.00783;  // p + 15N: the masses a c.m. grid is converted with
  t.pairs[0].heavyMass = 15.0001;
  return t;
}

BuiltProject BuildText(const std::string &text, bool relativistic = false, bool readFiles = false,
                       DataFiles dataFiles = DataFiles::Required, const LevelTables &pairs = Pairs()) {
  const Document doc = Document::Parse(text);
  std::vector<SectionRecords> sections;
  for (const Document::Section &s : doc.Sections()) {
    if (s.depth != 0 || Schema::KindsOfSection(s.name).empty()) continue;
    sections.push_back({s.name, azure2::io::ReadRecords(doc, s, Schema::KindsOfSection(s.name)).set.records});
  }
  const ValidationResult v = Schema::Validate(sections);
  BuiltProject b;
  if (!v.Ok()) {
    b.diagnostics = v.diagnostics;
    for (Diagnostic &d : b.diagnostics) d.message = "(validation) " + d.message;
    return b;
  }
  BuildOptions o;
  o.relativistic = relativistic;
  o.readDataFiles = readFiles;
  o.dataFiles = dataFiles;
  return Schema::Build(v, pairs, o);
}

const std::string kDataset =
    "dataset d1\n"
    "    reaction       15N(p,a)12C\n"
    "    quantity       sigma\n"
    "    unit           b\n"
    "    file           build_test_data.dat\n"
    "    columns        E_lab[MeV] _ value error\n"
    "    energy_window  0.2 1.4 MeV\n"
    "    norm           1 fit prior 1 5%\n";

std::string Set(const std::string &base, const std::string &key, const std::string &line) {
  std::string out;
  std::size_t a = 0;
  bool done = false;
  while (a < base.size()) {
    const std::size_t b = base.find('\n', a);
    const std::string l = base.substr(a, b - a);
    if (!done && l.compare(0, 4 + key.size() + 1, "    " + key + " ") == 0) {
      if (!line.empty()) out += line + "\n";
      done = true;
    } else {
      out += l + "\n";
    }
    a = b + 1;
  }
  return out;
}
std::string Data(const std::string &records) { return "<data>\n" + records + "</data>\n"; }
std::string Rename(const std::string &record, const std::string &name) {
  return "dataset " + name + record.substr(record.find('\n'));
}

void ExpectOne(const std::string &code, const BuiltProject &b) {
  const bool ok = b.diagnostics.size() == 1 && b.diagnostics[0].code == code;
  check(code + " alone", ok);
  if (!ok)
    for (const Diagnostic &d : b.diagnostics) std::printf("        got %s: %s\n", d.code.c_str(), d.message.c_str());
}

// Units (project_format3.md sections 3.3, 7.2): the factor of every number Build holds and of every column of a data
// file comes from the unit table; a per-charge yield and an S factor are factors on the model.
void UnitCases(const std::string &targets) {
  auto data = [](const BuiltProject &b) -> const DatasetSpec & { return b.data.datasets.items.at(0).spec; };
  const BuiltProject mb = BuildText(Data(Set(kDataset, "unit", "    unit mb")));
  check("unit mb: the value column times 1e-3 at the points, the model unscaled",
        mb.Ok() && data(mb).columns.value == 1e-3 && data(mb).reaction.scale.Identity() && data(mb).columns.energy == 1.0);
  const BuiltProject keV = BuildText(Data(Set(Set(kDataset, "columns", "    columns E_cm[keV] _ value error"), "energy_window",
                                              "    energy_window 200 1400 keV")));
  {
    const DatasetSpec &d = data(keV);
    const double lab = 16.00793 / 15.0001;  // E_lab / E_cm of pair 1 (masses of Pairs())
    check("E_cm[keV]: energy factor 1e-3, c.m. with pair 1's masses; the window in c.m. keV to lab MeV",
          keV.Ok() && d.columns.energy == 1e-3 && d.columns.energyCM && d.columns.lightMass == 1.00783 &&
              d.columns.heavyMass == 15.0001 && std::fabs(d.minE - 0.2 * lab) < 1e-15 && std::fabs(d.maxE - 1.4 * lab) < 1e-15);
  }
  const BuiltProject rad = BuildText(Data(Set(Set(Set(kDataset, "quantity", "    quantity dsigma_domega"), "columns",
                                                  "    columns E_lab[MeV] theta_lab[rad] value error"),
                                              "unit", "    unit mb/sr")));
  check("theta_lab[rad], mb/sr: angle factor 180/pi, value 1e-3",
        rad.Ok() && data(rad).columns.angle == 180.0 / 3.14159265358979323846 && data(rad).columns.value == 1e-3);
  ExpectOne("E_NOT_BUILT", BuildText(Data(Set(kDataset, "unit", "    unit mb") + "    covariance cov.txt\n")));
  // an extrapolation in another unit: the model in that unit
  const BuiltProject xmb = BuildText("<extrapolations>\nextrapolation x1\n    reaction 15N(p,g)16O\n    quantity sigma\n    unit mb\n"
                                     "    energies list 0.3 MeV lab\n</extrapolations>\n");
  check("an extrapolation in mb: the model x 1000", xmb.Ok() && xmb.extrapolations.extrapolations.items[0].spec.reaction.scale.factor == 1000.0);
  // a wrong dimension is the validator's (the unit is not one of the quantity's)
  ExpectOne("E_UNIT_NOT_ALLOWED", BuildText(Data(Set(kDataset, "unit", "    unit MeV*b"))));
  // the S factor: a factor on the model, defined for a charged entrance
  const BuiltProject sf = BuildText(Data(Set(Set(kDataset, "quantity", "    quantity sfactor"), "unit", "    unit keV*b")));
  check("sfactor keV*b: an S-factor factor on the model, the values times 1e-3 (to MeV b)",
        sf.Ok() && data(sf).reaction.scale.sFactor && data(sf).reaction.scale.factor == 1.0 && data(sf).columns.value == 1e-3 &&
            data(sf).reaction.observable == Observable::CrossSection);
  ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(Set(Set(Set(kDataset, "quantity", "    quantity sfactor"), "unit", "    unit keV*b"),
                                                         "reaction", "    reaction 16O(g,a)12C"))));
  // the modified S factor: the S factor's factor with g from 'shape' in 1/MeV (1/keV x 1e3), refused without it
  const std::string msf = Set(Set(kDataset, "quantity", "    quantity modified_sfactor"), "unit", "    unit MeV*b");
  const BuiltProject ms = BuildText(Data(msf + "    shape 0.46 1/MeV\n"));
  check("modified_sfactor, shape 0.46 1/MeV: the S-factor factor with g = 0.46 /MeV, values in MeV b",
        ms.Ok() && data(ms).reaction.scale.sFactor && data(ms).reaction.scale.sFactorShape_perMeV == 0.46 &&
            data(ms).reaction.scale.factor == 1.0 && data(ms).columns.value == 1.0 &&
            data(ms).reaction.observable == Observable::CrossSection);
  const BuiltProject mk = BuildText(Data(msf + "    shape 4.6e-4 1/keV\n"));
  check("modified_sfactor, shape 4.6e-4 1/keV: g = 0.46 /MeV",
        mk.Ok() && std::fabs(data(mk).reaction.scale.sFactorShape_perMeV - 0.46) < 1e-15);
  check("sfactor: g = 0", sf.Ok() && data(sf).reaction.scale.sFactorShape_perMeV == 0.0);
  ExpectOne("E_FIELD_REQUIRED", BuildText(Data(msf)));
  ExpectOne("E_UNIT_NOT_ALLOWED", BuildText(Data(msf + "    shape 0.46 MeV\n")));
  ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(Set(msf, "reaction", "    reaction 16O(g,a)12C") + "    shape 0.46 1/MeV\n")));
  // Legendre expansions: each one's spec on data (the base A_L / A_0 or A_L in `absolute`) and on an extrapolation
  {
    const std::string leg = Set(Set(Set(kDataset, "quantity", "    quantity legendre"), "columns",
                                    "    columns E_lab[MeV] order value error"), "norm", "    norm 1 fixed");
    const struct {
      const char *word, *unit;
      LegendreExpansion expansion;
      bool absolute;
    } forms[] = {{"a_over_a0", "1", LegendreExpansion::AOverA0, false},
                 {"absolute", "b/sr", LegendreExpansion::Absolute, true},
                 {"rsl", "1", LegendreExpansion::Rsl, false},
                 {"2l2", "mb/sr", LegendreExpansion::TwoL2, true},
                 {"4pi", "b", LegendreExpansion::FourPi, true}};
    for (const auto &f : forms) {
      const BuiltProject b = BuildText(Data(Set(leg, "unit", std::string("    unit ") + f.unit) + "    expansion " + f.word + "\n"));
      check(std::string("legendre expansion ") + f.word + ": data spec (expansion, A_L or A_L/A_0, value factor)",
            b.Ok() && data(b).reaction.observable == Observable::AngularCoefficients &&
                data(b).reaction.legendre == f.expansion && data(b).absolute == f.absolute &&
                data(b).columns.value == (std::string(f.unit) == "mb/sr" ? 1e-3 : 1.0) && data(b).reaction.scale.Identity());
      const BuiltProject x = BuildText(std::string("<extrapolations>\nextrapolation x1\n    reaction 15N(p,a)12C\n    quantity legendre\n") +
                                       "    unit " + f.unit + "\n    expansion " + f.word + "\n    orders 0 4\n" +
                                       "    energies list 0.3 MeV lab\n</extrapolations>\n");
      check(std::string("legendre expansion ") + f.word + ": extrapolation spec",
            x.Ok() && x.extrapolations.extrapolations.items[0].spec.reaction.legendre == f.expansion &&
                x.extrapolations.extrapolations.items[0].spec.reaction.observable == Observable::AngularDistribution &&
                x.extrapolations.extrapolations.items[0].spec.maxAngDistOrder == 4);
    }
  }
  // a ratio to a reference table: read once, its E_cm energies taken to the lab, mb to b; its refusals
  {
    std::ofstream("build_test_ref.dat") << "# E_cm[keV] sigma[mb]\n100 2\n800 4\n1600 8\n";
    const std::string rr = Set(Set(Set(kDataset, "quantity", "    quantity ratio_to_reference"), "unit", "    unit 1"), "columns",
                               "    columns E_cm[keV] _ value error") + "    reference build_test_ref.dat unit mb\n";
    const BuiltProject b = BuildText(Data(rr));
    const double lab = 16.00793 / 15.0001;  // E_lab / E_cm of pair 1 (masses of Pairs())
    const ReferenceTable &t = data(b).reaction.reference;
    check("ratio_to_reference: the table in lab MeV and b, the sigma observable, the tree kind",
          b.Ok() && t.file == "build_test_ref.dat" && t.energyLab_MeV.size() == 3 &&
              std::fabs(t.energyLab_MeV[1] - 0.8 * lab) < 1e-15 && t.sigma_b[2] == 8e-3 &&
              data(b).reaction.observable == Observable::CrossSection);
    check("ReferenceAt: linear in ln sigma (the geometric mean half way), NaN outside, the end rows",
          std::fabs(ReferenceAt(t, 0.45 * lab) / std::sqrt(2e-3 * 4e-3) - 1) < 1e-14 && std::isnan(ReferenceAt(t, 0.05 * lab)) &&
              ReferenceAt(t, t.energyLab_MeV.back()) == 8e-3 && ReferenceAt(t, t.energyLab_MeV.front()) == 2e-3);
    std::ofstream("build_test_ref.dat") << "100 2\n800 -4\n";
    ExpectOne("E_REFERENCE_TABLE", BuildText(Data(rr)));
    std::ofstream("build_test_ref.dat") << "100 2\n80 4\n";
    ExpectOne("E_REFERENCE_TABLE", BuildText(Data(rr)));
    std::ofstream("build_test_ref.dat") << "0.1 2\n0.8 4\n";  // MeV, the grid's unit: 1.2 MeV is outside
    ExpectOne("E_REFERENCE_TABLE",
              BuildText("<extrapolations>\nextrapolation x1\n    reaction 15N(p,a)12C\n    quantity ratio_to_reference\n"
                        "    reference build_test_ref.dat\n    unit 1\n    energies list 0.3 1.2 MeV cm\n</extrapolations>\n"));
  }
  // yields: per particle and per uC on an infinite target and on a layer; a fitted efficiency and no charge state refused
  {
    const std::string inf = targets.substr(0, targets.size() - std::string("</targets>\n").size()) +
                            "target t9\n    kind infinite\n    active 15N\n    stopping formula \"a0\" a0=1e-20 MeV*cm2/atom\n"
                            "    straggling none\n</targets>\n";
    const std::string y = Set(Set(kDataset, "quantity", "    quantity yield"), "unit", "    unit 1/uC") + "    quadrature points 20\n";
    const BuiltProject q2 = BuildText(Data(y + "    target t9\n    charge_state 2\n") + inf);
    const double perUC = 1e-6 / (2 * 1.602176634e-19);
    check("yield 1/uC, q = 2: the model x 1e-6 C / (2 e)",
          q2.Ok() && std::fabs(data(q2).reaction.scale.factor / perUC - 1) < 1e-15 && !data(q2).reaction.scale.sFactor);
    const BuiltProject c = BuildText(Data(Set(y, "unit", "    unit counts/mC") + "    target t9\n    charge_state 1\n    efficiency 0.5 fixed\n") + inf);
    check("yield counts/mC, q = 1, efficiency 0.5: the model x 1e-3 C / e x 0.5",
          c.Ok() && std::fabs(data(c).reaction.scale.factor / (0.5e-3 / 1.602176634e-19) - 1) < 1e-15);
    const BuiltProject p = BuildText(Data(Set(y, "unit", "    unit 1/particle") + "    target t9\n") + inf);
    check("yield 1/particle: no factor", p.Ok() && data(p).reaction.scale.Identity());
    // a yield on a layer (energy_grid.md section 5): its own effect, per incident particle, the layer's density, the
    // per-uC factor; a cross section on the same layer (its screening free: E_FOLD_CONFLICT across two effects) is
    // another effect, the target-averaged one; fold windows on the yield are refused
    {
      const std::string noScreening = Set(targets, "screening", "");
      const BuiltProject l = BuildText(Data(y + "    target t1\n    charge_state 2\n" +
                                            Rename(kDataset + "    target t1\n    quadrature points 20\n", "s1")) +
                                       noScreening.substr(0, noScreening.size() - std::string("</targets>\n").size()) +
                                       inf.substr(inf.find("target t9")));
      const auto &fx = l.data.targetEffects.items;
      const bool two = l.Ok() && fx.size() == 2;
      const TargetEffectSpec *ey = nullptr, *es = nullptr;
      for (const auto &item : fx) (item.spec.layerYield ? ey : es) = &item.spec;
      check("yield on a layer: an effect of its own (layerYield, the layer's 1e18 atoms/cm2), the per-uC factor; "
            "sigma on the same layer: the target-averaged effect",
            two && ey && es && ey->density == 1e18 && ey->targetIntegration && ey->datasetKeys == std::vector<int>{1} &&
                es->datasetKeys == std::vector<int>{2} && std::fabs(data(l).reaction.scale.factor / perUC - 1) < 1e-15 &&
                ey->source.find("yield per incident particle on the layer") != std::string::npos);
      if (!two)
        for (const Diagnostic &d : l.diagnostics) std::printf("        got %s: %s\n", d.code.c_str(), d.message.c_str());
      ExpectOne("E_FOLD_CONFLICT", BuildText(Data(y + "    target t1\n    charge_state 2\n" +
                                                  Rename(kDataset + "    target t1\n    quadrature points 20\n", "s1")) + inf));
    }
    ExpectOne("E_NOT_BUILT", BuildText(Data(Set(y, "unit", "    unit counts/uC") + "    target t9\n    charge_state 1\n"
                                                                                      "    efficiency 0.5 fit prior 0.5 3%\n") + inf));
    ExpectOne("E_FIELD_REQUIRED", BuildText(Data(y + "    target t9\n") + inf));
  }
  // a stopping from the library (energy_grid.md section 6): the spec of an evaluation (composition, active element, the
  // projectile of the data set's entrance pair, the scale's key and name) and the build's refusals
  {
    const std::string tin = "<targets>\ntarget e1\n    kind layer\n    active 15N\n    composition Ti 1 N 1\n"
                            "    areal_density 1e18 atoms/cm2 fixed\n    stopping evaluation scale 1 fit prior 1 4%\n"
                            "    straggling none\n</targets>\n";
    const std::string ds = kDataset + "    target e1\n    quadrature points 20\n";
    const BuiltProject b = BuildText(Data(ds) + tin);
    const StoppingSpec *e = b.Ok() && b.data.targetEffects.items.size() == 1 ? &b.data.targetEffects.items[0].spec.stopping : nullptr;
    check("stopping evaluation: TiN, active Z 7, the proton of pair 1 (1.00783 u), fitted scale with prior 0.04, named "
          "stopping_scale.TiN.1H",
          e && e->source == StoppingSpec::Source::Evaluation && e->material == "TiN" && e->activeZ == 7 &&
              e->composition == std::vector<std::pair<int, double>>{{22, 1.0}, {7, 1.0}} && e->projectileZ == 1 &&
              e->projectileA == 1 && e->projectileMass == 1.00783 && e->hasScale && e->scaleVary && e->scale == 1.0 &&
              std::fabs(e->scalePriorWidth - 0.04) < 1e-15 && e->scaleName == "stopping_scale.TiN.1H" &&
              b.parameterSources.count("stopping_scale.TiN.1H") == 1);
    if (!e)
      for (const Diagnostic &d : b.diagnostics) std::printf("        got %s: %s\n", d.code.c_str(), d.message.c_str());
    ExpectOne("E_STOPPING_ACTIVE", BuildText(Data(ds) + Set(tin, "composition", "    composition Ti 1 O 1")));
    ExpectOne("E_STOPPING_PROJECTILE", BuildText(Data(Set(ds, "reaction", "    reaction 16O(g,a)12C")) + tin));
    std::string e2 = Set(tin.substr(tin.find("target e1")), "stopping", "    stopping evaluation scale 1.02 fixed");
    e2.replace(e2.find("e1"), 2, "e2");
    const std::string two = tin.substr(0, tin.size() - std::string("</targets>\n").size()) + e2;
    ExpectOne("E_STOPPING_SCALE_CONFLICT", BuildText(Data(ds + Set(Rename(ds, "d2"), "target", "    target e2")) + two));
  }
  // targets: areal density in atoms/b, U_e in keV, a stopping formula in keV*cm2/atom
  {
    std::string t = Set(Set(targets, "areal_density", "    areal_density 1e-6 atoms/b fit prior 1e-6 2e-7"), "screening",
                        "    screening 1 keV fit prior 1 0.2");
    t = Set(t, "stopping", "    stopping formula \"a0\" a0=1e-17 keV*cm2/atom");
    const BuiltProject b = BuildText(Data(kDataset + "    target t1\n    quadrature points 20\n") + t);
    const bool one = b.Ok() && b.data.targetEffects.items.size() == 1;
    const TargetEffectSpec *e = one ? &b.data.targetEffects.items[0].spec : nullptr;
    check("target: 1e-6 atoms/b = 1e18 atoms/cm2 (prior 2e17), U_e 1 keV = 1000 eV (prior 200 eV), stopping (a0)*0.001",
          e && e->density == 1e18 && e->densitySigmaText == "2e+17" && e->screeningUe == 1000.0 && e->screeningSigma == 200.0 &&
              e->stoppingPowerEquation == "(a0)*0.001");
    if (!one)
      for (const Diagnostic &d : b.diagnostics) std::printf("        got %s: %s\n", d.code.c_str(), d.message.c_str());
  }
}

}  // namespace

int main() {
  std::ofstream("build_test_data.dat") << "0.3 0 1.0 0.1\n";
  const std::string targets =
      "<targets>\n"
      "target t1\n    kind layer\n    active 15N\n    areal_density 1e18 atoms/cm2 fixed\n"
      "    stopping formula \"a0\" a0=1e-20 MeV*cm2/atom\n    straggling none\n    screening 1000 eV fit prior 1000 200\n"
      "beam b1\n    spread 1 keV lab\n"
      "beam b2\n    spread 0.002 MeV lab\n"
      "</targets>\n";

  // a valid project and its specs
  {
    const std::string text =
        Data("normalization D\n    value 1.1 fit prior 1 8%\n" + kDataset +
             Rename(Set(Set(kDataset, "reaction", "    reaction 15N(p,a)12C[4.439] + 2*16O(g,a)12C @ 90 deg lab"), "norm", "    norm D"), "d2") +
             Rename(Set(Set(Set(kDataset, "quantity", "    quantity dsigma_domega"), "columns",
                            "    columns E_lab[MeV] theta_cm[deg] value error"),
                        "unit", "    unit b/sr") +
                        "    shift offset 0.001 MeV fit prior 0.002 0.003\n",
                    "d3") +
             Rename(Set(Set(Set(kDataset, "norm", "    norm D"), "reaction", "    reaction 12C(d,d)12C"), "quantity", "    quantity sigma_nuclear") +
                        "    entrance_pair 6\n    exit_pair 6\n    target t1\n    beam b1\n    quadrature points 20\n",
                    "d4") +
             Rename(Set(Set(kDataset, "norm", "    norm profiled"), "unit", "    unit arbitrary") + "    thm LC\n", "d5")) +
        "<extrapolations>\nextrapolation x1\n    reaction 15N(p,g)16O\n    quantity sigma\n    unit b\n"
        "    energies range 0.1 0.4 MeV lab step 0.1\n</extrapolations>\n" + targets;
    const BuiltProject b = BuildText(text);
    for (const Diagnostic &d : b.diagnostics) std::printf("        %s: %s\n", d.code.c_str(), d.message.c_str());
    check("the valid project builds without a diagnostic", b.Ok() && b.diagnostics.empty());
    if (b.data.datasets.items.size() == 5 && b.extrapolations.extrapolations.items.size() == 1) {
      const DatasetSpec &d1 = b.data.datasets.items[0].spec, &d2 = b.data.datasets.items[1].spec;
      const DatasetSpec &d3 = b.data.datasets.items[2].spec, &d4 = b.data.datasets.items[3].spec;
      check("d1: key 1, pairs 1 -> 2, cross section", d1.key == 1 && d1.reaction.entranceKey == 1 && d1.reaction.exitKey == 2 &&
                                                         d1.reaction.observable == Observable::CrossSection);
      check("d1: energy window 0.2 .. 1.4 MeV", d1.minE == 0.2 && d1.maxE == 1.4);
      check("d1: norm 1 fit, 5 %, centred on the value", d1.norm == 1.0 && d1.varyNorm && d1.normError == 5.0 && !d1.normCentre.written);
      check("d2: [4.439] matches 4.43891 (pair 3); a sum with a scaled term at 90 deg", d2.reaction.exitKey == 3 &&
                d2.reaction.combination == ReactionSpec::Combination::Sum && d2.reaction.components.size() == 1 &&
                d2.reaction.components[0].entranceKey == 4 && d2.reaction.components[0].exitKey == 2 &&
                d2.reaction.components[0].scaling == 2.0 && d2.reaction.components[0].hasAngle &&
                d2.reaction.components[0].angle == 90.0);
      check("d2, d4: the shared normalization D's values and label", d2.normGroup == "D" && d4.normGroup == "D" && d2.norm == 1.1 &&
                                                                         d2.normError == 8.0 && d2.normCentre.written && d2.normCentre.value == 1.0);
      check("d3: theta_cm -> differential c.m.; the shift offset with its prior centre",
            d3.reaction.observable == Observable::DifferentialCM && d3.energyShift == 0.001 && d3.varyEnergyShift &&
                d3.energyShiftError == 0.003 && d3.shiftCentre.written && d3.shiftCentre.value == 0.002);
      check("d4: entrance_pair 6 picks the second d+12C pair", d4.reaction.entranceKey == 6 && d4.reaction.exitKey == 6);
      const DatasetSpec &d5 = b.data.datasets.items[4].spec;
      check("d5: THM experiment LC, profiled norm", d5.reaction.thm && d5.varyNorm && b.thm.experiments.size() == 1 &&
                                                       b.thm.experiments[0].name == "LC" &&
                                                       b.thm.experiments[0].datasetKeys == std::vector<int>{5});
      const ExtrapolationSpec &x1 = b.extrapolations.extrapolations.items[0].spec;
      check("x1: E_k = lo + k step (F10), 4 points", x1.energies.size() == 4 && x1.energies[3] == 0.1 + 3 * 0.1 && x1.minE == 0.1 &&
                                                         x1.maxE == 0.4 && x1.reaction.exitKey == 4);
      check("one effect: target t1 and beam b1 on data set 4", b.data.targetEffects.items.size() == 1 &&
                                                                  b.data.targetEffects.items[0].spec.datasetKeys == std::vector<int>{4});
      if (b.data.targetEffects.items.size() == 1) {
        const TargetEffectSpec &e = b.data.targetEffects.items[0].spec;
        check("the effect: a layer of 1e18 atoms/cm2, screening 1000 eV fitted with 200 eV, sigma 1 keV = 0.001 MeV, 20 points "
              "(multiplier and points per width left out: the engine's defaults)",
              e.active && e.targetIntegration && e.density == 1e18 && e.stoppingPowerEquation == "a0" && e.screening &&
                  e.screeningUe == 1000 && e.screeningVary && e.screeningSigma == 200 && e.convolution && e.sigma == 1 * 1e-3 &&
                  e.numIntegrationPoints == 20 && !e.hasResonanceWidthMultiplier && !e.hasPointsPerWidth);
      }
    } else {
      check("5 data sets and 1 extrapolation", false);
    }
  }

  // one case per build check: each gives exactly one diagnostic, with its code
  ExpectOne("E_UNKNOWN_PAIR", BuildText(Data(Set(kDataset, "reaction", "    reaction 14N(p,a)11C"))));
  const std::string dd = Set(Set(kDataset, "reaction", "    reaction 12C(d,d)12C"), "quantity", "    quantity sigma_nuclear");
  ExpectOne("E_AMBIGUOUS_PAIR", BuildText(Data(dd)));
  ExpectOne("E_PAIR_KEY", BuildText(Data(kDataset + "    entrance_pair 1\n")));
  ExpectOne("E_PAIR_KEY", BuildText(Data(dd + "    entrance_pair 1\n    exit_pair 5\n")));
  {
    // a label that names several pairs (d+12C twice): the keys choose, and whether the reaction is elastic is whether
    // they are one pair (PairsDecideElastic), not how the label reads
    const std::string sigma = Set(dd, "quantity", "    quantity sigma");
    const BuiltProject across = BuildText(Data(sigma + "    entrance_pair 5\n    exit_pair 6\n"));
    check("sigma of 12C(d,d)12C from pair 5 to pair 6: inelastic, builds", across.diagnostics.empty());
    const BuiltProject same = BuildText(Data(sigma + "    entrance_pair 5\n    exit_pair 5\n"));
    ExpectOne("E_REACTION_NOT_ALLOWED", same);
    check("sigma of 12C(d,d)12C on pair 5 alone: refused by the set-up as charged-particle elastic",
          same.diagnostics.size() == 1 && same.diagnostics[0].message.find("(validation)") == std::string::npos &&
              same.diagnostics[0].message.find("charged-particle elastic") != std::string::npos);
    check("sigma_nuclear of 12C(d,d)12C on pair 6 alone: elastic, builds",
          BuildText(Data(dd + "    entrance_pair 6\n    exit_pair 6\n")).diagnostics.empty());
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(dd + "    entrance_pair 6\n    exit_pair 5\n")));
  }
  {
    // a sum or ratio: entrance_pair / exit_pair apply to every term whose label names several pairs on that side
    // (d+12C: pairs 5 and 6); a term whose label names one pair keeps it
    const std::string sigma = Set(dd, "quantity", "    quantity sigma");
    auto composite = [&](const std::string &reaction, const std::string &keys) {
      return BuildText(Data(Set(sigma, "reaction", "    reaction " + reaction) + keys));
    };
    const BuiltProject both = composite("12C(d,d)12C + 0.5*12C(d,d)12C", "    entrance_pair 5\n    exit_pair 6\n");
    const auto &sum = both.data.datasets.items;
    check("a sum of two ambiguous terms with entrance_pair 5, exit_pair 6: every term from 5 to 6",
          both.diagnostics.empty() && sum.size() == 1 && sum[0].spec.reaction.entranceKey == 5 &&
              sum[0].spec.reaction.exitKey == 6 && sum[0].spec.reaction.components.size() == 1 &&
              sum[0].spec.reaction.components[0].entranceKey == 5 && sum[0].spec.reaction.components[0].exitKey == 6);
    const BuiltProject mixed = composite("15N(p,a)12C + 12C(d,d)12C", "    entrance_pair 6\n    exit_pair 5\n");
    const auto &m = mixed.data.datasets.items;
    check("15N(p,a)12C + 12C(d,d)12C with keys 6, 5: the first term keeps its one pair (1 -> 2), the second takes the keys",
          mixed.diagnostics.empty() && m.size() == 1 && m[0].spec.reaction.entranceKey == 1 &&
              m[0].spec.reaction.exitKey == 2 && m[0].spec.reaction.components.size() == 1 &&
              m[0].spec.reaction.components[0].entranceKey == 6 && m[0].spec.reaction.components[0].exitKey == 5);
    const BuiltProject ratio = BuildText(Data(Set(Set(sigma, "reaction", "    reaction 12C(d,d)12C / 15N(p,a)12C"), "unit",
                                                  "    unit 1") + "    entrance_pair 6\n    exit_pair 5\n"));
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(Set(Set(sigma, "reaction", "    reaction 12C(d,d)12C / 15N(p,a)12C"),
                                                           "unit", "    unit 1") + "    entrance_pair 6\n    exit_pair 6\n")));
    check("a ratio: the numerator's keys from the record, the denominator's from its label",
          ratio.diagnostics.empty() && ratio.data.datasets.items.size() == 1 &&
              ratio.data.datasets.items[0].spec.reaction.entranceKey == 6 &&
              ratio.data.datasets.items[0].spec.reaction.components[0].entranceKey == 1);
    // without keys the label decides elastic: sigma_nuclear (elastic only) of a sum whose second term names two pairs
    ExpectOne("E_AMBIGUOUS_PAIR", BuildText(Data(Set(dd, "reaction", "    reaction 15N(p,p)15N + 12C(d,d)12C"))));
    ExpectOne("E_PAIR_KEY", composite("15N(p,a)12C + 15N(p,a)12C[4.439]", "    entrance_pair 1\n"));
    ExpectOne("E_PAIR_KEY", composite("15N(p,a)12C + 12C(d,d)12C", "    entrance_pair 7\n    exit_pair 5\n"));
    ExpectOne("E_PAIR_KEY", composite("15N(p,a)12C + 15N(p,a)12C[4.439]", "    exit_pair 2\n"));
  }
  ExpectOne("E_DATA_FILE", BuildText(Data(Set(kDataset, "file", "    file no_such_file.dat")), false, true));
  // a run that does not use the data (an extrapolation): the same file is a warning, and the project builds
  {
    const BuiltProject b = BuildText(Data(Set(kDataset, "file", "    file no_such_file.dat")), false, true, DataFiles::NotUsed);
    ExpectOne("W_DATA_FILE_NOT_READ", b);
    check("W_DATA_FILE_NOT_READ: a warning, the project builds, the path in 'found'",
          b.Ok() && !b.diagnostics.empty() && b.diagnostics[0].severity == Severity::Warning &&
              b.diagnostics[0].found == "no_such_file.dat" && b.data.datasets.items.size() == 1);
    check("W_DATA_FILE_NOT_READ: the JSON carries the path as 'found'",
          !b.diagnostics.empty() && b.diagnostics[0].ToJson().find("\"found\": \"no_such_file.dat\"") != std::string::npos);
  }
  check("the data file read in the valid case", BuildText(Data(kDataset), false, true).diagnostics.empty());
  ExpectOne("E_DATA_FILE", BuildText(Data(Set(kDataset, "columns", "    columns E_lab[MeV] _ value error _ _")), false, true));
  // every row the set-up's reader would refuse, not only the first (Measurement.h CheckDataRows)
  {
    std::ofstream("build_test_rows.dat") << "# E p value error\n0.3 0 1.0 0.1\n0.4 x 1.0 0.1\n0.5 0 1.0\n0.6 0 1.0 0.1\n";
    const BuiltProject b = BuildText(Data(Set(kDataset, "file", "    file build_test_rows.dat")), false, true);
    const bool two = b.diagnostics.size() == 2 && b.diagnostics[0].code == "E_DATA_ROW" && b.diagnostics[1].code == "E_DATA_ROW";
    check("E_DATA_ROW: each row that does not parse (two), with the line, the column and the text found",
          two && b.diagnostics[0].found == "x" && b.diagnostics[0].message.find("line 3, column 2") != std::string::npos &&
              b.diagnostics[1].message.find("line 4:") != std::string::npos && !b.Ok());
    if (!two)
      for (const Diagnostic &d : b.diagnostics) std::printf("        got %s: %s\n", d.code.c_str(), d.message.c_str());
    // the same file in a run that does not use the data: only its first row is looked at (the engine's own build)
    check("E_DATA_ROW: not made by a build for a run without data",
          BuildText(Data(Set(kDataset, "file", "    file build_test_rows.dat")), false, true, DataFiles::NotUsed).diagnostics.empty());
    std::ofstream("build_test_rows.dat") << "0.3 0 1.0 0.1\n0.4 2.5 1.0 0.1\n";  // 2.5 is no Legendre order
    const std::string legendre = Set(Set(Set(Set(kDataset, "file", "    file build_test_rows.dat"), "quantity", "    quantity legendre"),
                                         "columns", "    columns E_lab[MeV] order value error"), "unit", "    unit b/sr");
    ExpectOne("E_DATA_ROW", BuildText(Data(legendre + "    expansion absolute\n"), false, true));
    std::ofstream("build_test_rows.dat") << "0.3 0 1.0 0.1\n0.4 0 1.0 0\n2.0 0 1.0 0\n";
    const BuiltProject w = BuildText(Data(Set(kDataset, "file", "    file build_test_rows.dat")), false, true);
    ExpectOne("W_DATA_ERROR", w);
    check("W_DATA_ERROR: a warning for the row inside the window only, the project builds",
          w.Ok() && w.diagnostics.size() == 1 && w.diagnostics[0].severity == Severity::Warning && w.diagnostics[0].found == "0");
  }
  // the covariance file the set-up reads (CovarianceFile.h): missing, not covering the data file, a variance <= 0
  {
    const std::string cov = Set(kDataset, "norm", "    norm 1 fixed") + "    covariance build_test_cov.txt\n";
    ExpectOne("E_COVARIANCE_FILE", BuildText(Data(Set(cov, "covariance", "    covariance no_such_cov.txt")), false, true));
    std::ofstream("build_test_cov.txt") << "file build_test_data.dat 2\ndiagonal 0.01 0.01\n";
    ExpectOne("E_COVARIANCE_FILE", BuildText(Data(cov), false, true));  // the data file has 1 row, the header says 2
    std::ofstream("build_test_other.dat") << "1 0 1 0.1\n";
    std::ofstream("build_test_cov.txt") << "file build_test_other.dat 1\ndiagonal 0.01\n";
    ExpectOne("E_COVARIANCE_FILE", BuildText(Data(cov), false, true));  // not among its file lines
    std::ofstream("build_test_cov.txt") << "file build_test_data.dat 1\ndiagonal 0\n";
    ExpectOne("E_COVARIANCE_FILE", BuildText(Data(cov), false, true));  // a variance 0 on the row in the window
    std::ofstream("build_test_cov.txt") << "file build_test_data.dat 1\ndiagonal 0.01\n";
    check("a readable covariance file covering the data file builds", BuildText(Data(cov), false, true).diagnostics.empty());
  }
  // x errors (energy_error, XErrors.h): the spec of each source, and the refusals E_ENERGY_ERROR
  {
    std::ofstream("build_test_xerr.dat") << "0.3 0 1.0 0.1 2.0\n0.5 0 1.0 0.1 3.0\n";
    const std::string col = Set(Set(kDataset, "file", "    file build_test_xerr.dat"), "columns",
                                "    columns        E_lab[MeV] _ value error energy_error[keV]");
    const BuiltProject b = BuildText(Data(col + "    energy_error   column\n"), false, true);
    const XErrorSpec &x = b.data.datasets.items.empty() ? XErrorSpec() : b.data.datasets.items[0].spec.columns.xError;
    check("energy_error column: the fifth column, keV", b.Ok() && x.source == XErrorSpec::Source::Column && x.extraColumn == 0 &&
                                                          std::fabs(x.value - 1e-3) < 1e-18);
    const BuiltProject c = BuildText(Data(kDataset + "    energy_error   constant 2 keV\n"));
    const XErrorSpec &y = c.data.datasets.items.empty() ? XErrorSpec() : c.data.datasets.items[0].spec.columns.xError;
    check("energy_error constant 2 keV: 0.002 MeV", c.Ok() && y.source == XErrorSpec::Source::Constant && std::fabs(y.value - 0.002) < 1e-18);
    const BuiltProject p = BuildText(Data(kDataset + "    energy_error   percent 0.5\n"));
    const XErrorSpec &z = p.data.datasets.items.empty() ? XErrorSpec() : p.data.datasets.items[0].spec.columns.xError;
    check("energy_error percent 0.5: the fraction 0.005", p.Ok() && z.source == XErrorSpec::Source::Percent && std::fabs(z.value - 0.005) < 1e-18);
    check("no energy_error: none", BuildText(Data(kDataset)).data.datasets.items[0].spec.columns.xError.source == XErrorSpec::Source::None);
    ExpectOne("E_ENERGY_ERROR", BuildText(Data(kDataset + "    energy_error   column\n")));  // no energy_error column
    std::ofstream("build_test_cov.txt") << "file build_test_data.dat 1\ndiagonal 0.01\n";
    ExpectOne("E_ENERGY_ERROR", BuildText(Data(Set(kDataset, "norm", "    norm 1 fixed") + "    covariance build_test_cov.txt\n"
                                               "    energy_error   constant 2 keV\n"), false, true));
    std::ofstream("build_test_xerr.dat") << "0.3 0 1.0 0.1 2.0\n0.5 0 1.0 0.1 -3.0\n";  // a negative sigma
    ExpectOne("E_ENERGY_ERROR", BuildText(Data(col + "    energy_error   column\n"), false, true));
  }
  // a shared Doppler temperature (a temperature record named by 'doppler free_gas <record>'): the record's numbers in
  // the effect of every target naming it, one group, one parameter <record>.value written in the record; a target
  // with its own temperature beside them; the refusals
  {
    auto layer = [](const std::string &name, const std::string &doppler) {
      return "target " + name + "\n    kind layer\n    active 15N\n    areal_density 1e18 atoms/cm2 fixed\n"
             "    stopping formula \"a0\" a0=1e-20 MeV*cm2/atom\n    straggling none\n    doppler free_gas " + doppler + "\n";
    };
    auto on = [](const std::string &name, const std::string &target) {
      return Rename(Set(kDataset, "norm", "    norm 1 fixed") + "    target " + target + "\n    quadrature points 20\n", name);
    };
    const std::string data = Data(on("d1", "ta") + on("d2", "tb") + on("d3", "tc"));
    const std::string record = "temperature TS\n    value 310 K fit prior 300 5 grid_max 600\n";
    const BuiltProject b = BuildText(data + "<targets>\n" + record + layer("ta", "TS") + layer("tb", "TS") +
                                     layer("tc", "310 K fit prior 300 5") + "</targets>\n");
    for (const Diagnostic &d : b.diagnostics) std::printf("        %s: %s\n", d.code.c_str(), d.message.c_str());
    const auto &fx = b.data.targetEffects.items;
    const bool three = b.Ok() && fx.size() == 3;
    check("temperature TS named by two targets: its numbers in both effects, one group; the third target its own",
          three && fx[0].spec.dopplerGroup == "TS" && fx[1].spec.dopplerGroup == "TS" && fx[2].spec.dopplerGroup.empty() &&
              fx[0].spec.doppler && fx[1].spec.dopplerFit && fx[0].spec.dopplerTemperature == 310.0 &&
              fx[1].spec.dopplerTemperature == 310.0 && fx[0].spec.dopplerSigmaText == "5" && fx[1].spec.dopplerMaxText == "600" &&
              fx[0].spec.dopplerCentre.Or(0.0) == 300.0 && fx[2].spec.dopplerFit && fx[2].spec.dopplerMaxText.empty());
    check("its parameter TS.value is written in the record's value; tc.doppler in the target's field; no ta.doppler",
          b.parameterSources.count("TS.value") && b.parameterSources.at("TS.value").record == "TS" &&
              b.parameterSources.at("TS.value").field == "value" && b.parameterSources.count("tc.doppler") &&
              !b.parameterSources.count("ta.doppler") && !b.parameterSources.count("tb.doppler"));
    const BuiltProject fixed = BuildText(data + "<targets>\ntemperature TS\n    value 300 K fixed\n" + layer("ta", "TS") +
                                         layer("tb", "TS") + layer("tc", "300 K fixed") + "</targets>\n");
    check("a fixed record: the temperature in the effects, no parameter and no group to fit",
          fixed.Ok() && fixed.data.targetEffects.items.size() == 3 && fixed.data.targetEffects.items[0].spec.doppler &&
              fixed.data.targetEffects.items[0].spec.dopplerTemperature == 300.0 &&
              !fixed.data.targetEffects.items[0].spec.dopplerFit && !fixed.parameterSources.count("TS.value"));
    // a target naming the record may be folded two ways (two effects, one group); its own free temperature may not
    const std::string twoFolds = Data(on("d1", "ta") + Rename(on("d2", "ta") + "    beam b1\n", "d2"));
    const BuiltProject two = BuildText(twoFolds + "<targets>\n" + record + layer("ta", "TS") + "beam b1\n    spread 1 keV lab\n</targets>\n");
    check("a target naming the record through two folds: two effects of one group",
          two.Ok() && two.data.targetEffects.items.size() == 2 && two.data.targetEffects.items[0].spec.dopplerGroup == "TS" &&
              two.data.targetEffects.items[1].spec.dopplerGroup == "TS");
    ExpectOne("E_FOLD_CONFLICT", BuildText(twoFolds + "<targets>\n" + layer("ta", "310 K fit prior 300 5") +
                                           "beam b1\n    spread 1 keV lab\n</targets>\n"));
    ExpectOne("E_OUT_OF_RANGE", BuildText(data + "<targets>\ntemperature TS\n    value 0 K fixed\n" + layer("ta", "TS") +
                                          layer("tb", "TS") + layer("tc", "TS") + "</targets>\n"));
    ExpectOne("E_OUT_OF_RANGE", BuildText(data + "<targets>\ntemperature TS\n    value 310 K fit grid_max 200\n" +
                                          layer("ta", "TS") + layer("tb", "TS") + layer("tc", "TS") + "</targets>\n"));
    check("a name no temperature record has: refused by validation",
          !BuildText(data + "<targets>\n" + record + layer("ta", "TS") + layer("tb", "TX") + layer("tc", "TS") + "</targets>\n").Ok());
  }
  // an angle offset (angle_scale, angle_shift; AngleOffset.h): the spec, the parameter's source, and E_ANGLE_SHIFT
  {
    const std::string cm = Set(Set(Set(kDataset, "quantity", "    quantity dsigma_domega"), "columns",
                                   "    columns E_lab[MeV] theta_cm[deg] value error"),
                               "unit", "    unit b/sr");
    const std::string lab = "angle_scale A\n    offset 0.1 deg fit prior 0 0.5\n";
    const BuiltProject b = BuildText(Data(lab + cm + "    angle_shift A\n"));
    for (const Diagnostic &d : b.diagnostics) std::printf("        %s: %s\n", d.code.c_str(), d.message.c_str());
    const bool built = b.Ok() && b.data.angleScales.size() == 1 && b.data.datasets.items.size() == 1;
    check("angle_scale A: offset 0.1 deg free, prior 0 +- 0.5 deg, frame lab by default; d1 names it",
          built && b.data.angleScales[0].name == "A" && !b.data.angleScales[0].cm && b.data.angleScales[0].vary &&
              std::fabs(b.data.angleScales[0].offset - 0.1) < 1e-15 && b.data.angleScales[0].priorWidth == 0.5 &&
              b.data.angleScales[0].centre.Or(1.0) == 0.0 && b.data.datasets.items[0].spec.angleScale == "A");
    check("angle_scale A: its parameter A.offset is written in its field offset",
          b.parameterSources.count("A.offset") && b.parameterSources.at("A.offset").record == "A" &&
              b.parameterSources.at("A.offset").field == "offset");
    const BuiltProject r = BuildText(Data("angle_scale A\n    offset 0.01 rad fixed\n    frame cm\n" + cm + "    angle_shift A\n"));
    check("angle_scale in rad, frame cm: 0.01 rad in deg, fixed",
          r.Ok() && r.data.angleScales.size() == 1 && r.data.angleScales[0].cm && !r.data.angleScales[0].vary &&
              std::fabs(r.data.angleScales[0].offset - 0.01 * 180.0 / 3.14159265358979323846) < 1e-12);
    // the refusals
    ExpectOne("E_ANGLE_SHIFT", BuildText(Data(lab + cm + "    angle_shift A\n    target t1\n    quadrature points 20\n") + targets));
    ExpectOne("E_ANGLE_SHIFT", BuildText(Data(lab + Set(cm, "reaction", "    reaction 15N(p,a)12C + 15N(p,a)12C[4.439]") +
                                              "    angle_shift A\n")));
    const std::string photon = Set(cm, "reaction", "    reaction 15N(p,g)16O");
    ExpectOne("E_ANGLE_SHIFT", BuildText(Data(lab + photon + "    angle_shift A\n")));
    check("a c.m. offset (frame cm) on c.m. angles with a photon exit builds",
          BuildText(Data("angle_scale A\n    offset 0.1 deg fixed\n    frame cm\n" + photon + "    angle_shift A\n")).Ok());
    ExpectOne("E_ANGLE_SHIFT", BuildText(Data(lab + cm + "    angle_shift A\n"), true));
    ExpectOne("E_ANGLE_SHIFT", BuildText(Data("angle_scale A\n    offset 0.1 deg fit prior 0 5%\n" + cm + "    angle_shift A\n")));
    const BuiltProject none = BuildText(Data(lab + kDataset + "    angle_shift A\n"));  // a cross section: no angle
    check("angle_shift on a data set with no angle: refused by validation", !none.Ok());
  }
  // the final state of external capture (FinalStates.h, the set-up's rule): g+16O (pair 4) with external capture
  {
    LevelTables t = Pairs();
    t.pairs[3].externalCapture = 1;
    t.externalCapturePairs = {4};
    const std::string capture = Set(kDataset, "reaction", "    reaction 15N(p,g)16O");
    ExpectOne("E_FINAL_STATE_NOT_LEVEL", BuildText(Data(capture), false, false, DataFiles::Required, t));
    check("E_FINAL_STATE_NOT_LEVEL: not made when no data set exits into the pair",
          BuildText(Data(kDataset), false, false, DataFiles::Required, t).diagnostics.empty());
    LevelInfo ground;
    ground.twoJ = 0;
    ground.parity = 1;
    ground.energy = 0.0;
    ground.group = ground.level = 1;
    ground.nucleusZ = 8;
    ground.nucleusA = 16;
    t.levels = {ground};
    check("the final state listed: builds", BuildText(Data(capture), false, false, DataFiles::Required, t).diagnostics.empty());
    t.levels.push_back(ground);
    t.levels[1].energy = 0.0008;
    t.levels[1].level = 2;
    ExpectOne("E_FINAL_STATE_NOT_LEVEL", BuildText(Data(capture), false, false, DataFiles::Required, t));  // ambiguous
    t.levels.pop_back();
    t.pairs.push_back(t.pairs[3]);
    t.pairs.back().key = 10;
    t.externalCapturePairs = {4, 10};
    const BuiltProject shared = BuildText(Data(capture + "    exit_pair 4\n"), false, false, DataFiles::Required, t);
    ExpectOne("E_FINAL_STATE_SHARED", shared);
    check("E_FINAL_STATE_SHARED: on the data set exiting into one of the pairs, naming both",
          shared.diagnostics.size() == 1 && shared.diagnostics[0].record == "d1" &&
              shared.diagnostics[0].message.find("photon pairs 4 and 10") != std::string::npos);
    const std::vector<FinalStateOfPair> finals = ExternalCaptureFinalStates(t, t.externalCapturePairs);
    check("the rule: the earlier pair keeps the level, the later names it",
          finals.size() == 2 && finals[0].sharedWithPairKey == 0 && finals[1].sharedWithPairKey == 4);
  }
  // an external-capture final state above a particle threshold (FinalStates.h, UnboundFinalStates): p+15N (pair 1,
  // threshold 12.127 MeV) into g+16O (pair 4) whose final state, a 0+ level of 16O, is moved across that threshold
  {
    auto tables = [](double finalEnergy, bool externalCapture, bool protonChannel) {
      LevelTables t = Pairs();
      t.pairs[0].threshold = 12.127;
      t.pairs[3].heavyExcitation = t.pairs[3].threshold = finalEnergy;
      t.pairs[3].heavyExcitationText = std::to_string(finalEnergy);
      if (externalCapture) {
        t.pairs[3].externalCapture = 1;
        t.externalCapturePairs = {4};
      }
      LevelInfo state;
      state.ids = {7};
      state.twoJ = 0;
      state.parity = 1;
      state.energy = finalEnergy;
      state.group = state.level = 1;
      state.nucleusZ = 8;
      state.nucleusA = 16;
      if (protonChannel) state.channels = {{1, 1, 1}};
      state.channels.push_back({4, 1, 2});
      t.levels = {state};
      return t;
    };
    const std::string capture = Set(kDataset, "reaction", "    reaction 15N(p,g)16O[13.5]");
    const std::string below = Set(kDataset, "reaction", "    reaction 15N(p,g)16O[12.1]");
    const std::string close = Set(kDataset, "reaction", "    reaction 15N(p,g)16O[12.1271]");
    const std::string atThreshold = Set(kDataset, "reaction", "    reaction 15N(p,g)16O[12.127]");
    // an unbound final state 1.373 MeV above the p+15N threshold (eta = 0.9): a narrow resonance, computed
    check("final state 1.373 MeV above the threshold, external capture: builds (a narrow resonance)",
          BuildText(Data(capture), false, false, DataFiles::Required, tables(13.5, true, true)).diagnostics.empty());
    check("... and with no data set exiting into the pair",
          BuildText(Data(kDataset), false, false, DataFiles::Required, tables(13.5, true, true)).diagnostics.empty());
    // internal capture from an entrance that opens below the final state: the photon channel is closed below it
    check("internal capture into a final state above the entrance threshold: builds",
          BuildText(Data(capture), false, false, DataFiles::Required, tables(13.5, false, true)).diagnostics.empty());
    check("external capture, no p+15N channel in the final state's group: builds",
          BuildText(Data(capture), false, false, DataFiles::Required, tables(13.5, true, false)).diagnostics.empty());
    // just below the threshold: builds, with and without external capture
    check("final state 27 keV below the threshold, external capture: builds",
          BuildText(Data(below), false, false, DataFiles::Required, tables(12.1, true, true)).diagnostics.empty());
    check("final state 27 keV below the threshold, internal capture: builds",
          BuildText(Data(below), false, false, DataFiles::Required, tables(12.1, false, true)).diagnostics.empty());
    // 0.1 keV above the threshold of the charged pair (eta = 107): refused on the data set, with the level, the
    // energies and eta
    const BuiltProject near = BuildText(Data(close), false, false, DataFiles::Required, tables(12.1271, true, true));
    ExpectOne("E_FINAL_STATE_UNBOUND", near);
    check("E_FINAL_STATE_UNBOUND, 0.1 keV above: on the data set, naming the level ID, both energies and eta",
          near.diagnostics.size() == 1 && near.diagnostics[0].record == "d1" &&
              near.diagnostics[0].message.find("level ID 7") != std::string::npos &&
              near.diagnostics[0].message.find("12.1271 MeV") != std::string::npos &&
              near.diagnostics[0].message.find("12.127 MeV") != std::string::npos &&
              near.diagnostics[0].message.find("keV above") != std::string::npos &&
              near.diagnostics[0].message.find("eta = 10") != std::string::npos);
    // no data set exits into the pair: still refused (a rate can), in <levels>
    const BuiltProject unused = BuildText(Data(kDataset), false, false, DataFiles::Required, tables(12.1271, true, true));
    ExpectOne("E_FINAL_STATE_UNBOUND", unused);
    check("E_FINAL_STATE_UNBOUND, no data set exits into the pair: in <levels>",
          unused.diagnostics.size() == 1 && unused.diagnostics[0].record.empty() && unused.diagnostics[0].section == "levels");
    // internal capture only: nothing takes an outgoing wave
    check("0.1 keV above, internal capture only: builds",
          BuildText(Data(close), false, false, DataFiles::Required, tables(12.1271, false, true)).diagnostics.empty());
    // the rule itself: at the threshold refused; the first capture asked into the pair carries the finding
    const std::vector<UnboundFinalState> at = UnboundFinalStates(tables(12.127, true, true), {});
    check("UnboundFinalStates: a final state at the threshold",
          at.size() == 1 && at[0].photonPairKey == 4 && at[0].particlePairKey == 1 && at[0].finalEnergy == 12.127 &&
              at[0].threshold == 12.127 && at[0].eta == 0.0 && at[0].level == 0 && at[0].request == -1);
    ExpectOne("E_FINAL_STATE_UNBOUND", BuildText(Data(atThreshold), false, false, DataFiles::Required, tables(12.127, true, true)));
    const std::vector<UnboundFinalState> asked = UnboundFinalStates(tables(12.1271, true, true), {{1, 4, 0}, {1, -1, 5}});
    check("UnboundFinalStates: one finding, on the first capture asked into the pair, with its eta",
          asked.size() == 1 && asked[0].request == 0 && asked[0].eta > 100.0 && asked[0].eta < 115.0);
    check("UnboundFinalStates: 1.373 MeV above, none", UnboundFinalStates(tables(13.5, true, true), {{1, 4, 0}}).empty());
  }
  UnitCases(targets);
  {
    // sigma_total: the total of the entrance pair, its elastic term; the pairs decide, not the label (two n+12C pairs)
    LevelTables t = Pairs();
    for (int key : {10, 11}) {
      PairInfo n;
      n.key = key;
      n.lightZ = 0;
      n.lightA = 1;
      n.heavyZ = 6;
      n.heavyA = 12;
      n.twoJLight = 1;
      t.pairs.push_back(n);
    }
    const std::string total = Set(Set(kDataset, "reaction", "    reaction 12C(n,n)12C"), "quantity", "    quantity sigma_total");
    check("sigma_total, entrance and exit pair 10: builds",
          BuildText(Data(total + "    entrance_pair 10\n    exit_pair 10\n"), false, false, DataFiles::Required, t).diagnostics.empty());
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(total + "    entrance_pair 10\n    exit_pair 11\n"), false, false, DataFiles::Required, t));
  }
  const std::string thm = Set(Set(kDataset, "norm", "    norm profiled"), "unit", "    unit arbitrary") + "    thm global\n";
  check("a THM data set builds", BuildText(Data(thm)).diagnostics.empty());
  ExpectOne("E_THM_RELATIVISTIC", BuildText(Data(thm), true));
  ExpectOne("E_THM_COVARIANCE", BuildText(Data(thm + "    covariance cov.txt\n")));
  ExpectOne("E_FOLD_CONFLICT",
            BuildText(Data(kDataset + "    target t1\n    beam b1\n    quadrature points 20\n" +
                           Rename(kDataset, "d2") + "    target t1\n    beam b2\n    quadrature points 20\n") +
                      targets));
  const std::string phase = Set(Set(Set(Set(kDataset, "quantity", "    quantity phase_shift"), "unit", "    unit deg"), "reaction",
                                    "    reaction 12C(p,p)12C"),
                                "norm", "    norm 1 fixed");
  check("a phase shift (J, l, s) = (1/2, 0, 1/2) of p+12C builds", BuildText(Data(phase + "    J 1/2\n    l 0\n    s 1/2\n")).diagnostics.empty());
  ExpectOne("E_FIELD_NOT_APPLICABLE", BuildText(Data(phase + "    J 1/2\n    l 0\n    s 3/2\n")));
  // the format-3 refusals of the old engine's reading checks that the table makes already (no Build check needed)
  check("a covariance on an extrapolation is refused by the validator (E_UNKNOWN_FIELD)",
        BuildText("<extrapolations>\nextrapolation x1\n    reaction 15N(p,a)12C\n    quantity sigma\n    unit b\n"
                  "    energies list 0.3 MeV lab\n    covariance c.txt\n</extrapolations>\n")
                .diagnostics.size() == 1);
  // the grid forms of an extrapolation (Grids.h): a c.m. list with the entrance pair's masses, a file, an adaptive grid
  {
    std::ofstream("build_test_grid.txt") << "# E_lab (keV)\n100\n200\n";
    const std::string x = "<extrapolations>\nextrapolation x1\n    reaction 15N(p,a)12C\n    quantity sigma\n    unit b\n";
    const BuiltProject cm = BuildText(x + "    energies list 0.3 MeV cm\n</extrapolations>\n");
    check("a c.m. list: E_lab = 0.3 (1.00783 + 15.0001)/15.0001 MeV, with pair 1's masses",
          cm.Ok() && cm.extrapolations.extrapolations.items.size() == 1 &&
              std::fabs(cm.extrapolations.extrapolations.items[0].spec.energies[0] - 0.3 * 16.00793 / 15.0001) < 1e-15);
    const BuiltProject file = BuildText(x + "    energies file \"build_test_grid.txt\" keV lab\n</extrapolations>\n");
    check("a file grid in keV: 0.1 and 0.2 MeV, the path kept for --describe",
          file.Ok() && file.extrapolations.extrapolations.items[0].spec.energies == std::vector<double>({0.1, 0.2}) &&
              file.extrapolations.extrapolations.items[0].spec.gridFile == "build_test_grid.txt");
    ExpectOne("E_DATA_FILE", BuildText(x + "    energies file \"no_such_grid.txt\" MeV lab\n</extrapolations>\n"));
    const BuiltProject adaptive =
        BuildText(x + "    energies adaptive 0.1 0.35 MeV lab tolerance 1e-3 max_points 500 start_step 0.1\n</extrapolations>\n");
    const ExtrapolationSpec &a = adaptive.extrapolations.extrapolations.items[0].spec;
    check("an adaptive grid: its start grid 0.1, 0.2, 0.30000000000000004, 0.35, tolerance and max_points",
          adaptive.Ok() && a.adaptive.on && a.adaptive.tolerance == 1e-3 && a.adaptive.maxPoints == 500 &&
              a.energies == std::vector<double>({0.1, 0.1 + 0.1, 0.1 + 2 * 0.1, 0.35}) && a.minE == 0.1 && a.maxE == 0.35);
  }
  check("the removed polarization quantity is not in the table (E_NOT_IN_LIST)",
        BuildText(Data(Set(kDataset, "quantity", "    quantity polarization"))).diagnostics.size() >= 1);

  // ratio to Rutherford and to Mott (data_kinds.md section 4.3): the spec, and the refusals of Build
  {
    const std::string rth = "dataset r1\n    reaction 12C(a,a)12C\n    quantity ratio_to_rutherford\n    unit 1\n"
                            "    file build_test_data.dat\n    columns E_lab[MeV] theta_lab[deg] value error\n"
                            "    norm 1 fit prior 1 3%\n";
    const std::string mott = Rename(Set(Set(Set(rth, "reaction", "    reaction 4He(a,a)4He\n    entrance_pair 8\n    exit_pair 8"),
                                            "quantity", "    quantity ratio_to_mott"),
                                        "columns", "    columns E_lab[MeV] theta_cm[deg] value error"),
                                    "m1");
    const std::string xr = "<extrapolations>\nextrapolation x1\n    reaction 12C(a,a)12C\n    quantity ratio_to_rutherford\n"
                           "    unit 1\n    energies range 3 4 MeV lab step 0.5\n    angles list 30 60 deg lab\n</extrapolations>\n";
    const BuiltProject b = BuildText(Data(rth + mott) + xr);
    for (const Diagnostic &d : b.diagnostics) std::printf("        %s: %s\n", d.code.c_str(), d.message.c_str());
    check("ratio_to_rutherford, ratio_to_mott and an extrapolation build", b.Ok() && b.diagnostics.empty());
    if (b.data.datasets.items.size() == 2 && b.extrapolations.extrapolations.items.size() == 1) {
      const ReactionSpec &r = b.data.datasets.items[0].spec.reaction, &m = b.data.datasets.items[1].spec.reaction;
      const ReactionSpec &x = b.extrapolations.extrapolations.items[0].spec.reaction;
      check("r1: a+12C elastic (pair 2), lab angles: differential lab over Rutherford, one term",
            r.entranceKey == 2 && r.exitKey == 2 && r.observable == Observable::DifferentialLab &&
                r.coulombReference == CoulombReference::Rutherford && r.combination == ReactionSpec::Combination::None &&
                r.components.empty());
      check("r1: norm 1 fit, 3 %", b.data.datasets.items[0].spec.varyNorm && b.data.datasets.items[0].spec.normError == 3.0);
      check("m1: a+a (pair 8), c.m. angles: differential c.m. over Mott",
            m.entranceKey == 8 && m.exitKey == 8 && m.observable == Observable::DifferentialCM &&
                m.coulombReference == CoulombReference::Mott);
      check("x1: the extrapolation over Rutherford at lab angles",
            x.observable == Observable::DifferentialLab && x.coulombReference == CoulombReference::Rutherford);
    } else {
      check("2 data sets and 1 extrapolation", false);
    }
    check("dsigma_domega has no Coulomb reference",
          BuildText(Data(kDataset)).data.datasets.items[0].spec.reaction.coulombReference == CoulombReference::None);
    // refusals: the validator's (from the labels) and Build's (from the pairs of <levels>), one diagnostic each
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(Set(rth, "reaction", "    reaction 4He(a,a)4He\n    entrance_pair 8\n    exit_pair 8"))));
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(Set(rth, "reaction", "    reaction 12C(a,a)12C[4.439]"))));
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(Set(mott, "reaction", "    reaction 12C(a,a)12C"))));
    {
      const BuiltProject n = BuildText(Data(Set(Set(mott, "entrance_pair", "    entrance_pair 9"), "exit_pair", "    exit_pair 9")));
      ExpectOne("E_REACTION_NOT_ALLOWED", n);
      check("Build: a ratio_to_mott on a pair that is not identical names ratio_to_rutherford",
            n.diagnostics.size() == 1 && n.diagnostics[0].message.find("ratio_to_rutherford") != std::string::npos &&
                n.diagnostics[0].message.find("(validation)") == std::string::npos);
    }
    {
      const std::string id = Set(rth, "reaction", "    reaction 4He(a,a)4He\n    entrance_pair 8\n    exit_pair 8");
      const BuiltProject n = BuildText(Data(id));
      check("ratio_to_rutherford with identical particles names ratio_to_mott",
            n.diagnostics.size() == 1 && n.diagnostics[0].message.find("ratio_to_mott") != std::string::npos);
    }
    // the folds the Coulomb reference does not follow (BuildEffects.cpp, CoulombRatioFolds): one E_NOT_BUILT each
    const std::string t2 = "<targets>\ntarget t2\n    kind layer\n    active 12C\n    areal_density 1e18 atoms/cm2 fixed\n"
                           "    stopping formula \"a0\" a0=1e-20 MeV*cm2/atom\n    straggling none\n";
    const std::string beam = "beam b3\n    spread 0.01 MeV lab\n";
    check("a target layer and a beam spread build",
          BuildText(Data(rth + "    target t2\n    beam b3\n    quadrature points 20\n") + t2 + beam + "</targets>\n")
              .diagnostics.empty());
    ExpectOne("E_NOT_BUILT", BuildText(Data(rth + "    target t2\n    quadrature points 20\n") + t2 +
                                       "    screening 1000 eV fixed\n</targets>\n"));
    ExpectOne("E_NOT_BUILT", BuildText(Data(rth + "    target t2\n    quadrature points 20\n") + t2 +
                                       "    doppler free_gas 300 K fixed\n</targets>\n"));
    ExpectOne("E_NOT_BUILT", BuildText(Data(rth + "    beam b3\n    detector d3\n    quadrature points 20\n") +
                                       "<targets>\n" + beam + "detector d3\n    attenuation 1 0.99 0.98\n</targets>\n"));
  }

  // hybrid potentials (`potential` records, BuildPotentials): the settings member by member, units converted, the
  // defaults noted, and one case per refusal
  {
    const std::string pot =
        "potential p12C\n    pair p+12C\n    coulomb_radius 4.5 fm\n"
        "    central woods_saxon depth 20000 keV radius 3.6 fm diffuseness 0.6 fm\n    matching_radius 16 fm\n";
    const std::string gauss = "potential pN\n    pair p+15N\n    coulomb_radius 3.5 fm\n    central gaussian depth 40 MeV width 2.5 fm\n"
                              "    step 0.02 fm\n";
    auto potentials = [](const std::string &records) { return "<potentials>\n" + records + "</potentials>\n"; };
    const BuiltProject b = BuildText(potentials(pot + gauss));
    for (const Diagnostic &d : b.diagnostics) std::printf("        %s: %s\n", d.code.c_str(), d.message.c_str());
    check("two potential records build", b.Ok() && b.diagnostics.empty());
    check("one setting per pair named (7: p+12C, 1: p+15N), no default", b.potentials.pairs.size() == 2 &&
                                                                            b.potentials.pairs.count(7) && b.potentials.pairs.count(1) &&
                                                                            !b.potentials.defaults.enabled);
    if (b.potentials.pairs.size() == 2) {
      const HybridPotentialSetting &ws = b.potentials.pairs.at(7), &g = b.potentials.pairs.at(1);
      check("p12C: Woods-Saxon, 20000 keV = 20 MeV, R 3.6, a 0.6, R_C 4.5, r_m 16 fm, the default step",
            ws.enabled && ws.shape == azure2::physics::FormShape::WoodsSaxon && ws.V0 == 20000 * 1e-3 && ws.R == 3.6 &&
                ws.a == 0.6 && ws.coulomb_radius_fm == 4.5 && ws.matching_radius_fm == 16.0 && ws.step_fm == 0.0275);
      check("pN: Gaussian 40 MeV, r0 2.5 fm, R_C 3.5 fm, the default r_m, step 0.02 fm",
            g.enabled && g.shape == azure2::physics::FormShape::Gaussian && g.V0 == 40.0 && g.r0 == 2.5 &&
                g.coulomb_radius_fm == 3.5 && g.matching_radius_fm == 15.0 && g.step_fm == 0.02);
      check("the potential values carry R_C, r_m and the step", ws.Potential().coulomb_radius_fm == 4.5 &&
                                                                 ws.Potential().matching_radius_fm == 16.0 &&
                                                                 g.Potential().step_fm == 0.02);
      check("the record of each pair", b.potentialRecords.at(7).first == "p12C" && b.potentialRecords.at(1).first == "pN");
    }
    check("the defaults used are noted with the table's values",
          b.potentialNotes == std::vector<std::string>{"potential p12C: step not given, 0.0275 fm (the default)",
                                                       "potential pN: matching_radius not given, 15 fm (the default)"});
    // the table's default texts are the solver's defaults
    const RecordKind *kind = Schema::FindKind("potential");
    check("matching_radius and step defaults of the table = HybridPotentialSetting's",
          kind && kind->Find("matching_radius")->defaultText == "15 fm" && kind->Find("step")->defaultText == "0.0275 fm" &&
              HybridPotentialSetting().matching_radius_fm == 15.0 && HybridPotentialSetting().step_fm == 0.0275);
    const std::string dd = "potential d\n    pair d+12C\n    coulomb_radius 3.5 fm\n    central gaussian depth 40 MeV width 2.5 fm\n";
    check("pair_key names one of the two d+12C pairs",
          BuildText(potentials(dd + "    pair_key 6\n")).potentials.pairs.count(6) == 1);
    ExpectOne("E_UNKNOWN_PAIR", BuildText(potentials(Set(pot, "pair", "    pair p+13C"))));
    ExpectOne("E_AMBIGUOUS_PAIR", BuildText(potentials(dd)));
    ExpectOne("E_PAIR_KEY", BuildText(potentials(pot + "    pair_key 7\n")));
    ExpectOne("E_PAIR_KEY", BuildText(potentials(dd + "    pair_key 1\n")));
    ExpectOne("E_POTENTIAL_TWICE", BuildText(potentials(pot + "potential again\n" + pot.substr(pot.find('\n') + 1))));
    ExpectOne("E_POTENTIAL_PAIR_KIND", BuildText(potentials(Set(pot, "pair", "    pair g+16O"))));
    ExpectOne("E_POTENTIAL_RELATIVISTIC", BuildText(potentials(pot), true));
    // the `wave` fields (potential_background.md): a depth per partial wave and the interior background
    {
      const BuiltProject w = BuildText(potentials(pot + "    wave l 0 depth 67.5 MeV background interior boundary -1 subtract 2\n"
                                                        "    wave l 1 J 3/2 depth 83.83 MeV\n"));
      check("two wave fields build", w.Ok() && w.diagnostics.empty() && w.potentials.pairs.count(7) &&
                                         w.potentials.pairs.at(7).waves.size() == 2);
      if (w.Ok() && w.potentials.pairs.count(7) && w.potentials.pairs.at(7).waves.size() == 2) {
        const std::vector<azure2::physics::PartialWave> &v = w.potentials.pairs.at(7).waves;
        check("wave l 0: every J, depth, background B -1, subtract 2",
              v[0].l == 0 && v[0].two_j == -1 && v[0].depth_MeV && *v[0].depth_MeV == 67.5 && v[0].background &&
                  v[0].background->boundary == -1.0 && v[0].background->subtract_nodes == std::vector<int>{2});
        check("wave l 1 J 3/2: 2J = 3, depth, no background", v[1].l == 1 && v[1].two_j == 3 && v[1].depth_MeV &&
                                                                 *v[1].depth_MeV == 83.83 && !v[1].background);
        check("the waves reach the potential value", w.potentials.pairs.at(7).Potential().waves == v);
      }
      ExpectOne("E_POTENTIAL_WAVE", BuildText(potentials(pot + "    wave l 0 background interior\n")));
      ExpectOne("E_POTENTIAL_WAVE", BuildText(potentials(pot + "    wave l 0 boundary 0\n")));
      ExpectOne("E_POTENTIAL_WAVE", BuildText(potentials(pot + "    wave l 0 width 2 fm\n")));
      ExpectOne("E_POTENTIAL_WAVE", BuildText(potentials(pot + "    wave l 0 capture interior\n")));
      check("wave l 0 subtract 2 has no interior capture", w.Ok() && w.potentials.pairs.count(7) &&
                                                               !w.potentials.pairs.at(7).waves[0].background->capture);
      const BuiltProject bw = BuildText(potentials(pot + "    wave l 0 background interior boundary 0 capture interior\n"
                                                         "    wave l 1 J 3/2 depth 83.6 MeV only bound_state\n"));
      check("only bound_state reaches the wave", bw.Ok() && bw.potentials.pairs.count(7) &&
                                                     bw.potentials.pairs.at(7).waves.size() == 2 &&
                                                     bw.potentials.pairs.at(7).waves[1].bound_state_only &&
                                                     !bw.potentials.pairs.at(7).waves[0].bound_state_only);
      ExpectOne("E_POTENTIAL_WAVE", BuildText(potentials(pot + "    wave l 1 depth 83.6 MeV only bound_state\n")));
      ExpectOne("E_POTENTIAL_WAVE", BuildText(potentials(pot + "    wave l 0 background interior boundary 0 capture interior "
                                                               "only bound_state\n")));
      const BuiltProject cw = BuildText(potentials(pot + "    wave l 0 background interior boundary 0 capture interior\n"));
      check("capture interior reaches the background", cw.Ok() && cw.potentials.pairs.count(7) &&
                                                           cw.potentials.pairs.at(7).waves.size() == 1 &&
                                                           cw.potentials.pairs.at(7).waves[0].background &&
                                                           cw.potentials.pairs.at(7).waves[0].background->capture);
      const BuiltProject gw = BuildText(potentials(gauss + "    wave l 0 depth 50 MeV width 3.03 fm\n"));
      check("a Gaussian width per wave", gw.Ok() && gw.potentials.pairs.count(1) && gw.potentials.pairs.at(1).waves.size() == 1 &&
                                             gw.potentials.pairs.at(1).waves[0].width_fm &&
                                             *gw.potentials.pairs.at(1).waves[0].width_fm == 3.03);
      ExpectOne("E_POTENTIAL_WAVE", BuildText(potentials(pot + "    wave l 0 depth 1 MeV\n    wave l 0 depth 2 MeV\n")));
    }
    // ---- the `channel_radius` records of <channelRadii>: entries in record order, s and J where given
    {
      auto radii = [](const std::string &body) { return "<channelRadii>\n" + body + "</channelRadii>\n"; };
      const std::string l1 = "channel_radius p1\n    pair p+12C\n    l 1\n    radius 4.0 fm\n";
      const std::string j = "channel_radius p1j\n    pair p+12C\n    l 1\n    radius 4.5e-15 m\n    J 3/2\n";
      const std::string sj = "channel_radius p1sj\n    pair p+12C\n    l 1\n    radius 4.2 fm\n    s 1/2\n    J 3/2\n";
      const BuiltProject r = BuildText(radii(l1 + j + sj));
      const bool three = r.Ok() && r.diagnostics.empty() && r.channelRadii.size() == 3;
      check("three channel_radius records build", three);
      if (three) {
        const std::vector<ChannelRadiusEntry> &e = r.channelRadii;
        check("pair key, l and radius in fm", e[0].pair_key == 7 && e[0].l == 1 && e[0].radius_fm == 4.0 && !e[0].has_s && !e[0].has_J);
        check("J where given, the radius through the unit table", e[1].has_J && e[1].two_J == 3 && !e[1].has_s &&
                                                                      std::fabs(e[1].radius_fm - 4.5) < 1e-12);
        check("s and J", e[2].has_s && e[2].two_s == 1 && e[2].has_J && e[2].two_J == 3);
        bool ambiguous = true;
        const ChannelRadiusEntry *best = ChannelRadiusFor(e, 7, 1, 1, 3, &ambiguous);
        check("the most specific record names the channel (l, s, J)", best == &e[2] && !ambiguous);
        best = ChannelRadiusFor(e, 7, 1, 1, 1, &ambiguous);
        check("another J falls back to the record with l alone", best == &e[0] && !ambiguous);
        check("another l or pair: no record", !ChannelRadiusFor(e, 7, 2, 1, 3, &ambiguous) && !ChannelRadiusFor(e, 1, 1, 1, 3, &ambiguous));
        std::vector<ChannelRadiusEntry> two = {e[1], e[1]};
        two[1].has_J = false;
        two[1].has_s = true;
        two[1].two_s = 1;
        ChannelRadiusFor(two, 7, 1, 1, 3, &ambiguous);
        check("a record with s only and one with J only on one channel: ambiguous", ambiguous);
        check("the entry's text", e[1].Text() == "pair 7, l = 1, J = 3/2");
      }
      ExpectOne("E_CHANNEL_RADIUS_TWICE", BuildText(radii(l1 + "channel_radius again\n" + l1.substr(l1.find('\n') + 1))));
      check("the same l with another J is another selection", BuildText(radii(l1 + j)).Ok());
      ExpectOne("E_CHANNEL_RADIUS_PAIR_KIND", BuildText(radii(Set(l1, "pair", "    pair g+16O"))));
      {
        // phase_radius_table: pairs (ascending energy, positive radius), two or more, not beside phase_radius
        const auto table = [&](const std::string &t) { return BuildText(radii(l1 + "    phase_radius_table " + t + "\n")); };
        const BuiltProject good = table("0.001 4.0 0.1 5.0 1 4.5");
        check("a phase_radius_table builds", good.Ok() && good.channelRadii.size() == 1 &&
                                                 good.channelRadii[0].phase_radius_table ==
                                                     std::vector<double>({0.001, 4.0, 0.1, 5.0, 1.0, 4.5}));
        for (const char *bad : {"0.001 4.0", "0.001 4.0 0.1", "0.1 4.0 0.001 5.0", "0.001 4.0 0.1 0", "0.001 4.0 0.001 5.0"})
          ExpectOne("E_CHANNEL_RADIUS_PHASE_TABLE", table(bad));
        ExpectOne("E_CHANNEL_RADIUS_PHASE_TABLE",
                  BuildText(radii(l1 + "    phase_radius 4 fm\n    phase_radius_table 0.001 4.0 0.1 5.0\n")));
        const std::vector<double> t = {1.0, 4.0, 2.0, 6.0, 4.0, 5.0};
        check("PhaseRadiusAt: the end values outside, linear between",
              PhaseRadiusAt(t, 0.5) == 4.0 && PhaseRadiusAt(t, 1.0) == 4.0 && PhaseRadiusAt(t, 1.5) == 5.0 &&
                  PhaseRadiusAt(t, 2.0) == 6.0 && PhaseRadiusAt(t, 3.0) == 5.5 && PhaseRadiusAt(t, 9.0) == 5.0);
      }
      ExpectOne("E_UNKNOWN_PAIR", BuildText(radii(Set(l1, "pair", "    pair p+13C"))));
      // the THM data set enters through p+15N: a channel radius on that pair refuses it
      const std::string thmSet = Set(Set(kDataset, "norm", "    norm profiled"), "unit", "    unit arbitrary") + "    thm global\n";
      ExpectOne("E_CHANNEL_RADIUS_THM", BuildText(Data(thmSet) + radii(Set(l1, "pair", "    pair p+15N"))));
    }
    // the THM data set d5 above enters through p+15N: a potential on that pair refuses it
    const std::string thm = Set(Set(kDataset, "norm", "    norm profiled"), "unit", "    unit arbitrary") + "    thm global\n";
    ExpectOne("E_THM_HYBRID_POTENTIAL", BuildText(Data(thm) + potentials(gauss)));
    check("a THM data set with a potential on another pair builds", BuildText(Data(thm) + potentials(pot)).diagnostics.empty());
    // the validator's refusals of the record (no build check needed)
    ExpectOne("E_FIELD_REQUIRED", BuildText(potentials(Set(pot, "coulomb_radius", ""))));
    ExpectOne("E_OUT_OF_RANGE", BuildText(potentials(Set(pot, "coulomb_radius", "    coulomb_radius 0 fm"))));
    ExpectOne("E_OUT_OF_RANGE", BuildText(potentials(Set(gauss, "step", "    step -0.01 fm"))));
    ExpectOne("E_OUT_OF_RANGE", BuildText(potentials(Set(gauss, "central", "    central gaussian depth 40 MeV width 0 fm"))));
    ExpectOne("E_UNIT_NOT_ALLOWED", BuildText(potentials(Set(pot, "matching_radius", "    matching_radius 16 MeV"))));
    ExpectOne("E_PART_MISSING", BuildText(potentials(Set(pot, "central", "    central woods_saxon depth 20 MeV radius 3.6 fm"))));
    // a spin-orbit term (spin_orbit): the term member by member (keV converted), the potential value carries it;
    // one case per refusal
    {
      const std::string so = "    spin_orbit woods_saxon depth 6000 keV radius 3.5 fm diffuseness 0.65 fm on light operator 2l.s\n";
      const BuiltProject s = BuildText(potentials(pot + so));
      for (const Diagnostic &d : s.diagnostics) std::printf("        %s: %s\n", d.code.c_str(), d.message.c_str());
      const bool built = s.Ok() && s.diagnostics.empty() && s.potentials.pairs.count(7) && s.potentials.pairs.at(7).spin_orbit;
      check("p12C with a spin-orbit term builds", built);
      if (built) {
        const azure2::physics::SpinOrbitTerm &t = *s.potentials.pairs.at(7).spin_orbit;
        check("spin_orbit: 6000 keV = 6 MeV, R_so 3.5 fm, a_so 0.65 fm, on the light particle",
              t.depth_MeV == 6000 * 1e-3 && t.form.radius_fm == 3.5 && t.form.diffuseness_fm == 0.65 &&
                  t.acts_on == azure2::physics::SpinOrbitParticle::Light && t.form.shape == azure2::physics::FormShape::WoodsSaxon);
        check("the potential value carries the term", s.potentials.pairs.at(7).Potential().spin_orbit == t);
      }
      check("a record without spin_orbit has none", !b.potentials.pairs.at(7).spin_orbit);
      ExpectOne("E_SO_ZERO_SPIN", BuildText(potentials(pot + Set(so, "spin_orbit",
                                                                 "    spin_orbit woods_saxon depth 6 MeV radius 3.5 fm diffuseness 0.65 fm on heavy operator 2l.s"))));
      const std::string soN = "    spin_orbit woods_saxon depth 6 MeV radius 3.5 fm diffuseness 0.65 fm on light operator 2l.s\n";
      ExpectOne("E_SO_TWO_SPINS", BuildText(potentials(gauss + soN)));
      ExpectOne("E_SO_RELATIVISTIC", BuildText(potentials(pot + so), true));
      // THM through p+15N with the spin of 15N set to 0 (one spinning particle): E_SO_THM in place of E_THM_HYBRID_POTENTIAL
      LevelTables oneSpin = Pairs();
      oneSpin.pairs[0].twoJHeavy = 0;
      ExpectOne("E_SO_THM", BuildText(Data(thm) + potentials(gauss + soN), false, false, DataFiles::Required, oneSpin));
      ExpectOne("E_THM_HYBRID_POTENTIAL", BuildText(Data(thm) + potentials(gauss), false, false, DataFiles::Required, oneSpin));
      // the validator's: the operator is 2l.s only (an l.s strength is half), the shape woods_saxon only
      ExpectOne("E_NOT_IN_LIST", BuildText(potentials(pot + Set(so, "spin_orbit",
                                                         "    spin_orbit woods_saxon depth 6 MeV radius 3.5 fm diffuseness 0.65 fm on light operator l.s"))));
      ExpectOne("E_PART_MISSING", BuildText(potentials(pot + Set(so, "spin_orbit",
                                                                 "    spin_orbit woods_saxon depth 6 MeV radius 3.5 fm diffuseness 0.65 fm on light"))));
      ExpectOne("E_OUT_OF_RANGE", BuildText(potentials(pot + Set(so, "spin_orbit",
                                                                 "    spin_orbit woods_saxon depth 0 MeV radius 3.5 fm diffuseness 0.65 fm on light operator 2l.s"))));
    }
    // the refusals shared with pyazr and the API (SpinOrbitChecks.h)
    {
      using azure2::physics::SpinOrbitParticle;
      check("one spinning particle, the term on it: allowed",
            !SpinOrbitPairRefusal(1, 0, SpinOrbitParticle::Light, "p+12C") && !SpinOrbitPairRefusal(0, 3, SpinOrbitParticle::Heavy, "a+7Li"));
      check("E_SO_TWO_SPINS: both spins non-zero", SpinOrbitPairRefusal(1, 1, SpinOrbitParticle::Light, "p+15N").code == "E_SO_TWO_SPINS");
      check("E_SO_ZERO_SPIN: the term on the spin-0 particle", SpinOrbitPairRefusal(1, 0, SpinOrbitParticle::Heavy, "p+12C").code == "E_SO_ZERO_SPIN");
      check("E_SO_NEEDS_J: channel functions of a spin-orbit pair without J", ChannelFunctionsJRefusal(true, false, "1").code == "E_SO_NEEDS_J");
      check("E_SO_NO_TERM: a J for a pair without a spin-orbit term", ChannelFunctionsJRefusal(false, true, "1").code == "E_SO_NO_TERM");
      check("J with a spin-orbit pair, none without: allowed", !ChannelFunctionsJRefusal(true, true, "1") && !ChannelFunctionsJRefusal(false, false, "1"));
    }
    // the old block in a format-3 project (the reading path: ProjectReader)
    {
      Format3ReadOptions read;
      read.build = false;
      const Format3Project p = ReadFormat3Text("<config>\nformat=3\n</config>\n<potential>\nuseHybridPotential=1\n</potential>\n", read);
      const bool one = p.diagnostics.size() == 1 && p.diagnostics[0].code == "E_OLD_POTENTIAL_BLOCK" &&
                       p.diagnostics[0].line == 4 && p.diagnostics[0].message.find("--convert") != std::string::npos;
      check("E_OLD_POTENTIAL_BLOCK alone, at the block's line, naming the converter", one);
      if (!one)
        for (const Diagnostic &d : p.diagnostics) std::printf("        got %s: %s\n", d.code.c_str(), d.message.c_str());
    }
    // what nothing would read (the reading path: ProjectReader): a section format 3 does not have (a newer AZURE2's
    // blocks named as such), a section inside one that does not hold it, a <config> key or line, a line of <mcmc>
    {
      Format3ReadOptions read;
      read.build = false;
      const std::string config = "<config>\ntrue\noutput/\nchecks/\nnone\nnone\nnone\nnone\nnone\nnone\nnone\nnone\n";
      auto one = [&read](const std::string &text, const char *code, int line, const std::string &words) {
        const Format3Project p = ReadFormat3Text(text, read);
        const bool ok = p.diagnostics.size() == 1 && p.diagnostics[0].code == code && p.diagnostics[0].line == line &&
                        p.diagnostics[0].message.find(words) != std::string::npos;
        if (!ok)
          for (const Diagnostic &d : p.diagnostics) std::printf("        got %s line %d: %s\n", d.code.c_str(), d.line, d.message.c_str());
        return ok;
      };
      const std::string base = config + "format=3\n</config>\n";
      check("E_UNKNOWN_SECTION: a section of no AZURE2", one(base + "<notes>\nhello\n</notes>\n", "E_UNKNOWN_SECTION", 15,
                                                              "not a section of format 3"));
      check("E_UNKNOWN_SECTION: a section inside <mcmc> other than <parameters>",
            one(base + "<mcmc>\n<priors>\n</priors>\n</mcmc>\n", "E_UNKNOWN_SECTION", 16, "inside <mcmc>"));
      check("<mcmc> with its <parameters> block: no diagnostic",
            ReadFormat3Text(base + "<mcmc>\n<parameters>\n</parameters>\n</mcmc>\n", read).diagnostics.empty());
      check("E_UNREAD_LINE: a <config> key format 3 does not have",
            one(config + "useChannelRadii=1\nformat=3\n</config>\n", "E_UNREAD_LINE", 13, "not a key of <config>"));
      check("E_UNREAD_LINE: a <config> line that is not key=value",
            one(config + "maxOrbitalMomentum 4\nformat=3\n</config>\n", "E_UNREAD_LINE", 13, "not key=value"));
      check("a comment and a blank line after the entries of <config>: no diagnostic",
            ReadFormat3Text(config + "# a note\n\nformat=3\n</config>\n", read).diagnostics.empty());
      check("E_UNREAD_LINE: a line of <mcmc> outside <parameters>",
            one(base + "<mcmc>\nnwalkers 50\n<parameters>\n</parameters>\n</mcmc>\n", "E_UNREAD_LINE", 16, "outside its"));
      // the file's structure: a section without its closing tag is refused (the run would read it to the end of the
      // file, while its records stay unchecked here); a repeated section is a warning (only the first is read)
      check("E_SECTION_NOT_CLOSED: a trailing <modelData> without </modelData>",
            one(base + "<modelData>\ndatum d1\n    level 99\n", "E_SECTION_NOT_CLOSED", 15, "<modelData> is not closed"));
      {
        const Format3Project p = ReadFormat3Text(base + "<modelData>\ndatum d1\n    level 99\n", read);
        check("E_SECTION_NOT_CLOSED refuses the project", !p.Ok());
      }
      check("W_SECTION_STRUCTURE: a second <modelData>",
            one(base + "<modelData>\n</modelData>\n<modelData>\n</modelData>\n", "W_SECTION_STRUCTURE", 17,
                "only the first is read"));
      {
        const Format3Project p = ReadFormat3Text(base + "<modelData>\n</modelData>\n<modelData>\n</modelData>\n", read);
        check("W_SECTION_STRUCTURE is a warning: the project is not refused", p.Ok() && p.diagnostics[0].severity == Severity::Warning);
      }
    }
    // the removed <config> key useAdaptiveGrid (the reading path: ProjectReader), with either value
    for (const char *value : {"0", "1"}) {
      Format3ReadOptions read;
      read.build = false;
      const std::string text = std::string("<config>\ntrue\noutput/\nchecks/\nnone\nnone\nnone\nnone\nnone\nnone\nnone\nnone\n"
                                           "useAdaptiveGrid=") + value + "\nformat=3\n</config>\n";
      const Format3Project p = ReadFormat3Text(text, read);
      const bool one = p.diagnostics.size() == 1 && p.diagnostics[0].code == "E_CONFIG_KEY_REMOVED" &&
                       p.diagnostics[0].line == 13 && p.diagnostics[0].message.find("delete the line") != std::string::npos;
      check(std::string("E_CONFIG_KEY_REMOVED alone for useAdaptiveGrid=") + value + ", at its line, saying to delete it", one);
      if (!one)
        for (const Diagnostic &d : p.diagnostics) std::printf("        got %s line %d: %s\n", d.code.c_str(), d.line, d.message.c_str());
      const Format3Project without = ReadFormat3Text(text.substr(0, text.find("useAdaptiveGrid")) + "format=3\n</config>\n", read);
      check("without the line: no diagnostic", without.diagnostics.empty());
    }
    // the removed option use_gsl_coul (docs/upgrade/coulomb.md section 9.1), with either value: the same code, the line
    // to delete and the reason (GSL's Coulomb functions are wrong below the barrier), never E_UNREAD_LINE
    for (const char *value : {"0", "1", "true"}) {
      Format3ReadOptions read;
      read.build = false;
      const std::string text = std::string("<config>\ntrue\noutput/\nchecks/\nnone\nnone\nnone\nnone\nnone\nnone\nnone\nnone\n"
                                           "use_gsl_coul=") + value + "\nformat=3\n</config>\n";
      const Format3Project p = ReadFormat3Text(text, read);
      const bool one = p.diagnostics.size() == 1 && p.diagnostics[0].code == "E_CONFIG_KEY_REMOVED" &&
                       p.diagnostics[0].line == 13 && p.diagnostics[0].field == "use_gsl_coul" &&
                       p.diagnostics[0].message.find("use_gsl_coul is no longer a key of <config>: delete the line") == 0 &&
                       p.diagnostics[0].message.find("wrong by up to 5 % in the penetrability") != std::string::npos &&
                       p.diagnostics[0].message.find("AZURE2's own Coulomb functions") != std::string::npos;
      check(std::string("E_CONFIG_KEY_REMOVED alone for use_gsl_coul=") + value + ", at its line, saying to delete it and why", one);
      if (!one)
        for (const Diagnostic &d : p.diagnostics) std::printf("        got %s line %d: %s\n", d.code.c_str(), d.line, d.message.c_str());
    }
    // the options of the calculation in <config> (the reading path: ProjectReader; project_format3.md section 3.12): a value
    // the engine does not read, and each contradiction with its two keys named, an absent key at its default
    {
      Format3ReadOptions read;
      read.build = false;
      const auto codesOf = [&read](const std::string &keys, int *line = nullptr, std::string *message = nullptr) {
        const std::string text = "<config>\ntrue\noutput/\nchecks/\nnone\nnone\nnone\nnone\nnone\nnone\nnone\nnone\n" + keys +
                                 "format=3\n</config>\n";
        std::vector<std::string> codes;
        for (const Diagnostic &d : ReadFormat3Text(text, read).diagnostics) {
          codes.push_back(d.code);
          if (line) *line = d.line;
          if (message) *message = d.message;
        }
        return codes;
      };
      const std::vector<std::string> none, value = {"E_CONFIG_OPTION_VALUE"}, both = {"E_CONFIG_OPTIONS_CONTRADICT"};
      check("every option at 0 and 1 where it contradicts nothing: no diagnostic",
            codesOf("use_brune=1\nuse_park=1\ntransform=0\nignore_externals=0\nuse_long_wavelength=0\n"
                    "ec_convection_current=0\nuse_coulomb_table=false\nuse_ec_table=0\nreplace_grids=0\n") == none &&
            codesOf("use_rmc=1\nuse_brune=0\n") == none && codesOf("use_brune=0\n") == none);
      int line = 0;
      std::string message;
      check("E_CONFIG_OPTION_VALUE: use_brune=yes, at its line",
            codesOf("use_brune=yes\n", &line, &message) == value && line == 13 && message.find("0, 1, true or false") != std::string::npos);
      check("E_CONFIG_OPTION_VALUE: an empty value", codesOf("transform=\n") == value);
      check("E_CONFIG_OPTIONS_CONTRADICT: use_park=1 with use_brune=0, both keys named",
            codesOf("use_park=1\nuse_brune=0\n", &line, &message) == both && line == 13 &&
                message.find("use_park=1 (this file)") != std::string::npos && message.find("use_brune=0 (this file)") != std::string::npos);
      check("E_CONFIG_OPTIONS_CONTRADICT: use_rmc=1 alone (use_brune at its default 1)",
            codesOf("use_rmc=1\n", &line, &message) == both && message.find("use_brune=1 (the default)") != std::string::npos);
      check("E_CONFIG_OPTIONS_CONTRADICT: use_brune=1 written with use_rmc=1", codesOf("use_brune=1\nuse_rmc=1\n") == both);
      check("E_CONFIG_OPTIONS_CONTRADICT: ec_convection_current=0 with the long-wavelength approximation at its default",
            codesOf("ec_convection_current=0\n") == both && codesOf("ec_convection_current=0\nuse_long_wavelength=1\n") == both);
      check("the last line of a key wins: use_brune=0 then use_brune=1 with use_park=1 is valid",
            codesOf("use_brune=0\nuse_brune=1\nuse_park=1\n") == none);
    }
    // a thm field naming an experiment <thm> lacks (the reading path: ProjectReader)
    {
      Format3ReadOptions read;
      read.build = false;
      const std::string thm = Set(Set(kDataset, "norm", "    norm profiled"), "unit", "    unit arbitrary");
      const std::string block = "<thm>\n  # a comment\n  experiment[LC09] beam=15N target=d spectator=n Ebeam=60 # x\n</thm>\n";
      const auto codesOf = [&read](const std::string &text) {
        std::vector<std::string> out;
        for (const Diagnostic &d : ReadFormat3Text(text, read).diagnostics) out.push_back(d.code + "@" + std::to_string(d.line));
        return out;
      };
      const std::vector<std::string> named = codesOf(Data(thm + "    thm LC09\n") + block);
      const std::vector<std::string> global = codesOf(Data(thm + "    thm global\n"));
      const std::vector<std::string> wrong = codesOf(Data(thm + "    thm LC10\n") + block);
      const std::vector<std::string> none = codesOf(Data(thm + "    thm LC09\n"));
      check("thm naming an experiment of <thm>, or global: no diagnostic", named.empty() && global.empty());
      check("E_THM_EXPERIMENT_UNKNOWN alone, at the thm field's line (a name <thm> lacks; no <thm> at all)",
            wrong == std::vector<std::string>{"E_THM_EXPERIMENT_UNKNOWN@10"} && none == wrong);
      const std::string inactive = Data(thm + "    thm LC10\n    active no\n") + block;
      check("an inactive data set's thm is checked when it is switched on", codesOf(inactive).empty());
      read.allRecordsActive = true;
      check("... with every record active it is refused", codesOf(inactive) == std::vector<std::string>{"E_THM_EXPERIMENT_UNKNOWN@10"});
      if (wrong.size() != 1)
        for (const std::string &c : wrong) std::printf("        got %s\n", c.c_str());
      // the old member and weight lists of <thm> are refused at their line, with the record field to use
      read.allRecordsActive = false;
      const std::string members = "<thm>\n  experiment[LC09] beam=15N target=d spectator=n Ebeam=60 segments=1 # x\n</thm>\n";
      const std::string weights = "<thm>\nweight[1]=w.dat\n  experiment[LC09] beam=15N target=d spectator=n Ebeam=60\n</thm>\n";
      const std::string comment = "<thm>\n  experiment[LC09] beam=15N target=d spectator=n Ebeam=60 # segments=1\n</thm>\n";
      const std::vector<std::string> oldMembers = codesOf(Data(thm + "    thm LC09\n") + members);
      const std::vector<std::string> oldWeights = codesOf(Data(thm + "    thm LC09\n") + weights);
      check("E_THM_OLD_LIST alone, at the line of segments= and of weight[k]=",
            oldMembers == std::vector<std::string>{"E_THM_OLD_LIST@13"} && oldWeights == oldMembers);
      if (oldMembers.size() != 1)
        for (const std::string &c : oldMembers) std::printf("        got %s\n", c.c_str());
      check("... not in a comment", codesOf(Data(thm + "    thm LC09\n") + comment).empty());
      const std::vector<Diagnostic> old = ReadFormat3Text(Data(thm + "    thm LC09\n") + members, read).diagnostics;
      check("... the message names the record field (thm LC09)",
            old.size() == 1 && old[0].message.find("'thm LC09'") != std::string::npos && old[0].found == "segments=");
    }
  }

  // ---- spin_observable: A_y's observable with the operator's token; the pairs' kinds and spins decide what is refused
  {
    auto data = [](const BuiltProject &b) -> const DatasetSpec & { return b.data.datasets.items.at(0).spec; };
    const std::string spin = Set(Set(Set(kDataset, "quantity", "    quantity spin_observable"), "unit", "    unit 1"), "columns",
                                 "    columns E_lab[MeV] theta_cm[deg] value error");
    const BuiltProject b = BuildText(Data(spin + "    operator b:y*t:y\n"));
    check("spin_observable b:y*t:y on 15N(p,a)12C: the analysing-power observable with its operator",
          b.Ok() && data(b).reaction.observable == Observable::AnalyzingPower && data(b).reaction.spinObservable == "b:y*t:y");
    const BuiltProject ay = BuildText(Data(Set(spin, "quantity", "    quantity analyzing_power")));
    check("analyzing_power: no operator in the spec", ay.Ok() && data(ay).reaction.spinObservable.empty());
    // the alpha and 12C have spin 0; the proton has spin 1/2
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(spin + "    operator e1:y\n")));
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(spin + "    operator b:yy\n")));
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(spin + "    operator b:T20\n")));
    // capture (a photon exit): an analysing power of the beam, up to rank 2 (Seyler and Weller)
    const std::string capture = Set(spin, "reaction", "    reaction 15N(p,g)16O");
    const BuiltProject by = BuildText(Data(capture + "    operator b:y\n"));
    check("spin_observable b:y on 15N(p,g)16O: the analysing-power observable of capture",
          by.Ok() && data(by).reaction.observable == Observable::AnalyzingPower && data(by).reaction.spinObservable == "b:y");
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(capture + "    operator t:y\n")));     // the target's: not computed
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(capture + "    operator b:y*t:y\n")));
    ExpectOne("E_REACTION_NOT_ALLOWED", BuildText(Data(capture + "    operator b:T20\n")));   // rank 2 > 2 x 1/2
    // a lab angle
    ExpectOne("E_NOT_BUILT", BuildText(Data(Set(spin, "columns", "    columns E_lab[MeV] theta_lab[deg] value error") + "    operator b:y\n")));
    // the operator is required, and its grammar is the validator's
    ExpectOne("E_FIELD_REQUIRED", BuildText(Data(spin)));
    ExpectOne("E_SPIN_OPERATOR", BuildText(Data(spin + "    operator b:y*b:x\n")));
  }

  // ---- line_window: capture into a broad unbound final state; keV in the spec; a photon exit only
  {
    auto data = [](const BuiltProject &b) -> const DatasetSpec & { return b.data.datasets.items.at(0).spec; };
    const std::string capture = Set(kDataset, "reaction", "    reaction 15N(p,g)16O");
    const BuiltProject w = BuildText(Data(capture + "    line_window 0.039 MeV\n"));
    check("line_window 0.039 MeV on a capture: 39 keV in the reaction's spec",
          w.Ok() && std::fabs(data(w).reaction.lineWindow_keV - 39.0) < 1e-12);
    check("no line_window: 0", BuildText(Data(capture)).Ok() && data(BuildText(Data(capture))).reaction.lineWindow_keV == 0.0);
    ExpectOne("E_FIELD_NOT_APPLICABLE", BuildText(Data(kDataset + "    line_window 39 keV\n")));
  }

  std::printf("experiment_build: %d checks, %d failed\n", checks, failures);
  return failures == 0 ? 0 : 1;
}
