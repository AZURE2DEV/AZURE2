// The words of a value's grammar and of a field's condition, as the schema's JSON, the reference page and the
// diagnostics print them (Schema.h).  Split from Schema.cpp, which holds the record kinds and their fields.
#include "azure2/experiment/Schema.h"

#include <string>
#include <vector>

namespace azure2 {
namespace experiment {

std::string Grammar(const ValueSpec &spec) {
  auto join = [](const std::vector<std::string> &v, const char *sep) {
    std::string s;
    for (std::size_t i = 0; i < v.size(); i++) s += (i ? sep : "") + v[i];
    return s;
  };
  const std::string unit = spec.dimension.empty()            ? ""
                           : spec.dimension == "@quantity" ? " <unit of the quantity>"
                           : spec.dimension == "*"         ? " <unit>"
                                                           : " <" + spec.dimension + " unit>";
  switch (spec.type) {
    case ValueType::Number: return spec.positive ? "<number > 0>" : "<number>";
    case ValueType::Integer: return spec.min == LONG_MIN ? "<integer>" : "<integer >= " + std::to_string(spec.min) + ">";
    case ValueType::Unit: return unit.empty() ? "<unit>" : unit.substr(1);
    case ValueType::NumberWithUnit: return "<number>" + unit;
    case ValueType::Range: return "<lo> <hi>" + unit;
    case ValueType::Nuisance: {
      if (spec.percentOrModeless) return "<value>" + unit + "|% [fixed|fit [prior <centre> <width>[%]]]";
      std::string g = "<value>" + (spec.dimension == "*" ? std::string(" [<unit>]") : unit) +
                      " fixed|fit [prior <centre> <width>[%]] [grid_max <value>]";
      if (spec.profiled) g += " | profiled";
      if (!spec.refKinds.empty()) g += " | <name of a " + join(spec.refKinds, " or ") + ">";
      return g;
    }
    case ValueType::Enum: return spec.values.empty() ? "<one word of the field's list>" : join(spec.values, "|");
    case ValueType::Reference: return "<name of a " + join(spec.values, " or ") + ">" + (spec.epoch ? "[@<epoch>]" : "");
    case ValueType::Name: return "<name>";
    case ValueType::Path: return "<path>";
    case ValueType::Text: return "<text>";
    case ValueType::Formula: return "\"<expression in x>\" [<name>=<number> ...]";
    case ValueType::NumberList: return "<number> ...";
    case ValueType::Spin: return "<J>";
    case ValueType::SpinParity: return "<J><parity>";
    case ValueType::SpinOperator: return "<who>:<op>[*<who>:<op>][><who>:<op>[*<who>:<op>]]";
    case ValueType::Nucleus: return "<A><Symbol>";
    case ValueType::Pair: return "<particle>+<nucleus>[<E_x>]";
    case ValueType::Composition: return "<Symbol> <atoms> ...";
    case ValueType::Reaction: return "<reaction> { + <reaction> } | <reaction> / <reaction>";
    case ValueType::Columns: return "<role> <role> ... | from_file";
    case ValueType::Grid:
      return "range <lo> <hi>" + unit + " lab|cm step <s> | range <lo> <hi>" + unit + " lab|cm points <n> [log] | list <v> ..." +
             unit + " lab|cm | file <path>" + unit + " lab|cm | adaptive <lo> <hi>" + unit +
             " lab|cm tolerance <t> max_points <n> start_step <s>" + (spec.none ? " | none" : "");
    case ValueType::Form: {
      std::vector<std::string> alts;
      for (const Alternative &a : spec.form->alternatives) {
        std::string s = a.keyword;
        for (const PartSpec &p : a.parts) {
          std::string part = p.keyword ? p.name + " " + Grammar(p.spec) : Grammar(p.spec);
          if (p.optional) part = "[" + part + "]";
          s += (s.empty() ? "" : " ") + part;
        }
        alts.push_back(s);
      }
      return join(alts, " | ");
    }
  }
  return "";
}

const char *ConditionKindName(Condition::Kind k) {
  switch (k) {
    case Condition::Always: return "always";
    case Condition::FieldIs: return "field_is";
    case Condition::FieldPresent: return "field_present";
    case Condition::UnitDimension: return "unit_dimension";
    case Condition::RatioReaction: return "ratio_reaction";
    case Condition::AngleAxis: return "angle_axis";
    case Condition::GammaExit: return "gamma_exit";
    case Condition::ThmExperiment: return "thm_experiment";
    case Condition::Fold: return "fold";
  }
  return "?";
}

std::string Describe(const Condition &c) {
  std::string values;
  for (std::size_t i = 0; i < c.values.size(); i++) values += (i ? " or " : "") + c.values[i];
  const char *no = c.negate ? " not" : "";
  switch (c.kind) {
    case Condition::Always: return c.negate ? "never" : "always";
    case Condition::FieldIs: return c.field + " is" + no + " " + values;
    case Condition::FieldPresent: return c.field + " is" + (c.negate ? " not" : "") + " given";
    case Condition::UnitDimension: return "the unit is" + std::string(no) + " " + values;
    case Condition::RatioReaction: return "the reaction is" + std::string(no) + " a ratio";
    case Condition::AngleAxis: return "the record has" + std::string(c.negate ? " no" : " an") + " angle axis (a theta column or an angle grid)";
    case Condition::GammaExit: return "the reaction has" + std::string(c.negate ? " no" : " a") + " photon exit";
    case Condition::ThmExperiment: return "thm" + std::string(c.negate ? " does not name" : " names") + " an experiment of <thm>";
    case Condition::Fold:
      return std::string("the record is") + no + " folded (a target layer or infinite target, a Doppler-broadening target, a beam, "
             "or a detector resolution)";
  }
  return "";
}

}  // namespace experiment
}  // namespace azure2
