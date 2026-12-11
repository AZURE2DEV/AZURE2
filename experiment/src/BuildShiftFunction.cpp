// Schema::Build: the function of an energy_scale record (project_format3.md section 3.6) into the data set that owns
// it, its expression and its parameters a0, a1, ... (BuildContext.h ShiftFunctionInto).  A `param` field names the
// parameter it gives a value to; the engine's formula reader (src/Equation.cpp) knows a parameter only by the index j
// of "aj", so each value goes to the index its name says, whatever the order of the lines.  Until 2026-12-11 the
// values were taken in line order and the names never read: "param a1 ..." above "param a0 ..." swapped the two
// values without a message, and a name the expression does not use passed --validate and stopped the set-up.
#include <set>
#include <string>
#include <vector>

#include "azure2/experiment/BuildContext.h"
#include "azure2/experiment/Diagnostics.h"

namespace azure2 {
namespace experiment {
namespace build {

namespace {

// j of a parameter name "aj" (j written without leading zeros), else -1.
int ParamIndex(const std::string &name) {
  if (name.size() < 2 || name[0] != 'a') return -1;
  if (name.size() > 2 && name[1] == '0') return -1;
  int j = 0;
  for (std::size_t k = 1; k < name.size(); k++) {
    if (name[k] < '0' || name[k] > '9' || j > 100000) return -1;
    j = 10 * j + (name[k] - '0');
  }
  return j;
}

// The indices j of the parameters "aj" the expression uses, read as the engine's formula reader reads them: "a"
// followed by digits (asin, acos, atan are functions, not parameters).
std::set<int> ParamRefs(const std::string &e) {
  std::set<int> refs;
  for (std::size_t k = 0; k + 1 < e.size(); k++) {
    if (e[k] != 'a' || e[k + 1] < '0' || e[k + 1] > '9') continue;
    int j = 0;
    std::size_t m = k + 1;
    for (; m < e.size() && e[m] >= '0' && e[m] <= '9'; m++) j = j < 100000 ? 10 * j + (e[m] - '0') : j;
    refs.insert(j);
    k = m - 1;
  }
  return refs;
}

std::string Range(std::size_t n) { return n == 0 ? "none" : "a0..a" + std::to_string(n - 1); }

}  // namespace

int ShiftFunctionParamField(const ValidatedRecord &scale, std::size_t j) {
  const std::vector<const Value *> params = scale.GetAll("param");
  for (std::size_t k = 0; k < params.size(); k++) {
    const Value *name = params[k]->Get("name");
    if (name && ParamIndex(name->word) == (int)j) return (int)k;
  }
  return -1;
}

void ShiftFunctionInto(Context &c, const ValidatedRecord &scale, DatasetSpec &d) {
  const Value *f = scale.Get("function");
  if (!f) return;
  const Value *expr = f->Get("expression");
  d.shiftFunction = expr ? expr->formula.expression : "";
  const std::vector<const Value *> params = scale.GetAll("param");
  const std::size_t n = params.size();
  const std::string fn = "function \"" + d.shiftFunction + "\"";
  std::vector<const Value *> at(n, nullptr);
  bool ok = true;
  for (const Value *p : params) {
    const Value *name = p->Get("name");
    const std::string word = name ? name->word : "";
    const int j = ParamIndex(word);
    if (j < 0 || j >= (int)n) {
      c.Error(codes::kFormulaSyntax, scale, "param",
              "parameter '" + word + "' of " + fn + ": the " + std::to_string(n) + " parameter" + (n == 1 ? " is" : "s are") +
                  " named " + Range(n) + ", each once, as the expression uses them (any order)");
      ok = false;
    } else if (at[j]) {
      c.Error(codes::kFormulaSyntax, scale, "param", "parameter " + word + " of " + fn + " is given twice");
      ok = false;
    } else {
      at[j] = p;
    }
  }
  if (!ok) return;
  // the engine's own refusals at set-up (WorkingCopy::ResolveShiftFunctions), said by the build so that --validate
  // finds them; the same words, which tests/shift_fn looks for
  const std::set<int> refs = ParamRefs(d.shiftFunction);
  for (int j : refs)
    if (j >= (int)n) {
      c.Error(codes::kFormulaSyntax, scale, "function",
              fn + " uses a" + std::to_string(j) + " but declares " + std::to_string(n) + " parameter" + (n == 1 ? "" : "s") +
                  " (" + Range(n) + ")");
      ok = false;
    }
  for (std::size_t j = 0; j < n; j++)
    if (!refs.count((int)j)) {
      c.Error(codes::kFormulaSyntax, scale, "param", fn + " declares a" + std::to_string(j) + " but never uses it");
      ok = false;
    }
  if (!ok) return;
  for (std::size_t j = 0; j < n; j++) {
    const Value *value = at[j]->Get("value");
    const Nuisance none;
    const Nuisance &v = value ? value->nuisance : none;
    d.shiftFunctionValues.push_back(v.value.value);
    d.shiftFunctionErrors.push_back(v.hasPrior ? v.priorWidth.value : 0.0);
    d.shiftFunctionVary.push_back(v.mode == NuisanceMode::Fit);
    d.shiftFunctionCentres.push_back(PriorCentreOf(v, v.priorCentre.value, "shift function parameter"));
  }
}

}  // namespace build
}  // namespace experiment
}  // namespace azure2
