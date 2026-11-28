// The x errors of a data set's rows (XErrors.h).
#include "azure2/experiment/XErrors.h"

#include <cmath>
#include <limits>
#include <sstream>

#include "azure2/experiment/BuildContext.h"
#include "azure2/experiment/Diagnostics.h"
#include "azure2/experiment/Units.h"

namespace azure2 {
namespace experiment {

double RowXError(const XErrorSpec &spec, double energyMeV, const std::vector<double> &rawExtra) {
  switch (spec.source) {
    case XErrorSpec::Source::Column:
      if (spec.extraColumn < 0 || spec.extraColumn >= (int)rawExtra.size()) return std::numeric_limits<double>::quiet_NaN();
      return Rescale(rawExtra[(std::size_t)spec.extraColumn], spec.value);
    case XErrorSpec::Source::Constant:
      return spec.value;
    case XErrorSpec::Source::Percent:
      return spec.value * std::fabs(energyMeV);
    case XErrorSpec::Source::None:
      break;
  }
  return 0.0;
}

std::string XErrorRefusal(double sigma) {
  if (std::isnan(sigma)) return "the energy_error column is missing or not a number";
  if (!std::isfinite(sigma)) return "the energy uncertainty is infinite";
  if (sigma < 0.0) return "the energy uncertainty is negative";
  return "";
}

Diagnostic EnergyErrorCoarse(const std::string &where, int count, double ratio) {
  Diagnostic d;
  d.code = codes::kEnergyErrorCoarse;
  d.severity = Severity::Warning;
  d.section = "data";
  d.recordKind = "dataset";
  std::ostringstream s;
  s.precision(3);
  s << count << " point(s) with an energy error comparable to the structure of the model (first: " << where
    << "; largest |f(E +- sqrt3 sigma) - f(E)| / f(E) = " << ratio
    << "); the three-point effective variance is approximate there";
  std::ostringstream f;
  f.precision(3);
  f << ratio;
  d.hasFound = true;
  d.found = f.str();
  d.message = s.str();
  return d;
}

namespace build {

// The x errors of the rows (field energy_error, XErrors.h) into the column conversion, with the refusals of
// E_ENERGY_ERROR: a 'column' without the energy_error column, THM data (a profiled scale, energies below threshold),
// beta-delayed spectra (no beam energy) and a covariance file (its groups are factored with the errors as read).
bool XErrorInto(Context &c, const ValidatedRecord &r, const Columns *cols, DatasetSpec &d) {
  const Value *x = r.Get("energy_error");
  if (!x) return true;
  bool ok = true;
  auto refuse = [&](const std::string &why) {
    c.Error(codes::kEnergyError, r, "energy_error", why);
    ok = false;
  };
  if (d.reaction.thm) refuse("THM data take no energy_error (their norm is profiled and their energies reach below threshold)");
  if (r.quantity && r.quantity->name == "beta_delayed_spectrum") refuse("a beta-delayed spectrum has no beam energy to be uncertain");
  if (!d.covarianceFile.empty())
    refuse("a data set with a covariance file takes no energy_error (the covariance groups are built from the errors as read); "
           "put the energy scatter into the covariance file, or remove one of the two fields");
  XErrorSpec &spec = d.columns.xError;
  if (x->word == "column") {
    spec.source = XErrorSpec::Source::Column;
    const ColumnRole *role = cols ? cols->Find("energy_error") : nullptr;
    if (!role || cols->fromFile) {
      refuse("'energy_error column' needs a column energy_error[<unit>] among the columns (after the fourth)");
    } else {
      spec.value = role->unit ? role->unit->factor : 1.0;
      int place = 0;
      for (const ColumnRole &q : cols->roles) {
        if (&q == role) break;
        place++;
      }
      spec.extraColumn = place - 4;
    }
  } else if (x->word == "constant") {
    spec.source = XErrorSpec::Source::Constant;
    if (const Value *v = x->Get("sigma")) spec.value = Context::InBase(v->number, v->unit);
  } else if (x->word == "percent") {
    spec.source = XErrorSpec::Source::Percent;
    if (const Value *v = x->Get("value")) spec.value = v->number.value / 100.0;
  }
  if (!ok) spec = XErrorSpec();
  return ok;
}

}  // namespace build

}  // namespace experiment
}  // namespace azure2
