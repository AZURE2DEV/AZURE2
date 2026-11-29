/*!
 * A trial point whose energy shift asks for a mesh beyond the node budget is a refused evaluation of the fit, never
 * the end of the program, and it leaves the working copies as they were (2026-11-28).
 *
 * Reported from a fit to convergence of a large project with folded data (MIGRAD, analytic gradient, 4 threads):
 * after about 9400 evaluations a line search tried an energy shift that widened one folded point's planned support to
 * 1e6 MeV; the re-plan of the shared mesh (WorkingCopy::ReplaceSubPointGrids) threw MeshPlanBudgetError (4.9e8 nodes
 * against the budget of 1e6) out of AZURECalc::operator(), and the program stopped with "Calculation was aborted."
 * (inside Minuit's parallel numerical gradient the same throw ends the process by std::terminate:
 * tests/mesh_node_budget case 2).  The throw also left the working copy half updated: the segment's shift recorded as
 * applied while its points were never re-energised, and the moved supports recorded while the mesh kept its old plan.
 * An evaluation that reused the copy at the same shift (a retried point, a sampler's next proposal) then computed
 * stale points silently.
 *
 * Now (1) the re-plan commits the new supports only when every mesh's plan succeeded, and the shift update restores
 * the segments' shift states when the re-plan throws (the copy is as before the call); (2) a fit's evaluation takes
 * the refusal as a failed point: operator() returns the chi-squared ceiling (1e100), Chi2Value NaN, ResidualJacobian
 * and ResidualsOnly false, the fitters' paths for a failed step (as for a non-finite vector, nonfinite_step_test.cpp),
 * with one note in the output.  An evaluation that is not a fit's (a calculation) still ends with the refusal.
 *
 * Model (synthetic): tests/thin_layer_limit/models/thin_limit.azr with a 1e16 atoms/cm^2 layer and a free energy shift
 * on its two folded data sets, as tests/mesh_node_budget case 2 (where MIGRAD steps the shift by MeV).  Checked:
 *   - the start vector evaluates (operator() = Chi2Value, ResidualJacobian, ResidualsOnly);
 *   - the shift at -30 MeV (twice) and -20 MeV: ceiling, NaN, false, false, no exception;
 *   - the start vector again: the same chi-squared bit for bit (the pooled copies are not stale);
 *   - on the master copy: FillEnergyShiftsFromParams at -30 MeV throws MeshPlanBudgetError, twice in a row, and a
 *     calculation at the start vector afterwards gives the chi-squared of the first evaluation bit for bit.
 * Without the change a fit's -30 MeV case throws (the test ends the case with "exception"), and a second refused
 * call on the same copy is not refused: the copy takes the shift as applied.
 *
 * Run from the directory CMake prepares (data/ of the model, output/, checks/):
 *   refused_trial_point_test <path to thin_limit.azr>   (ctest: refused_trial_point)
 */
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "../upgrade/SetUpForTests.h"
#include "AZURECalc.h"
#include "AZUREParams.h"
#include "CompoundSystem.h"
#include "Config.h"
#include "MeshPlanner.h"
#include "WorkingCopy.h"

namespace {

int failures = 0;

void check(const std::string &name, bool ok, const std::string &detail = "") {
  std::printf("  %s  %s%s%s\n", ok ? "ok  " : "FAIL", name.c_str(), ok || detail.empty() ? "" : "  -- ",
              ok ? "" : detail.c_str());
  if (!ok) failures++;
}

/// thin_limit.azr with a 1e16 atoms/cm^2 layer and a free shift on the first two data sets (mesh_node_budget case 2).
bool Variant(const std::string &source, const std::string &target) {
  std::ifstream in(source.c_str());
  if (!in) return false;
  std::ofstream out(target.c_str());
  std::string line;
  int shifts = 0, densities = 0;
  while (std::getline(in, line)) {
    const std::string density = "    areal_density  1e+14 ";
    if (line.compare(0, density.size(), density) == 0) {
      line = "    areal_density  1e+16 " + line.substr(density.size());
      densities++;
    }
    out << line << "\n";
    if (line.compare(0, 9, "    norm ") == 0 && shifts < 2) {
      out << "    shift          offset 0.02 MeV fit\n";
      shifts++;
    }
  }
  return shifts == 2 && densities == 1;
}

struct Model {
  Config cfg;
  std::unique_ptr<const CompoundSystem> owner;
  const CompoundSystem *compound = nullptr;
  LevelState state;
  LevelInputs inputs;
  FitterStates fitterStates;
  WorkingCopy *data = nullptr;
  AZUREParams params;
  explicit Model(const std::string &azr) : cfg(std::cout) { cfg.configfile = azr; }
  ~Model() { delete data; }
  bool Load() {
    if (cfg.ReadConfigFile() < 0) return false;
    data = new WorkingCopy();
    CompoundSetUp setUp = test_setup::WithData(cfg, *data);
    if (setUp.refusal != CompoundSetUp::Refusal::kNone) return false;
    owner = std::move(setUp.compound);
    compound = owner.get();
    state = std::move(setUp.state);
    inputs = std::move(setUp.inputs);
    compound->FillMnParams(params, state, inputs, &cfg);
    data->FillMnParams(params);
    return data->Initialize(compound, cfg) != -1;
  }
};

std::string Hex(double v) {
  char text[64];
  std::snprintf(text, sizeof text, "%a", v);
  return text;
}

}  // namespace

int main(int argc, char **argv) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: refused_trial_point_test <thin_limit.azr>\n");
    return 2;
  }
  if (!Variant(argv[1], "shifted.azr")) {
    check("the variant with a free shift is written", false, argv[1]);
    return 1;
  }
  Model m("shifted.azr");
  if (!m.Load()) {
    check("the project loads", false);
    return 1;
  }
  ROOT::Minuit2::MnUserParameters &mp = m.params.GetMinuitParams();
  const int n = (int)mp.Params().size();
  vector_r p(n);
  std::vector<bool> fixed(n);
  int shift = -1;
  for (int i = 0; i < n; i++) {
    p[i] = mp.Value(i);
    fixed[i] = mp.Parameter(i).IsFixed();
    if (!fixed[i] && m.params.Kind(i) == ParamKind::EnergyShift && shift < 0) shift = i;
  }
  check("a free energy shift", shift >= 0);
  if (shift < 0) return 1;

  azure2::Results results;
  AZURECalc calc(m.data, results, m.compound, m.state, m.inputs, m.fitterStates, m.cfg);
  calc.SetErrorDef(1.0);
  calc.SetFixedMask(fixed);

  // The master copy first (a calculation, not a fit): the reference chi-squared, then a refused shift on it.
  m.data->SetFit(false);
  double reference = std::nan("");
  try {
    reference = calc(p);
  } catch (const std::exception &e) {
    check("the start vector evaluates on the master copy", false, e.what());
    return 1;
  }
  check("the start vector evaluates on the master copy (chi2 " + std::to_string(reference) + ")",
        std::isfinite(reference) && reference < 1e99);
  {
    vector_r q = p;
    q[shift] = -30.0;
    // Twice: a copy left half updated by the first refusal takes the second call as already done and computes on.
    for (int k = 0; k < 2; k++) {
      bool refused = false;
      try {
        m.data->FillEnergyShiftsFromParams(q, results, m.compound, &m.state, &m.inputs, &m.cfg);
      } catch (const azure2::MeshPlanBudgetError &) {
        refused = true;
      } catch (const std::exception &e) {
        check("a -30 MeV shift on the master copy", false, std::string("another exception: ") + e.what());
      }
      check("a -30 MeV shift on the master copy is refused (MeshPlanBudgetError), call " + std::to_string(k + 1),
            refused);
    }
    try {
      const double again = calc(p);
      check("the master copy afterwards: the start chi2 bit for bit", again == reference,
            Hex(again) + " vs " + Hex(reference));
    } catch (const std::exception &e) {
      check("the master copy afterwards evaluates", false, e.what());
    }
  }

  // A fit's evaluations: pooled copies.
  m.data->SetFit(true);
  try {
    const double full = calc(p), value = calc.Chi2Value(p);
    vector_r r, jac, ro;
    std::vector<int> p2f;
    const bool rj = calc.ResidualJacobian(p, r, jac, p2f), rs = calc.ResidualsOnly(p, ro);
    check("the start vector evaluates in a fit (" + std::to_string(full) + ")",
          full == reference && std::fabs(value - full) <= 1e-12 * full && rj && rs,
          Hex(full) + " " + Hex(value) + " " + std::to_string(rj) + " " + std::to_string(rs));
  } catch (const std::exception &e) {
    check("the start vector evaluates in a fit", false, std::string("exception: ") + e.what());
  }
  for (double s : {-30.0, -30.0, -20.0}) {
    vector_r q = p;
    q[shift] = s;
    const std::string what = "a fit's trial shift of " + std::to_string(s) + " MeV";
    try {
      const double full = calc(q), value = calc.Chi2Value(q);
      vector_r r, jac, ro;
      std::vector<int> p2f;
      const bool rj = calc.ResidualJacobian(q, r, jac, p2f), rs = calc.ResidualsOnly(q, ro);
      check(what + ": a failed evaluation (ceiling, NaN, false, false)",
            full == 1e100 && std::isnan(value) && !rj && !rs,
            std::to_string(full) + " " + std::to_string(value) + " " + std::to_string(rj) + " " + std::to_string(rs));
    } catch (const std::exception &e) {
      check(what + ": a failed evaluation", false, std::string("exception: ") + e.what());
    }
  }
  try {
    for (int k = 0; k < 3; k++) {
      const double again = calc(p), value = calc.Chi2Value(p);
      check("the start vector after the refusals, evaluation " + std::to_string(k + 1) + ": the same chi2 bit for bit",
            again == reference && value == calc.Chi2Value(p) && std::fabs(value - reference) <= 1e-12 * reference,
            Hex(again) + " " + Hex(value) + " vs " + Hex(reference));
    }
  } catch (const std::exception &e) {
    check("the start vector after the refusals evaluates", false, std::string("exception: ") + e.what());
  }
  // A trial point taken nearly as far, not refused: a shift of -0.65 MeV (20 keV of the 0.6 MeV beam left below the
  // layer) plans the mesh again with about 2e5 slots against the run's 945, 250 MB a copy.  Kept idle, every copy
  // that evaluated such a point held it for the rest of the fit (four threads: 1.09 GB, 0.86 GB after twenty
  // evaluations at the start vector).  Now the copy is freed when it is given back (OversizedWorkingCopy) and the
  // next evaluation clones the master copy: the same chi-squared bit for bit.
  {
    vector_r q = p;
    q[shift] = -0.65;
    std::unique_ptr<WorkingCopy> wild(m.data->Clone());
    LevelState ls(m.state);
    azure2::Results r;
    m.compound->FillCompoundFromParams(q, ls);
    wild->FillEnergyShiftsFromParams(q, r, m.compound, &ls, &m.inputs, &m.cfg);
    const bool big = OversizedWorkingCopy(*wild, *m.data);
    check("a -0.65 MeV shift plans an oversized mesh (" + std::to_string(wild->NumSlots()) + " slots against " +
              std::to_string(m.data->NumSlots()) + ")",
          big);
    wild.reset();
    const std::size_t idleBefore = m.fitterStates.idleData.Idle();
    calc(q);
    const std::size_t idleAfter = m.fitterStates.idleData.Idle();
    check("its copy is freed, not kept idle (" + std::to_string(idleBefore) + " idle before, " +
              std::to_string(idleAfter) + " after)",
          idleBefore >= 1 && idleAfter == idleBefore - 1);
    const double again = calc(p);
    check("the start vector afterwards, on a new copy: the same chi2 bit for bit", again == reference,
          Hex(again) + " vs " + Hex(reference));
  }
  std::printf(failures ? "refused_trial_point: %d FAILED\n" : "refused_trial_point: all passed\n", failures);
  return failures ? 1 : 0;
}
