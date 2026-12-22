// The facade's calls of the window's review of 2026-11-28 (docs/upgrade/qt_gui.md section 21), without Qt:
//   front_parity_test <source dir> <scratch dir>
//  (a) RebasePaths: a copy of T1 saved into a sub-folder validates there (its data files found) only after the paths
//      are rebased; a data file, a grid file of an extrapolation, a reference cross section and priorCovariance are
//      rewritten, an absolute path is kept, the output directory is the copy's own; a second rebase back gives the
//      text of the first;
//  (b) ReadReactionRates: reactionrates.out as the engine writes it (header, T9 and rate), a row that does not read
//      refused with its line, no file named;
//  (c) ReadParameterErrors: param.errors (name, value, the two MINOS errors);
//  (d) ChannelAtLevel of a row whose pair has no channel radius: an error in words, no exception (it ended the window
//      when a level was added to a new pair before its radius was typed);
//  (e) the progress records of a calculation carry the command, not "fit" (the window's status bar said "fit:
//      evaluation 0, chi-squared ..." for a calculation and an extrapolation);
//  (f) ConvertParameterFile (File > Convert an Old Parameter File...): T2's old param.sav renamed for its conversion,
//      every line kept, an existing file not overwritten.
// Each check prints PASS or FAIL; exit 1 on a failure.  First run: the build of 2026-11-28 (review/parity); (a), (d)
// and (e) fail on 478a45cd (no RebasePaths, the exception, the stage "fit").
#include "azure2/front/Engine.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;
namespace front = azure2::front;

namespace {

int failures = 0;

void Check(bool ok, const std::string &what) {
  std::cout << (ok ? "PASS " : "FAIL ") << what << std::endl;
  if (!ok) failures++;
}

void Write(const fs::path &p, const std::string &text) {
  fs::create_directories(p.parent_path());
  std::ofstream(p) << text;
}

bool HasError(const front::Validation &v, std::string *first = nullptr) {
  for (const front::Diagnostic &d : v.diagnostics)
    if (d.severity == "error") {
      if (first) *first = d.text;
      return true;
    }
  return false;
}

struct Stages : front::RunObserver {
  std::vector<std::string> stages;
  void Message(const std::string &, bool) override {}
  void Progress(const front::RunProgress &p) override { stages.push_back(p.stage); }
};

}  // namespace

int main(int argc, char **argv) {
  if (argc < 3) {
    std::cerr << "usage: front_parity_test <source dir> <scratch dir>" << std::endl;
    return 2;
  }
  const fs::path source = argv[1], scratch = fs::absolute(argv[2]);
  fs::remove_all(scratch);
  fs::create_directories(scratch);
  const fs::path t1 = scratch / "T1";
  fs::copy(source / "tests/upgrade/T1", t1, fs::copy_options::recursive);
  for (const char *d : {"output", "checks"}) fs::remove_all(t1 / d);

  // (a) a copy saved into a sub-folder
  {
    front::Project p;
    std::string why;
    Check(front::Project::Open((t1 / "T1.azr").string(), p, why), "(a) T1 opens " + why);
    // a grid file, a reference cross section (as written: a ratio to a reference) and priorCovariance to rebase too
    Write(t1 / "grids/e.dat", "0.5\n1.0\n");
    Write(t1 / "prior/cov.txt", "# none\n");
    std::vector<front::Record> ex = p.Records("extrapolations");
    bool gridSet = false;
    for (front::Record &r : ex)
      for (front::Field &f : r.fields)
        if (!gridSet && f.key == "energies") {
          f.value = "file grids/e.dat MeV lab";
          gridSet = p.SetRecord("extrapolations", r, why);
        }
    Check(gridSet, "(a) an extrapolation's energies from a grid file " + why);
    Check(p.SetConfig("priorCovariance", "prior/cov.txt", why), "(a) priorCovariance set " + why);
    std::vector<front::Record> data = p.Records("data");
    front::Record absolute = data.at(1);
    const std::string absFile = (t1 / "data" / fs::path(absolute.Value("file")).filename()).string();
    for (front::Field &f : absolute.fields)
      if (f.key == "file") f.value = "\"" + absFile + "\"";
    Check(p.SetRecord("data", absolute, why), "(a) a data set with an absolute path " + why);

    const fs::path sub = t1 / "copies" / "a b";  // a folder name with a blank
    fs::create_directories(sub);
    // without the rebase: the copy names files that are not there
    {
      front::Project copy = front::Project::FromText(p.Text(), (sub / "T1.azr").string());
      std::string err;
      const bool refused = HasError(copy.Validate(), &err);
      Check(refused, "(a) the copy without the rebase does not validate: " + err);
    }
    const std::string before = p.Text();
    std::vector<std::string> changed;
    Check(front::RebasePaths(p, sub.string(), &changed, why), "(a) RebasePaths " + why);
    std::cout << "  rewritten:";
    for (const std::string &c : changed) std::cout << "\n    " << c;
    std::cout << std::endl;
    Check(p.Records("data").at(0).Value("file").rfind("../../data/", 0) == 0,
          "(a) the first data file is read from ../../data/: " + p.Records("data").at(0).Value("file"));
    Check(p.Records("data").at(1).Value("file") == "\"" + absFile + "\"", "(a) the absolute path is kept");
    Check(p.ConfigValue("priorCovariance") == "../../prior/cov.txt",
          "(a) priorCovariance: " + p.ConfigValue("priorCovariance"));
    Check(p.ConfigValue("output_dir") == "output/", "(a) the output directory is the copy's own");
    bool gridMoved = false;
    for (const front::Record &r : p.Records("extrapolations"))
      gridMoved = gridMoved || r.Value("energies").find("../../grids/e.dat") != std::string::npos;
    Check(gridMoved, "(a) the grid file is read from ../../grids/");
    Check(p.Save((sub / "T1.azr").string(), why), "(a) saved into the sub-folder " + why);
    std::string err;
    const bool clean = !HasError(p.Validate(), &err);
    Check(clean, "(a) the copy validates where it is " + err);
    Check(front::RebasePaths(p, t1.string(), nullptr, why) && p.Text() == before,
          "(a) a rebase back gives the text before " + why);
    Check(changed.size() >= 10, "(a) every data file, the grid and the prior counted (" + std::to_string(changed.size()) + ")");
  }

  // (b) the reaction rate
  {
    front::Project p;
    std::string why;
    front::Project::Open((t1 / "T1.azr").string(), p, why);
    front::RateTable rates;
    const bool none = !front::ReadReactionRates(p, rates, why);
    Check(none && why.find("reactionrates.out") != std::string::npos, "(b) no rate yet: " + why);
    Write(t1 / "output/reactionrates.out",
          "                  T9                Rate\n                0.01        1.234567e-20\n"
          "                 0.1            3.25e-08\n");
    why.clear();
    const bool read = front::ReadReactionRates(p, rates, why);
    Check(read && rates.points.size() == 2 && rates.points[0].temperature == 0.01 &&
              std::fabs(rates.points[1].rate - 3.25e-8) < 1e-20,
          "(b) two temperatures and their rates " + why);
    Write(t1 / "output/reactionrates.out", "T9 Rate\n0.01 1e-20\n0.1 nan?\n");
    const bool refused = !front::ReadReactionRates(p, rates, why);
    Check(refused && why.find(":3:") != std::string::npos, "(b) a row refused: " + why);
  }

  // (c) MINOS's errors
  {
    Write(t1 / "output/param.errors", "  energy_1  1.0000000e+00  1.0000000e-02  2.0000000e-02\n"
                                      "  width_1_1  -5.0000000e-01  3.0000000e-03  4.0000000e-03\n");
    std::vector<front::ParameterInterval> e;
    std::string why;
    Check(front::ReadParameterErrors((t1 / "output/param.errors").string(), e, why) && e.size() == 2 &&
              e[1].name == "width_1_1" && e[1].value == -0.5 && e[1].lower == 3e-3 && e[1].upper == 4e-3,
          "(c) param.errors read " + why);
  }

  // (d) a channel of a pair without a radius
  {
    front::Project p;
    std::string why;
    front::Project::Open((t1 / "T1.azr").string(), p, why);
    front::LevelRow row = p.Levels().at(0);
    row.tokens.at(front::LevelColumnIndex("chRad")) = "0";
    bool threw = false;
    front::ChannelQuantities q;
    try {
      q = front::ChannelAtLevel(row, 0.0);
    } catch (...) {
      threw = true;
    }
    Check(!threw && !q.error.empty() && std::isnan(q.P), "(d) no channel radius: said, not thrown: " + q.error);
    const front::ChannelQuantities ok = front::ChannelAtLevel(p.Levels().at(0), 0.0);
    Check(ok.error.empty() && ok.P > 0, "(d) with its radius the channel is computed");
  }

  // (e) the progress of a calculation
  {
    front::RunRequest r;
    r.command = "calculate";
    r.project = (t1 / "T1.azr").string();
    r.threads = 2;
    fs::create_directories(t1 / "output");
    fs::create_directories(t1 / "checks");
    Stages s;
    const front::RunResult result = front::Run(r, s, nullptr);
    bool allCalculate = !s.stages.empty();
    for (const std::string &st : s.stages) allCalculate = allCalculate && st == "calculate";
    Check(result.exitCode == 0 && allCalculate,
          "(e) a calculation's progress says calculate (" + std::to_string(s.stages.size()) + " record(s), first '" +
              (s.stages.empty() ? std::string() : s.stages[0]) + "')");
  }

  // (f) an old parameter file renamed for its project's conversion (as tests/convert_params (a))
  {
    const fs::path dir = scratch / "params";
    fs::create_directories(dir);
    fs::copy_file(source / "tests/convert/fixtures/tests/upgrade/T2/T2.azr", dir / "old.azr");
    fs::copy_file(source / "tests/upgrade/golden/T2/fit/param.sav", dir / "old.sav");
    std::vector<std::pair<std::string, std::string>> renamed;
    std::string why;
    const bool done = front::ConvertParameterFile((dir / "old.sav").string(), (dir / "old.azr").string(),
                                                  (dir / "new.sav").string(), renamed, why);
    // every line kept (the values with them), only names changed
    auto lines = [](const fs::path &f) {
      std::ifstream in(f);
      std::string l;
      int n = 0;
      while (std::getline(in, l)) n++;
      return n;
    };
    const bool levelsKept = lines(dir / "old.sav") == lines(dir / "new.sav");
    Check(done && !renamed.empty() && levelsKept && fs::exists(dir / "new.sav"),
          "(f) an old param.sav renamed: " + std::to_string(renamed.size()) + " name(s) " + why);
    const bool again = front::ConvertParameterFile((dir / "old.sav").string(), (dir / "old.azr").string(),
                                                   (dir / "new.sav").string(), renamed, why);
    Check(!again && why.find("not overwritten") != std::string::npos, "(f) an existing file is not overwritten: " + why);
  }

  // (g) a level whose widths no reduced width gives (W_WIDTHS_OUT_OF_REACH): tests/ec_e1m1_phase/models/p_1.azr with
  //     its p + 16O ANC raised from 20 to 84 -- the run's result names the level, Validate finds it with J^pi and E_x
  {
    const fs::path dir = scratch / "reach";
    fs::create_directories(dir / "output");
    fs::create_directories(dir / "checks");
    fs::copy(source / "tests/ec_e1m1_phase/models/data", dir / "data", fs::copy_options::recursive);
    std::ifstream in(source / "tests/ec_e1m1_phase/models/p_1.azr");
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const std::string row = "0.5 -1 0.4996 1 1 1 1 2 1 1 1 20.0 ";
    const std::size_t at = text.find(row);
    if (at != std::string::npos) text.replace(at + row.size() - 5, 4, "84.0");
    Write(dir / "anc84.azr", text);
    front::RunRequest r;
    r.command = "calculate";
    r.project = (dir / "anc84.azr").string();
    r.threads = 2;
    Stages s;
    const front::RunResult result = front::Run(r, s, nullptr);
    const bool named = result.levelWarnings.size() == 1 && result.levelWarnings[0].code == "W_WIDTHS_OUT_OF_REACH" &&
                       result.levelWarnings[0].J == 0.5 && result.levelWarnings[0].parity == -1 &&
                       result.levelWarnings[0].energy == 0.4996 &&
                       result.levelWarnings[0].channel.find("p+16O") != std::string::npos;
    Check(at != std::string::npos && result.exitCode == 0 && named,
          "(g) the run names the 1/2- level at 0.4996 MeV (" + std::to_string(result.levelWarnings.size()) + " level(s))");
    front::Project project;
    std::string why;
    front::Project::Open((dir / "anc84.azr").string(), project, why);
    const front::Validation v = project.Validate();
    int found = 0;
    for (const front::Diagnostic &d : v.diagnostics)
      if (d.code == "W_WIDTHS_OUT_OF_REACH" && d.found.rfind("1/2- 0.4996", 0) == 0 && d.line > 0) found++;
    Check(v.ok && found == 1, "(g) Validate: one W_WIDTHS_OUT_OF_REACH with J^pi, E_x and a line");
  }

  // (h) a fit's THM coherent backgrounds into the project (PlaceCoherentValues): tests/18O_p_a_thm with its two data
  //     sets in experiment[E] and four free cbackground terms.  The values of a parameter file go into the
  //     experiment's cbackground= as pyazr's save_fit writes them (tests/pyazr/thm_coherent_background_test.py 4);
  //     before 2026-11-28 the window refused a project with free coherent backgrounds.
  {
    const fs::path dir = scratch / "cbkg";
    fs::create_directories(dir / "output");
    fs::create_directories(dir / "checks");
    fs::copy(source / "tests/18O_p_a_thm/data", dir / "data", fs::copy_options::recursive);
    std::ifstream in(source / "tests/18O_p_a_thm/18O_p_a_thm.azr");
    std::string text, line;
    while (std::getline(in, line)) {
      if (line.rfind("    thm ", 0) == 0) line = "    thm            E";
      text += line + "\n";
      if (line == "</config>")
        text += "<thm>\nexperiment[E] background=linear cbackground=1/2+:2:linear=0.3,-0.2,0.05,0.1\n</thm>\n";
    }
    Write(dir / "cbkg.azr", text);
    front::RunRequest r;
    r.command = "calculate";
    r.project = (dir / "cbkg.azr").string();
    r.threads = 2;
    Stages s;
    const front::RunResult calculated = front::Run(r, s, nullptr);
    // param.par of the calculation with the four coherent-background values replaced
    std::ifstream par(dir / "output/param.par");
    std::string sav;
    const double values[4] = {0.31, -0.19, 0.04, 0.12};
    int k = 0;
    while (std::getline(par, line)) {
      std::istringstream fields(line);
      std::string name, value, error;
      fields >> name >> value >> error;
      if (name.find("cbkg") != std::string::npos && k < 4) {
        std::ostringstream row;
        row << name << " " << values[k++] << " " << error;
        line = row.str();
      }
      sav += line + "\n";
    }
    Write(dir / "fit.sav", sav);
    front::Project project;
    std::string why, summary;
    front::Project::Open((dir / "cbkg.azr").string(), project, why);
    const bool written = front::WriteFittedValues(project, (dir / "fit.sav").string(), summary, why);
    const bool carried =
        project.Text().find("cbackground=1/2+:2:1/2,0,1/2,1:linear=0.31,-0.19,0.04,0.12") != std::string::npos;
    Check(calculated.exitCode == 0 && k == 4 && written && carried,
          "(h) the coherent backgrounds of a parameter file into experiment[E]'s cbackground= (" + summary + why + ")");
  }

  // (i) With the option transform off <levels> hold the formal energies and amplitudes: the values written are the
  // parameters themselves, not the physical widths (which would be read back as amplitudes).  The model's levels are
  // all fixed, so the rows must come back as they are.
  {
    const fs::path dir = scratch / "no_transform";
    fs::create_directories(dir / "output");
    fs::create_directories(dir / "checks");
    fs::create_directories(dir / "data");
    // the model has extrapolations only: three elastic points make it a project of data
    Write(dir / "data/el.dat", "5.0e-06 0 10.0 1.0\n2.0e-05 0 10.0 1.0\n3.0e-05 0 10.0 1.0\n");
    std::ifstream in(source / "tests/no_shift/models/f_shift0.azr");
    std::string text, line;
    while (std::getline(in, line)) {
      text += line + "\n";
      if (line == "<data>")
        text += "dataset points\n    reaction       238U(n,n)238U\n    quantity       sigma\n    unit           b\n"
                "    file           data/el.dat\n    columns        E_lab[MeV] _ value error\n"
                "    norm           1 fixed\n";
    }
    Write(dir / "f.azr", text);
    Write(dir / "fit.sav", "");
    const auto widths = [](const std::string &text) {
      std::vector<double> out;
      std::istringstream lines(text);
      std::string line;
      bool inside = false;
      while (std::getline(lines, line)) {
        if (line == "<levels>" || line == "</levels>") {
          inside = line == "<levels>";
          continue;
        }
        if (!inside) continue;
        std::istringstream fields(line);
        std::string field;
        for (int column = 1; column <= 12 && (fields >> field); column++)
          if (column == 3 || column == 12) out.push_back(std::stod(field));
      }
      return out;
    };
    front::Project project;
    std::string why, summary;
    front::Project::Open((dir / "f.azr").string(), project, why);
    const std::vector<double> before = widths(project.Text());
    const bool written = front::WriteFittedValues(project, (dir / "fit.sav").string(), summary, why);
    const std::vector<double> after = widths(project.Text());
    bool same = written && before.size() == 16 && after.size() == before.size();
    for (std::size_t i = 0; same && i < before.size(); i++)
      same = std::abs(after[i] - before[i]) <= 1e-9 * std::abs(before[i]);
    Check(same, "(i) transform=0: the rows keep the formal energies and amplitudes (" + summary + why + ")");
  }

  std::cout << (failures ? "FAILED: " : "ok: ") << failures << " failure(s)" << std::endl;
  return failures ? 1 : 0;
}
