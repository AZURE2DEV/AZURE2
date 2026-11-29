// The set-up's check of widths no reduced width reproduces, for --validate (LevelsOutOfReach.h).
#include "LevelsOutOfReach.h"

#include <cmath>
#include <cstdlib>
#include <optional>
#include <sstream>

#include "CompoundSystem.h"
#include "CompoundSystemSetUp.h"
#include "Config.h"
#include "LevelInputMessages.h"
#include "azure2/experiment/ProjectReader.h"
#include "azure2/io/Document.h"
#include "azure2/io/LevelRows.h"

std::vector<azure2::experiment::Diagnostic> LevelsOutOfReach(const azure2::experiment::Format3Project &project,
                                                             const std::string &bytes, const std::string &file,
                                                             const std::string &projectDir) {
  std::vector<azure2::experiment::Diagnostic> out;
  if (!project.Ok() || !project.levelSection || project.levelSection->rows.empty()) return out;
  std::ostringstream quiet;  // the set-up's own lines are a run's, not the validation's
  Config configure(quiet);
  configure.configfile = file;
  configure.baseDirectory = projectDir;
  CompoundSetUp setUp;
  try {
    if (configure.ReadConfigBytes(bytes) != 0) return out;
    // The exact Coulomb functions: a validation neither loads nor reports the run's table (its values agree with the
    // exact ones to the table's accuracy, far below what moves the sign of a denominator).
    configure.useCoulombTable = false;
    setUp = SetUpCompoundSystem(configure, [](const CompoundSystem &, const LevelInputs &) {
      return std::optional<CompoundSetUpRequests>(CompoundSetUpRequests());
    });
  } catch (const std::exception &) {
    return out;  // a run refuses this project in its own words
  }
  if (setUp.refusal != CompoundSetUp::Refusal::kNone) return out;
  // The line of each <levels> row: the rows are the section's non-blank lines in order (io::ReadLevelSection).
  const azure2::io::Document doc = azure2::io::Document::Parse(bytes);
  std::vector<int> rowLine;
  if (const auto *section = doc.Find("levels")) {
    std::istringstream text(bytes);
    std::string line;
    for (int n = 1; std::getline(text, line); n++) {
      if (n <= (int)section->open + 1) continue;
      if (line.find("</levels>") != std::string::npos) break;
      if (line.find_first_not_of(" \t\r") != std::string::npos) rowLine.push_back(n);
    }
  }
  const std::vector<azure2::io::LevelRow> &rows = project.levelSection->rows;
  for (const LevelInputs::OutOfReach &level : setUp.inputs.OutOfReachLevels()) {
    azure2::experiment::Diagnostic d = OutOfReachDiagnostic(level);
    d.file = file;
    // the level as found: J^pi and E_x as the file gives it, which a front end matches to its row
    // E_x with the fewest digits that read back to the file's double
    std::string energy;
    for (int digits = 6; digits <= 17; digits++) {
      std::ostringstream e;
      e.precision(digits);
      e << level.energy;
      energy = e.str();
      if (std::strtod(energy.c_str(), nullptr) == level.energy) break;
    }
    std::ostringstream found;
    const int twoJ = (int)std::lround(2.0 * level.J);
    found << (twoJ % 2 ? std::to_string(twoJ) + "/2" : std::to_string(twoJ / 2)) << (level.parity < 0 ? "-" : "+") << " "
          << energy;
    d.hasFound = true;
    d.found = found.str();
    for (std::size_t r = 0; r < rows.size() && r < rowLine.size(); r++)
      if (rows[r].levelJ() == level.J && rows[r].levelPi() == level.parity && rows[r].levelE() == level.energy) {
        d.line = rowLine[r];
        break;
      }
    out.push_back(d);
  }
  return out;
}
