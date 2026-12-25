// A run request turned into the run's Config (include/RunPreparation.h).
#include "RunPreparation.h"

#include "Config.h"
#include "NucleusModes.h"
#include "ProjectSetup.h"
#include "RunDiagnostics.h"
#include "azure2/experiment/ProjectReader.h"
#include "azure2/io/LevelRows.h"

#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <utility>
#include <vector>

namespace {

/*!
 * Whether the run has external capture: a level with an external-capture multipolarity feeds the exit of one of
 * `exits` (the active data sets', or the rate's), or one of them is the total capture (-1).  Sets
 * Config::USE_EXTERNAL_CAPTURE (cleared again, with a warning, under Reich-Moore); false when the <levels> cannot be
 * read (said on the output).
 */
bool checkExternalCapture(Config &configure, const std::vector<std::pair<int, int>> &segPairs) {
  std::istringstream in = SectionText(configure, "levels");
  if (!in) {
    configure.outStream << "Cannot read nuclear information. Check configuration file." << std::endl;
    return false;
  }
  std::string line = "";
  while (line != "<levels>" && !in.eof()) getline(in, line);
  if (line != "<levels>") {
    configure.outStream << "Cannot read nuclear information. Check configuration file." << std::endl;
    return false;
  }
  line = "";
  while (line != "</levels>" && !in.eof() &&
         !(configure.paramMask & Config::USE_EXTERNAL_CAPTURE)) {
    getline(in, line);
    bool empty = true;
    for (unsigned int i = 0; i < line.size(); ++i)
      if (line[i] != ' ' && line[i] != '\t') {
        empty = false;
        break;
      }
    if (empty == true) continue;
    if (line != "</levels>" && !in.eof()) {
      std::istringstream stm;
      stm.str(line);
      azure2::io::LevelRow tempNucLine(stm);
      if ((stm.rdstate() & (std::stringstream::failbit | std::stringstream::badbit))) {
        configure.outStream << "Problem reading nuclear information. Check configuration file.  The line:\n  "
                            << line << std::endl;
        return false;
      }
      if (tempNucLine.ecMultMask() != 0) {
        for (std::size_t i = 0; i < segPairs.size(); i++) {
          if (tempNucLine.ir() == segPairs[i].second || segPairs[i].second == -1) {
            configure.paramMask |= Config::USE_EXTERNAL_CAPTURE;
            break;
          }
        }
      }
    }
  }
  in.clear();
  // External capture is one calculation for the run: it is dropped with use_rmc and refused with use_shift=0 below,
  // which nucleus_mode records that change a nucleus's mode would make a rule per nucleus (not built: refused).
  if ((configure.paramMask & Config::USE_EXTERNAL_CAPTURE) && NucleusModeRecordsChangeMode(configure))
    return RefuseWithMixedNucleusModes(configure, "external capture (an external-capture flag of a level)") == 0;
  if ((configure.paramMask & Config::USE_EXTERNAL_CAPTURE) && (configure.paramMask & Config::USE_RMC_FORMALISM)) {
    configure.outStream << "WARNING: External capture is not compatible with Reich-Moore.  Ignoring external capture." << std::endl;
    configure.paramMask &= ~Config::USE_EXTERNAL_CAPTURE;
  }
  if ((configure.paramMask & Config::USE_EXTERNAL_CAPTURE) && !configure.useShift) {
    // the final states' normalizations and the exterior keep the bound-state shift functions (S - B = 0 is a
    // convention of the level matrix, which external capture's final states are not part of)
    configure.outStream << "ERROR: use_shift=0 (S - B = 0) is not implemented with external capture; set the "
                        << "external-capture flags of the levels to 0 or keep the shift function (use_shift=1)."
                        << std::endl;
    return false;
  }
  if ((configure.paramMask & Config::USE_EXTERNAL_CAPTURE) && configure.project && !configure.project->built.boundaryConditions.empty()) {
    // the final states' normalizations take the lowest level of a group at the boundary, B_c = S_c(E_1)
    configure.outStream << "ERROR: <boundaryConditions>: a fixed boundary value is not implemented with external "
                        << "capture; set the external-capture flags of the levels to 0 or remove the records."
                        << std::endl;
    return false;
  }
  return true;
}

/// The calculation of `command`: the bits of the Config that select it.
void SelectCalculation(RunCommand command, Config &configure) {
  switch (command) {
    case RunCommand::kCalculate:
      break;
    case RunCommand::kFit:
      configure.paramMask |= Config::PERFORM_FIT;
      break;
    case RunCommand::kExtrapolate:
      configure.paramMask &= ~Config::CALCULATE_WITH_DATA;
      break;
    case RunCommand::kMinos:
      configure.paramMask |= Config::PERFORM_FIT;
      configure.paramMask |= Config::PERFORM_ERROR_ANALYSIS;
      break;
    case RunCommand::kRate:
      configure.paramMask &= ~Config::CALCULATE_WITH_DATA;
      configure.paramMask |= Config::CALCULATE_REACTION_RATE;
      break;
    case RunCommand::kMcmc:
      configure.paramMask |= Config::PERFORM_MCMC;
      break;
  }
}

/// Whether the run has external capture (Config::USE_EXTERNAL_CAPTURE set from the project and the rate's pairs);
/// stops the run when the <levels> cannot be read.
bool RunHasCapture(Config &configure, const RunRequest &request) {
  std::vector<std::pair<int, int>> exits;
  if (request.command == RunCommand::kRate)
    exits.push_back({request.rateEntrance, request.rateExit});
  else  // the active data sets (or extrapolations, for a run without data) from their specs (ProjectSetup.h)
    exits = ProjectReactionPairs(configure, (configure.paramMask & Config::CALCULATE_WITH_DATA) != 0);
  if (!checkExternalCapture(configure, exits)) ExitRun(configure, 1);
  // the rate reads no amplitude file
  return (configure.paramMask & Config::USE_EXTERNAL_CAPTURE) && request.command != RunCommand::kRate;
}

/// The answers into the Config (the calculation's bits are set already).
void ApplyAnswers(const RunRequest &request, Config &configure) {
  if (request.covarianceBand) configure.paramMask |= Config::CALCULATE_COVARIANCE_BAND;
  if (request.scaleCovariance) configure.paramMask |= Config::SCALE_COVARIANCE_BY_CHI2;
  if (request.command == RunCommand::kMinos) configure.chiVariance = request.deltaChi2;
  if (!request.parameterFile.empty()) {
    configure.paramMask |= Config::USE_PREVIOUS_PARAMETERS;
    configure.paramfile = request.parameterFile;
  }
  if (!request.captureFile.empty()) {
    configure.paramMask |= Config::USE_PREVIOUS_INTEGRALS;
    configure.integralsfile = request.captureFile;
  }
  if (request.command == RunCommand::kRate) {
    RateParams &rate = configure.rateParams;
    rate.entrancePair = request.rateEntrance;
    rate.exitPair = request.rateExit;
    rate.useFile = request.temperaturesFromFile;
    rate.minTemp = rate.maxTemp = rate.tempStep = -1.;  // the grid's "not given"
    if (rate.useFile) {
      rate.temperatureFile = request.temperatureFile;
    } else {
      rate.minTemp = request.temperatureMin;
      rate.maxTemp = request.temperatureMax;
      rate.tempStep = request.temperatureStep;
    }
  }
}

}  // namespace

std::istringstream SectionText(const Config &configure, const std::string &name) {
  std::istringstream in;
  if (std::unique_ptr<std::istream> section = configure.SectionStream(name)) {
    std::ostringstream text;
    text << section->rdbuf();
    in.str(text.str());
  } else {
    in.setstate(std::ios::failbit);
  }
  return in;
}

std::string RequestFileRefusal(const Config &configure, const RunRequest &request) {
  for (const RunQuestion &q : RunQuestions()) {
    if (q.kind != AnswerKind::kFile || (request.*q.text).empty()) continue;
    const std::string &name = request.*q.text;
    if (std::ifstream(configure.OpenPath(name).c_str())) continue;
    return CommandRefusal(std::string(q.option) + "=" + name + ": cannot read " + configure.OpenPath(name) +
                              " (a file an option names is relative to the directory of the project file).",
                          request.command,
                          std::string("Name a file that exists there, or leave ") + q.option + " out.");
  }
  return "";
}

void PrepareRun(Config &configure, RunRequest &request) {
  SelectCalculation(request.command, configure);
  // The project decides, once the rate's pairs are known, whether the run has external capture; an amplitude file
  // given to a run without it is not used.
  if (!RunHasCapture(configure, request) && !request.captureFile.empty()) {
    configure.outStream << "Notice: --capture-amplitudes=" << request.captureFile
                        << " is not used: this run has no external capture." << std::endl;
    request.captureFile.clear();
  }
  ApplyAnswers(request, configure);
}
