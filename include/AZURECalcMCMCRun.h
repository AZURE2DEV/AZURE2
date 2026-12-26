#ifndef AZURECALCMCMCRUN_H
#define AZURECALCMCMCRUN_H

// The state of one run of the sampler and the one reader of a number in its files: a private header of
// src/AZURECalcMCMCRun.cpp (which makes the Run and drives the chain) and src/AZURECalcMCMCChain.cpp (which
// writes each step from it).  It was in AZURECalcMCMC.cpp while these were one file.

#include <fstream>
#include <limits>
#include <string>
#include <vector>
#include "AZURECalcMCMC.h"

// The state of one run of RunMCMCSampling, owned by that call and reached by the callbacks it hands the ensemble
// sampler (lambdas capturing it): the sample file, the step numbering and the best walker of the last step.
struct AZURECalcMCMC::Run {
  std::ofstream *sampleFile = nullptr;
  int nwalkers = 0;
  int currentStep = 0;  // absolute: steps of earlier runs of a resumed chain included
  int stepOffset = 0;   // the step this run started from, so a resumed run keeps numbering the chain
  bool useRWA = true;
  // walkers.mcmc, rewritten after every step ("" for none): what a killed run leaves is then the chain's last step
  std::string walkerFile;
  // Best walker of the most recent completed step, for the progress callback and the snapshot files
  double lastLikelihood = 0.0;
  double lastPrior = 0.0;
  double lastLogprob = -std::numeric_limits<double>::infinity();
  std::vector<double> lastParams;
};

// Custom robust string-to-double parser for scientific notation (src/AZURECalcMCMCChain.cpp)
double robust_stod(const std::string &str);

// What an existing samples.mcmc holds (src/AZURECalcMCMCChain.cpp).  A run that was killed can leave the file ending
// inside a step, or inside a row: only whole steps count, and `keepBytes` is where the last of them ends.
struct ChainFileEnd {
  bool header = false;                 // the file starts with this engine's header line
  long long steps = 0;                 // whole steps after the header (nwalkers rows each)
  long long keepBytes = 0;             // the file's length up to the end of its last whole step (of the header: none)
  long long fileBytes = 0;             // the file's length
  std::vector<std::string> lastStep;   // the rows of the last whole step
};
ChainFileEnd ReadChainFileEnd(const std::string &path, int nwalkers);
// The walkers' positions of `rows` (the rows of step `step`, walkers 0..n-1 in order, `ndim` parameters each); false
// when the rows are not that.
bool ChainStepPositions(const std::vector<std::string> &rows, int ndim, long long step,
                        std::vector<std::vector<double>> &positions);
// The walkers' positions into `filename`, through a temporary file renamed over it: a reader, or a kill during the
// write, finds the earlier file or the new one, whole.
bool SaveWalkerState(const std::string &filename, const std::vector<std::vector<double>> &positions);

#endif
