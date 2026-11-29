#ifndef PROGRAMOBSERVER_H
#define PROGRAMOBSERVER_H

// What a front end that runs the program in its own process hands to the run (docs/upgrade/qt_gui.md section 3): the
// stop request it may set from another thread, and the sinks of the fit's progress and of the final chi^2.  Owned by
// the caller, outliving the run; the run holds a pointer (Config::observer, null for the command line, which prints
// these on standard output only).  Every member may be empty.  The sinks are called from the run's threads (the
// progress from several at once): each must be thread-safe and must not call back into the run.

#include <atomic>
#include <functional>
#include <string>

#include "FitControl.h"

/// A level the run warns about by name (W_WIDTHS_OUT_OF_REACH: widths no reduced width gives), as its end summary says.
struct LevelWarning {
  std::string code;     ///< the diagnostic code
  double J = 0;         ///< the level's spin
  int parity = 0;       ///< +1 or -1
  double energy = 0;    ///< E_x (MeV) as the project gives it
  std::string channel;  ///< the channel of the largest term, in words ("" when none)
  std::string message;  ///< the summary's line
};

struct ProgramObserver {
  /// Set by the caller to stop the run: a fit ends at its best point and the run writes its outputs there; the
  /// set-up's channel rows and external-capture integrals end early and the run is aborted.  A calculation without a
  /// fit runs to its end once its set-up is done.
  const std::atomic<bool> *stop = nullptr;
  /// Every progress record of the run's objective and fitter (the records the console's "Iteration:" lines print).
  std::function<void(const FitProgress &)> progress;
  /// The final evaluation's chi^2 of one data set: its segment number (the "Segment #" of the console and the first
  /// column of chiSquared.out), its chi^2 and its number of points.
  std::function<void(int segment, double chiSquared, int points)> dataSetChiSquared;
  /// The final evaluation's total chi^2 (data and priors).
  std::function<void(double chiSquared)> totalChiSquared;
  /// After each step of the sampler (command mcmc): the step (from 1), the steps asked, the walkers' mean
  /// log-posterior, log-likelihood and log-prior after it (the numbers of the console's progress line).
  std::function<void(int step, int total, double logPosterior, double logLikelihood, double logPrior)> samplerStep;
  /// Each level of the run's end summary of named level warnings (LevelInputMessages.h, SummarizeOutOfReach).
  std::function<void(const LevelWarning &)> levelWarning;
};

#endif
