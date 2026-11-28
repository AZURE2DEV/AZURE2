// AZURECalc, the x errors: the frozen effective variances of the points refreshed on the caller's working copy, and
// the pooled copies made from it dropped (EffectiveVariance.h).  Not an evaluation: it runs between fit passes.
#include "AZURECalc.h"
#include "EffectiveVariance.h"
#include "WorkingCopy.h"

XVarianceRefresh AZURECalc::RefreshXVariances(const vector_r &p) {
  if (!HasXErrors(data_->Data())) return XVarianceRefresh();
  const XVarianceRefresh r = ::RefreshXVariances(*data_, compound_, state_, inputs_, configure_, p);
  states_.idleData.Clear();
  {
    std::lock_guard<std::mutex> lock(states_.outputMutex);
    states_.outputData.reset();
  }
  configure_.outStream << "x errors: effective variances of " << r.points << " point(s) in " << r.dataSets
                       << " data set(s) taken at the present parameters (largest x contribution sqrt(V_x)/dy = "
                       << r.largestContribution << ")." << std::endl;
  ReportXVarianceRefresh(r, configure_);
  return r;
}

void AZURECalc::EnsureXVariancesAt(const vector_r &p) {
  if (HasXErrors(data_->Data()) && !XVariancesAt(*data_, p)) RefreshXVariances(p);
}
