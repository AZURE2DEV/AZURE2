#ifndef AZURE2_WORKINGDATA_H
#define AZURE2_WORKINGDATA_H

#include <memory>

#include "Results.h"

class WorkingCopy;

/*!
 * A working copy of the data set, as the pools of AZURECalc and AZURECalcMCMC hand them to an evaluation, with the
 * buffer that evaluation writes (Results.h, docs/upgrade/data_model.md S3).  The two travel together, so a copy never
 * writes into another owner's values.  The buffer starts empty and is sized by the copy's first hand-over
 * (WorkingCopy::BeginEvaluation).  Goes with the pools (Phase 6).
 */
struct WorkingData {
  std::unique_ptr<WorkingCopy> data;
  azure2::Results results;
};

/// Is `copy`, a working copy of `source` given back to a pool, too large to keep idle?  Its shared meshes hold more
/// than kOversizedSlotFactor times the slots of `source` (and of kOversizedSlotFloor): what a fit's wild trial point
/// leaves behind (an energy shift planned just under the node budget: 2e5 slots of about 1.2 kB against 945 on
/// tests/thin_layer_limit, 6.1 GB against 0.18 GB in a reported fit with four threads).  Such a copy is freed instead
/// of being given back (AZURECalc::ReturnPooledData, AZURECalcMCMC::ReturnPooledData); a copy made afresh gives the
/// same numbers bit for bit (FitterStates, tests/upgrade/history_test.cpp, tests/reference/refused_trial_point_test).
bool OversizedWorkingCopy(const WorkingCopy &copy, const WorkingCopy &source);
constexpr int kOversizedSlotFactor = 4;
constexpr int kOversizedSlotFloor = 25000;

#endif
