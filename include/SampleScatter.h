#ifndef AZURE2_SAMPLE_SCATTER_H
#define AZURE2_SAMPLE_SCATTER_H

// The engine's side of a yield's single- and multiple-scattering terms (experiment/SampleScattering.h, SAMMY manual
// III.D): the table of model cross sections at the scattered energies E' <= E, built from the levels of the
// evaluation, and where an evaluation finds it.
//
// A table spans the segment's energies (its points and their sub-points) down to alpha E (one scattering) or alpha^3 E
// (two or more; y = 0 below, the truncation SAMMY makes at the bottom of its auxiliary grid, Emins of
// src/dat/mdat1.f90), alpha = ((A - 1)/(A + 1))^2.  Its nodes: a geometric lattice (relative step 2e-3), every level
// energy of the entrance nucleus with nodes at relative offsets 1e-9 .. 1e-3 around it, then bisection wherever a
// node's value departs from the line through its neighbours by more than kScatterTableTolerance of the value (floor
// 1e-4 of the largest value), for sigma_c, sigma_t, sigma_el = 4 pi B_0 and 4 pi B_1.  Each node is one solve at that
// energy of free-standing units (the segment's reaction terms, its total term, elastic Legendre coefficients of the
// entrance pair).  With free-gas Doppler on the sample, every quantity is broadened on the nodes (the engine's
// kernel, experiment::BroadeningWeights) before the corrections, as SAMMY orders them.  Then the nodes the others
// interpolate within the same tolerance are dropped, and the Legendre orders above the highest nonzero one.  Between
// nodes every quantity is linear in E.
//
// Built once per evaluation at the end of the point pass (WorkingCopy::CalculatePointsInParallel) into
// Results::scatter; a model evaluation reads it if it was made for the same parameters (its stamp) and covers the
// point's rows, and otherwise builds its own (the point-by-point path: correct, slow).

#include <memory>
#include <string>
#include <vector>

#include "azure2/experiment/SampleScattering.h"

class CompoundSystem;
class Config;
class LevelState;
class Segment;
class WorkingCopy;

namespace azure2 {

struct Results;

/// Relative tolerance of the table's second differences (see above).
constexpr double kScatterTableTolerance = 2e-5;

struct ScatterTable {
  experiment::scattering::Table table;
  double rowLo = 0.0, rowHi = 0.0;  ///< the c.m. energies of the rows it serves
  std::vector<double> stamp;        ///< the parameters it was built for (ScatterStamp)
  std::string failure;              ///< why it could not be built; empty when it was
};

/// Whether the segment is a yield with scattering terms.
bool Scatters(const Segment &segment);
/// What a segment's table depends on: the level energies and amplitudes, the sample thickness, the Doppler values.
std::vector<double> ScatterStamp(const WorkingCopy &data, const Segment &segment, const CompoundSystem *compound,
                                 const LevelState &state);
/// The table of `segment` for the parameters of `state` and `data`.  `parallel`: over the nodes, with a team of its own.
std::shared_ptr<const ScatterTable> BuildScatterTable(WorkingCopy &data, const Segment &segment, const CompoundSystem *compound,
                                                      const LevelState &state, const Config &configure, bool parallel);
/// The tables of the segments of a point pass that scatter, into results.scatter (WorkingCopy::CalculatePointsInParallel).
void BuildScatterTables(WorkingCopy &data, const std::vector<const Segment *> &segments, const CompoundSystem *compound,
                        const LevelState &state, const Config &configure, Results &results, bool parallel);
/// The table a model evaluation of `segment` uses for rows in [lo, hi]: results.scatter's if its stamp is this
/// evaluation's and it covers them, else a new one.
std::shared_ptr<const ScatterTable> ScatterTableFor(WorkingCopy &data, const Segment &segment, const CompoundSystem *compound,
                                                    const LevelState &state, const Config &configure,
                                                    const Results &results, double lo, double hi);

}  // namespace azure2

#endif
