#ifndef AZURE2_EXPERIMENT_EXTERNALRENTRY_H
#define AZURE2_EXPERIMENT_EXTERNALRENTRY_H

#include <string>
#include <vector>

#include "azure2/experiment/ChannelRadii.h"

namespace azure2 {
namespace experiment {

/*!
 * One `external_r` record of <externalR> (ExternalR.cpp): the external R-function of the channels (l, and where given
 * s and J) of one particle pair, R_ext(E) of physics/ExternalR.h.  The channels are selected as a channel_radius
 * record selects them (`channel`, whose radius fields are unused); E is the record's energy, in `unit` (MeV per unit
 * in `unit_MeV`) and in the lab frame of the pair's light particle (`lab`) or its c.m. frame.
 */
struct ExternalREntry {
  ChannelRadiusEntry channel;  ///< the selection (pair, l, s, J), the record's name and line
  bool lab = true;             ///< E is the light particle's lab energy (non-relativistic), else the c.m. energy
  double unit_MeV = 1e-6;      ///< MeV per unit of E (eV: 1e-6)
  double e_down = 0.0, e_up = 0.0, r_con = 0.0, r_lin = 0.0, r_q = 0.0, s_con = 0.0, s_lin = 0.0;
};

/// The entry of channel (l, 2s) of a group 2J of pair `key`: the most specific that matches (ChannelRadiusFor), or
/// nullptr; `ambiguous` as there.
const ExternalREntry *ExternalRFor(const std::vector<ExternalREntry> &entries, int key, int l, int twoS, int twoJ,
                                   bool *ambiguous);

}  // namespace experiment
}  // namespace azure2

#endif
