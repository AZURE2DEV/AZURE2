#ifndef ACHANNEL_H
#define ACHANNEL_H

#include <vector>

#include "azure2/experiment/ChannelRadii.h"
#include "azure2/physics/ExternalR.h"

namespace azure2 {
namespace io {
class LevelRow;
}
}  // namespace azure2

/// An AZURE channel object.

/*!
 * An R-Matrix channel for a given \f$J^\pi\f$ group represents a specfic combination of \f$ \alpha,s,l \f$ couplings.
 *
 * A channel is one way of reaching the group's \f$J^\pi\f$: a particle pair,
 * an orbital angular momentum and a channel spin. Every level in the group
 * carries a reduced width for every channel in it -- which is why the channel
 * set belongs to the group and not to the individual level.
 */

class AChannel {
 public:
  /// Build from a channel line of the nuclear input file; \p pairNum is the pair it decays to.
  AChannel(const azure2::io::LevelRow &, int);
  /// Build directly from couplings: l, s, pair number, radiation type.
  AChannel(int, double, int, char);
  /// 1-based index of this channel's particle pair, as CompoundSystem::GetPair takes it.
  int GetPairNum() const;
  /// Orbital angular momentum of the channel.
  int GetL() const;
  /// Channel spin, the coupling of the two particles' intrinsic spins.
  double GetS() const;
  /// Boundary condition \f$B_c\f$, fixed at the energy of the group's lowest level by the compound system's last
  /// part (CompoundSystem::CalcBoundaryConditions); std::logic_error before it set it.
  double GetBoundaryCondition() const;
  /// Radiation type: 'P' particle, 'E'/'M' electric/magnetic multipole, 'F'/'G' beta decay, 'X' fission (pair type 30).
  char GetRadType() const;
  void SetBoundaryCondition(double);
  /// Set the channel's radius a_c (fm) and, from it and the pair's reduced mass (u), its Wigner limit.
  /// Deferred until the PPair is known; a zero radius leaves the limit zero.
  void SetRadius(double channelRadius, double reducedMass);
  /// The channel radius a_c (fm) at which every quantity of this channel is taken: penetrability, shift function
  /// and its derivatives, hard-sphere phase (unless a phase radius is set), boundary condition, Wigner limit, the
  /// bound-state integrals.  Set at set-up (CompoundSystem's build); std::logic_error before it.
  double GetRadius() const;
  /// A radius of the hard-sphere phase alone (fm), when it differs from a_c: ENDF's APE != APT (the "effective"
  /// radius of SAMMY); the penetrability, shift and everything else stay at a_c (`phase_radius` of channel_radius).
  void SetPhaseRadius(double phaseRadius) { phase_radius_ = phaseRadius; }
  /// A phase radius that depends on the channel's c.m. energy (`phase_radius_table` of channel_radius; ENDF's
  /// AP(E) of NRO=1): pairs (energy in MeV, radius in fm), experiment::PhaseRadiusAt.  Empty: none.
  void SetPhaseRadiusTable(const std::vector<double> &table) { phase_radius_table_ = table; }
  /// The radius of the hard-sphere phase: the phase radius if one is set, else a_c.
  double GetPhaseRadius() const { return phase_radius_ > 0.0 ? phase_radius_ : GetRadius(); }
  /// The radius of the hard-sphere phase at the channel's c.m. energy (MeV): the table's where the channel has one.
  double GetPhaseRadius(double energy) const {
    if (phase_radius_table_.empty()) return GetPhaseRadius();
    return azure2::experiment::PhaseRadiusAt(phase_radius_table_, energy);
  }
  /// Whether the hard-sphere phase is taken at a radius of its own.
  bool HasPhaseRadius() const {
    return (phase_radius_ > 0.0 && phase_radius_ != radius_) || !phase_radius_table_.empty();
  }
  /// Wigner limit on the *reduced width* \f$\gamma^2\f$ in MeV, i.e.
  /// \f$3\hbar^2 / (2 m_{red} a^2)\f$ (Teichmann-Wigner, with the 3/2 factor)
  /// -- not a bound on the partial width.
  /// Zero until SetRadius has been called.
  double GetWignerLimit() const;
  /// The channel's external R-function (an `external_r` record; physics/ExternalR.h), added to R_cc at every
  /// energy by folding it into the channel's row (Site::CalcEDependentValues); nullptr when it has none.
  const azure2::physics::ExternalR *GetExternalR() const { return has_external_r_ ? &external_r_ : nullptr; }
  void SetExternalR(const azure2::physics::ExternalR &x) { external_r_ = x, has_external_r_ = true; }
  /// A boundary value B_c the project fixes for this channel (a `boundary_condition` record), which
  /// CompoundSystem::CalcBoundaryConditions then sets in place of S_c at the group's lowest level; nullptr when the
  /// channel has none.
  const double *FixedBoundary() const { return has_fixed_boundary_ ? &fixed_boundary_ : nullptr; }
  void SetFixedBoundary(double value) { fixed_boundary_ = value, has_fixed_boundary_ = true; }

 private:
  int l_;
  int pair_;
  double s_;
  char radtype_;
  double boundary_condition_;
  bool hasBoundaryCondition_ = false;  ///< set by SetBoundaryCondition; GetBoundaryCondition refuses before
  double wigner_limit_;
  double radius_ = 0.0;
  bool hasRadius_ = false;  ///< set by SetRadius; GetRadius refuses before
  double phase_radius_ = 0.0;  ///< 0: the hard-sphere phase at radius_
  std::vector<double> phase_radius_table_;  ///< (E, radius) pairs of an energy-dependent phase radius; empty: none
  azure2::physics::ExternalR external_r_;
  bool has_external_r_ = false;
  double fixed_boundary_ = 0.0;
  bool has_fixed_boundary_ = false;
};

#endif
