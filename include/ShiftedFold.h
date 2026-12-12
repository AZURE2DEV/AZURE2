#ifndef AZURE2_SHIFTEDFOLD_H
#define AZURE2_SHIFTEDFOLD_H

#include <functional>
#include <vector>

#include "MeshPlanner.h"
#include "Unit.h"

class CompoundSystem;
class LevelState;
class Config;
class Segment;
class TargetEffect;
class WorkingCopy;
struct SegmentState;
namespace azure2 {
struct Results;
}

/*!
 * Folded data with an energy shift, on the fixed nodes of the shared mesh (docs/upgrade/energy_grid.md section 2.5).
 *
 * A point of a data set with an energy shift nu (a constant a, b sqrt(E), a shift function, a follower of a shift
 * leader; Segment::TotalEnergyShift) is measured at the nominal lab energy E_lab and modelled at E_lab + s(nu; E_lab).
 * Its c.m. shift is Delta_i(nu) = E_cm,i(nu) - E_cm,i(0).  The shift is a calibration of the beam energy, so
 *
 *   THE RULE: the fold of a point with a shift is the fold of the same point without a shift at the beam energy
 *   E_lab + s, for every kernel that depends on the beam energy.
 *
 * With a fold, the nodes stay and the kernel moves to the true energy E_0 = E_lab + s:
 *
 *   m_i(nu) = sum_n w_n(E_0) sigma(E_n),   the kernel K_i(E; E_0) on the fixed nodes E_n,
 *
 * chi^2 is smooth in nu, and a change of nu recomputes no node.  For a kernel whose shape does not depend on E_0 (a
 * constant beam spread, a rectangular or triangular resolution) K_i(E; E_0) = K_i(E - Delta_i; E_lab), a rigid
 * translation.  The target kernel is not one: the layer's back edge E_out solves int_{E_out}^{E_0} dE/epsilon = N from
 * the true E_0, so the width of its depth window changes with the shift by (d ln epsilon/d ln E) x shift/E relative (a
 * thin layer); an infinitely thick target reaches from E_0 down to 1 keV; the straggling grows along that window.  Its
 * three inputs that depend on the beam energy are all taken at E_0 (MoveKernelsToShift): the stopping at the nodes is
 * each node's own epsilon(E_n), as for any unshifted reader of the node; the point's target thickness
 * (KernelPoint::targetThickness: a thin target's back edge, a thick target's 1 keV floor) is computed at E_0; and the
 * support the kernel integrates over is the one the set-up would lay out at E_0 (question 3).  Nor are the kernels whose
 * shape depends on the energy otherwise (TargetEffect::SupportFollowsEnergy; the owner's answer of 2026-11-18): a beam
 * spread sigma(E) given as a formula (its 5 sigma reach is that of E_0), a beam profile (an absolute profile clipped to
 * the point's reconstructed-energy window, which moves with the shift; its detailed-balance norm at E_0), a UDR kernel
 * (the delay table read, and a logarithmic channel formed, at E_0: PointFold.cpp reads it again for a shifted point),
 * a free-gas Doppler window (its width in energy grows as sqrt(E)).  Their support is the set-up's at E_0
 * (SupportAtEnergy, SupportChangeAt).  The five questions of the design, answered:
 *
 * 1. What the planner is given (PlannedShiftSupport).  The point's unshifted support [a_i, b_i] (the kernels'
 *    EffectSupport at the nominal point), moved by a centre c_i and widened by a reach R_i on each side, its low edge
 *    further by the growth G_i of the target's window: [a_i + c_i - R_i - G_i, b_i + c_i + R_i]; its low edge never
 *    goes below the integration floor (it is a hard edge there).
 *    The bound G_i.  At the shift Delta the support's low edge is a_i + Delta - dT(Delta), dT(Delta) =
 *    T_s(E + Delta) - T_s(E) the change of the target thickness the support spans (TargetEffect::SupportThickness:
 *    the layout density's, a layer's with its margin, a thick target's down to 1 keV; c.m.; SupportThicknessChange),
 *    0 for a kernel without a target and for an energy-independent stopping, bit for bit.  For Delta in
 *    [c_i - R_i, c_i + R_i] the low edge is >= a_i + c_i - R_i - max dT, so G_i bounds max dT over the reach: the
 *    largest of dT at c_i - R_i, c_i and c_i + R_i plus their spread (largest minus smallest).  dT is the integral of a
 *    smooth function of the energy over a reach of a fraction of a keV: monotone, its extreme is a sample; near the
 *    stopping's maximum, where it turns, its excess over the samples is at most (1/8)|T''| R_i^2, which the spread
 *    (|T''| R_i^2 / 2 there) covers.  With R_i = 0 (a fixed shift) G_i = dT(c_i): the planned support is the one the
 *    set-up lays out for the same point without a shift at E + c_i (to rounding).  The upper edge b_i + Delta does not
 *    depend on the stopping (the target kernel's forward reach is the beam spread's).  For a kernel whose support
 *    follows the energy (above) the support at Delta is the set-up's at E + Delta, [a_i + Delta - dL(Delta), b_i + Delta
 *    + dH(Delta)] (SupportChangeAt): dL takes the place of dT in G_i, and the high edge is widened by H_i, bound from
 *    dH by the same three samples and their spread (0 for every other kernel, bit for bit).  dL and dH are piecewise
 *    smooth (a profile clipped at the window is monotone in Delta on each side), so the samples bound them as dT.
 *    R_i = 3 sum_k |Delta_i(nu_0 + sigma_k e_k) - Delta_i(nu_0)| over the shift parameters k that a fit varies (the
 *    leader's for a shift-group follower, the owner's for a shift-function group), sigma_k the parameter's prior
 *    width; a varied parameter without a prior adds the support's own width b_i - a_i (ShiftReach).  R_i = 0 when no
 *    shift parameter of the point varies: a fixed shift moves the support once and adds no node.  The planner's nodes
 *    are functions of the anchors, the supports and the settings (MeshPlanner.h, "Determinism"): a wider support adds
 *    nodes and moves none of the narrower one's except where an interval's "kept" decision changes; the cost in nodes
 *    on the shift projects is measured in energy_grid.md section 2.5.  The reach comes from what the project says
 *    (the priors), no new field; a new kind of shift enters only through Delta_i.
 *
 * 2. When nu leaves the reach.  The centre is a function of nu alone, c_i = Delta_i(nu_0) + 2 R_i
 *    round((Delta_i(nu) - Delta_i(nu_0)) / (2 R_i)) (R_i = 0: c_i = Delta_i(nu)) (ShiftCentre), so the moved support
 *    always lies inside the planned one.  When some c_i changes, the hand-over plans the nucleus again with the copy's
 *    supports and re-places the sharing groups whose nodes changed, through the path of a moved narrow level
 *    (WorkingCopy::ReplaceSubPointGrids, decision D1): no second code path, a function of (theta, nu) only, so the
 *    same at any thread count; counted in run.log.  chi^2 steps by the quadrature difference there, as at a moved
 *    level.  Not a refusal: a fit that walks far is not an error.
 *
 * 3. Which sites a point reads at nu (ShiftedFoldNodes).  The point's slots are its planned range (fixed for the
 *    stage); per evaluation the fold reads the tightest range of them enclosing the moved support [a_i + Delta_i -
 *    dT_i, b_i + Delta_i + dH_i] (at least two nodes; dT_i = Unit::SupportLowChange, the support's growth at the true
 *    energy, dH_i = Unit::SupportHighChange, question 1) and the kernel integrates over the moved support alone (KernelNodes::supportLow, supportHigh,
 *    the clip of section 2.4).  The block is not rewritten.  What still depends on nu, and where it lives:
 *    - the kernels at the true energy (MoveKernelsToShift, called by the shift step Segment::UpdatePointEnergyWithShift
 *      for every point it moves): the point's target lab energy and thickness at E_0 (a fitted density or stopping
 *      scale recomputes the thickness at that energy), dT_i and dH_i.  The stopping at a node is the site's own,
 *      epsilon(E_n), the same for every reader of the node, shifted or not.  A support clipped at the integration
 *      floor at the set-up stays clipped (a thick target, where Delta - dT = 0 to rounding); a thin target reaching the
 *      floor would lose up to Delta - dT of its window there.
 *    - the Jacobian of a point given at a lab angle, which the point converts at its own shifted energy
 *      (Segment::ConvertRowToCM) and multiplies its lab fold by (Unit::LabFoldFactor).  Its c.m. angle at a node is
 *      not the point's: it is theta_cm(E_n; theta_lab), a function of the node's energy and the lab angle, held by the
 *      row set shared by every reader of that lab angle (RowSet.h, energy_grid.md section 4.3), so the shift does not
 *      move it.
 *    - nothing else: the node's energies, channel rows, Q coefficients (a function of the node energy), screening and
 *      external-capture amplitudes are the node's.  The kernel's own nu dependence (its centre E0 = the point's
 *      shifted c.m. energy; a beam-spread formula sigma(E) at the shifted depth energies) is in the kernel's input,
 *      as before.  The kernels know nothing of shifts: they get nodes, values, stopping, a support, a centre and a
 *      target thickness, all at the true energy; a kernel that read KernelPoint::nominalLabEnergy would break the
 *      rule (only the beam profile reads it, to move its stored, unshifted window by the point's shift; its
 *      detailed-balance norm is at the true energy since 2026-11-18, tests/shift_true_energy check 4).
 *
 * 4. Who writes a slot.  A shifted point's slot range is its planned range, fixed for the stage, so the block (the
 *    union of the planned ranges), the writer of each slot (WorkingCopy::WritesSlot: first reader in data order), the
 *    plan's tasks and the energy pass's task list do not depend on nu.  Every site of the block is computed at every
 *    evaluation: the margin's nodes are the price (the director's proposal).
 *
 * 5. The gradient.  The column of a shift parameter of a folded segment is the central difference of the fold on
 *    the fixed nodes (RefoldShiftedSegments): at nu +- h the points move (their centre, support, target thickness),
 *    and each point is folded again from the node values already computed at nu with the same fold (FoldValues: one
 *    implementation of each fold); no node is recomputed and no level matrix solved.  The column does not plan again,
 *    so its step keeps every moved support inside the planned nodes (InsideShiftStep: the step halved; failing that,
 *    the caller's path that plans for each side): a reach below the step, or a shift near the edge of its window, made
 *    ShiftedFoldNodes throw inside the parallel refold before.  Kinds of shift enter through
 *    Delta_i(nu) only.  The difference carries the kernel's own dependence on E_0 (its window's edges and 1/epsilon
 *    move with it), since the move recomputes the target at the true energy (MoveKernelsToShift).  An analytic dK/dE0 is not within reach of this branch: it would need every kernel's energy
 *    arithmetic (its centre in sigma(E0), the clip limits, the Gaussian, the depth window) on a dual type, the kernels'
 *    folds beyond their centre; open for every kernel.  A segment given at a lab angle is no exception: its node
 *    values and its row sets do not depend on the shift, only its points' own Jacobians.
 *
 * A support narrower than MeshZeroWidth() (a layer losing less than 1 eV) gets a single node from the planner, its
 * upper edge, and the fold of a single node is the kernels' thin limit (Kernel::thinLimit).  The same holds for a
 * shifted point whose planned support [a_i + c_i - R_i, b_i + c_i + R_i] is narrower than MeshZeroWidth(): a fixed
 * shift (R_i = 0, the node at the moved support's upper edge b_i + Delta_i: the unshifted thin limit at the shifted
 * energy), or a varied shift without a prior on a layer below about 1/7 eV (R_i = 3 (b_i - a_i)).  Its fold is the thin
 * limit at the node b_i + c_i + R_i whatever nu: the moved support lies inside the planned one, so the node is at most
 * the planned support's width (below 1 eV) above the moved support, and the fold is off by at most sigma' x 1 eV
 * (ShiftedFoldNodes refuses a moved support that reaches farther than MeshZeroWidth() below the node).  Within one
 * reach the fold does not change with nu; at a re-plan (nearly every step of a fit, the reach being a fraction of an
 * eV) it steps by sigma' x 2 R_i, so chi^2(nu) is a staircase of that size, which a numerical second derivative of
 * MIGRAD sees (tests/thin_layer_limit; the follow-ups' report has the numbers).  A shifted point with a wider planned
 * support has more nodes, and its fold reads at least two of them.
 *
 * THM data with a shift are this case too.  A THM shift is not floored at zero energy (a HOES excitation function
 * reaches below the entrance threshold, THM.md): Delta_i is the point's own c.m. shift, which the shift step leaves
 * unfloored for such a data set, and the floor of the moved support is the data kind's (spec.floorEnergy, from
 * Segment::IntegrationFloor: E_x = minIntegrationEnergy of the compound system), a hard edge of the planned support as
 * a thick target's is.  The reach widens the support; the kernel moves on fixed nodes; nothing else is THM's.
 *
 * Every folded point is on the shared mesh of its nucleus; no point has a grid of its own (TargetSetup.cpp).
 * Not here: unfolded shifted points, whose exact evaluation energy moves with nu (section 2.5).
 */
namespace azure2 {

/// Whether a data set's energy shift is active at the set-up (a varied, non-zero, group, sqrt or function shift).
bool HasEnergyShift(const Segment &segment);

/// Whether a folded point is on the shared mesh with an energy shift: its data set's shift was active at the set-up,
/// or its support has moved since (a shift set later).  Its fold then reads ShiftedFoldNodes.
bool IsShiftedOnMesh(const Unit &point, const WorkingCopy &data);

/// The c.m. shift Delta_i (MeV) of a point of grid record `spec` of `segment` at nominal lab energy `labEnergy` in
/// the shift state `state`: the change of the point's c.m. energy when its lab energy moves by TotalEnergyShift, under
/// the map the shift step uses -- spec.stoppingConversion x TotalEnergyShift (Segment::CMEnergyFactor) for
/// non-relativistic kinematics, E_cm(E + s) - E_cm(E) for relativistic (spec.relMass1 > 0).  The moved support
/// (ShiftedFoldNodes) is measured from the point's c.m. energy after the shift step, so the planned centre must be the
/// same difference: with the linear factor under relativistic kinematics a fixed shift (no reach) left its support
/// (NaN chi^2, 2026-12-12).
double PointShift(const Segment &segment, const SegmentState &state, double labEnergy, const Unit::SubGridSpec &spec);

/// The reach R_i (c.m. MeV) of a point of `segment` (question 1): 3 x the sum over the varied shift parameters of
/// the move of its c.m. shift by one prior width, the support's width for a varied parameter without a prior; 0 when
/// no shift parameter of the point varies.  `segments` are the data set's (a follower reads its leader's prior).
double ShiftReach(const std::vector<Segment> &segments, const Segment &segment, const SegmentState &start, double labEnergy,
                  const Unit::SubGridSpec &spec, double supportWidth);

/// The centre c_i (c.m. MeV) of the planned support at c.m. shift `delta` (question 2): a function of delta alone.
double ShiftCentre(double delta, double startDelta, double reach);

/// The change dT (c.m. MeV) of the target thickness the support of a point of grid record `spec` spans, at the c.m.
/// shift `delta` from the set-up's (question 1): TargetEffect::SupportThickness at E + delta less the set-up's; 0 at
/// delta 0 and for a kernel without a target.
double SupportThicknessChange(const Unit &point, const Unit::SubGridSpec &spec, const TargetEffect &effect,
                              const Config &configure, double delta);
/// How far (c.m. MeV) the support of a point at the c.m. shift `delta` lies beyond its nominal support [a, b] moved by
/// delta (question 1): its low edge `low` below a + delta, its high edge `high` above b + delta.
struct SupportChange {
  double low = 0.0, high = 0.0;
};
/// The support change of a point of grid record `spec` at the c.m. shift `delta` (question 1): for a kernel whose
/// support is a translation apart from the target (not TargetEffect::SupportFollowsEnergy) the low edge drops by
/// SupportThicknessChange and the high edge stays (bit for bit as before 2026-11-18); otherwise the support is the one
/// the set-up lays out for the same point without a shift at E + delta (SupportAtEnergy): its window, the beam
/// spread's sigma, the UDR table and the Doppler window all at the true energy.  {0, 0} at delta 0.  `udrMass` is the
/// point's DataSet::PointSetUp::udrMass (0 without a UDR kernel).
SupportChange SupportChangeAt(const Unit &point, const Unit::SubGridSpec &spec, double udrMass, const TargetEffect &effect,
                              const Config &configure, double delta);
/// The support [low, high] (c.m. MeV) the set-up lays out for a point of grid record `spec` at the lab energy
/// `labEnergy` and c.m. energy `cmEnergy`, its reconstructed-energy window moved by the c.m. shift `delta`: the
/// effect's kernels' EffectSupport with the target thickness (TargetEffect::SupportThickness) and a UDR kernel
/// (TargetEffect::BuildUdrKernel) at that energy.  Throws when the UDR kernel is refused at that energy.
void SupportAtEnergy(const Unit &point, const Unit::SubGridSpec &spec, double udrMass, const TargetEffect &effect,
                     const Config &configure, double labEnergy, double cmEnergy, double delta, double &low, double &high);
/// The support handed to the planner (E_x) for a shifted point of grid record `spec` at centre `centre` (question 1),
/// from the nominal support `nominal` (E_x); `change(delta)` is the point's SupportChangeAt.
MeshSupport PlannedShiftSupport(const MeshSupport &nominal, const Unit::SubGridSpec &spec, double centre,
                                const std::function<SupportChange(double)> &change);

/// The nodes a shifted point's fold reads (question 3): slots [first, first + count) of its range (0-based), the
/// moved support [low, high] (c.m. MeV) and its c.m. shift.
struct ShiftedNodes {
  int first = 0, count = 0;
  double low = 0.0, high = 0.0;
  double delta = 0.0;
};
/// For a point on the shared mesh whose data set has an energy shift (Unit::SubGridSpec::shifted); throws if the moved
/// support leaves the point's planned nodes (a planning defect: question 2 keeps it inside).
ShiftedNodes ShiftedFoldNodes(const Unit &point, const WorkingCopy &data);

/// Whether the moved support of every point of `segments` on the shared mesh with an energy shift lies inside its
/// planned nodes, the condition of ShiftedFoldNodes (question 5: a shift column moves the points without a re-plan).
bool ShiftedSupportsInside(const WorkingCopy &data, const std::vector<const Segment *> &segments);
/// The step of a central difference of a shift parameter at x0 that keeps the points of the data sets
/// `segmentNumbers` (1-based) inside their planned nodes on both sides (question 5): h, halved until move(x0 +- step)
/// does; 0 when 40 halvings do not (the caller then takes a path that plans again).  move(v) sets the parameter to v
/// and moves the points; it is left at x0.
double InsideShiftStep(const WorkingCopy &data, const std::vector<int> &segmentNumbers, double x0, double h,
                       const std::function<void(double)> &move);

/// The kernels of a folded point at the true energy its shift has moved it to (question 3, the rule): for a target
/// integration its target lab energy and thickness at E_0 (the copy's density and stopping scale); for every kernel
/// its support change (Unit::SupportLowChange, SupportHighChange; SupportChangeAt).  Called by the shift step after
/// the point's energies are set.
void MoveKernelsToShift(Unit &point, const WorkingCopy &data, const Config &configure);

/// Whether the node values of `segment`'s folded points do not depend on its shift (question 5): every point of every
/// term folded on the shared mesh.
bool FoldOnlyShift(const WorkingCopy &data, const Segment &segment);
/// The central difference of a shift on the fixed nodes (question 5): if FoldOnlyShift holds for every one of
/// `segments` (their points moved to a new shift), each of their folded points is folded again from the node values in
/// `results`, and true is returned (their model values are then read with LeafValues::Ready); false, with nothing
/// done, otherwise (the caller calculates them).
bool RefoldShiftedSegments(WorkingCopy &data, const std::vector<const Segment *> &segments, const Config &configure,
                           Results &results);

/// The chi^2 of `segment` alone at the shift its points hold now, its data compared at the norm `norm`, with its shift
/// prior unless `withShiftPriors` is false: the model of every point (refolded on the fixed nodes where FoldOnlyShift
/// holds, else calculated), the residuals, the penalty.  The local central difference of a shift column
/// (LocalShiftDerivative: AZURECalc::Gradient with the prior, AZUREAPI::CalculateChi2GradRWA without, since the API adds
/// the priors itself).
double SegmentLocalChi2(const Segment &segment, const CompoundSystem *compound, const LevelState &state, const Config &config, WorkingCopy &data,
                        Results &results, double norm, bool withShiftPriors = true);
/// The norm each of `segments` (1-based) is compared at in a local shift difference: the segment's own, or for a
/// profiled norm (THM, Segment::IsProfiledNorm) its profile n* at the models of the present shift, held fixed while the
/// shift moves -- at the profile d chi^2/d n* = 0, so the partial derivative at fixed n* is the total one (the envelope
/// theorem).  Calculates the profiled segments' models at the present parameters.
std::vector<double> HeldNorms(WorkingCopy &data, const std::vector<int> &segments, const CompoundSystem *compound, const LevelState &state, const Config &config,
                              Results &results);

}  // namespace azure2

#endif  // AZURE2_SHIFTEDFOLD_H
