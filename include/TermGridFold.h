// The kernel of a transmission or yield whose terms sit on sub-point grids of their own: a sample of several compound
// nuclei under a sub-point effect (free-gas Doppler broadening, a resolution kernel).
#ifndef TERMGRIDFOLD_H
#define TERMGRIDFOLD_H

#include <cstddef>
#include <memory>

#include "azure2/experiment/Expression.h"

class Config;
class Unit;
class WorkingCopy;

namespace azure2 {

/*!
 * Every term of a segment has folded points of its own, laid out with its own entrance pair (TargetSetup.cpp): its
 * c.m./lab factor, the support of its kernels (the Doppler window of ITS target mass) and the shared mesh of ITS
 * compound nucleus.  The terms of one entrance pair share the base point's nodes, and the transform of a
 * transmission or yield combines them node by node (BaseKernel in ModelPass.cpp).  The terms of another nucleus do
 * not: the transform needs them at the same LAB energies, each broadened with its own mass.
 *
 * The kernel here gives each leaf a map of its own (experiment::TransformStage::leafMaps) from its nodes to common
 * rows:
 *
 * - without a resolution kernel (Doppler alone): one row, the point; a leaf's map is the Doppler weights of its own
 *   point at its own c.m. energy on its own nodes -- what a project with that nucleus alone computes;
 * - with a resolution kernel: the rows are the union of the leaves' nodes, as energies of the base point's frame
 *   (E_base = E_leaf / rho, rho the ratio of the two points' c.m. energies, both at the point's lab energy), so every
 *   nucleus's resonances are resolved on the rows; a leaf's map is its Doppler weights at each row's energy in its
 *   own frame or, without a Doppler step, the linear interpolation of its node values (the kernels' own rule between
 *   nodes).  The base point's resolution kernel then folds the transformed rows (FoldValuesOn), over the part of
 *   its support that every leaf's support covers.
 *
 * The cotangents go back through each leaf's map to its own sub-points, the temperature's through each leaf's
 * dw/dT (Tree::TransformBackward).
 *
 * Returns null when every leaf point is on the base point's grid (OnBaseGrid): the caller then uses the base's
 * kernel, whose arithmetic is unchanged.  `leafPoints` are the points of the tree's leaf inputs (all non-null);
 * `temperatureSlot` as BaseKernel's.
 */
std::unique_ptr<experiment::SubPointFold> MakeTermGridFold(const WorkingCopy &data, Unit *base, Unit *const *leafPoints,
                                                           std::size_t numLeaves, const Config &configure,
                                                           int temperatureSlot);

/// Whether `term`'s point reads the nodes of `base`: the same c.m./lab factor, the same number of sub-points, the
/// same energies.
bool OnBaseGrid(const WorkingCopy &data, const Unit &base, const Unit &term);

/// Whether the transform can combine `term` with `base` under the base's sub-point effect: the term has sub-points,
/// and either reads the base's nodes or the effect's resolution kernel needs no target stopping (FoldValuesOn).
bool TermFoldsWithBase(const WorkingCopy &data, const Unit &base, const Unit *term);

}  // namespace azure2

#endif
