#ifndef AMATRIXFUNC_H
#define AMATRIXFUNC_H

#include "GenMatrixFunc.h"
#include "azure2/physics/CollisionMatrix.h"
#include "azure2/physics/CollisionMatrixAdjoint.h"
#include "azure2/physics/ChannelSolveAdjoint.h"
#include "azure2/physics/ObservablesAdjoint.h"
#include "ChannelSpace.h"
#include <memory>

struct GradAccum;
struct FreeLevelMask;
class JGroup;
class Unit;

/*!
 * Cotangents of the T-matrix elements of one decay (AMatrixFunc::PointTBar):
 * t[k-1][m-1] for the internal pathways T(k,m), ec[k-1][m-1] for the
 * external-capture ones.  Convention: zbar = dL/dRe(z) +
 * i dL/dIm(z).
 */
struct TMatrixCotangent {
  std::vector<vector_c> t;
  std::vector<vector_c> ec;
  /// Electron screening: (screening parameter k, d/dU_e in eV) of the points these cotangents came from
  /// (PointTBar), added to the accumulator by TBarAdjoint.
  std::vector<std::pair<int, double>> screen;
  /// Reich-Moore capture (--use-rmc, AMatrixFunc::PointTBar): rmc[ir-1][k-1][m-1] for the T(k,m) of every exit ir of
  /// the entrance pair (the capture cross section is the absorption less the particle exits); t and ec then empty.
  std::vector<std::vector<vector_c>> rmc;
};

/// One term beta * g_ch^T A g_chp of the level-matrix bilinear forms of a J-group (beta: the cotangent of the
/// form): the internal T-matrix depends on the level matrix only through these (AMatrixFunc::CollectBilinearTerms),
/// so its adjoint is a sum over them (AMatrixFunc::BilinearAdjoint; azure2/physics/CollisionMatrixAdjoint.h).
typedef azure2::physics::BilinearTerm BilinearTerm;

/// A function class to calculate the T-Matrix using the A-Matrix

/*!
 * The AMatrixFunc function class calculates the T-Matrix for a given energy point using the compound
 * nucleus object.  The AMatrixFunc class is a child class of GenMatrixFunc, where the cross section is
 * calculated from the T-Matrix.
 *
 * Each J-group takes one of two routes at each energy:
 *
 *   - channel space (the default, ChannelSpace.h): the level matrix is never
 *     formed; the bilinear forms \f$g_c^T A g_{c'}\f$ come from the c x c matrix
 *     \f$(1 - R\Lambda)^{-1} R\f$ of the formal representation of the level
 *     matrix.  Taken when the J-group has fewer coupled channels than levels;
 *   - level space: the level matrix is filled and LU-factored.  Taken otherwise,
 *     near a formal pole or for an ill-conditioned \f$1 - R\Lambda\f$, when the
 *     formal representation cannot be built, with AZURE_LEVEL_SPACE=1, and for
 *     an object switched to it with SetLevelSpaceOnly().
 *
 * Both routes serve the same interface: GetUBilinear, the channel-capture and
 * general bilinear forms, the A g_c solves of the adjoint and, through the
 * Woodbury identity, individual elements of A (GetAMatrixElement).
 */

class AMatrixFunc : public GenMatrixFunc {
 public:
  /// The compound (structure) and the levels it is solved at (`state`, held by the caller, which outlives the use).
  AMatrixFunc(const CompoundSystem *, const LevelState &state, const Config &configure);
  /// Keep the channel-space route's values in `memo` (an energy task's scratch, which outlives this object's use)
  /// instead of the object's own; null: the own one again.
  void ShareChannelMemo(ChannelSpace::Memo *memo) { sharedMemo_ = memo; }
  /*!
   * Returns a pointer to the compound nucleus object.
   */
  const CompoundSystem *compound() const { return compound_; };
  const LevelState &state() const override { return *state_; }
  /*!
   * Returns a reference to the Config structure.
   */
  const Config &configure() const { return *configure_; };
  /*!
   * Repoints the object at a compound nucleus and configuration so that one
   * instance can serve many energy points without reallocating its scratch
   * storage.  ClearMatrices() must still be called before each point.
   */
  void Reset(const CompoundSystem *compound, const LevelState &state, const Config &configure) {
    compound_ = compound;
    state_ = &state;
    configure_ = &configure;
  };
  /*!
   * Solves every J-group of this object in level space (fill and LU), as
   * before the channel-space route existed.  For callers that want the level
   * matrix itself or many of its elements.
   */
  void SetLevelSpaceOnly(bool levelOnly) { level_only_ = levelOnly; };
  /// True if J-group jGroupNum (1-based) is solved in channel space at the current energy.
  bool IsChannelRoute(int jGroupNum) const {
    return jGroupNum >= 1 && jGroupNum <= (int)route_.size() && route_[jGroupNum - 1] == kRouteChannel;
  };
  /// True if no J-group of the last fill took the channel route: the level matrices are then those of a fill with
  /// SetLevelSpaceOnly, bit for bit (the same FillLevelMatrix and factorisation), and every element can be read.
  bool LevelSpaceThroughout() const {
    for (char r : route_)
      if (r == kRouteChannel) return false;
    return true;
  };
  /*!
   * Turns the formal-parameter cotangents a gradient pass accumulated in
   * `accum` (GradAccum::fe/fg, see FormalBilinearAdjoint) into cotangents of the
   * level energies and reduced widths, through the adjoint of the generalized
   * eigen-decomposition that defines the formal parameters, and clears them.
   * The parameters held by the compound must be those of the pass.
   */
  void ResolveFormalCotangents(GradAccum &accum, const vector_matrix_r *shiftDeriv);

  /// Drop the stored level matrices.
  void ClearMatrices();
  void ResetTMatrix() override {
    GenMatrixFunc::ResetTMatrix();
    tbar_decay_ = nullptr;
  }
  /// Build \f$A^{-1}\f$ per J-group from the level parameters at this point.
  void FillMatrices(Site *);
  /*!
   * Factors the level matrix of every J-group.  The full inverse is no longer
   * formed here: the T-matrix needs only bilinear forms of it, and Inverse() is
   * materialized lazily for the callers that need individual elements.
   */
  void InvertMatrices();
  /// T-matrix per pathway from the inverted level matrix.
  void CalculateTMatrix(Site *);
  /*!
   * Instantiated in the parent class.
   */
  void CalculateCrossSection();

  /*!
   * The compound-system energy E_x (MeV) at which FillMatrices solves the level matrix of `point`: E_c.m. plus the
   * separation and excitation energies of the entrance pair (of the exit pair for a beta-delayed entrance).  Units
   * with the same nucleus and the same bits of this number share one solve (CalculationPlan.h, EnergyTask).
   */
  static double InEnergy(const CompoundSystem *compound, Site *point);

  /// Level-matrix element at (J-group, level, level'), all 1-based.
  complex GetAMatrixElement(int, int, int);
  const matrix_c &GetAMatrix(int);
  matrix_c *GetJSpecAInvMatrix(int);

  /*!
   * Returns \f$ \sum_{\lambda\mu} \gamma_{\lambda c} \gamma_{\mu c'}
   * A_{\lambda\mu} \f$ for a J-group, the only way the A-matrix enters the
   * internal T-matrix.  Reduced widths below 1e-12 are dropped, reproducing the
   * cutoff the explicit double loop over levels applied.
   */
  complex GetUBilinear(int jGroupNum, int chNum, int chpNum);
  /// GetUBilinear for an internal capture pathway, at a node of a group line shape (line_shape group, LineWindow.h)
  /// the sum over the fed levels' capture pairs of the bilinear into the same multipole, times each level's amplitude.
  complex LineFedBilinear(int jGroupNum, int chNum, int chpNum);
  /*!
   * The same bilinear form for the channel-capture pathway, where levels whose
   * reduced width in `maskChannel` is negligible are excluded from both indices.
   * Pass maskChannel = 0 to include every level.  No cutoff is applied to the
   * entrance and exit widths themselves.
   */
  complex GetChannelCaptureBilinear(int jGroupNum, int chNum, int chpNum,
                                    int maskChannel);

  /*!
   * The level-matrix part of the THM (HOES) adjoint: given the cotangent
   * `aBar` of the level matrix A of J group `jNum` (active-level indexing, as
   * GetAMatrix), accumulates its contribution to dE and dgamma -- the inverse
   * lemma Mbar = -A^H Abar A^H (dense) and the structural dependence of
   * M = A^{-1} (LevelMatrixAdjoint: Brune terms through `shiftDeriv`, Park
   * terms through the stored shift values).  `levelOf` maps active level r
   * (1-based) to its level number; null means every level is in the R matrix.
   * `inEnergy` is the compound-system energy of the point.
   */
  void LevelMatrixABarAdjoint(Site *point, int jNum, const matrix_c &aBar, double inEnergy,
                              const vector_matrix_r *shiftDeriv, GradAccum &accum,
                              const std::vector<int> *levelOf = nullptr);

  /*!
   * Reverse mode, first half (the gradient over the energy tasks, GradEnergyTasks.cpp, sums these over the units
   * of a T-matrix group): the cotangents of the T-matrix elements
   * held by this object, for `fitBar` times the derivative of `point`'s
   * observable.  The T-matrix may be that of another unit at the same energy
   * (the provider of the unit's T-matrix group, CalculationPlan.h): only the angle-dependent parts
   * (Legendre polynomials, Coulomb amplitude, A_y coefficients) are read from
   * `point`.  Handles angle-integrated, differential (incl. UPOS), phase-shift, A_y and angular-coefficient
   * observables; `xsComponent` selects the cross-section component (0 full, 1 E1, 2 E2, -1 the angle-integrated
   * A_0 of an angular distribution), `ayCrossSection` the differential cross section an A_y point carries
   * instead of A_y.  Returns false, with `bar` unusable, where the configuration is outside the analytic path
   * (active-level compaction, angular-distribution test points; with --use-rmc a capture point other than an
   * unscreened angle-integrated one): finite differences then.  `rows`: the point
   * whose angular row reads the observable of `point` where `point` is a slot holding Legendre coefficients (its
   * Legendre rows, coefficient order: Site::ValueFor) and `rowSlot` the slot's number in its range (Site::RowP);
   * `point` itself and 0 otherwise.
   */
  bool PointTBar(Site *point, const azure2::Results &results, double fitBar, TMatrixCotangent &bar,
                 int xsComponent, bool ayCrossSection, const Site &rows, int rowSlot);
  /// PointTBar's part for a gamma-ray profile (src/GammaProfileSetup.cpp): the internal cotangents of the value of
  /// `reader` at its slot, added to tBar.
  void GammaProfileTBar(const Site *point, const azure2::Results &results, const Site &reader, int slot, double fitBar,
                        const azure2::EntrancePathways &P, const azure2::ExitRow &theDecay, int aa, int exitPairNum,
                        std::vector<vector_c> &tBar);
  /*!
   * Reverse mode, second half: back-propagates T-matrix cotangents to the
   * level energies and reduced widths, at the energy of `energyPoint` (whose
   * T-matrix this object holds).  Linear in `bar`, so the cotangents of all the
   * points sharing one T-matrix may be summed first.
   */
  void TBarAdjoint(Site *energyPoint, const TMatrixCotangent &bar, GradAccum &accum,
                   const vector_matrix_r *shiftDeriv = nullptr);
  /*!
   * The internal-pathway cotangents of `bar` as bilinear-form terms, per
   * J-group (terms[j-1]), merged by channel pair.  False if the decay has
   * external capture, whose channel-capture terms are not of this form
   * (TBarAdjoint then takes the dense path).
   */
  bool CollectBilinearTerms(Site *energyPoint, const TMatrixCotangent &bar,
                            std::vector<std::vector<BilinearTerm>> &terms);
  /*!
   * Adjoint of the bilinear terms of J-group j: the explicit reduced-width
   * derivatives and, through d(A) = -A d(M) A, the level-matrix ones, at the
   * energy of `energyPoint`.  The cotangent of A is a sum of rank-one terms, so
   * that of the level matrix is formed from the solves A g_c in O(n^2) per
   * term instead of the two O(n^3) products of the dense path.
   */
  void BilinearAdjoint(Site *energyPoint, int jNum, const std::vector<BilinearTerm> &terms,
                       GradAccum &accum, const vector_matrix_r *shiftDeriv = nullptr);
  /// Free level parameters of each J-group (AZUREGrad.h).
  typedef FreeLevelMask FreeMask;
  /*!
   * The derivative of one bilinear term beta g_ch^T A g_chp of J-group j, at
   * the energy held now, with respect to the free level parameters of `mask`,
   * as the basis of the rows of an energy task uses (GradEnergyTasks.cpp; energies, then widths level by level; zero for
   * fixed parameters).  A level parameter changes the level matrix
   * M = K - E N - G Lambda G^T by rank two in its level's row and column,
   * dK = e_l k^T + k e_l^T and dN = e_l q^T + q e_l^T with k, q kept per
   * parameter set (ChannelSpace::CurrentLevelDerivatives), so with the solves
   * u = A g its derivative is O(n) per free parameter instead of the O(n^2 c)
   * structural contraction of LevelMatrixAdjoint.  Standard, Brune and Park
   * level matrices on either route.
   */
  bool LevelBasis(Site *energyPoint, int j, const BilinearTerm &term, const FreeMask &mask,
                  const vector_matrix_r *shiftDeriv, std::vector<double> &block);
  /*!
   * The single-term form of BilinearAdjoint for the diagonal form B = g_ch^T A g_ch of one channel:
   * accumulates Re(conj(mBar) dB) into accum through the explicit widths of channel chNum and the
   * level matrix (energies and every width of the group, standard, Brune or Park).  The matrices must
   * have been filled and inverted for `point`.  Used for the scattering length
   * (ScatteringLength::Adjoint).  Returns false, accumulating nothing, for the RMC formalism or a group
   * with levels left out of the R-matrix.
   */
  bool BilinearAdjoint(Site *point, int jGroupNum, int chNum, complex mBar, GradAccum &accum,
                       const vector_matrix_r *shiftDeriv = nullptr);

 private:
  /// One memoized channel-capture bilinear form, keyed by its pathway.
  struct ChanCapEntry {
    int jGroupNum;
    int chNum;
    int chpNum;
    int maskChannel;
    complex value;
  };

  const vector_r &GetGammaVector(int jGroupNum, int chNum);
  const vector_c &GetChannelSolve(int jGroupNum, int chNum);
  /// A times the reduced-width vector of a channel WITHOUT the 1e-12 cutoff
  /// (the adjoint differentiates the widths as they are), cached per energy.
  const vector_c &GetRawChannelSolve(int jGroupNum, int chNum);
  /// Beam energy in the compound system, as FillMatrices takes it.
  double InEnergy(Site *point) { return InEnergy(compound(), point); }
  /// d(level matrix) part of the adjoint of one J-group, given the level-matrix
  /// cotangent Mbar (n x n): structural energy and reduced-width gradients of
  /// the standard, Brune and Park level matrices.  The channel kernel is read
  /// from `energyPoint` (Lo-matrix plus, for Brune and Park particle channels,
  /// the boundary condition) unless `lambda` gives it per channel.
  void LevelMatrixAdjoint(Site *energyPoint, int jNum, const matrix_c &Mbar, double inEnergy,
                          GradAccum &accum, const vector_matrix_r *shiftDeriv,
                          const complex *lambda = nullptr, const std::vector<int> *levelOf = nullptr);
  /// LevelMatrixAdjoint's level data over the active levels of a THM block (levelOf).
  ChannelSpace::LevelArrays lma_active_;

  enum Route : char { kRouteNone = 0, kRouteLevel = 1, kRouteChannel = 2 };
  /// Per-energy channel-space state of one J-group (the solve of azure2/physics/ChannelSolve.h and this class's memo).
  typedef azure2::physics::channel_space::ChannelSolve ChannelState;
  /// Level matrix of J-group j at this energy, into a_inv_matrices_ (level route).
  void FillLevelMatrix(int j, Site *point, double inEnergy);
  /// Channel-space solve of J-group j at this energy; false sends it to the level route.
  bool SolveChannelSpace(int j, Site *point, double inEnergy);
  /// Rank-two derivatives of the bilinear terms by free level parameter (see LevelBasis).
  template <class Add>
  bool LevelAdjoint(Site *energyPoint, int j, const std::vector<BilinearTerm> &terms, const FreeMask &mask,
                    const vector_matrix_r *shiftDeriv, Add add);
  std::vector<int> la_used_, la_slot_;
  std::vector<char> la_particle_;
  /// Reich-Moore capture: PointTBar of an angle-integrated capture point (TMatrixCotangent::rmc).
  bool RmcCaptureTBar(Site *point, double fitBar, TMatrixCotangent &bar);
  /// The Reich-Moore photon channels of J-group j (nch flags), or null without --use-rmc.
  const char *RmcPhotons(int j);
  std::vector<char> rmc_photon_;
  std::vector<complex> rmc_diag_;
  std::vector<const vector_c *> la_u_;
  vector_c la_gu_, la_ku_;
  /// Channel kernel Lambda_d of J-group j at the energy of `point` (as LevelMatrixAdjoint takes it).
  const std::vector<complex> &KernelLambda(Site *point, int j);
  std::vector<complex> kernel_scratch_;
  /// Solves the bordered system (deflated levels, channels) in place (wp may be null without deflated levels).
  void SolveBordered(int j, complex *wp, complex *wz);
  /// y = A_f w on the formal route, in formal-level coordinates.
  void FormalApply(int j, const complex *w, complex *y);
  /// Column b (position among the active channels) of (1 - R Lambda)^-1 R.
  const complex *FColumn(int j, int b);
  /// A u in channel space (level-space vectors over the active levels).
  void ApplyA(int j, const complex *u, complex *out);
  /// u^T A v in channel space.
  complex ChannelBilinear(int j, const complex *u, const complex *v);
  /// Formal channel solve A_f Gamma_c (zero for a channel without widths), cached per energy.
  const vector_c &FormalSolve(int j, int ch0);
  /*!
   * Adjoint of the bilinear terms of J-group j in the formal representation:
   * O(n c) per term, no n x n matrix.  The cotangents go to the level
   * parameters directly for the standard level matrix (V = 1), and to the
   * formal ones (GradAccum::fe/fg) otherwise.
   */
  void FormalBilinearAdjoint(int j, const std::vector<BilinearTerm> &terms, GradAccum &accum);
  /// Builds tbar_q_ for the T-matrix held now (see the definition).
  bool TBarProducts(const azure2::EntrancePathways &P, const azure2::ExitRow &exit, bool particleExit);
  /// Cotangent coefficients of the differential sum, [pathway][order], over
  /// the exit's interference pathways and its orders.
  std::vector<complex> tbar_q_;
  std::vector<double> tbar_legendre_;
  const azure2::ExitRow *tbar_decay_ = nullptr;
  bool tbar_particle_ = false;
  /// AZURE_CHANNEL_VERIFY: compare the channel-space solve of J-group j with the level matrix.
  void VerifyChannelSpace(int j, Site *point, double inEnergy);

  const Config *configure_;
  const CompoundSystem *compound_;
  const LevelState *state_;
  vector_matrix_c a_inv_matrices_;
  /// Factored level matrix of each J-group.
  std::vector<azure2::physics::LevelMatrixSolver> solvers_;
  /// Whether the corresponding solver holds a usable factorization.
  std::vector<char> solver_valid_;
  // private:
  std::vector<std::vector<int>> level_active_index_;  // [jGroup-1][origLevel] -> activeIndex (1..k) or 0 if inactive

  // Per-point caches over active levels, indexed [jGroup-1][channel-1].
  /// Reduced widths of a channel, with the 1e-12 cutoff applied.
  std::vector<std::vector<vector_r>> gamma_vectors_;
  std::vector<std::vector<char>> gamma_valid_;
  /// A times the reduced-width vector of a channel.
  std::vector<std::vector<vector_c>> channel_solves_;
  std::vector<std::vector<char>> channel_solve_valid_;
  std::vector<std::vector<vector_c>> raw_solves_;
  std::vector<std::vector<char>> raw_solve_valid_;
  /// Scratch level-matrix cotangent of BilinearAdjoint.
  matrix_c mbar_scratch_;
  /// Scratch of azure2::physics::level_matrix_adjoint, and what LevelMatrixAdjoint collects for it of a J-group
  /// (kept between calls): the channel kernel, B_c and the shift channels; S', S'' and J over a THM block's levels.
  azure2::physics::LevelMatrixAdjointScratch lma_scratch_;
  struct LevelAdjointGather {
    std::vector<complex> kernel;
    std::vector<double> boundary, d1, d2, parkNorm;
    std::vector<char> shiftChannel;
  };
  LevelAdjointGather lma_gather_;
  std::vector<ChanCapEntry> chan_cap_cache_;
  vector_c chan_cap_entrance_;
  vector_c chan_cap_exit_;

  /// The arrays FillLevelMatrix collects of a J-group for azure2::physics::fill_level_matrix (kept between calls).
  struct LevelMatrixGather {
    std::vector<double> E, gamma, shift, shiftD1, shiftD2, parkNorm, boundary;
    std::vector<complex> lo;
    std::vector<char> radType;
  };
  LevelMatrixGather level_gather_;
  /// Total energy of the last FillMatrices (for the singular-matrix warning).
  double lastInEnergy_ = 0.0;
  /// Compound nucleus (1-based) of the point being evaluated: groups of the
  /// others are skipped by FillMatrices and InvertMatrices.
  int activeNucleus_ = 0;

  /// Route of each J-group at the current energy.
  std::vector<char> route_;
  /// Formal representation of each J-group (per parameter set).
  std::vector<std::shared_ptr<ChannelSpace::FormalLevels>> formal_;
  /// What the channel-space route keeps between energies: the object's own, or the energy task's scratch's
  /// (ShareChannelMemo), which the point pass's and the gradient's solvers of one thread then share.
  ChannelSpace::Memo ownMemo_;
  ChannelSpace::Memo *sharedMemo_ = nullptr;
  ChannelSpace::Memo &ChannelMemo() { return sharedMemo_ ? *sharedMemo_ : ownMemo_; }
  /// J-group each entry of formal_ belongs to (the object may be Reset to another compound).
  std::vector<const JGroup *> formal_jgroup_;
  /// Channel-space state of each J-group (per energy).
  std::vector<ChannelState> chan_;
  /// Active levels of each J-group (original numbers).
  std::vector<std::vector<int>> active_levels_;
  bool level_only_ = false;
  /// Every level of every J-group in the R-matrix is itself in it (ClearMatrices).
  bool all_levels_active_ = true;
};

#endif
