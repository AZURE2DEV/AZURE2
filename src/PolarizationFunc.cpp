#include "PolarizationFunc.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>

#include "AChannel.h"
#include "AngCoeff.h"
#include "CompoundSystem.h"
#include "Config.h"
#include "Unit.h"
#include "JGroup.h"
#include "PPair.h"
#include "azure2/physics/SpinObservable.h"
#include "azure2/support/Environment.h"

namespace Polarization {
namespace {

//! Half-integer-safe equality for spins and projections.
inline bool Same(double a, double b) { return std::fabs(a - b) < 1.e-6; }

/*!
 * <j1 m1 j2 m2 | s nu>: decomposes a channel spin s into its two particles,
 * particle 1 (the light one) first, as Lane and Thomas couple them.
 *
 * AZURE2_SWAP_COUPLING_ORDER=1 couples them the other way round,
 * <j2 m2 j1 m1 | s nu> = (-1)^(j1+j2-s) <j1 m1 j2 m2 | s nu>.  It exists solely
 * to test convention invariance: the swap alone must move A_y on a target with
 * spin, and the swap together with a sign flip of every reduced-width amplitude
 * whose channel spin has (-1)^(j1+j2-s) = -1 must reproduce the original A_y to
 * round-off.  It is read once per process (azure2/support/Environment.h) and is not a physics option.
 */
inline double ParticleCG(double j1, double j2, double s, double m1, double m2, double nu) {
  // Read from the process's record: the amplitude matrix of a stored A_y record is evaluated without a run object.
  static const bool swapOrder =
      azure2::support::ProcessEnvironment().On(azure2::support::Switch::kSwapCouplingOrder);
  return swapOrder ? AngCoeff::ClebGord(j2, j1, s, m2, m1, nu)
                   : AngCoeff::ClebGord(j1, j2, s, m1, m2, nu);
}

}  // namespace

// ---------------------------------------------------------------------------

void HarmonicTable(double theta, int lMax, int muMax, vector_c &table) {
  table.assign((std::size_t)(lMax + 1) * (2 * muMax + 1), complex(0.0, 0.0));
  for (int lp = 0; lp <= lMax; lp++)
    for (int mu = -std::min(lp, muMax); mu <= std::min(lp, muMax); mu++)
      table[(std::size_t)lp * (2 * muMax + 1) + (mu + muMax)] = AngCoeff::SphericalHarmonic(lp, mu, theta);
}

int MaxProjection(double j1, double j2, double jp1, double jp2) {
  return (int)std::lround(j1 + j2 + jp1 + jp2);
}

AmplitudeMatrix::AmplitudeMatrix(const CompoundSystem *compound, double angle, int aa, int ir)
    : AmplitudeMatrix(compound->GetPair(aa)->GetJ(1), compound->GetPair(aa)->GetJ(2), compound->GetPair(ir)->GetJ(1),
                      compound->GetPair(ir)->GetJ(2)) {
  compound_ = compound;
  aa_ = aa;
  ir_ = ir;
  theta_ = angle * pi / 180.0;
  HarmonicTable(theta_, Config::maxLOrder, muMax_, harmonics_);
}

AmplitudeMatrix::AmplitudeMatrix(const CompoundSystem *compound, int aa, int ir)
    : AmplitudeMatrix(compound->GetPair(aa)->GetJ(1), compound->GetPair(aa)->GetJ(2), compound->GetPair(ir)->GetJ(1),
                      compound->GetPair(ir)->GetJ(2)) {
  compound_ = compound;
  aa_ = aa;
  ir_ = ir;
}

AmplitudeMatrix::AmplitudeMatrix(double j1, double j2, double jp1, double jp2)
    : j1_(j1), j2_(j2), jp1_(jp1), jp2_(jp2) {
  muMax_ = MaxProjection(j1, j2, jp1, jp2);
  for (double s = std::fabs(j1 - j2); s <= j1 + j2 + 1.e-6; s += 1.0) entranceSpins_.push_back(s);
  for (double s = std::fabs(jp1 - jp2); s <= jp1 + jp2 + 1.e-6; s += 1.0) exitSpins_.push_back(s);

  for (std::size_t i = 0; i < entranceSpins_.size(); i++) {
    const double s = entranceSpins_[i];
    for (double v = -s; v <= s + 1.e-6; v += 1.0) {
      for (std::size_t j = 0; j < exitSpins_.size(); j++) {
        const double sp = exitSpins_[j];
        for (double vp = -sp; vp <= sp + 1.e-6; vp += 1.0) {
          Amplitude a = {s, v, sp, vp, complex(0.0, 0.0)};
          amplitudes_.push_back(a);
        }
      }
    }
  }
}

complex &AmplitudeMatrix::At(double s, double v, double sp, double vp) {
  for (std::size_t i = 0; i < amplitudes_.size(); i++) {
    Amplitude &a = amplitudes_[i];
    if (Same(a.s, s) && Same(a.v, v) && Same(a.sp, sp) && Same(a.vp, vp))
      return a.value;
  }
  discarded_ = complex(0.0, 0.0);
  return discarded_;
}

complex AmplitudeMatrix::Get(double s, double v, double sp, double vp) const {
  for (std::size_t i = 0; i < amplitudes_.size(); i++) {
    const Amplitude &a = amplitudes_[i];
    if (Same(a.s, s) && Same(a.v, v) && Same(a.sp, sp) && Same(a.vp, vp))
      return a.value;
  }
  return complex(0.0, 0.0);
}

void AmplitudeMatrix::AddPathway(int jNum, int chNum, int chpNum,
                                 complex tMatrixElement) {
  const JGroup *jgroup = compound_->GetJGroup(jNum);
  const AChannel *entrance = jgroup->GetChannel(chNum);
  const AChannel *exitCh = jgroup->GetChannel(chpNum);

  const double jValue = jgroup->GetJ();
  const int l = entrance->GetL();
  const int lp = exitCh->GetL();
  const double s = entrance->GetS();
  const double sp = exitCh->GetS();

  const double identical = IdenticalFactor(lp, sp);
  if (identical == 0.0) return;

  // Seyler Eq. (4): the sum over J, l, l' of
  //   sqrt(2l+1) (s l v 0|J v) (s' l' v' v-v'|J v) [bracket] Y_{l'}^{v-v'}
  // The incident wave travels along z, so the entrance orbital projection is
  // zero and the entrance Clebsch-Gordan fixes the total projection to v.
  for (double v = -s; v <= s + 1.e-6; v += 1.0) {
    const double cg1 = AngCoeff::ClebGord(s, (double)l, jValue, v, 0.0, v);
    if (std::fabs(cg1) < 1.e-12) continue;
    for (double vp = -sp; vp <= sp + 1.e-6; vp += 1.0) {
      const double mu = v - vp;  // outgoing orbital projection
      if (std::fabs(mu) > lp + 1.e-6) continue;
      const double cg2 = AngCoeff::ClebGord(sp, (double)lp, jValue, vp, mu, v);
      if (std::fabs(cg2) < 1.e-12) continue;

      const complex y = HarmonicOf(harmonics_.data(), muMax_, lp, (int)std::lround(mu));
      At(s, v, sp, vp) += complex(0.0, 1.0) * std::sqrt(2.0 * l + 1.0) *
          cg1 * cg2 * tMatrixElement * y * identical;
    }
  }
}

void AmplitudeMatrix::AddPathwayCoefficients(int jNum, int chNum, int chpNum, complex tMatrixElement,
                                             complex *coefficients, int nLp) const {
  const JGroup *jgroup = compound_->GetJGroup(jNum);
  const AChannel *entrance = jgroup->GetChannel(chNum);
  const AChannel *exitCh = jgroup->GetChannel(chpNum);

  const double jValue = jgroup->GetJ();
  const int l = entrance->GetL();
  const int lp = exitCh->GetL();
  const double s = entrance->GetS();
  const double sp = exitCh->GetS();
  if (lp >= nLp) throw std::logic_error("AmplitudeMatrix::AddPathwayCoefficients: l' = " + std::to_string(lp) +
                                        " beyond the record's " + std::to_string(nLp) + " orders");

  const double identical = IdenticalFactor(lp, sp);
  if (identical == 0.0) return;

  for (double v = -s; v <= s + 1.e-6; v += 1.0) {
    const double cg1 = AngCoeff::ClebGord(s, (double)l, jValue, v, 0.0, v);
    if (std::fabs(cg1) < 1.e-12) continue;
    for (double vp = -sp; vp <= sp + 1.e-6; vp += 1.0) {
      const double mu = v - vp;  // outgoing orbital projection
      if (std::fabs(mu) > lp + 1.e-6) continue;
      const double cg2 = AngCoeff::ClebGord(sp, (double)lp, jValue, vp, mu, v);
      if (std::fabs(cg2) < 1.e-12) continue;
      const int a = IndexOf(s, v, sp, vp);
      if (a < 0) continue;
      coefficients[(std::size_t)a * nLp + lp] +=
          complex(0.0, 1.0) * std::sqrt(2.0 * l + 1.0) * cg1 * cg2 * tMatrixElement * identical;
    }
  }
}

double AmplitudeMatrix::IdenticalFactor(int lp, double sp) const {
  // Two identical particles in the exit channel: the physical amplitude is
  // A(k') + eps P12 A(-k'), eps = (-1)^(2j). P12 on the exit channel-spin
  // state gives (-1)^(2j-s'), and Y_l'(pi-theta, pi) = (-1)^l' Y_l'(theta, 0),
  // so each pathway is multiplied by 1 + (-1)^(l'+s'): 2 on allowed channels,
  // 0 on forbidden ones. Applied to elastic scattering only, which is where
  // GenMatrixFunc applies the same symmetrization (its factor 4 on |f_N|^2),
  // so the two routes stay equal; a reaction into or out of an identical pair
  // keeps the unsymmetrized normalization the cross-section route uses.
  if (aa_ != ir_ || !compound_->GetPair(aa_)->IsIdentical()) return 1.0;
  const int parity = (lp + (int)std::lround(sp)) % 2;
  return (parity == 0) ? 2.0 : 0.0;
}

void AmplitudeMatrix::AddCoulomb(complex direct, complex exchange) {
  if (aa_ != ir_) return;
  for (std::size_t i = 0; i < entranceSpins_.size(); i++) {
    const double s = entranceSpins_[i];
    // f_C(s) = f_d + (-1)^s f_x (f_x = 0 but for identical particles with spin, whose channel spins are integers)
    const complex coulombAmplitude = (((std::lround(2.0 * s) / 2) % 2 == 0) ? 1.0 : -1.0) * exchange + direct;
    for (double v = -s; v <= s + 1.e-6; v += 1.0)
      At(s, v, s, v) += -coulombAmplitude;
  }
}

double AmplitudeMatrix::UnpolarizedCrossSection() const {
  // Average over entrance projections, sum over exit ones. The (2s+1) weights
  // and the wave-number factor are supplied by the caller, which knows the
  // conventions the rest of AZURE2 works in; this returns the bare spin sum.
  double total = 0.0;
  int nEntrance = 0;
  for (std::size_t i = 0; i < entranceSpins_.size(); i++)
    nEntrance += (int)std::lround(2.0 * entranceSpins_[i] + 1.0);
  if (nEntrance == 0) return 0.0;

  for (std::size_t i = 0; i < amplitudes_.size(); i++)
    total += std::norm(amplitudes_[i].value);
  return total / nEntrance;
}

int AmplitudeMatrix::IndexOf(double s, double v, double sp, double vp) const {
  for (std::size_t i = 0; i < amplitudes_.size(); i++) {
    const Amplitude &a = amplitudes_[i];
    if (Same(a.s, s) && Same(a.v, v) && Same(a.sp, sp) && Same(a.vp, vp))
      return (int)i;
  }
  return -1;
}

std::vector<complex> AmplitudeMatrix::AnalyzingPowerBar() const {
  std::vector<complex> bar(amplitudes_.size(), complex(0.0, 0.0));

  const double j1 = j1_;
  const double j2 = j2_;
  if (std::fabs(j1 - 0.5) > 1.e-6) return bar;

  // N and D are needed in full before any slot can be differentiated, so the
  // projectile/target decomposition is walked twice: once to accumulate them,
  // once to distribute the derivative back onto the channel-spin amplitudes.
  complex interference(0.0, 0.0);
  double denominator = 0.0;
  for (std::size_t j = 0; j < exitSpins_.size(); j++) {
    const double sp = exitSpins_[j];
    for (double vp = -sp; vp <= sp + 1.e-6; vp += 1.0) {
      for (double m2 = -j2; m2 <= j2 + 1.e-6; m2 += 1.0) {
        complex up(0.0, 0.0), down(0.0, 0.0);
        for (std::size_t i = 0; i < entranceSpins_.size(); i++) {
          const double s = entranceSpins_[i];
          const double nuUp = 0.5 + m2, nuDn = -0.5 + m2;
          if (std::fabs(nuUp) <= s + 1.e-6)
            up += ParticleCG(j1, j2, s, 0.5, m2, nuUp) * Get(s, nuUp, sp, vp);
          if (std::fabs(nuDn) <= s + 1.e-6)
            down += ParticleCG(j1, j2, s, -0.5, m2, nuDn) * Get(s, nuDn, sp, vp);
        }
        interference += up * std::conj(down);
        denominator += std::norm(up) + std::norm(down);
      }
    }
  }
  if (denominator <= 0.0) return bar;
  const double N = 2.0 * std::imag(interference);
  const double D = denominator;
  const complex I(0.0, 1.0);

  for (std::size_t j = 0; j < exitSpins_.size(); j++) {
    const double sp = exitSpins_[j];
    for (double vp = -sp; vp <= sp + 1.e-6; vp += 1.0) {
      for (double m2 = -j2; m2 <= j2 + 1.e-6; m2 += 1.0) {
        const double nuUp = 0.5 + m2, nuDn = -0.5 + m2;
        complex up(0.0, 0.0), down(0.0, 0.0);
        for (std::size_t i = 0; i < entranceSpins_.size(); i++) {
          const double s = entranceSpins_[i];
          if (std::fabs(nuUp) <= s + 1.e-6)
            up += ParticleCG(j1, j2, s, 0.5, m2, nuUp) * Get(s, nuUp, sp, vp);
          if (std::fabs(nuDn) <= s + 1.e-6)
            down += ParticleCG(j1, j2, s, -0.5, m2, nuDn) * Get(s, nuDn, sp, vp);
        }
        // dA/du* and dA/dd*, with u and d the decomposed amplitudes.
        const complex dA_du = I * down / D - (N / (D * D)) * up;
        const complex dA_dd = -I * up / D - (N / (D * D)) * down;
        // u and d are holomorphic in M, so du*/dM* is just the (real)
        // Clebsch-Gordan coefficient. The factor of two is the cotangent
        // convention AMatrixFunc uses, not part of the derivative.
        for (std::size_t i = 0; i < entranceSpins_.size(); i++) {
          const double s = entranceSpins_[i];
          if (std::fabs(nuUp) <= s + 1.e-6) {
            const int idx = IndexOf(s, nuUp, sp, vp);
            if (idx >= 0)
              bar[idx] += 2.0 * ParticleCG(j1, j2, s, 0.5, m2, nuUp) * dA_du;
          }
          if (std::fabs(nuDn) <= s + 1.e-6) {
            const int idx = IndexOf(s, nuDn, sp, vp);
            if (idx >= 0)
              bar[idx] += 2.0 * ParticleCG(j1, j2, s, -0.5, m2, nuDn) * dA_dd;
          }
        }
      }
    }
  }
  return bar;
}

complex AmplitudeMatrix::PathwayAdjoint(int jNum, int chNum, int chpNum,
                                        const std::vector<complex> &bar) const {
  const JGroup *jgroup = compound_->GetJGroup(jNum);
  const AChannel *entrance = jgroup->GetChannel(chNum);
  const AChannel *exitCh = jgroup->GetChannel(chpNum);

  const double jValue = jgroup->GetJ();
  const int l = entrance->GetL();
  const int lp = exitCh->GetL();
  const double s = entrance->GetS();
  const double sp = exitCh->GetS();

  const double identical = IdenticalFactor(lp, sp);
  if (identical == 0.0) return complex(0.0, 0.0);

  // The mirror of AddPathway: same loop, same coefficients, contracted against
  // the cotangents instead of multiplied by T. M is linear in T, so the
  // coefficient is the entire derivative and nothing has to be re-derived.
  complex tbar(0.0, 0.0);
  for (double v = -s; v <= s + 1.e-6; v += 1.0) {
    const double cg1 = AngCoeff::ClebGord(s, (double)l, jValue, v, 0.0, v);
    if (std::fabs(cg1) < 1.e-12) continue;
    for (double vp = -sp; vp <= sp + 1.e-6; vp += 1.0) {
      const double mu = v - vp;
      if (std::fabs(mu) > lp + 1.e-6) continue;
      const double cg2 = AngCoeff::ClebGord(sp, (double)lp, jValue, vp, mu, v);
      if (std::fabs(cg2) < 1.e-12) continue;
      const int idx = IndexOf(s, v, sp, vp);
      if (idx < 0) continue;
      const complex y = HarmonicOf(harmonics_.data(), muMax_, lp, (int)std::lround(mu));
      const complex coeff = complex(0.0, 1.0) * std::sqrt(2.0 * l + 1.0) *
          cg1 * cg2 * y * identical;
      tbar += std::conj(coeff) * bar[idx];
    }
  }
  return tbar;
}

void AmplitudeMatrix::DumpSpinHalf() const {
  // For spin-1/2 on spin-0 the matrix should read
  //   M = g + h sigma.n  =  [[g, -i h], [i h, g]]
  // so the two flip elements must be equal and opposite in phase. If instead
  // they come out equal, the sigma.n structure is absent and A_y vanishes by
  // construction rather than by physics.
  const complex pp = Get(0.5, 0.5, 0.5, 0.5);
  const complex pm = Get(0.5, -0.5, 0.5, 0.5);  // exit +1/2 from entrance -1/2
  const complex mp = Get(0.5, 0.5, 0.5, -0.5);  // exit -1/2 from entrance +1/2
  const complex mm = Get(0.5, -0.5, 0.5, -0.5);
  std::printf("MDUMP nonflip(++)=(%.4e,%.4e) nonflip(--)=(%.4e,%.4e) "
              "flip(+-)=(%.4e,%.4e) flip(-+)=(%.4e,%.4e)\n",
              pp.real(), pp.imag(), mm.real(), mm.imag(),
              pm.real(), pm.imag(), mp.real(), mp.imag());
}

double AmplitudeMatrix::MaxSpinFlip() const {
  double m = 0.0;
  for (std::size_t i = 0; i < amplitudes_.size(); i++) {
    const Amplitude &a = amplitudes_[i];
    if (!Same(a.v, a.vp)) m = std::max(m, std::abs(a.value));
  }
  return m;
}

double AmplitudeMatrix::AnalyzingPowerAy() const {
  // A_y is defined with respect to the polarization of the *projectile*, so the
  // Pauli matrix acts on the projectile spin alone and the target spin is
  // traced over. The amplitudes are held in the channel-spin basis, in which
  // projectile and target spin are coupled, so the entrance index has to be
  // decomposed before the projectile can be addressed on its own:
  //
  //   M_{out; m1 m2} = sum_s <j1 m1 j2 m2 | s, m1+m2> M_{out; s, m1+m2}
  //
  // For a spin-0 target this collapses to the channel spin being the
  // projectile's own, which is the only case that needs no decomposition -- and
  // was the only case the first implementation handled. With a spin-1/2 target
  // such as 15N the channel spins are 0 and 1, never 1/2, and looking for a
  // channel spin of 1/2 finds nothing and returns zero for what is a perfectly
  // well defined and non-zero observable.
  // The coupling order follows Lane and Thomas, on whose formalism AZURE2 is
  // built: "this channel spin s is formed by coupling I1 and I2 together:
  // s = I1 + I2", with coefficients "(I1 I2 i1 i2 | s v) ... from the
  // (I1 i1, I2 i2) scheme to the (I1 I2, s v) scheme ... as discussed by
  // Condon and Shortley" (RMP 30 (1958) 257, sec. III.2a). So particle 1 comes
  // first and the phases are Condon-Shortley, which is what AngCoeff::ClebGord
  // provides. Nothing else in AZURE2 fixes this order -- the unpolarized cross
  // section adds channel spins incoherently and is blind to it -- so it is
  // recorded here rather than left implicit.  ParticleCG supplies the
  // coefficients, and can reverse the order for a convention-invariance test.
  const double j1 = j1_;  // particle 1, the light one
  const double j2 = j2_;  // particle 2, the heavy one
  // The vector analyzing power is a spin-1/2 beam observable.
  if (std::fabs(j1 - 0.5) > 1.e-6) return 0.0;

  complex interference(0.0, 0.0);
  double denominator = 0.0;
  for (std::size_t j = 0; j < exitSpins_.size(); j++) {
    const double sp = exitSpins_[j];
    for (double vp = -sp; vp <= sp + 1.e-6; vp += 1.0) {
      for (double m2 = -j2; m2 <= j2 + 1.e-6; m2 += 1.0) {
        complex up(0.0, 0.0), down(0.0, 0.0);
        for (std::size_t i = 0; i < entranceSpins_.size(); i++) {
          const double s = entranceSpins_[i];
          const double nuUp = 0.5 + m2, nuDn = -0.5 + m2;
          if (std::fabs(nuUp) <= s + 1.e-6)
            up += ParticleCG(j1, j2, s, 0.5, m2, nuUp) * Get(s, nuUp, sp, vp);
          if (std::fabs(nuDn) <= s + 1.e-6)
            down += ParticleCG(j1, j2, s, -0.5, m2, nuDn) * Get(s, nuDn, sp, vp);
        }
        interference += up * std::conj(down);
        denominator += std::norm(up) + std::norm(down);
      }
    }
  }
  if (denominator <= 0.0) return 0.0;
  return 2.0 * std::imag(interference) / denominator;
}

std::vector<complex> AmplitudeMatrix::ProductBasis(std::vector<std::vector<std::pair<int, double>>> *slots) const {
  // Both channel-spin indices decomposed into the particles' projections with the same Lane-Thomas coefficients A_y
  // uses (particle 1, the light one, first):
  //   F(m3 m4; m1 m2) = sum_{s s'} (j1 m1 j2 m2|s nu)(j3 m3 j4 m4|s' nu') M(s nu -> s' nu').
  // Projections are ordered m = j, j-1, ..., -j, as in SpinObservable::TermMatrix, and a two-particle index is
  // (row of particle 1) * dim2 + (row of particle 2).
  const double j[5] = {0.0, j1_, j2_, jp1_, jp2_};
  int d[5];
  for (int p = 1; p <= 4; p++) d[p] = (int)std::lround(2.0 * j[p] + 1.0);
  const int din = d[1] * d[2], dout = d[3] * d[4];
  std::vector<complex> F((std::size_t)dout * din, complex(0.0, 0.0));
  if (slots) slots->assign(amplitudes_.size(), {});
  for (std::size_t a = 0; a < amplitudes_.size(); a++) {
    const Amplitude &am = amplitudes_[a];
    for (int r1 = 0; r1 < d[1]; r1++)
      for (int r2 = 0; r2 < d[2]; r2++) {
        const double m1 = j[1] - r1, m2 = j[2] - r2;
        if (!Same(m1 + m2, am.v)) continue;
        const double cin = ParticleCG(j[1], j[2], am.s, m1, m2, am.v);
        if (std::fabs(cin) < 1.e-14) continue;
        for (int r3 = 0; r3 < d[3]; r3++)
          for (int r4 = 0; r4 < d[4]; r4++) {
            const double m3 = j[3] - r3, m4 = j[4] - r4;
            if (!Same(m3 + m4, am.vp)) continue;
            const double cout = ParticleCG(j[3], j[4], am.sp, m3, m4, am.vp);
            if (std::fabs(cout) < 1.e-14) continue;
            const int idx = (r3 * d[4] + r4) * din + (r1 * d[2] + r2);
            F[idx] += cin * cout * am.value;
            if (slots) (*slots)[a].push_back(std::make_pair(idx, cin * cout));
          }
      }
  }
  return F;
}

std::vector<complex> AmplitudeMatrix::HeavyDensity() const {
  const int d1 = (int)std::lround(2.0 * j1_ + 1.0), d2 = (int)std::lround(2.0 * j2_ + 1.0);
  const int d3 = (int)std::lround(2.0 * jp1_ + 1.0), d4 = (int)std::lround(2.0 * jp2_ + 1.0);
  const int din = d1 * d2;
  const std::vector<complex> F = ProductBasis(nullptr);
  std::vector<complex> rho((std::size_t)d4 * d4, complex(0.0, 0.0));
  for (int r3 = 0; r3 < d3; r3++)
    for (int M = 0; M < d4; M++)
      for (int Mp = 0; Mp < d4; Mp++) {
        complex sum(0.0, 0.0);
        for (int in = 0; in < din; in++)
          sum += F[(std::size_t)(r3 * d4 + M) * din + in] * std::conj(F[(std::size_t)(r3 * d4 + Mp) * din + in]);
        rho[(std::size_t)M * d4 + Mp] += sum / (double)din;
      }
  return rho;
}

double AmplitudeMatrix::SpinObservableValue(const azure2::physics::SpinObservable &obs) const {
  return azure2::physics::SpinObservableValue(obs, j1_, j2_, jp1_, jp2_, ProductBasis(nullptr));
}

std::vector<complex> AmplitudeMatrix::SpinObservableBar(const azure2::physics::SpinObservable &obs) const {
  std::vector<complex> bar(amplitudes_.size(), complex(0.0, 0.0));
  std::vector<std::vector<std::pair<int, double>>> slots;
  const std::vector<complex> F = ProductBasis(&slots);
  std::vector<complex> g;  // dO/dF*
  azure2::physics::SpinObservableValue(obs, j1_, j2_, jp1_, jp2_, F, &g);
  // F is linear in M with real coefficients, so a slot's cotangent is the coefficient-weighted sum; the factor of
  // two is the cotangent convention AMatrixFunc uses (as in AnalyzingPowerBar).
  for (std::size_t a = 0; a < amplitudes_.size(); a++)
    for (const std::pair<int, double> &sl : slots[a]) bar[a] += 2.0 * sl.second * g[sl.first];
  return bar;
}

}  // namespace Polarization
