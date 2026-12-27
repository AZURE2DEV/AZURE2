// The line-shape integration of a capture into a broad unbound final state (LineWindow.h).
#include "LineWindow.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <sstream>
#include <stdexcept>

#include <gsl/gsl_integration.h>

#include "AChannel.h"
#include "AMatrixFunc.h"
#include "azure2/physics/CollisionMatrix.h"
#include "azure2/physics/ExternalCapture.h"
#include "azure2/physics/LevelMatrixSolver.h"
#include "ALevel.h"
#include "ChannelTable.h"
#include "CompoundSystem.h"
#include "Config.h"
#include "CoulFunc.h"
#include "GenMatrixFunc.h"
#include "JGroup.h"
#include "Kinematics.h"
#include "LevelState.h"
#include "NFIntegral.h"
#include "PPair.h"
#include "PathwayTable.h"
#include "Results.h"
#include "RunScratch.h"
#include "Site.h"
#include "SiteObservable.h"

/// The external-capture amplitude of one pathway with its parts by final-state exterior function
/// (UnitExternalCapture.cpp).
complex ExternalCapturePathwayParts(const CompoundSystem *compound, const Config &configure, int entrance,
                                    const azure2::EntrancePathways &P, const azure2::SpinGroupRow &group,
                                    const azure2::ExternalRow &pathway, double levelEnergy, double cmEnergy,
                                    complex parts[2]);

namespace azure2 {

namespace {

constexpr int kLineNodes = 48;

/// The final level of a site's capture: its group, level and its one open particle channel.
struct LineFinal {
  int aa = 0, ir = 0, j = 0, la = 0, ch = 0, exit = 0;
  const PPair *fp = nullptr;
  double thr = 0.0;
  bool ecLinked = true;  ///< false: internal capture alone, the final level found by J^pi and energy
  std::vector<std::pair<int, int>> feed;  ///< line_shape group: (capture pair, level of the final group it feeds)
};

/// The final level's energy at set-up (MeV, E_x): the energy external capture takes for it where it has the
/// external-capture link, else its energy in <levels> (the observed energy in the Brune parametrizations, the only
/// ones that serve a final level without the link).
double SetUpEnergy(const CompoundSystem *c, const LineFinal &lf) {
  const ALevel *lv = c->GetJGroup(lf.j)->GetLevel(lf.la);
  return lf.ecLinked ? lv->GetECEnergy() : lv->FileE();
}

std::string FindLineFinal(const CompoundSystem *c, int entranceKey, int exitKey, LineFinal &lf) {
  if (!c->IsPairKey(entranceKey) || !c->IsPairKey(exitKey)) return "its entrance or exit pair is not in the project";
  lf.aa = c->GetPairNumFromKey(entranceKey);
  lf.ir = c->GetPairNumFromKey(exitKey);
  const PPair *xp = c->GetPair(lf.ir);
  if (xp->GetPType() != 10) return "its exit pair (key " + std::to_string(exitKey) + ") is not a capture pair";
  const EntrancePathways &P = c->Pathways().Entrance(lf.aa);
  lf.exit = P.ExitOf(lf.ir);
  if (!lf.exit) return "its exit pair is not a decay of its entrance pair";
  for (int j = 1; j <= c->NumJGroups() && !lf.j; j++)
    for (int la = 1; la <= c->GetJGroup(j)->NumLevels(); la++)
      if (c->GetJGroup(j)->GetLevel(la)->IsECLevel() && c->GetJGroup(j)->GetLevel(la)->GetECPairNum() == lf.ir) {
        lf.j = j;
        lf.la = la;
        break;
      }
  if (!lf.j) {
    // Internal capture alone (no external capture into the pair, or external capture off for the run): the final
    // state is not linked to a level.  It is the level of the pair's J^pi whose energy in <levels> is the pair's
    // excitation energy (within 1 keV, the rule of the external-capture link, experiment::ExternalCaptureFinalStates).
    JGroup probe(xp->GetJ(2), xp->GetPi(2));
    probe.SetNucleus(xp->GetNucleus(), xp->GetNucleusZ(), xp->GetNucleusA());
    const int jn = c->IsJGroup(probe);
    int matches = 0;
    if (jn && c->GetJGroup(jn)->IsInRMatrix())
      for (int la = 1; la <= c->GetJGroup(jn)->NumLevels(); la++) {
        const ALevel *cand = c->GetJGroup(jn)->GetLevel(la);
        if (!cand->IsInRMatrix() || std::fabs(cand->FileE() - xp->GetHeavyExE()) > 1.0e-3) continue;
        matches++;
        lf.j = jn;
        lf.la = la;
      }
    if (matches != 1) {
      lf.j = lf.la = 0;
      std::ostringstream os;
      os << "its final state (J^pi = " << xp->GetJ(2) << (xp->GetPi(2) > 0 ? "+" : "-") << ", E_x = " << xp->GetHeavyExE()
         << " MeV) "
         << (matches ? "is ambiguous: more than one level of that J^pi lies"
                     : "is not a level of the project: the line shape needs that level, with its particle width,")
         << " within 1 keV of the pair's excitation energy";
      return os.str();
    }
    lf.ecLinked = false;
  }
  const JGroup *jg = c->GetJGroup(lf.j);
  const double levelEnergy = SetUpEnergy(c, lf);
  int open = 0;
  for (int ch = 1; ch <= jg->NumChannels(); ch++) {
    const PPair *p = c->GetPair(jg->GetChannel(ch)->GetPairNum());
    if (p->GetPType() != 0) continue;
    if (levelEnergy - p->GetSepE() - p->GetExE() > 0.0) {
      open++;
      lf.ch = ch;
      lf.fp = p;
      lf.thr = p->GetSepE() + p->GetExE();
    }
  }
  if (open == 0) return "its final state is bound (below every particle threshold): it has no line shape";
  if (lf.fp && lf.fp->GetHybridPotential() && azure2::physics::HasInteriorCapture(*lf.fp->GetHybridPotential()))
    return "its final state's pair has a potential with interior capture, which the line-shape integration is not built "
           "for; without line_window the final state is taken as a narrow resonance";
  if (open > 1) return "its final state lies above more than one particle threshold; the line-shape integration handles one";
  const ExitRow &exit = P.exits[lf.exit - 1];
  for (int k = 1; k <= exit.num_groups; k++) {
    const SpinGroupRow &g = P.Group(exit, k);
    for (int m = 1; m <= g.num_external; m++)
      if (P.External(g, m).final_channel != lf.ch)
        return "its external capture also runs through a closed channel of the final level, which the line-shape "
               "integration does not handle";
  }
  return "";
}

/// line_shape group: the levels of the final J^pi group that capture feeds, each through a capture pair of its own.
/// The exit pair feeds the final level; every other capture pair into the same nucleus and J^pi feeds the level of the
/// group it names (its external-capture link, else the level of <levels> within 1 keV of its excitation energy).
std::string FindFeeders(const CompoundSystem *c, LineFinal &lf) {
  lf.feed = {{lf.ir, lf.la}};
  const PPair *xp = c->GetPair(lf.ir);
  const JGroup *jg = c->GetJGroup(lf.j);
  const EntrancePathways &P = c->Pathways().Entrance(lf.aa);
  for (int p = 1; p <= c->NumPairs(); p++) {
    const PPair *pp = c->GetPair(p);
    if (p == lf.ir || pp->GetPType() != 10 || pp->GetNucleus() != xp->GetNucleus() || pp->GetJ(2) != xp->GetJ(2) ||
        pp->GetPi(2) != xp->GetPi(2))
      continue;
    const std::string name = "the capture pair key " + std::to_string(pp->GetPairKey());
    int level = 0, matches = 0;
    for (int la = 1; la <= jg->NumLevels(); la++) {
      const ALevel *lv = jg->GetLevel(la);
      if (lv->IsInRMatrix() && ((lv->IsECLevel() && lv->GetECPairNum() == p) || std::fabs(lv->FileE() - pp->GetHeavyExE()) <= 1.0e-3))
        level = la, matches++;
    }
    if (matches != 1)
      return name + " (into the final level's J^pi) names " + (matches ? "more than one level" : "no level") +
             " of the final J^pi group within 1 keV of its excitation energy; with line_shape group each such pair feeds "
             "one level of the group";
    if (level == lf.la) return name + " feeds the final level, which the exit pair feeds already";
    if (const int e = P.ExitOf(p))
      for (int k = 1; k <= P.exits[e - 1].num_groups; k++)
        if (P.Group(P.exits[e - 1], k).num_external > 0)
          return name + " has external capture: with line_shape group the final state's exterior is one scattering "
                        "state, taken once through the exit pair";
    lf.feed.push_back({p, level});
  }
  return "";
}

/// 1/N_f - 1 = sum over the particle channels of gamma~_c^2 dS_c/dE at the level energy, per unit gamma~_c^2: dS/dE
/// for an open channel, (2 mu a / hbar^2) int_a^inf W^2/W(a)^2 dr for a closed one (the same quantity,
/// ECFinalStateFactors of ExternalCaptureFinalStates.cpp).  For a final level whose N_f the state does not carry at
/// this energy: one without the external-capture link, or one whose line centre has moved.
std::vector<double> LineNFTerms(const CompoundSystem *c, const Config &configure, const LineFinal &lf, double levelEnergy) {
  const JGroup *jg = c->GetJGroup(lf.j);
  std::vector<double> terms((std::size_t)jg->NumChannels(), 0.0);
  for (int ch = 1; ch <= jg->NumChannels(); ch++) {
    const AChannel *chan = jg->GetChannel(ch);
    const PPair *p = c->GetPair(chan->GetPairNum());
    if (p->GetPType() != 0 || chan->GetRadType() != 'P') continue;
    const double e = levelEnergy - p->GetSepE() - p->GetExE();
    const int twoJ = p->SpinOrbitTwoJ(jg->GetJ());
    if (e > 0.0) {
      CoulFunc coul(p);
      terms[ch - 1] = coul.PEShift_dE(chan->GetL(), twoJ, chan->GetRadius(), e);
    } else {
      NFIntegral nf(p, chan->GetRadius());
      terms[ch - 1] = 2.0 * p->GetRedMass() * uconv * chan->GetRadius() / (hbarc * hbarc) * nf(chan->GetL(), twoJ, levelEnergy);
    }
  }
  return terms;
}

/// The excitation energy the line shape is centred on: the final level's observed energy from the CURRENT
/// parameters in the Brune parametrizations, where the level's working energy is the observed one, so that a fitted
/// final-level energy moves the line; the energy of the set-up in the formal parametrization.
double LineCentreEnergy(const CompoundSystem *c, const LevelState &state, const Config &configure, const LineFinal &lf) {
  const double setUp = SetUpEnergy(c, lf);
  if (!(configure.paramMask & Config::USE_BRUNE_FORMALISM)) return setUp;
  const double working = state.E(lf.j, lf.la);
  return working != 0.0 ? working : setUp;  // 0: the working values are not filled yet
}

/// The final level's observed reduced width amplitude in its open channel, gamma~ N_f^(1/2), from the current
/// parameters.  With the external-capture link the state carries N_f, at the energy of the set-up; without the link,
/// or once the line centre has moved away from that energy, 1/N_f = 1 + sum_c gamma~_c^2 dS_c/dE (`nfTerms`, at the
/// centre) is formed here.
double LineObservedAmplitude(const CompoundSystem *c, const LevelState &state, const Config &configure, const LineFinal &lf,
                             double centre, const std::vector<double> &nfTerms) {
  const bool brune = !!(configure.paramMask & Config::USE_BRUNE_FORMALISM);
  if (lf.ecLinked && (!brune || centre == SetUpEnergy(c, lf)))
    return state.ECGamma(lf.j, lf.la, lf.ch) * state.SqrtNF(lf.j, lf.la);
  auto amplitude = [&](int ch) { return lf.ecLinked ? state.ECGamma(lf.j, lf.la, ch) : state.Gamma(lf.j, lf.la, ch); };
  double sum = 1.0;
  for (std::size_t ch = 0; ch < nfTerms.size(); ch++)
    if (nfTerms[ch] != 0.0) sum += std::pow(amplitude((int)ch + 1), 2.0) * nfTerms[ch];
  return amplitude(lf.ch) / std::sqrt(sum);
}

std::uint64_t Bits(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  return b;
}

/// The nodes of `site` around the line centre `centre`, made (throws std::runtime_error where they cannot be).
std::shared_ptr<const LineNodeSet> MakeLineNodes(const Site &site, const CompoundSystem *c, const LevelState &state,
                                                 const Config &configure, const LineFinal &lf, double centre) {
  auto set = std::make_shared<LineNodeSet>();
  set->centre = centre;
  set->nfTerms = LineNFTerms(c, configure, lf, centre);
  const JGroup *jg = c->GetJGroup(lf.j);
  const AChannel *fc = jg->GetChannel(lf.ch);
  const int l = fc->GetL(), twoJ = lf.fp->SpinOrbitTwoJ(jg->GetJ());
  const double a = fc->GetRadius();
  CoulFunc coul(lf.fp);
  const double ER = centre - lf.thr;
  if (!(ER > 0.0)) throw std::runtime_error("line_window: the final level's energy has moved below its particle threshold.");
  const double gt = LineObservedAmplitude(c, state, configure, lf, centre, set->nfTerms);
  const double gam = 2.0 * coul.Penetrability(l, twoJ, a, ER) * gt * gt;
  if (!(gam > 0.0)) throw std::runtime_error("line_window: the final level has no width in its open channel.");
  const PPair *entrancePair = c->GetPair(lf.aa);
  const double inEnergy = site.GetCMEnergy() + entrancePair->GetSepE() + entrancePair->GetExE();
  const double W = site.GetLineWindow() * 1e-3;
  double lo = std::max(ER - W, 1e-3);
  const double hi = std::min(ER + W, inEnergy - lf.thr - 1e-3);
  // the outgoing-wave limit of the narrow resonance: no node within about a keV of a charged threshold
  while (lo < hi && Kinematics::Channel(lf.fp).Eta(lo) > 100.0) lo *= 1.05;
  if (!(hi > lo)) return set;
  const std::unique_ptr<gsl_integration_glfixed_table, void (*)(gsl_integration_glfixed_table *)> gl(
      gsl_integration_glfixed_table_alloc(kLineNodes), gsl_integration_glfixed_table_free);
  const double t0 = std::atan(2.0 * (lo - ER) / gam), t1 = std::atan(2.0 * (hi - ER) / gam);
  const double twoMuH2 = 2.0 * lf.fp->GetRedMass() * uconv / (hbarc * hbarc);
  const EntrancePathways &P = c->Pathways().Entrance(lf.aa);
  const ExitRow &exit = P.exits[lf.exit - 1];
  for (std::size_t i = 0; i < gl->n; i++) {
    double t, w;
    gsl_integration_glfixed_point(t0, t1, i, &t, &w, gl.get());
    LineNodeData n;
    n.ef = ER + 0.5 * gam * std::tan(t);
    n.weight = w * 0.5 * gam / (std::cos(t) * std::cos(t));
    n.sqrtDens = std::sqrt(twoMuH2 / (pi * std::sqrt(twoMuH2 * n.ef)));
    const CoulWaves cw = coul(l, twoJ, a, n.ef);
    n.Fa = cw.F;
    n.Ga = cw.G;
    n.P = coul.Penetrability(l, twoJ, a, n.ef);
    n.S = coul.PEShift(l, twoJ, a, n.ef);
    n.parts.resize((std::size_t)exit.num_groups);
    for (int k = 1; k <= exit.num_groups; k++) {
      const SpinGroupRow &g = P.Group(exit, k);
      n.parts[k - 1].resize((std::size_t)g.num_external);
      for (int m = 1; m <= g.num_external; m++) {
        complex pp[2];
        ExternalCapturePathwayParts(c, configure, lf.aa, P, g, P.External(g, m), lf.thr + n.ef, site.GetCMEnergy(), pp);
        n.parts[k - 1][m - 1] = std::make_pair(pp[0], pp[1]);
      }
    }
    if (site.IsLineGroup())  // the channel functions of the final group's level matrix (the open channel's as above)
      for (int ch = 1; ch <= jg->NumChannels(); ch++) {
        const AChannel *chan = jg->GetChannel(ch);
        const PPair *p = c->GetPair(chan->GetPairNum());
        ChannelTable::Row row{0.0, 0.0};
        if (ch == lf.ch)
          row.P = n.P, row.S = n.S;
        else if (p->GetPType() == 0 && chan->GetRadType() == 'P')
          row = ChannelTable::Compute(p, chan->GetL(), p->SpinOrbitTwoJ(jg->GetJ()), chan->GetRadius(),
                                      chan->GetPhaseRadius(), lf.thr + n.ef - p->GetSepE() - p->GetExE(), configure);
        n.groupS.push_back(row.S);
        n.groupP.push_back(row.P);
      }
    set->nodes.push_back(std::move(n));
  }
  return set;
}

/// The nodes of `site` at `centre`: the run's, made and kept when the run has none (the newest two centres stay).
std::shared_ptr<const LineNodeSet> LineNodesOf(const Site &site, const CompoundSystem *c, const LevelState &state,
                                               const Config &configure, const LineFinal &lf, double centre) {
  LineNodeStore &store = configure.scratch->lineNodes;
  const std::vector<double> key = {(double)site.GetEntranceKey(), (double)site.GetExitKey(), site.GetCMEnergy(),
                                   site.GetLineWindow()};
  {
    std::lock_guard<std::mutex> lock(store.mutex);
    const auto found = store.sets.find(key);
    if (found != store.sets.end())
      for (const std::shared_ptr<const LineNodeSet> &s : found->second)
        if (Bits(s->centre) == Bits(centre)) return s;
  }
  std::shared_ptr<const LineNodeSet> made = MakeLineNodes(site, c, state, configure, lf, centre);  // outside the lock
  std::lock_guard<std::mutex> lock(store.mutex);
  std::vector<std::shared_ptr<const LineNodeSet>> &kept = store.sets[key];
  for (const std::shared_ptr<const LineNodeSet> &s : kept)
    if (Bits(s->centre) == Bits(centre)) return s;  // another thread made it meanwhile
  if (kept.size() >= 2) kept.erase(kept.begin());
  kept.push_back(made);
  return made;
}

}  // namespace

std::string LineWindowProblem(int entranceKey, int exitKey, bool otherObservable, bool group, const CompoundSystem *compound,
                              const Config &configure) {
  const PPair *in = compound->GetPairFromKey(entranceKey);  // (an unknown key is refused below)
  if (in ? compound->Mode(in->GetNucleus()).rmc : compound->Modes().AnyRmc()) return "the RMC formalism is not supported";
  if (group && (!(configure.paramMask & Config::USE_BRUNE_FORMALISM) || (configure.paramMask & Config::USE_PARK_FORMALISM)))
    return "line_shape group is built for the Brune parametrization only";
  if (group && !(configure.paramMask & Config::USE_AMATRIX)) return "line_shape group is built for the A-matrix route only";
  if (otherObservable)
    return "only a capture cross section (angle-integrated or differential) or analysing power can be integrated over "
           "the line shape";
  LineFinal lf;
  const std::string why = FindLineFinal(compound, entranceKey, exitKey, lf);
  // Without the external-capture link nothing keeps the observed energy and amplitude of a final state whose formal
  // parameters differ from them.
  if (lf.j && !lf.ecLinked && !(configure.paramMask & Config::USE_BRUNE_FORMALISM)) {
    // the boundary conditions are taken at the lowest level of a group: its formal parameters are its observed ones
    const JGroup *jg = compound->GetJGroup(lf.j);
    bool lowest = true;
    for (int la = 1; la <= jg->NumLevels(); la++)
      if (la != lf.la && jg->GetLevel(la)->IsInRMatrix() && jg->GetLevel(la)->FileE() < jg->GetLevel(lf.la)->FileE())
        lowest = false;
    if (!lowest)
      return "without external capture into its pair, the formal parametrization (--no-brune) serves only a final "
             "state that is the lowest level of its J^pi group (the one the boundary conditions are taken at); use the "
             "Brune parametrization, or switch external capture on for the pair";
  }
  if (why.empty() && group) return FindFeeders(compound, lf);
  return why;
}

std::string LineWindowProblem(const Site &site, const CompoundSystem *compound, const Config &configure) {
  return LineWindowProblem(site.GetEntranceKey(), site.GetExitKey(), site.IsAngularDist() || site.IsPhase() || site.IsTHM(),
                           site.IsLineGroup(), compound, configure);
}

namespace {

/// The one-level parameters of the final level at the line centre, as the nodes read them: E_R, the observed
/// amplitude g~, S(E_R), the formal gamma^2 and s = sqrt(2 mu a)/hbar; the excitation energy of the entrance.
struct LineLevel {
  double ER = 0.0, gt = 0.0, SR = 0.0, g2 = 0.0, s = 0.0, inEnergy = 0.0;
};

LineLevel LineLevelOf(const CompoundSystem *c, const Site &site, const LineFinal &lf, double centre, double gt) {
  const JGroup *jg = c->GetJGroup(lf.j);
  const AChannel *fc = jg->GetChannel(lf.ch);
  const int l = fc->GetL(), twoJ = lf.fp->SpinOrbitTwoJ(jg->GetJ());
  const double a = fc->GetRadius();
  CoulFunc coul(lf.fp);
  LineLevel L;
  L.ER = centre - lf.thr;
  L.gt = gt;
  L.SR = coul.PEShift(l, twoJ, a, L.ER);
  const double dSR = coul.PEShift_dE(l, twoJ, a, L.ER);
  if (!(1.0 - gt * gt * dSR > 0.0) || gt == 0.0)
    throw std::runtime_error("line_window: the final level's reduced width has no formal (one-level) equivalent.");
  L.g2 = gt * gt / (1.0 - gt * gt * dSR);
  L.s = std::sqrt(2.0 * lf.fp->GetRedMass() * uconv * a) / hbarc;
  const PPair *entrancePair = c->GetPair(lf.aa);
  L.inEnergy = site.GetCMEnergy() + entrancePair->GetSepE() + entrancePair->GetExE();
  return L;
}

/// The node `n` as the T-matrix builders read it, for the final level `L`.
void SetLineNode(const LineFinal &lf, const LineLevel &L, const LineNodeData &n, LineNode &node) {
  const double dR = std::atan2(n.P * L.g2, L.ER - n.ef - L.g2 * (n.S - L.SR));
  const double d = dR - std::atan2(n.Fa, n.Ga);
  const double cd = std::cos(d), sd = std::sin(d);
  node.photonEnergy = L.inEnergy - (lf.thr + n.ef);
  node.amp = n.sqrtDens * (cd * n.Fa + sd * n.Ga) / (L.gt * L.s);
  node.ec.resize(n.parts.size());
  for (std::size_t k = 0; k < n.parts.size(); k++) {
    node.ec[k].resize(n.parts[k].size());
    for (std::size_t m = 0; m < n.parts[k].size(); m++)
      node.ec[k][m] = n.sqrtDens * (cd * n.parts[k][m].first + sd * n.parts[k][m].second);
  }
}

/// line_shape group: the final J^pi group at the current parameters, as the nodes read it (its levels in the
/// R-matrix and their Brune parameters; n_mu of each fed level, LineWindow.h).
struct LineGroup {
  int nl = 0, nc = 0;
  std::vector<double> E, gamma, shift, d1, d2, boundary;  ///< per level; per level and channel (row-major); per channel
  std::vector<char> rad;
  std::vector<std::pair<int, int>> feed;  ///< (capture pair, position of its level among the levels)
  std::vector<double> norm;               ///< n_mu of each fed level
  double k1 = 0.0;                        ///< sqrt(a) / s of the open channel, a its radius
};

LineGroup LineGroupOf(const CompoundSystem *c, const LevelState &state, const Config &configure, const LineFinal &lf,
                      double centre, double s) {
  const JGroup *jg = c->GetJGroup(lf.j);
  LineGroup g;
  g.nc = jg->NumChannels();
  std::vector<int> levels;
  for (int la = 1; la <= jg->NumLevels(); la++)
    if (jg->GetLevel(la)->IsInRMatrix()) levels.push_back(la);
  g.nl = (int)levels.size();
  const std::size_t cells = (std::size_t)g.nl * g.nc;
  g.E.resize(g.nl);
  g.gamma.resize(cells), g.shift.resize(cells), g.d1.resize(cells), g.d2.resize(cells);
  for (int i = 0; i < g.nl; i++) {
    g.E[i] = state.E(lf.j, levels[i]);
    for (int ch = 1; ch <= g.nc; ch++) {
      const std::size_t at = (std::size_t)i * g.nc + ch - 1;
      g.gamma[at] = state.Gamma(lf.j, levels[i], ch);
      g.shift[at] = state.Shift(lf.j, levels[i], ch);
      g.d1[at] = state.ShiftDerivative(lf.j, levels[i], ch);
      g.d2[at] = state.ShiftSecondDerivative(lf.j, levels[i], ch);
    }
  }
  g.boundary.assign(g.nc, 0.0);
  g.rad.resize(g.nc);
  for (int ch = 1; ch <= g.nc; ch++) {
    const AChannel *chan = jg->GetChannel(ch);
    g.rad[ch - 1] = chan->GetRadType();
    if (g.rad[ch - 1] != 'P') continue;
    for (int i = 0; i < g.nl; i++)
      if (std::fabs(g.gamma[(std::size_t)i * g.nc + ch - 1]) >= azure2::physics::kWidthCutoff) {
        g.boundary[ch - 1] = chan->GetBoundaryCondition();
        break;
      }
  }
  for (const std::pair<int, int> &f : lf.feed) {
    const int i = (int)(std::find(levels.begin(), levels.end(), f.second) - levels.begin());
    double norm;
    if (f.second == lf.la && lf.ecLinked && centre == SetUpEnergy(c, lf)) {
      norm = 1.0 / state.SqrtNF(lf.j, lf.la);  // the state's N_f, as LineObservedAmplitude takes it
    } else {
      const std::vector<double> terms = LineNFTerms(c, configure, lf, g.E[i]);
      double sum = 1.0;
      for (int ch = 0; ch < g.nc; ch++) sum += std::pow(g.gamma[(std::size_t)i * g.nc + ch], 2.0) * terms[ch];
      norm = std::sqrt(sum);
    }
    g.feed.push_back({f.first, i});
    g.norm.push_back(norm);
  }
  g.k1 = std::sqrt(jg->GetChannel(lf.ch)->GetRadius()) / s;
  return g;
}

/// line_shape group: the node `n` from the group's level matrix at E_f (LineWindow.h).
void SetGroupNode(const LineFinal &lf, const LineLevel &L, const LineGroup &g, const LineNodeData &n, LineNode &node) {
  std::vector<complex> lo(g.nc, complex(0.0, 0.0));  // a photon channel has no term in the level matrix
  for (int ch = 1; ch <= g.nc; ch++) {
    if (g.rad[ch - 1] != 'P') continue;
    if (ch != lf.ch && n.groupP[ch - 1] > 0.0)
      throw std::runtime_error("line_window: with line_shape group the window reaches a second open particle channel of "
                               "the final J^pi group.");
    lo[ch - 1] = complex(n.groupS[ch - 1] - g.boundary[ch - 1], n.groupP[ch - 1]);
  }
  azure2::physics::LevelMatrixTables t;
  t.n = g.nl, t.nc = g.nc;
  t.E = g.E.data(), t.gamma = g.gamma.data(), t.shift = g.shift.data(), t.shift_d1 = g.d1.data(), t.shift_d2 = g.d2.data();
  t.lo = lo.data(), t.boundary = g.boundary.data(), t.rad_type = g.rad.data();
  t.brune = true;
  azure2::physics::LevelMatrixSolver::matrix_c M;
  azure2::physics::fill_level_matrix(t, lf.thr + n.ef, M);
  azure2::physics::LevelMatrixSolver solver;
  if (!solver.Decompose(M)) throw std::runtime_error("line_window: the final J^pi group's level matrix is singular.");
  std::vector<complex> w(g.nl);
  for (int i = 0; i < g.nl; i++) w[i] = g.gamma[(std::size_t)i * g.nc + lf.ch - 1];
  solver.Solve(w.data());
  complex gw(0.0, 0.0);
  for (int i = 0; i < g.nl; i++) gw += g.gamma[(std::size_t)i * g.nc + lf.ch - 1] * w[i];
  // w = e^{i d} x a real vector; 1 + i P g~^T w = cos d e^{i d}, d the group's resonant phase
  const double dR = std::arg(1.0 + complex(0.0, n.P) * gw);
  const complex unphase = std::polar(1.0, -dR);
  const double d = dR - std::atan2(n.Fa, n.Ga);
  const double cd = std::cos(d), sd = std::sin(d);
  // sqrt(k_f a)/s: sqrtDens = sqrt(2 mu/(pi hbar^2 k_f)), so k_f = 2 mu/(pi hbar^2 sqrtDens^2)
  const double kf = 2.0 * lf.fp->GetRedMass() * uconv / (hbarc * hbarc) / (pi * n.sqrtDens * n.sqrtDens);
  const double base = n.sqrtDens * std::sqrt(kf) * g.k1 * std::sqrt(n.P);
  node.photonEnergy = L.inEnergy - (lf.thr + n.ef);
  node.amp = 1.0;
  node.feed.clear();
  for (std::size_t f = 0; f < g.feed.size(); f++)
    node.feed.push_back({g.feed[f].first, base * g.norm[f] * std::real(unphase * w[g.feed[f].second])});
  node.ec.resize(n.parts.size());
  for (std::size_t k = 0; k < n.parts.size(); k++) {
    node.ec[k].resize(n.parts[k].size());
    for (std::size_t m = 0; m < n.parts[k].size(); m++)
      node.ec[k][m] = n.sqrtDens * (cd * n.parts[k][m].first + sd * n.parts[k][m].second);
  }
}

/// The entrance's excitation energy and s = sqrt(2 mu a)/hbar of the open channel: what a node of the group line
/// shape takes of LineLevel (whose one-level parameters it does not need).
LineLevel GroupLineLevelOf(const CompoundSystem *c, const Site &site, const LineFinal &lf) {
  LineLevel L;
  L.s = std::sqrt(2.0 * lf.fp->GetRedMass() * uconv * c->GetJGroup(lf.j)->GetChannel(lf.ch)->GetRadius()) / hbarc;
  const PPair *entrancePair = c->GetPair(lf.aa);
  L.inEnergy = site.GetCMEnergy() + entrancePair->GetSepE() + entrancePair->GetExE();
  return L;
}

/// node(weight) for each node of `set`, active in `func` with its T-matrix built.  Leaves the T-matrix of the last
/// node in `func`, and no node active.
template <class Visit>
void VisitLineNodes(GenMatrixFunc &func, Site *site, const LineFinal &lf, double centre, const LineNodeSet &set,
                    double gt, Visit visit) {
  if (set.nodes.empty()) return;
  const bool group = !lf.feed.empty();
  const LineLevel L = group ? GroupLineLevelOf(func.compound(), *site, lf) : LineLevelOf(func.compound(), *site, lf, centre, gt);
  const LineGroup g = group ? LineGroupOf(func.compound(), func.state(), func.configure(), lf, centre, L.s) : LineGroup();
  LineNode node;
  func.SetActiveLineNode(&node);
  try {
    for (const LineNodeData &n : set.nodes) {
      if (group)
        SetGroupNode(lf, L, g, n, node);
      else
        SetLineNode(lf, L, n, node);
      func.RecalculateTMatrix(site);
      visit(n.weight);
    }
  } catch (...) {
    func.SetActiveLineNode(nullptr);
    throw;
  }
  func.SetActiveLineNode(nullptr);
}

/// The slots of a site's record that hold its layout rather than values, kept (not summed) over the nodes: the count
/// of a Legendre record; of an analysing power (ay_record, capture form) its offset, form, orders and beam spin and the
/// count of the cross section's record after it.
std::vector<char> LayoutSlots(const Site &site, const double *rec, std::size_t length) {
  std::vector<char> layout(length, 0);
  if (!site.HasAngularPart()) return layout;
  const std::size_t a = Results::AngularOffset();
  layout[a] = 1;
  if (site.IsAnalyzingPower()) {
    using namespace ay_record;
    for (int i : {kForm, kElastic, kNumOrders, kBeamSpin})
      if (a + i < length) layout[a + i] = 1;
    const double w = rec[a + kWeight];
    if (std::isfinite(w) && a + (std::size_t)w < length) layout[a + (std::size_t)w] = 1;
  }
  return layout;
}

/// The site's record: the weighted sum of the nodes' records for the final level at `centre` with amplitude `gt`.  An
/// analysing power is a ratio: its record's sums add over the nodes, and the value is that of the summed record.
void WriteLine(GenMatrixFunc &func, Site *site, Results &results, const LineFinal &lf, double centre,
               const LineNodeSet &set, double gt) {
  const std::size_t length = site->RecordLength();
  std::vector<double> sum(length, 0.0), kept(length, 0.0);
  std::vector<char> layout;
  VisitLineNodes(func, site, lf, centre, set, gt, [&](double weight) {
    func.CalculateCrossSection(site, results);
    const double *rec = site->Record(results);
    if (layout.empty()) layout = LayoutSlots(*site, rec, length);
    for (std::size_t i = 0; i < length; i++)
      if (layout[i])
        kept[i] = std::max(kept[i], rec[i]);
      else
        sum[i] += weight * rec[i];
  });
  double *rec = site->Record(results);
  for (std::size_t i = 0; i < length; i++) rec[i] = (!layout.empty() && layout[i]) ? kept[i] : sum[i];
  if (site->IsAnalyzingPower() && !site->IsSubPoint()) {
    const double value = site->AnalyzingPowerFor(*site, 0, results);
    site->SetAnalyzingPower(results, value);
    site->SetFitCrossSection(results, value);
  }
}

/// The final level of a site that passed LineWindowProblem (throws what it says otherwise).
LineFinal CheckedLineFinal(const Site &site, const CompoundSystem *c, const Config &configure) {
  const std::string why = LineWindowProblem(site, c, configure);
  if (!why.empty()) throw std::runtime_error("line_window: " + why + ".");
  LineFinal lf;
  FindLineFinal(c, site.GetEntranceKey(), site.GetExitKey(), lf);
  if (site.IsLineGroup()) FindFeeders(c, lf);
  return lf;
}

}  // namespace

void LineWindowCrossSection(GenMatrixFunc &func, Site *site, Results &results) {
  const CompoundSystem *c = func.compound();
  const LevelState &state = func.state();
  const Config &configure = func.configure();
  const LineFinal lf = CheckedLineFinal(*site, c, configure);
  const double centre = LineCentreEnergy(c, state, configure, lf);
  const std::shared_ptr<const LineNodeSet> set = LineNodesOf(*site, c, state, configure, lf, centre);
  WriteLine(func, site, results, lf, centre, *set, LineObservedAmplitude(c, state, configure, lf, centre, set->nfTerms));
}

void ForEachLineNode(GenMatrixFunc &func, Site *site, const std::function<void(double)> &node) {
  const CompoundSystem *c = func.compound();
  const LevelState &state = func.state();
  const Config &configure = func.configure();
  const LineFinal lf = CheckedLineFinal(*site, c, configure);
  const double centre = LineCentreEnergy(c, state, configure, lf);
  const std::shared_ptr<const LineNodeSet> set = LineNodesOf(*site, c, state, configure, lf, centre);
  VisitLineNodes(func, site, lf, centre, *set, LineObservedAmplitude(c, state, configure, lf, centre, set->nfTerms), node);
}

void LineWindowCrossSectionAt(GenMatrixFunc &func, Site *site, Results &results, double dCentre, double dLogAmplitude) {
  const CompoundSystem *c = func.compound();
  const LevelState &state = func.state();
  const Config &configure = func.configure();
  const LineFinal lf = CheckedLineFinal(*site, c, configure);
  const double centre = LineCentreEnergy(c, state, configure, lf) + dCentre;
  // a moved centre has its own nodes, made here and not kept (the run keeps those of its evaluations)
  const std::shared_ptr<const LineNodeSet> set = dCentre != 0.0 ? MakeLineNodes(*site, c, state, configure, lf, centre)
                                                                : LineNodesOf(*site, c, state, configure, lf, centre);
  const double gt = LineObservedAmplitude(c, state, configure, lf, centre, set->nfTerms);
  WriteLine(func, site, results, lf, centre, *set, gt * (1.0 + dLogAmplitude));
}

LineShapeChain LineShapeChainOf(const Site &site, const CompoundSystem *c, const LevelState &state, const Config &configure) {
  const LineFinal lf = CheckedLineFinal(site, c, configure);
  const bool brune = !!(configure.paramMask & Config::USE_BRUNE_FORMALISM);
  const double centre = LineCentreEnergy(c, state, configure, lf);
  const JGroup *jg = c->GetJGroup(lf.j);
  LineShapeChain chain;
  chain.group = lf.j;
  chain.level = lf.la;
  chain.energy = brune && state.E(lf.j, lf.la) != 0.0;
  chain.dLogAmplitude.assign((std::size_t)jg->NumChannels(), 0.0);
  // g~ = g_f / sqrt(N), N = n0 + sum_d A_d g_d^2:  d ln g~ / d g_d = delta_df / g_f - A_d g_d / N
  double gf = 0.0;
  if (lf.ecLinked && (!brune || centre == SetUpEnergy(c, lf))) {
    // N_f of the state, at the energy of the set-up (the terms of AMatrixFunc::TBarAdjoint)
    const ALevel *level = jg->GetLevel(lf.la);
    const bool park = (configure.paramMask & Config::USE_PARK_FORMALISM) && level->IsInRMatrix();
    const double invN = std::pow(state.SqrtNF(lf.j, lf.la), 2.0);
    gf = state.ECGamma(lf.j, lf.la, lf.ch);
    const int numNF = level->NumNFIntegrals(), numD = park ? jg->NumChannels() : numNF;
    for (int d = 1; d <= numD; d++) {
      const PPair *pd = c->GetPair(jg->GetChannel(d)->GetPairNum());
      double Ad = (d <= numNF) ? azure2::physics::bound_state_coefficient(jg->GetChannel(d)->GetRadius(), pd->GetRedMass()) *
                                     level->GetNFIntegral(d)
                               : 0.0;
      if (park && jg->GetChannel(d)->GetRadType() == 'P' && pd->GetPType() == 0) Ad -= state.ShiftDerivative(lf.j, lf.la, d);
      chain.dLogAmplitude[d - 1] = -Ad * state.ECGamma(lf.j, lf.la, d) * invN;
    }
  } else {
    const std::vector<double> nfTerms = LineNFTerms(c, configure, lf, centre);
    auto amplitude = [&](int ch) { return lf.ecLinked ? state.ECGamma(lf.j, lf.la, ch) : state.Gamma(lf.j, lf.la, ch); };
    double sum = 1.0;
    for (std::size_t ch = 0; ch < nfTerms.size(); ch++)
      if (nfTerms[ch] != 0.0) sum += std::pow(amplitude((int)ch + 1), 2.0) * nfTerms[ch];
    gf = amplitude(lf.ch);
    for (std::size_t ch = 0; ch < nfTerms.size(); ch++)
      chain.dLogAmplitude[ch] = -nfTerms[ch] * amplitude((int)ch + 1) / sum;
  }
  if (gf != 0.0) chain.dLogAmplitude[lf.ch - 1] += 1.0 / gf;
  // the steps of the differences: a small part of the line's width in E_R, of the amplitude in g~
  const AChannel *fc = jg->GetChannel(lf.ch);
  CoulFunc coul(lf.fp);
  const double gt = LineObservedAmplitude(c, state, configure, lf, centre, LineNFTerms(c, configure, lf, centre));
  const double width = 2.0 * coul.Penetrability(fc->GetL(), lf.fp->SpinOrbitTwoJ(jg->GetJ()), fc->GetRadius(), centre - lf.thr) * gt * gt;
  chain.centreStep = std::min(1.0e-5, std::max(1.0e-8, 1.0e-3 * width));
  chain.amplitudeStep = 1.0e-4;
  return chain;
}

}  // namespace azure2

double GenMatrixFunc::ExitSqrtPenetrability(Site *point, int jNum, int chNum) const {
  if (lineNode_) {
    const AChannel *exitChannel = compound()->GetJGroup(jNum)->GetChannel(chNum);
    if (compound()->GetPair(exitChannel->GetPairNum())->GetPType() == 10)
      return lineNode_->photonEnergy > 0.0
                 ? lineNode_->amp * pow(lineNode_->photonEnergy / hbarc, (double)exitChannel->GetL() + 0.5)
                 : 0.0;
  }
  return point->GetSqrtPenetrability(jNum, chNum);
}

complex GenMatrixFunc::ExternalElementAt(int k, int m, const complex &element) const {
  return lineNode_ ? lineNode_->ec[k - 1][m - 1] : element;
}

complex AMatrixFunc::LineFedBilinear(int jNum, int chNum, int chpNum) {
  const azure2::LineNode *node = ActiveLineNode();
  const JGroup *jg = compound()->GetJGroup(jNum);
  const AChannel *x = jg->GetChannel(chpNum);
  if (!node || node->feed.empty() || compound()->GetPair(x->GetPairNum())->GetPType() != 10)
    return GetUBilinear(jNum, chNum, chpNum);
  // line_shape group: the photon channel of the same multipole into each fed level's capture pair, times that
  // level's amplitude (LineWindow.h)
  complex sum(0.0, 0.0);
  for (const std::pair<int, double> &f : node->feed)
    for (int c = 1; c <= jg->NumChannels(); c++) {
      const AChannel *y = jg->GetChannel(c);
      if (y->GetPairNum() == f.first && y->GetL() == x->GetL() && y->GetRadType() == x->GetRadType() && y->GetS() == x->GetS()) {
        sum += f.second * GetUBilinear(jNum, chNum, c);
        break;
      }
    }
  return sum;
}
