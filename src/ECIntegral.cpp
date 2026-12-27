#include "Kinematics.h"
#include "ECIntegral.h"
#include "InteriorTermsRow.h"
#include "ChannelFunc.h"
#include "AngCoeff.h"
#include "EffectiveCharge.h"
#include "Config.h"
#include <math.h>
#include <gsl/gsl_integration.h>
#include <assert.h>
#include <cmath>
#include <map>
#include <stdexcept>
#include <vector>

#include "RunScratch.h"

extern double DoubleFactorial(int);

/*
 * The FW and GW integrands share their two expensive quantities at each radius, the Coulomb functions and the scaled
 * bound-state Whittaker (Params::fgMemo).  They are identical apart from a final F vs G, and GSL evaluates them at
 * bit-identical abscissae (same Gauss-Kronrod nodes, same variable transform), so the first integrand to reach an x
 * computes both and stores them, the second reads them back: the result is byte-identical to two independent passes.
 * The memo belongs to the integral's parameters and is cleared at the start of each FW/GW Integrate().
 */

ECIntegral::ECIntegral(const PPair *pPair, const Config &configure, double radius)
    : scratch_(configure.scratch->ForThisThread().ec), radius_(radius) {
  params_.coulFunc = std::make_unique<CoulFunc>(pPair);
  // The terms of one l_i and energy share their radii (not in the reaction-rate mode, whose energies never recur).
  if (!(configure.paramMask & Config::CALCULATE_REACTION_RATE)) params_.coulFunc->SetRadialMemo(&scratch_.radial);
  params_.whitFunc = std::make_unique<WhitFunc>(pPair);
  params_.whitFunc->SetScaledMemo(&scratch_.whittaker, configure.profile);
  params_.useLongWavelengthApprox = !!(configure.paramMask & Config::USE_LONGWAVELENGTH_APPROX);
  params_.useChargeFunction = false;  // set per term in CalculateDirect
  pair_ = pPair;
  configure_ = &configure;
}

/*!
 * Computes (or reuses) the shared FW/GW quantities at x: the Coulomb functions
 * and the scaled bound-state Whittaker.  File-scope helper; ECIntegral::Params
 * is public so it can be named here.
 */
static ECIntegral::Params::FG fgEvaluate(double x, ECIntegral::Params *params) {
  auto it = params->fgMemo.find(x);
  if (it != params->fgMemo.end()) return it->second;
  struct CoulWaves coul = params->coulFunc->operator()(params->liValue, params->twoJi, x, params->pairEnergy);
  double sOut;
  double mOut = params->whitFunc->ScaledMemo(params->lfValue, params->twoJf, x, params->bindingEnergy, sOut);
  double exponent = sOut - params->log10RefOut;
  double whit = (exponent < -280.0) ? 0.0 : mOut * pow(10.0, exponent);
  ECIntegral::Params::FG e = {coul.F, coul.G, whit};
  params->fgMemo[x] = e;
  return e;
}

double ECIntegral::FWIntegrand(double x, void *p) {
  Params *params = (Params *)p;
  ECIntegral::Params::FG e = fgEvaluate(x, params);
  double returnValue = e.F * e.whit * pow(x, params->multLValue);
  return params->useChargeFunction ? params->effectiveCharge->operator()(x) * returnValue : returnValue;
}

double ECIntegral::GWIntegrand(double x, void *p) {
  Params *params = (Params *)p;
  ECIntegral::Params::FG e = fgEvaluate(x, params);
  double returnValue = e.G * e.whit * pow(x, params->multLValue);
  return params->useChargeFunction ? params->effectiveCharge->operator()(x) * returnValue : returnValue;
}

double ECIntegral::WWIntegrand(double x, void *p) {
  Params *params = (Params *)p;
  WhitFunc *theWhitFunc = (params->whitFunc.get());
  int liValue = (params->liValue);
  int lfValue = (params->lfValue);
  int multLValue = (params->multLValue);
  double pairEnergy = (params->pairEnergy);
  double bindingEnergy = (params->bindingEnergy);

  double returnValue;
  if (params->useScaledWhittaker) {
    // Both Whittaker factors can be ~1e-500 here.  Evaluate them with their
    // powers of ten kept separate and subtract the reference decades measured
    // at the channel radius, so the integrand is O(1) where it matters.  The
    // common scale is put back by the caller.
    double sIn, sOut;
    double mIn = theWhitFunc->Scaled(liValue, params->twoJi, x, fabs(pairEnergy), sIn);
    double mOut = theWhitFunc->ScaledMemo(lfValue, params->twoJf, x, fabs(bindingEnergy), sOut);  // final state: memo (3b (ii))
    double exponent = sIn + sOut - params->log10RefIn - params->log10RefOut;
    if (exponent < -280.0) return 0.0;  // genuinely negligible
    returnValue = mIn * mOut * pow(10.0, exponent) * pow(x, multLValue);
  } else {
    double whitIn = theWhitFunc->operator()(liValue, params->twoJi, x, fabs(pairEnergy));
    double whitOut = theWhitFunc->operator()(lfValue, params->twoJf, x, fabs(bindingEnergy));
    returnValue = whitIn * whitOut * pow(x, multLValue);
  }
  return params->useChargeFunction ? params->effectiveCharge->operator()(x) * returnValue : returnValue;
}

namespace {
// The GSL workspace of the integrals is the run's per-thread scratch (ECScratch::workspace): allocating and freeing
// a 1000-element workspace on every external-capture integral showed up as ~8% of a reaction-rate profile.

/* ------------------------------------------------------------------------
 * Fixed radial grid + cached final-state Whittaker, used ONLY for the reaction
 * rate (FW/GW branch).
 *
 * In the rate the radial integral is evaluated at thousands of incident
 * energies.  The final-state Whittaker whit(lf, r, bindingEnergy) does NOT
 * depend on the incident energy (bindingEnergy is the bound level's energy,
 * fixed), yet it was the dominant cost (~85% of runtime when it was GSL's U; it is physics/coulomb's whittaker
 * now, docs/upgrade/coulomb.md section 1.4) and
 * the adaptive qagiu recomputes it from scratch every time because it samples
 * different radii at each energy.
 *
 * Replacing qagiu with a FIXED Gauss-Laguerre radial grid makes the sample
 * radii energy-independent, so the final Whittaker on that grid is computed
 * once and reused for every energy.  Only the entrance Coulomb function (which
 * does depend on energy, ~10% of cost) is recomputed per energy.
 *
 * Gauss-Laguerre integrates weight (x-a)^0 exp(-b(x-a)) exactly for a
 * polynomial * that weight; the integrand here is Coulomb * Whittaker * r^L,
 * which decays like exp(-b r) with b set to the Whittaker decay rate, so the
 * un-weighted part is smooth and the rule converges quickly.
 * ------------------------------------------------------------------------ */
const int kRateRadialPoints = 150;

const ECRateGridEntry &getRateGrid(std::map<ECRateGridKey, ECRateGridEntry> &cache, WhitFunc *wf,
                                   const std::vector<double> &potential, int lf, int twoJf,
                                 double bindingEnergy, double chanrad) {
  ECRateGridKey key{wf->z1(), wf->z2(), wf->redmass(), lf, twoJf, potential, bindingEnergy, chanrad};
  auto it = cache.find(key);
  if (it != cache.end()) return it->second;

  ECRateGridEntry e;
  e.ok = false;
  e.refOut = 0.0;
  double b = sqrt(2.0 * uconv * wf->redmass() * bindingEnergy) / hbarc;  // Whittaker decay rate
  if (b > 1.0e-6 && std::isfinite(b)) {
    gsl_integration_fixed_workspace *ws = gsl_integration_fixed_alloc(
        gsl_integration_fixed_laguerre, kRateRadialPoints, chanrad, b, 0.0, 0.0);
    if (ws) {
      const double *xk = gsl_integration_fixed_nodes(ws);
      const double *wk = gsl_integration_fixed_weights(ws);
      double refOut;
      wf->Scaled(lf, twoJf, chanrad, bindingEnergy, refOut);
      e.refOut = refOut;
      e.x.resize(kRateRadialPoints);
      e.W.resize(kRateRadialPoints);
      e.whitOut.resize(kRateRadialPoints);
      for (int k = 0; k < kRateRadialPoints; ++k) {
        e.x[k] = xk[k];
        e.W[k] = wk[k] * exp(b * (xk[k] - chanrad));  // undo the exp(-b(x-a)) weight
        double sk;
        double mk = wf->Scaled(lf, twoJf, xk[k], bindingEnergy, sk);
        double expo = sk - refOut;
        e.whitOut[k] = (expo < -280.0) ? 0.0 : mk * pow(10.0, expo);
      }
      e.ok = true;
      gsl_integration_fixed_free(ws);
    }
  }
  auto res = cache.emplace(std::move(key), std::move(e));
  return res.first->second;
}
}  // namespace

void ECIntegral::Integrate(double chanrad) {
  gsl_integration_workspace *w = scratch_.workspace;

  if (params_.pairEnergy < 0.0) {
    gsl_function WW;
    WW.function = &WWIntegrand;
    WW.params = &params_;

    double wwintresult, wwinterror;

    status_ |= gsl_integration_qagiu(&WW, chanrad, 0.0, epsrel_, 1000, w, &wwintresult, &wwinterror);
    GW_ = wwintresult;
    FW_ = 0.0;
  } else {
    // Reaction rate: use the fixed Gauss-Laguerre grid with the cached
    // energy-independent final Whittaker.  Everything else keeps the adaptive
    // qagiu, which is the trusted path for fits and extrapolations.
    bool rateMode = configure_ && (configure_->paramMask & Config::CALCULATE_REACTION_RATE);
    const ECRateGridEntry *grid = rateMode ? &getRateGrid(scratch_.rateGrids, params_.whitFunc.get(), azure2::physics::PotentialKey(pair()->GetHybridPotential()),
                                                         params_.lfValue, params_.twoJf, params_.bindingEnergy, chanrad)
                                         : nullptr;
    if (grid && grid->ok) {
      params_.log10RefOut = grid->refOut;  // CalculateDirect restores 10^refOut
      long double fw = 0.0L, gw = 0.0L;
      for (size_t k = 0; k < grid->x.size(); ++k) {
        double x = grid->x[k];
        struct CoulWaves coul = params_.coulFunc->operator()(params_.liValue, params_.twoJi, x, params_.pairEnergy);
        double eff = params_.useChargeFunction ? params_.effectiveCharge->operator()(x) : 1.0;
        double common = grid->W[k] * eff * grid->whitOut[k] * pow(x, params_.multLValue);
        fw += (long double)coul.F * common;
        gw += (long double)coul.G * common;
      }
      FW_ = (double)fw;
      GW_ = (double)gw;
    } else {
      gsl_function FW;
      FW.function = &FWIntegrand;
      FW.params = &params_;
      gsl_function GW;
      GW.function = &GWIntegrand;
      GW.params = &params_;
      double fwintresult, fwinterror, gwintresult, gwinterror;
      // FW and GW share their expensive per-x evaluations through Params::fgMemo;
      // clear it so this call cannot see stale entries from a previous one.
      params_.fgMemo.clear();
      status_ |= gsl_integration_qagiu(&FW, chanrad, 0.0, epsrel_, 1000, w, &fwintresult, &fwinterror);
      status_ |= gsl_integration_qagiu(&GW, chanrad, 0.0, epsrel_, 1000, w, &gwintresult, &gwinterror);
      FW_ = fwintresult;
      GW_ = gwintresult;
    }
  }
}

/*!
 * The interior direct capture of a background partial wave (docs/upgrade/potential_background.md section 5, Eq. (C5)):
 * when the entrance partial wave (l_i, 2J_i) of this pair has a background with `capture interior`, the integrals of
 * the exterior waves, FW = int_a^inf F W~_f w dr and GW alike (or GW = int W_i W~_f w for a closed entrance channel),
 * get the part inside a, K(E) D_u(a) W~_f(a): K the kernel of physics/ InteriorCaptureIntegral (the potential's
 * interior response g_E(r), the bound state's interior shape phi_f(r) of the final partial wave at E_f), D_u = rho u'
 * - B_bg u of the undressed exterior wave u = F, G or W_i at a (the dressing of Eq. (9) keeps D), and W~_f(a) the
 * exterior bound wave at a in the scale of the integrals (10^-log10RefOut, and 10^-log10RefIn for W_i).  Both
 * external-capture terms are linear in FW and GW, so the hard-sphere term gets the interior of the potential's own
 * wave and the channel-capture term the interior driven by the level-fed outgoing wave.  Nothing without such a
 * background (or beyond the matching radius, where the background is not applied either).
 */
void ECIntegral::AddInteriorCapture(double chanRad, bool electric, double finalEnergy) {
  const std::optional<azure2::physics::HybridPotential> &pot = pair()->GetHybridPotential();
  if (!pot || chanRad > pot->matching_radius_fm) return;
  const int li = params_.liValue, lf = params_.lfValue, twoJi = params_.twoJi, twoJf = params_.twoJf;
  const azure2::physics::InteriorBackground *bg = azure2::physics::InteriorCaptureOf(*pot, li, twoJi);
  if (!bg) return;
  const double E = params_.pairEnergy, B = bg->boundary;
  const double mu = pair()->GetRedMass() * uconv;
  const int L = params_.multLValue;
  const bool charge = params_.useChargeFunction;
  EffectiveCharge *effective = params_.effectiveCharge;
  // The interior charge q (potential_background.md section 14) adds sqrt(alpha hbar c) q r^L to the operator inside
  // the radius.  The integrals are multiplied afterwards by the operator's constant: 1 in the exact form (the charge
  // function is in the weight), sqrt(alpha hbar c) (Z1 (m2/M)^L + Z2 (-m1/M)^L) in the long-wavelength form.
  const double q = !electric ? 0.0 : L == 1 ? bg->charge_e1 : L == 2 ? bg->charge_e2 : 0.0;
  double extra = 0.0;
  if (q != 0.0) {
    if (charge) extra = sqrt(fstruc * hbarc) * q;
    else {
      const double M = pair()->GetM(1) + pair()->GetM(2);
      const double own = pair()->GetZ(1) * pow(pair()->GetM(2) / M, L) + pair()->GetZ(2) * pow(-pair()->GetM(1) / M, L);
      if (own == 0.0)
        throw std::runtime_error("interior charge in the long-wavelength form: the pair's own E" + std::to_string(L) +
                                 " charge number is exactly zero, and the interior charge is carried as a multiple of it; "
                                 "use the exact form (--no-long-wavelength)");
      extra = q / own;
    }
  }
  const auto weight = [&](double r) { return (charge ? (*effective)(r) : 1.0) * pow(r, L) + extra * pow(r, L); };
  const double K = azure2::physics::InteriorCaptureIntegral(
      azure2::physics::ForPartialWave(*pot, li, twoJi), li, pair()->SpinOrbitFactor(li, twoJi), E, *bg,
      azure2::physics::ForPartialWave(*pot, lf, twoJf), lf, pair()->SpinOrbitFactor(lf, twoJf),
      finalEnergy > 0.0 ? finalEnergy : -params_.bindingEnergy, pair()->GetZ(1), pair()->GetZ(2), mu, chanRad, weight);
  if (finalEnergy > 0.0) {
    // An unbound final state (potential_background.md section 14.3): outside a_c its wave is O_f(r)/O_f(a)
    // (IntegrateUnbound); inside it is continued in value by the regular solution of the final partial wave's
    // potential at E_f, phi_f(r) with phi_f(a) = 1, as the bound state is by (C3).  The complex integrals of the
    // outgoing wave get K D of the undressed F and G, as (C5).  Not in the standing parts: a line window with
    // interior capture is refused (LineWindowProblem).
    const struct CoulWaves w = coulfunction()->operator()(li, twoJi, chanRad, E);
    const double rho = Kinematics::Channel(pair()).Rho(chanRad, E);
    FWc_ += K * (rho * w.dF - B * w.F);
    GWc_ += K * (rho * w.dG - B * w.G);
    return;
  }
  double sOut;
  const double wfA = whitfunction()->Scaled(lf, twoJf, chanRad, params_.bindingEnergy, sOut) * pow(10.0, sOut - params_.log10RefOut);
  if (E > 0.0) {
    const struct CoulWaves w = coulfunction()->operator()(li, twoJi, chanRad, E);  // the undressed exterior waves at a
    const double rho = Kinematics::Channel(pair()).Rho(chanRad, E);
    FW_ += K * (rho * w.dF - B * w.F) * wfA;
    GW_ += K * (rho * w.dG - B * w.G) * wfA;
  } else {
    double sIn;
    const double wiA = whitfunction()->Scaled(li, twoJi, chanRad, fabs(E), sIn) * pow(10.0, sIn - params_.log10RefIn);
    const double S = azure2::physics::HybridBoundShift(azure2::physics::ForPartialWave(*pot, li, twoJi), pair()->GetZ(1),
                                                       pair()->GetZ(2), mu, li, pair()->SpinOrbitFactor(li, twoJi), chanRad, fabs(E));
    GW_ += K * wiA * (S - B) * wfA;
  }
}

/*!
 * The radial integrals for an unbound (narrow-resonance) final state; see the declaration in ECIntegral.h.
 *
 * With O = G + iF for both states (O_i at the entrance energy E_i, O_f at the final energy E_f), the four real
 * products are real and imaginary parts of P = O_i O_f and Q = O_i conj(O_f):
 *   G_i G_f = Re(P + Q)/2,  F_i F_f = Re(Q - P)/2,  F_i G_f = Im(P + Q)/2,  G_i F_f = Im(P - Q)/2.
 * Beyond R both P and Q oscillate with the phases phi_P,Q = theta_i +- theta_f, theta = k r - eta ln(2 k r), and
 * phi_Q' = (k_i - k_f) + (eta_f - eta_i)/r > 0 because E_i > E_f.  With C_0 = w Z e^{-i phi}/(i phi'), Z = P or Q,
 * and C_{n+1} = C_n'/(i phi'), the Abel-regularized tail is int_R^inf w Z dr = e^{i phi(R)} (-C_0 + C_1 - C_2 ...);
 * C_0 is smooth (the fast phase is divided out), so its derivatives are taken by five-point differences.  R is
 * beyond three classical turning points of either state and has phi_Q' R >= 40, so each term is a few percent of
 * the one before and the tail itself is small next to the integral to R.
 */
bool ECIntegral::IntegrateUnbound(double chanrad, double finalEnergy) {
  if (!unboundCoul_)
    unboundCoul_ = std::make_unique<CoulFunc>(pair_);
  CoulFunc *cf = unboundCoul_.get();
  const Kinematics::Channel kin(pair());
  const int li = params_.liValue, lf = params_.lfValue, L = params_.multLValue;
  const int twoJi = params_.twoJi, twoJf = params_.twoJf;
  const double Ei = params_.pairEnergy, Ef = finalEnergy;
  const double ki = kin.Rho(1.0, Ei), kf = kin.Rho(1.0, Ef);
  const double etai = kin.Eta(Ei), etaf = kin.Eta(Ef);
  auto O = [&](int l, int twoJ, double r, double E) {
    struct CoulWaves c = cf->operator()(l, twoJ, r, E);
    return complex(c.G, c.F);
  };
  auto w = [&](double r) {
    double v = pow(r, L);
    return params_.useChargeFunction ? params_.effectiveCharge->operator()(r) * v : v;
  };
  auto turning = [](double eta, int l, double k) { return (eta + sqrt(eta * eta + l * (l + 1.0))) / k; };

  double R = std::max(chanrad + 20.0, 3.0 * std::max(turning(etai, li, ki), turning(etaf, lf, kf)));
  R = std::max(R, 40.0 / (ki - kf));
  if (!(R <= 50000.0)) return false;

  // a to R: 16-point Gauss-Legendre panels no wider than 8 fm or a quarter of the fastest period, 2 pi/(k_i + k_f).
  const std::unique_ptr<gsl_integration_glfixed_table, void (*)(gsl_integration_glfixed_table *)> gl(
      gsl_integration_glfixed_table_alloc(16), gsl_integration_glfixed_table_free);
  const double width = std::min(8.0, 0.25 * 2.0 * M_PI / (ki + kf));
  const int nPanels = (int)ceil((R - chanrad) / width);
  const double h = (R - chanrad) / nPanels;
  long double sGG = 0.0L, sGF = 0.0L, sFG = 0.0L, sFF = 0.0L;
  for (int p = 0; p < nPanels; ++p) {
    const double lo = chanrad + p * h, hi = lo + h;
    for (size_t j = 0; j < gl->n; ++j) {
      double x, wt;
      gsl_integration_glfixed_point(lo, hi, j, &x, &wt, gl.get());
      const complex oi = O(li, twoJi, x, Ei), of = O(lf, twoJf, x, Ef);
      const double ww = wt * w(x);
      sGG += (long double)(ww * std::real(oi) * std::real(of));
      sGF += (long double)(ww * std::real(oi) * std::imag(of));
      sFG += (long double)(ww * std::imag(oi) * std::real(of));
      sFF += (long double)(ww * std::imag(oi) * std::imag(of));
    }
  }

  // R to infinity: the P (s = +1) and Q (s = -1) tails.
  auto theta = [](double k, double eta, double r) { return k * r - (eta != 0.0 ? eta * log(2.0 * k * r) : 0.0); };
  auto tail = [&](int s) {
    auto phi = [&](double r) { return theta(ki, etai, r) + s * theta(kf, etaf, r); };
    auto dphi = [&](double r) { return (ki - etai / r) + s * (kf - etaf / r); };
    auto c0 = [&](double r) {
      complex of = O(lf, twoJf, r, Ef);
      if (s < 0) of = std::conj(of);
      return w(r) * O(li, twoJi, r, Ei) * of * std::exp(complex(0.0, -phi(r))) / complex(0.0, dphi(r));
    };
    const double d = 0.02 * R;
    const complex fm2 = c0(R - 2 * d), fm1 = c0(R - d), f0 = c0(R), fp1 = c0(R + d), fp2 = c0(R + 2 * d);
    const complex d1 = (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) / (12.0 * d);
    const complex d2 = (-fp2 + 16.0 * fp1 - 30.0 * f0 + 16.0 * fm1 - fm2) / (12.0 * d * d);
    const complex iphi1(0.0, dphi(R));
    const complex iphi2(0.0, etai / (R * R) + s * etaf / (R * R));
    const complex c1 = d1 / iphi1;
    const complex c2 = (d2 / iphi1 - d1 * iphi2 / (iphi1 * iphi1)) / iphi1;
    return std::exp(complex(0.0, phi(R))) * (-f0 + c1 - c2);
  };
  const complex tP = tail(+1), tQ = tail(-1);
  const double tGG = 0.5 * std::real(tP + tQ), tFF = 0.5 * std::real(tQ - tP);
  const double tFG = 0.5 * std::imag(tP + tQ), tGF = 0.5 * std::imag(tP - tQ);

  rawFF_ = (double)sFF + tFF;
  rawFG_ = (double)sFG + tFG;
  rawGF_ = (double)sGF + tGF;
  rawGG_ = (double)sGG + tGG;
  const complex ofa = O(lf, twoJf, chanrad, Ef);
  FWc_ = complex((double)sFG + tFG, (double)sFF + tFF) / ofa;
  GWc_ = complex((double)sGG + tGG, (double)sGF + tGF) / ofa;
  return std::isfinite(std::real(FWc_)) && std::isfinite(std::imag(FWc_)) && std::isfinite(std::real(GWc_)) &&
         std::isfinite(std::imag(GWc_));
}

namespace {
/// cos(delta) F + sin(delta) G for e = e^{i delta}, delta complex (|e| < 1 with absorption): the exterior wave of a
/// background with interior terms per unit of e.  For |e| = 1 this is Re(e) F + Im(e) G.
complex StandingWave(complex e, complex fw, complex gw) {
  const complex inv = 1.0 / e;
  return 0.5 * (e + inv) * fw + complex(0.0, -0.5) * (e - inv) * gw;
}
}  // namespace

/*!
 * Overloaded operator to make the class instance callable as a function.  The intial and final orbital
 * angular momentum, the gamma multipolarity, and the incoming energy and final state energy in the
 * compound system are the dependent variables. The function returns an ECIntResult structure.
 */

complex ECIntegral::operator()(int theInitialLValue, int theFinalLValue,
                               double theInitialSValue, double theFinalSValue,
                               double theInitialJValue, double theFinalJValue,
                               int theLMult, char radType,
                               double inEnergy, double levelEnergy,
                               bool isChannelCapture, bool forceRecalc) {
  complex integral = CalculateDirect(theInitialLValue, theFinalLValue, theInitialSValue, theFinalSValue,
                                     theInitialJValue, theFinalJValue, theLMult, radType,
                                     inEnergy, levelEnergy, isChannelCapture);
  return integral;
}

complex ECIntegral::CalculateDirect(int theInitialLValue, int theFinalLValue,
                                    double theInitialSValue, double theFinalSValue,
                                    double theInitialJValue, double theFinalJValue,
                                    int theLMult, char radType,
                                    double inEnergy, double levelEnergy,
                                    bool isChannelCapture) {
  ResetIntegrals();
  status_ = 0;

  double sepEnergy = pair()->GetSepE() + pair()->GetExE();
  double outEnergy = inEnergy - sepEnergy;
  double chanRad = radius_;
  double redMass = pair()->GetRedMass();

  // No photon below the final level: the transition is closed (reached for an unbound final state, E < E_f).
  if (!(inEnergy - levelEnergy > 0.0)) return complex(0.0, 0.0);
  // An unbound final state (E_f > 0 above this pair's threshold) is treated as a narrow resonance
  // (IntegrateUnbound).  It is reached from an open entrance channel only (E > E_f > threshold).
  const double finalEnergy = levelEnergy - sepEnergy;
  const bool unboundFinal = finalEnergy > 0.0;
  if (unboundFinal && !(outEnergy > 0.0)) return complex(0.0, 0.0);

  // Just above a charged-particle threshold the open-channel form fails: with eta >~ 110 the penetrability
  // underflows while G overflows, and sqrt(P) * int (G + iF) W came out as 0, as an overflow, as NaN or (from
  // eta ~ 300) finite but 30 % wrong -- found as NaN in a fold of 16O(n,g) data whose sub-point sat 0.2 keV above
  // the alpha + 13C threshold of 17O (13C+a/10-20-26_merged_ancprior_ng, HOLT RESOLUTION CHECK).  The physical
  // amplitude is smooth through the threshold, so between the threshold and the energy E_c where eta reaches
  // kMaxOpenChannelEta, channel capture is interpolated linearly between its threshold value (the closed-channel,
  // Whittaker-ratio form just below) and the open form at E_c: continuous at both ends (alpha + 13C: E_c = 1 keV,
  // amplitude slope 6e-5 per keV relative).  Direct capture from such an entrance channel is suppressed by
  // ~exp(-pi eta) < exp(-300): zero.
  if (outEnergy > 0.0 && pair()->GetZ(1) * pair()->GetZ(2) != 0) {
    const double eta = Kinematics::Channel(pair()).Eta(outEnergy);
    if (eta > kMaxOpenChannelEta) {
      if (!isChannelCapture) return complex(0.0, 0.0);
      const double eCut = outEnergy * pow(eta / kMaxOpenChannelEta, 2.0) * 1.001;  // eta just below the limit
      const double eBelow = -1e-2 * eCut;  // the threshold value: closer, the Whittaker tail runs to ~1e4 fm and its quadrature fails
      complex atCut = CalculateDirect(theInitialLValue, theFinalLValue, theInitialSValue, theFinalSValue,
                                      theInitialJValue, theFinalJValue, theLMult, radType, sepEnergy + eCut,
                                      levelEnergy, isChannelCapture);
      complex atThreshold = CalculateDirect(theInitialLValue, theFinalLValue, theInitialSValue, theFinalSValue,
                                            theInitialJValue, theFinalJValue, theLMult, radType, sepEnergy + eBelow,
                                            levelEnergy, isChannelCapture);
      const double t = (outEnergy - eBelow) / (eCut - eBelow);
      return atThreshold + t * (atCut - atThreshold);
    }
  }

  // The convection-current term needs the orbital momenta of this term (electric, exact form only).
  bool convection = configure_ && configure_->ecConvectionCurrent && radType == 'E';
  EffectiveCharge effectiveChargeFunc(pair(), inEnergy - levelEnergy, theLMult,
                                      convection ? theInitialLValue : -1, convection ? theFinalLValue : -1);

  params_.effectiveCharge = &effectiveChargeFunc;
  params_.liValue = theInitialLValue;
  params_.lfValue = theFinalLValue;
  params_.twoJi = pair()->SpinOrbitTwoJ(theInitialJValue);
  params_.twoJf = pair()->SpinOrbitTwoJ(theFinalJValue);
  params_.multLValue = theLMult;
  params_.pairEnergy = outEnergy;
  params_.bindingEnergy = fabs(levelEnergy - sepEnergy);

  // Whittaker functions are evaluated in scaled form throughout: measure their
  // decades at the channel radius, integrate the rescaled integrand, and put
  // the scale back afterwards.  Both branches need this -- a sub-threshold
  // entrance channel makes the WW integrand ~1e-500 (which used to divide as
  // 0/0), and a final level close to the separation energy does the same to
  // the bound-state factor in FW/GW (which used to vanish silently).  (Not for an unbound final state, which has
  // no Whittaker function.)
  if (!unboundFinal) {
    double sOut;
    whitfunction()->Scaled(theFinalLValue, params_.twoJf, chanRad, params_.bindingEnergy, sOut);
    params_.log10RefOut = sOut;
    params_.log10RefIn = 0.0;
    params_.useScaledWhittaker = false;
    if (outEnergy <= 0.0) {
      double sIn;
      whitfunction()->Scaled(theInitialLValue, params_.twoJi, chanRad, fabs(outEnergy), sIn);
      params_.log10RefIn = sIn;
      params_.useScaledWhittaker = true;
    }
  }

  if (radType == 'E')
    params_.multLValue = theLMult;
  else
    params_.multLValue = 0;
  // The charge function is the E_L operator's finite-wavelength form; applying
  // it to an M1 term multiplied that term by the E1 charge (x0.56 for p+16O, 0
  // for an N=Z pair) before 2026-10-23.
  params_.useChargeFunction = !params_.useLongWavelengthApprox && radType == 'E';

  // Absorption or a depth slope inside a_c of the entrance wave (potential_background.md section 15.5): the wave a
  // level feeds is divided by D, and the background's own wave has a complex phase shift.  Unit without them.
  const InteriorCaptureFactors fold =
      InteriorTermsCaptureFactors(pair(), theInitialLValue, params_.twoJi, chanRad, outEnergy);
  complex overlapIntegral(0., 0.);
  complex overlapF(0., 0.), overlapG(0., 0.);  // StandingParts
  if (unboundFinal) {
    // The expressions of the open bound branch below, with the complex integrals of the outgoing final-state wave.
    if (!IntegrateUnbound(chanRad, finalEnergy)) {
      status_ |= 1;
      return complex(0.0, 0.0);
    }
    struct CoulWaves coul = coulfunction()->ChannelWaves(theInitialLValue, params_.twoJi, chanRad, outEnergy);
    const complex hsp = CoulombHardSpherePhase(coul);
    const double flux = Kinematics::Channel(pair()).FluxFactor(fabs(outEnergy)) / sqrt(hbarc);
    auto overlap = [&](complex fw, complex gw) {
      if (isChannelCapture)
        return complex(0.0, -0.5) *
               sqrt(coulfunction()->Penetrability(theInitialLValue, params_.twoJi, chanRad, outEnergy)) * flux * hsp *
               (gw + complex(0.0, 1.0) * fw) * fold.inverseD;
      if (fold.acts) return StandingWave(hsp * fold.s, fw, gw) * flux;
      return (std::real(hsp) * fw + std::imag(hsp) * gw) * flux;
    };
    AddInteriorCapture(chanRad, radType == 'E', finalEnergy);
    overlapIntegral = overlap(FWc_, GWc_);
    // the same with the exterior F_f alone and G_f alone (unnormalized), for StandingParts
    overlapF = overlap(complex(rawFF_, 0.0), complex(rawGF_, 0.0));
    overlapG = overlap(complex(rawFG_, 0.0), complex(rawGG_, 0.0));
    hasParts_ = true;
  } else if (outEnergy > 0.0) {
    Integrate(chanRad);
    AddInteriorCapture(chanRad, radType == 'E', 0.0);
    struct CoulWaves
        coul = coulfunction()->ChannelWaves(theInitialLValue, params_.twoJi, chanRad, outEnergy);
    if (isChannelCapture) {
      complex chanExpHSP = CoulombHardSpherePhase(coul);
      overlapIntegral = complex(0.0, -0.5) *
          sqrt(coulfunction()->Penetrability(theInitialLValue, params_.twoJi, chanRad, outEnergy)) *
          Kinematics::Channel(pair()).FluxFactor(fabs(outEnergy)) / sqrt(hbarc) *
          chanExpHSP * (GW() + complex(0.0, 1.0) * FW()) * fold.inverseD;
    } else {
      const complex hsp = CoulombHardSpherePhase(coul);
      const complex standing =
          fold.acts ? StandingWave(hsp * fold.s, FW(), GW()) : std::real(hsp) * FW() + std::imag(hsp) * GW();
      overlapIntegral = standing * Kinematics::Channel(pair()).FluxFactor(fabs(outEnergy)) / sqrt(hbarc);
    }
    // FW_/GW_ were integrated with the bound-state Whittaker rescaled by
    // 10^-log10RefOut; restore it.  When the reference is far enough below the
    // double range the contribution really is negligible, so it becomes zero
    // rather than a denormal or an infinity.
    if (params_.log10RefOut != 0.0) {
      if (params_.log10RefOut < -290.0)
        overlapIntegral = complex(0.0, 0.0);
      else if (params_.log10RefOut > 290.0)
        overlapIntegral *= pow(10.0, 290.0);
      else
        overlapIntegral *= pow(10.0, params_.log10RefOut);
    }
  } else {
    Integrate(chanRad);
    AddInteriorCapture(chanRad, radType == 'E', 0.0);
    assert(isChannelCapture);
    // GW() now holds the integral divided by 10^(log10RefIn+log10RefOut), and
    // the Whittaker in the denominator is mWhit*10^log10RefIn.  The RefIn
    // decades therefore cancel exactly -- which is the whole point, since both
    // quantities are ~1e-500 and each underflows to zero on its own.  What
    // survives is the bound-state scale, applied in log space so that a
    // genuinely negligible result becomes zero instead of a NaN.
    double sWhit;
    double mWhit = whitfunction()->Scaled(theInitialLValue, params_.twoJi, chanRad, fabs(outEnergy), sWhit);
    double ratio = 0.0;
    if (mWhit != 0.0) {
      double log10Ratio = log10(fabs(GW() / mWhit)) + params_.log10RefOut;
      if (log10Ratio > -290.0) {
        double sign = ((GW() / mWhit) < 0.0) ? -1.0 : 1.0;
        ratio = sign * pow(10.0, log10Ratio);
      }
    }
    // A closed entrance wave with an interior background: the levels see the dressed decaying wave, whose value at a_c
    // is W~_d(a) = W~(a) (1 - R0 (S - B)) (Eq. (9) below threshold; the ANC <-> gamma factor reads the same), so the
    // exterior wave per unit of the level feed is W~(r)/W~_d(a), as H(r)/H~(a) above threshold (review 2026-11-20;
    // the interior part added to GW_ is divided alike).
    if (const std::optional<azure2::physics::HybridPotential> &pot = pair()->GetHybridPotential())
      if (azure2::physics::BackgroundOf(*pot, theInitialLValue, params_.twoJi) && chanRad <= pot->matching_radius_fm)
        ratio /= azure2::physics::BackgroundWFactor(*pot, pair()->GetZ(1), pair()->GetZ(2), redMass * uconv,
                                                    theInitialLValue, params_.twoJi,
                                                    pair()->SpinOrbitFactor(theInitialLValue, params_.twoJi), chanRad,
                                                    outEnergy);
    overlapIntegral = complex(0.0, -0.5) * ratio * fold.inverseD *
        sqrt(redMass * uconv * chanRad) / hbarc;
  }


  double effectiveCharge;
  if (radType == 'E') {
    if (params_.useLongWavelengthApprox) {
      double totalM = pair()->GetM(1) + pair()->GetM(2);
      effectiveCharge = sqrt(fstruc * hbarc) * (pair()->GetZ(1) * pow(pair()->GetM(2) / totalM, theLMult) + pair()->GetZ(2) * pow(-pair()->GetM(1) / totalM, theLMult));
    } else
      effectiveCharge = 1.;
  } else {
    // m_p in u: the effective orbital charge mu m_p (Z1/m1^2 + Z2/m2^2), all masses in u.
    effectiveCharge = redMass * (azure2::physics::kProtonMass_MeV / uconv) *
        (pair()->GetZ(1) / pow(pair()->GetM(1), 2.) +
         pair()->GetZ(2) / pow(pair()->GetM(2), 2.));
  }

  complex ecAmplitude(0.0, 0.0);
  if (radType == 'E') {
    ecAmplitude = complex(0.0, -1.0) *
        effectiveCharge * sqrt((8. * (2. * theLMult + 1.) * (theLMult + 1.)) / theLMult) / DoubleFactorial(2 * theLMult + 1) *
        pow(complex(0., 1.0), theInitialLValue + theLMult - theFinalLValue) *
        AngCoeff::ClebGord(theInitialLValue, theLMult, theFinalLValue, 0, 0, 0) * sqrt(2. * theInitialLValue + 1.) * sqrt(2. * theFinalJValue + 1.) *
        AngCoeff::Racah(theLMult, theFinalLValue, theInitialJValue, theInitialSValue, theInitialLValue, theFinalJValue);
  } else {
    // <(l s_f)J_f||L||(l s_i)J_i> is diagonal in the channel spin: L acts on the orbital part only, so the
    // orbital term exists for s_f = s_i alone.  Before 2026-10-26 it was also added on the spin-flip pathways
    // (s_f != s_i, which CompoundSystem::SortPathways builds for M1), where only g1 S1 + g2 S2 can act.  tests/ec_m1_exact
    // cases (n), (o).
    complex orbitalTerm(0.0, 0.0);
    if (fabs(theFinalSValue - theInitialSValue) < 1e-6)
      orbitalTerm = effectiveCharge *
          sqrt((2. * theInitialLValue + 1.) * (theInitialLValue + 1.) * theInitialLValue) *
          AngCoeff::Racah(1., theInitialLValue, theInitialJValue, theInitialSValue, theInitialLValue, theFinalJValue);
    // <(j1 j2)s_f||g1 S1 + g2 S2||(j1 j2)s_i> (Edmonds 7.1.7, 7.1.8).  Racah(a,b,c,d,e,f) = (-1)^(a+b+c+d) {a b e; d c f}
    // leaves an extra (-1)^(2 j1) in the g1 term and (-1)^(2 j2) in the g2 term; parityJ2 and parityJ1 remove it.
    // Before 2026-10-25 they were missing: a cluster's moment flipped sign whenever the OTHER cluster had
    // half-integer spin (p+14N s-wave: sigma_M1 x3.3 or x0.56).  tests/ec_m1_exact cases (k), (l).
    const double parityJ1 = (lround(2. * pair()->GetJ(1)) % 2) ? -1. : 1.;
    const double parityJ2 = (lround(2. * pair()->GetJ(2)) % 2) ? -1. : 1.;
    complex tau = pow(std::complex<double>(-1., 0.), pair()->GetJ(1) + pair()->GetJ(2)) *
        (parityJ2 * pow(complex(-1., 0.), theFinalSValue) *
             sqrt(pair()->GetJ(1) * (pair()->GetJ(1) + 1.) * (2. * pair()->GetJ(1) + 1.)) *
             AngCoeff::Racah(theFinalSValue, pair()->GetJ(1), theInitialSValue, pair()->GetJ(1), pair()->GetJ(2), 1.) *
             pair()->GetG(1) +
         parityJ1 * pow(complex(-1., 0.), theInitialSValue) *
             sqrt(pair()->GetJ(2) * (pair()->GetJ(2) + 1.) * (2. * pair()->GetJ(2) + 1.)) *
             AngCoeff::Racah(theFinalSValue, pair()->GetJ(2), theInitialSValue, pair()->GetJ(2), pair()->GetJ(1), 1.) *
             pair()->GetG(2));
    complex spinTerm = -sqrt((2. * theInitialSValue + 1.) * (2. * theFinalSValue + 1.)) *
        AngCoeff::Racah(1, theInitialSValue, theFinalJValue, theInitialLValue, theFinalSValue, theInitialJValue) * tau;
    ecAmplitude = complex(0.0, 1.0) *
        sqrt(fstruc) * pow(hbarc, 1.5) / (2 * azure2::physics::kProtonMass_MeV) * sqrt(16. / 3.) * sqrt(2 * theFinalJValue + 1.) *
        (orbitalTerm + spinTerm);
  }

  partF_ = ecAmplitude * overlapF;
  partG_ = ecAmplitude * overlapG;
  return ecAmplitude * overlapIntegral;
}
