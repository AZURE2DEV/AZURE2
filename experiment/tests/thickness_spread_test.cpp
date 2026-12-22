// The transmission averaged over the distribution of the sample's areal density (azure2/experiment/ThicknessSpread.h,
// node::SpreadTransmission) against things that do not use it: a quadrature of exp(-n' s) over the distribution
// written out here (composite Gauss-Legendre over the truncated range), the closed forms where they hold, central
// differences of the function itself for its derivatives, and the tree's value and backward pass with a spread.
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "azure2/experiment/Prediction.h"

using namespace azure2::experiment;

namespace {

int failures = 0;

void check(const char *what, bool ok, const std::string &detail = "") {
  std::printf("  %s  %s%s%s\n", ok ? "ok  " : "FAIL", what, detail.empty() ? "" : ": ", detail.c_str());
  if (!ok) failures++;
}
std::string num(double v) {
  char b[40];
  std::snprintf(b, sizeof b, "%.3e", v);
  return b;
}
double rel(double a, double b) { return std::fabs(a - b) / std::fabs(b); }

ThicknessSpread Spread(ThicknessSpread::Shape shape, double value, bool relative) {
  ThicknessSpread s;
  s.shape = shape;
  s.value = value;
  s.relative = relative;
  return s;
}

/// int_lo^hi f(x) dx, 5-point Gauss-Legendre on `panels` equal panels.
template <class F>
double Integrate(F f, double lo, double hi, int panels) {
  const double x[5] = {0.0, 0.5384693101056831, -0.5384693101056831, 0.9061798459386640, -0.9061798459386640};
  const double w[5] = {0.5688888888888889, 0.4786286704993665, 0.4786286704993665, 0.2369268850561891,
                              0.2369268850561891};
  const double h = (hi - lo) / panels;
  double sum = 0.0;
  for (int p = 0; p < panels; p++)
    for (int k = 0; k < 5; k++) sum += w[k] * f(lo + h * (p + 0.5 + 0.5 * x[k]));
  return 0.5 * h * sum;
}

/// <exp(-n' s)> over the Gaussian (n, d) truncated at n' >= 0, by quadrature.  The integrand exp(-n' s) p(n') is a
/// Gaussian of rms d centred at n - d^2 s: the range is +-12 d around that centre and around n, cut at 0.
double BruteGaussian(double n, double d, double s) {
  auto p = [&](double x) { return std::exp(-0.5 * (x - n) * (x - n) / (d * d)); };
  const double c = n - d * d * s;
  const double lo = std::fmax(0.0, std::fmin(c, n) - 12.0 * d), hi = std::fmax(c, n) + 12.0 * d;
  // the integrand is sharp (scale d, or 1/s at the cut): panels of d / 8, and the first d refined where 1/s < d
  const int panels = static_cast<int>(8.0 * (hi - lo) / d) + 16;
  double numerator = 0.0;
  if (lo == 0.0 && s * d > 1.0) {
    const double edge = std::fmin(hi, 40.0 / s);
    numerator = Integrate([&](double x) { return std::exp(-x * s) * p(x); }, 0.0, edge, 4000) +
                Integrate([&](double x) { return std::exp(-x * s) * p(x); }, edge, hi, panels);
  } else {
    numerator = Integrate([&](double x) { return std::exp(-x * s) * p(x); }, lo, hi, panels);
  }
  const double nlo = std::fmax(0.0, n - 12.0 * d);
  return numerator / Integrate(p, nlo, n + 12.0 * d, static_cast<int>(8.0 * (n + 12.0 * d - nlo) / d) + 16);
}

double BruteUniform(double n, double h, double s) {
  return Integrate([&](double x) { return std::exp(-x * s); }, n - h, n + h, 2000) / (2.0 * h);
}

void TestValues() {
  std::printf("the average against a quadrature over n'\n");
  const double n = 4.0e-3;
  double worstG = 0.0, worstU = 0.0, worstClosed = 0.0, worstUClosed = 0.0;
  std::string atG, atU;
  // n s from thin to black, widths from 0.1 % to the limit n/3; the relative width is the same function
  for (double r : {1.0e-3, 7.4e-3, 5.4e-2, 0.1, 0.2, 0.25, 1.0 / 3.0}) {
    for (double ns : {1.0e-6, 1.0e-3, 0.03, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 30000.0}) {
      const double s = ns / n, d = r * n;
      const double T = node::SpreadTransmission(Spread(ThicknessSpread::Shape::Gaussian, d, false), n, s);
      const double Tr = node::SpreadTransmission(Spread(ThicknessSpread::Shape::Gaussian, r, true), n, s);
      const double brute = BruteGaussian(n, d, s);
      const double w = std::fmax(rel(T, brute), rel(Tr, brute));
      if (brute > 1e-290 && w > worstG) {
        worstG = w;
        atG = "d/n " + num(r) + ", n s " + num(ns) + ": " + num(T) + " vs " + num(brute);
      }
      // the untruncated closed form, where the cut is far (z = n/d - d s >= 8.5: 1 - Phi < 1e-17)
      if (1.0 / r - r * ns >= 8.5) worstClosed = std::fmax(worstClosed, rel(T, std::exp(-ns + 0.5 * r * r * ns * ns)));
      const double U = node::SpreadTransmission(Spread(ThicknessSpread::Shape::Uniform, d, false), n, s);
      const double bu = BruteUniform(n, d, s);
      if (bu > 1e-290 && rel(U, bu) > worstU) {
        worstU = rel(U, bu);
        atU = "h/n " + num(r) + ", n s " + num(ns);
      }
      const double x = d * s;
      if (x < 300.0) worstUClosed = std::fmax(worstUClosed, rel(U, std::exp(-ns) * std::sinh(x) / x));
    }
  }
  check("Gaussian truncated at 0 = the quadrature, d/n 1e-3 .. 1/3, n s 1e-6 .. 3e4 (1e-9)", worstG < 1e-9, num(worstG) + " at " + atG);
  check("Gaussian = exp(-n s + (d s)^2/2) where the cut is beyond 8.5 rms (1e-13)", worstClosed < 1e-13, num(worstClosed));
  check("uniform = the quadrature (1e-10)", worstU < 1e-10, num(worstU) + " at " + atU);
  check("uniform = exp(-n s) sinh(h s)/(h s) (1e-12)", worstUClosed < 1e-12, num(worstUClosed));

  // what the truncation is for: at d/n = 5.4 % and n s = 1000 the untruncated form is e^{+458}; the average is tiny
  {
    const double s = 1000.0 / n, d = 0.054 * n;
    const double T = node::SpreadTransmission(Spread(ThicknessSpread::Shape::Gaussian, d, false), n, s);
    const double open = -1000.0 + 0.5 * 54.0 * 54.0;
    check("black resonance (d/n 5.4 %, n s 1000): the untruncated exponent is +458, the truncated average < 1e-70",
          open > 457.0 && T > 0.0 && T < 1e-70 && rel(T, BruteGaussian(n, d, s)) < 1e-9, num(T));
  }
  // limits and continuity
  {
    const ThicknessSpread g = Spread(ThicknessSpread::Shape::Gaussian, 1e-12, false);
    check("width -> 0: exp(-n s)", rel(node::SpreadTransmission(g, n, 500.0), std::exp(-n * 500.0)) < 1e-14);
    const ThicknessSpread g2 = Spread(ThicknessSpread::Shape::Gaussian, 0.25 * n, false);
    const double s0 = 4.0 / (0.25 * n);  // z = 0
    const double below = node::SpreadTransmission(g2, n, s0 * (1 - 1e-13)), above = node::SpreadTransmission(g2, n, s0 * (1 + 1e-13));
    check("continuous across z = 0 (the two forms)", rel(below, above) < 1e-11, num(rel(below, above)));
    const double s14 = (4.0 + 14.0) / (0.25 * n);  // z = -14: error function / asymptotic series
    const double b14 = node::SpreadTransmission(g2, n, s14 * (1 - 1e-13)), a14 = node::SpreadTransmission(g2, n, s14 * (1 + 1e-13));
    check("continuous across z = -14 (the series)", rel(b14, a14) < 1e-11, num(rel(b14, a14)));
    const ThicknessSpread u = Spread(ThicknessSpread::Shape::Uniform, 0.3 * n, false);
    const double sx = 0.1 / (0.3 * n);
    check("uniform continuous across h s = 0.1 (the series)",
          rel(node::SpreadTransmission(u, n, sx * (1 - 1e-13)), node::SpreadTransmission(u, n, sx * (1 + 1e-13))) < 1e-11);
    check("uniform wider than n: NaN", std::isnan(node::SpreadTransmission(Spread(ThicknessSpread::Shape::Uniform, 1.01, true), n, 1.0)));
    check("uniform at h = n: finite", std::isfinite(node::SpreadTransmission(Spread(ThicknessSpread::Shape::Uniform, 1.0, true), n, 1e5)));
    check("no spread is not active", !ThicknessSpread().Active() && !Spread(ThicknessSpread::Shape::Gaussian, 0.0, true).Active());
  }
}

void TestDerivatives() {
  std::printf("derivatives against central differences of the function\n");
  const double n = 4.0e-3;
  double worst[3] = {0.0, 0.0, 0.0};
  std::string at[3];
  for (int shape = 0; shape < 2; shape++) {
    for (int relative = 0; relative < 2; relative++) {
      for (double r : {7.4e-3, 5.4e-2, 0.2, 1.0 / 3.0}) {
        for (double ns : {1.0e-4, 0.03, 0.5, 2.0, 9.0, 40.0, 200.0, 2000.0}) {
          const double s = ns / n;
          const ThicknessSpread sp = Spread(shape ? ThicknessSpread::Shape::Uniform : ThicknessSpread::Shape::Gaussian,
                                            relative ? r : r * n, relative != 0);
          double dS, dN, dW;
          const double T = node::SpreadTransmission(sp, n, s, &dS, &dN, &dW);
          if (!(T > 1e-250)) continue;
          auto f = [&](double nn, double ss, double ww) {
            ThicknessSpread q = sp;
            q.value = ww;
            return node::SpreadTransmission(q, nn, ss);
          };
          // five-point differences; the relative step is small against the logarithmic slope of <T>, which is
          // about n s while the cut is far and about (n/d)^2 in the hole-dominated tail (n s < (n/d)^2 before it)
          const double e = 1.0e-3 / std::fmax(1.0, 2.0 * std::fmin(ns, 1.0 / (r * r)));
          auto d5 = [&](int which) {
            auto at = [&](double k) {
              return f(which == 1 ? n * (1 + k * e) : n, which == 0 ? s * (1 + k * e) : s,
                       which == 2 ? sp.value * (1 + k * e) : sp.value);
            };
            const double x = which == 0 ? s : which == 1 ? n : sp.value;
            return (at(-2) - 8.0 * at(-1) + 8.0 * at(1) - at(2)) / (12.0 * e * x);
          };
          const double fd[3] = {d5(0), d5(1), d5(2)};
          const double an[3] = {dS, dN, dW};
          const double scale[3] = {T / s, T / n, T / sp.value};
          for (int k = 0; k < 3; k++) {
            // against the derivative itself, or (where it nearly vanishes) the function's natural scale
            const double w = std::fabs(an[k] - fd[k]) / std::fmax(std::fabs(fd[k]), 1e-3 * scale[k]);
            if (w > worst[k]) {
              worst[k] = w;
              at[k] = std::string(shape ? "uniform" : "gaussian") + (relative ? " %" : " abs") + " r " + num(r) + " n s " + num(ns) +
                      ": " + num(an[k]) + " vs " + num(fd[k]);
            }
          }
        }
      }
    }
  }
  check("d<T>/ds (1e-7)", worst[0] < 1e-7, num(worst[0]) + " at " + at[0]);
  check("d<T>/dn, absolute and relative widths (1e-7)", worst[1] < 1e-7, num(worst[1]) + " at " + at[1]);
  check("d<T>/d(width) (1e-7)", worst[2] < 1e-7, num(worst[2]) + " at " + at[2]);
}

/// A transmission of two terms with abundances and a spread: the tree's value is the function of the weighted sum,
/// its backward pass the function's derivatives; a yield with a spread is refused.
void TestTree() {
  std::printf("the tree with a spread\n");
  PredictionSetup s;
  s.reaction.transmission = 0.02;
  s.reaction.thicknessSpread = Spread(ThicknessSpread::Shape::Gaussian, 0.05, true);
  s.reaction.combination = ReactionSpec::Combination::Sum;
  PredictionTerm t0, t1;
  t0.entranceKey = t0.exitKey = 1;
  t0.nucleus = 1;
  t1.entranceKey = t1.exitKey = 5;
  t1.nucleus = 2;
  t0.total = t1.total = true;
  s.terms = {t0, t1};
  s.sample = 2;
  s.sampleName = "mix";
  s.thickness = 0.02;
  const Prediction p = BuildPrediction(s);
  check("text", PredictionText(p) == "transmission(n=0.02, gaussian rms 5%, sum(abundance(mix, 1)*sigma_total(1->1), "
                                     "abundance(mix, 2)*J0/J1*sigma_total(5->5)))",
        PredictionText(p));
  // inputs: leaves v, the frame factor 1, parameters by kind
  const double v[2] = {180.0, 40.0}, a[3] = {0.0, 0.7, 0.3}, n = 0.02;
  std::vector<double> leaf, factor(p.factors.size(), 1.0), param;
  for (const LeafSelector &l : p.leaves) leaf.push_back(v[l.term]);
  for (const ParamRef &q : p.params) param.push_back(q.kind == ParamRef::Kind::Abundance ? a[q.nucleus] : n);
  std::vector<PointArray> leafArray, factorArray;
  for (double &x : leaf) leafArray.push_back({&x, 1});
  for (double &x : factor) factorArray.push_back({&x, 1});
  std::vector<const SubPointFold *> folds{nullptr};
  Inputs in;
  in.leaves = leafArray;
  in.factors = factorArray;
  in.params = param.data();
  in.folds = folds;
  Workspace ws;
  const double sum = a[1] * v[0] + a[2] * v[1];
  double dS, dN;
  const double want = node::SpreadTransmission(s.reaction.thicknessSpread, n, sum, &dS, &dN);
  const double got = p.tree.Value(in, 0, ws);
  check("value = <T>(n, sum_k w_k sigma_k), not exp(-n s)", rel(got, want) < 1e-15 && rel(got, std::exp(-n * sum)) > 1e-3,
        num(got) + " vs " + num(want) + ", exp(-n s) " + num(std::exp(-n * sum)));
  std::vector<double> leafBar(leaf.size(), 0.0), paramBar(param.size() + 1, 0.0);
  std::vector<double *> leafCot;
  for (double &x : leafBar) leafCot.push_back(&x);
  Cotangents cot;
  cot.leaves = leafCot;
  cot.params = paramBar.data();
  const double g = 1.0;
  const bool ok = p.tree.Backward(in, 1, &g, cot, ws);
  bool leavesOk = ok, paramsOk = ok;
  for (std::size_t k = 0; k < p.leaves.size(); k++) leavesOk = leavesOk && rel(leafBar[k], dS * a[p.leaves[k].term + 1]) < 1e-14;
  for (std::size_t q = 0; q < p.params.size(); q++) {
    const double expect = p.params[q].kind == ParamRef::Kind::Abundance ? dS * v[p.params[q].nucleus - 1] : dN;
    paramsOk = paramsOk && rel(paramBar[q], expect) < 1e-14;
  }
  check("backward: the leaves get d<T>/ds times their weights", leavesOk);
  check("backward: abundances d<T>/ds sigma_k, thickness d<T>/dn (the relative width included)", paramsOk);

  // the width as a parameter: the tree reads it from the parameters (0.08 here, not the 0.05 it was built with), and
  // the backward pass returns d<T>/d(width) in its slot; at 0 the value is exp(-n s) and that derivative is 0
  PredictionSetup f = s;
  f.reaction.thicknessSpread.fitted = true;
  const Prediction pf = BuildPrediction(f);
  std::size_t slot = pf.params.size();
  for (std::size_t q = 0; q < pf.params.size(); q++)
    if (pf.params[q].kind == ParamRef::Kind::ThicknessSpread) slot = q;
  check("a fitted width is one more parameter of the tree", pf.params.size() == p.params.size() + 1 && slot < pf.params.size());
  if (slot < pf.params.size()) {
    bool valueOk = true, backOk = true;
    for (const double w : {0.08, 0.3, 0.0}) {
      std::vector<double> pv;
      for (const ParamRef &q : pf.params)
        pv.push_back(q.kind == ParamRef::Kind::Abundance ? a[q.nucleus] : q.kind == ParamRef::Kind::ThicknessSpread ? w : n);
      Inputs inF = in;
      inF.params = pv.data();
      double dSf, dNf, dWf;
      double wantF = std::exp(-n * sum);  // at a width of 0 the tree takes the plain transmission
      dSf = -n * wantF, dNf = -sum * wantF, dWf = 0.0;
      if (w > 0.0) wantF = node::SpreadTransmission(Spread(ThicknessSpread::Shape::Gaussian, w, true), n, sum, &dSf, &dNf, &dWf);
      const double gotF = pf.tree.Value(inF, 0, ws);
      const bool vOk = rel(gotF, wantF) < 1e-15 && (w == 0.0 || rel(gotF, want) > 1e-4);
      if (!vOk) std::printf("    width %g: value %.17g, want %.17g (at 0.05: %.17g)\n", w, gotF, wantF, want);
      valueOk = valueOk && vOk;
      std::vector<double> lb(leaf.size(), 0.0), pb(pv.size() + 1, 0.0);
      std::vector<double *> lc;
      for (double &x : lb) lc.push_back(&x);
      Cotangents cf;
      cf.leaves = lc;
      cf.params = pb.data();
      backOk = backOk && pf.tree.Backward(inF, 1, &g, cf, ws);
      for (std::size_t q = 0; q < pf.params.size(); q++) {
        const double expect = pf.params[q].kind == ParamRef::Kind::Abundance ? dSf * v[pf.params[q].nucleus - 1]
                              : q == slot ? dWf : dNf;
        const bool bOk = expect == 0.0 ? pb[q] == 0.0 : rel(pb[q], expect) < 1e-14;
        if (!bOk) std::printf("    width %g, parameter %zu: backward %.17g, want %.17g\n", w, q, pb[q], expect);
        backOk = backOk && bOk;
      }
      if (w > 0.0) {  // and d<T>/d(width) is a derivative of the tree's own value
        const double h = 1e-6 * w;
        std::vector<double> up = pv, dn = pv;
        up[slot] += h;
        dn[slot] -= h;
        Inputs iu = inF, id = inF;
        iu.params = up.data();
        id.params = dn.data();
        const double fd = (pf.tree.Value(iu, 0, ws) - pf.tree.Value(id, 0, ws)) / (2 * h);
        backOk = backOk && rel(pb[slot], fd) < 1e-8;
      }
    }
    check("fitted width: the value follows the parameter (0.08, 0.3; exp(-n s) at 0)", valueOk);
    check("fitted width: backward returns d<T>/d(width) (central differences of the tree, 1e-8), 0 at 0", backOk);
  }

  PredictionSetup y = s;
  y.reaction.transmission = 0.0;
  y.reaction.yieldThickness = 0.02;
  y.sample = 0;
  y.terms[1].total = false;
  y.terms[1].yieldTotal = true;
  y.terms[0].total = false;
  bool threw = false;
  try {
    BuildPrediction(y);
  } catch (const std::invalid_argument &) {
    threw = true;
  }
  check("a yield with a spread is refused by the tree", threw);
}

}  // namespace

int main() {
  TestValues();
  TestDerivatives();
  TestTree();
  if (failures) {
    std::printf("FAILED: %d check(s)\n", failures);
    return 1;
  }
  std::printf("all thickness-spread checks passed\n");
  return 0;
}
