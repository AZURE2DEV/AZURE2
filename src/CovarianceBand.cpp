#include "CovarianceBand.h"
#include "CompoundSystem.h"
#include "WorkingCopy.h"
#include "AZUREParams.h"
#include "Config.h"
#include "LevelState.h"
#include "Segment.h"
#include "Unit.h"
#include "ModelPass.h"
#include <fstream>
#include <memory>
#include <sstream>
#include <cmath>
#include <map>
#include <tuple>

namespace {

// Lower-triangular packed index used by ROOT::Minuit2::MnUserCovariance.
inline int TriIndex(int i, int j) {
  return (i <= j) ? (j * (j + 1)) / 2 + i : (i * (i + 1)) / 2 + j;
}

// A parameter's identity, used to match columns across runs.  R-matrix columns
// are keyed on (kind, jGroup, level, channel); norm/shift columns on
// (kind, segment), shift-function terms on (kind, segment, j), abundances on
// (kind, sample, nucleus), THM coherent-background ones on (kind, index), with
// the unused slots set to -1.
std::tuple<int, int, int, int> IdentityKey(const ParamDesc &d) {
  int kind = (int)d.kind;
  switch (d.kind) {
    case ParamKind::LevelEnergy: return std::make_tuple(kind, d.jGroup, d.level, -1);
    case ParamKind::Gamma:
    case ParamKind::RadiativeDecay: return std::make_tuple(kind, d.jGroup, d.level, d.channel);
    case ParamKind::Norm: return std::make_tuple(kind, d.segment, -1, -1);
    case ParamKind::EnergyShift: return std::make_tuple(kind, d.segment, -1, -1);
    case ParamKind::EnergyShiftSqrt: return std::make_tuple(kind, d.segment, -1, -1);
    case ParamKind::EnergyShiftFn: return std::make_tuple(kind, d.segment, d.fnTerm, -1);
    case ParamKind::Abundance: return std::make_tuple(kind, d.sample, d.nucleus, -1);
    case ParamKind::ThmCoherent: return std::make_tuple(kind, d.channel, -1, -1);  // channel = its index
    case ParamKind::Screening: return std::make_tuple(kind, d.screening, -1, -1);
    case ParamKind::Density: return std::make_tuple(kind, d.density, -1, -1);
    case ParamKind::Doppler: return std::make_tuple(kind, d.doppler, -1, -1);
    case ParamKind::Thickness: return std::make_tuple(kind, d.segment, -1, -1);
    case ParamKind::Apparatus: return std::make_tuple(kind, d.apparatus, -1, -1);
    case ParamKind::IsospinShift: return std::make_tuple(kind, d.nucleus, -1, -1);
    case ParamKind::IsospinMix: return std::make_tuple(kind, d.jGroup, d.level, d.channel);
    case ParamKind::AngleShift: return std::make_tuple(kind, d.angleScale, -1, -1);
    case ParamKind::ThicknessSpread: return std::make_tuple(kind, d.spread, -1, -1);
  }
  return std::make_tuple(kind, -1, -1, -1);
}

}  // namespace

bool IsApparatusBandParameter(ParamKind kind) {
  switch (kind) {
    case ParamKind::Abundance:
    case ParamKind::Screening:
    case ParamKind::Density:
    case ParamKind::Doppler:
    case ParamKind::Thickness:
    case ParamKind::ThicknessSpread:
    case ParamKind::Apparatus: return true;
    default: return false;
  }
}

bool IsBandParameter(ParamKind kind) {
  return IsRMatrixParameter(kind) || kind == ParamKind::ThmCoherent || IsApparatusBandParameter(kind);
}

std::vector<int> BandPackedColumns(const ParamIndexMap &pmap) {
  std::vector<int> cols;
  const int n = pmap.NumPacked();
  for (int a = 0; a < n; a++)
    if (IsBandParameter(pmap.Desc(pmap.PackedToFull(a)).kind)) cols.push_back(a);
  return cols;
}

void AddApparatusSensitivities(const CompoundSystem *compound, const LevelState &state, const LevelInputs &inputs,
                               WorkingCopy *data, const Config &config, const ParamIndexMap &pmap, const vector_r &full,
                               std::map<Unit *, vector_r> &fullGrad) {
  std::vector<int> cols;
  for (int a : BandPackedColumns(pmap))
    if (IsApparatusBandParameter(pmap.Desc(pmap.PackedToFull(a)).kind)) cols.push_back(a);
  if (cols.empty()) return;
  // The model of every unit at a vector, on copies (as AZURECalc::WriteIterationOutput evaluates a snapshot): the
  // caller's state and data keep the best fit's values and grids.
  LevelState ls(state);
  std::unique_ptr<WorkingCopy> copy(data->Clone());
  azure2::Results results;
  // The points with a model record: those of the data set's own segments (WorkingCopy::LayoutResults), in one order
  // in the copy and in `data`.
  std::vector<Unit *> points;
  for (const Segment &seg : data->Data().GetSegments())
    for (Unit &point : seg.GetPoints(*data)) points.push_back(&point);
  auto modelAt = [&](const vector_r &p, std::vector<double> &values) {
    compound->FillCompoundFromParams(p, ls);
    copy->FillNormsFromParams(p);
    copy->FillEnergyShiftsFromParams(p, results, compound, &ls, &inputs, &config);
    if (config.paramMask & Config::USE_BRUNE_FORMALISM) compound->CalcShiftFunctions(config, ls);
    azure2::EvaluateModel(*copy, compound, ls, config, results, azure2::LeafValues::Calculate);
    values.clear();
    for (const Segment &seg : copy->Data().GetSegments())
      for (const Unit &point : seg.GetPoints(*copy)) values.push_back(point.GetModelValue(results));
  };
  const int nPacked = pmap.NumPacked();
  std::vector<double> plus, minus;
  for (int a : cols) {
    const int f = pmap.PackedToFull(a);
    if (f < 0 || f >= (int)full.size()) continue;
    const double h = 1.0e-6 * (std::fabs(full[f]) + 1.0);
    vector_r p = full;
    p[f] = full[f] + h;
    modelAt(p, plus);
    p[f] = full[f] - h;
    modelAt(p, minus);
    for (std::size_t i = 0; i < points.size() && i < plus.size() && i < minus.size(); i++) {
      const double d = (plus[i] - minus[i]) / (2.0 * h);
      std::map<Unit *, vector_r>::iterator it = fullGrad.find(points[i]);
      if (it == fullGrad.end()) {
        if (d == 0.0) continue;
        it = fullGrad.emplace(points[i], vector_r(nPacked, 0.0)).first;
      }
      if ((int)it->second.size() < nPacked) it->second.resize(nPacked, 0.0);
      it->second[a] = d;
    }
  }
}

BandCovariance BuildBandCovarianceFromMinuit(const std::vector<double> &covData,
                                             const ParamIndexMap &pmap) {
  BandCovariance cov;
  const int n = pmap.NumPacked();
  if (n <= 0) return cov;
  // Minuit stores the lower triangle: n(n+1)/2 entries for n variable params.
  if ((int)covData.size() != n * (n + 1) / 2) return cov;

  // Keep only the band columns (R-matrix, and THM coherent background if any):
  // the band is insensitive to norms and
  // energy shifts, so their rows/columns never contribute to dXS.  Dropping them
  // makes the saved matrix and the free-parameter count reflect the R-matrix
  // parameters alone (stable across fit and extrapolation runs).
  const std::vector<int> rc = BandPackedColumns(pmap);
  const int m = (int)rc.size();
  cov.cols.resize(m);
  for (int a = 0; a < m; a++) cov.cols[a] = pmap.Desc(pmap.PackedToFull(rc[a]));

  cov.M.assign(m, std::vector<double>(m, 0.0));
  for (int a = 0; a < m; a++)
    for (int b = 0; b < m; b++)
      cov.M[a][b] = covData[TriIndex(rc[a], rc[b])];
  return cov;
}

bool SaveBandCovariance(const std::string &path, const BandCovariance &cov) {
  std::ofstream out(path.c_str());
  if (!out) return false;
  // N x N matrix, one row per line, after '#' header lines (column names, scale
  // factor) that numpy.loadtxt, LoadBandCovariance and older builds skip.
  const int n = cov.size();
  if ((int)cov.names.size() == n && n > 0) {
    out << "#columns";
    for (const std::string &name : cov.names) out << " " << name;
    out << "\n";
  }
  out.precision(17);
  if (cov.scale != 1.0) out << "#scaled " << cov.scale << "\n";
  out << std::scientific;
  for (int a = 0; a < n; a++) {
    for (int b = 0; b < n; b++) out << cov.M[a][b] << (b + 1 < n ? " " : "");
    out << "\n";
  }
  return (bool)out;
}

bool LoadBandCovariance(const std::string &path, BandCovariance &cov) {
  std::ifstream in(path.c_str());
  if (!in) return false;
  cov.cols.clear();  // plain matrix carries no column identities
  cov.M.clear();
  cov.names.clear();

  // Read every non-empty line as a row of doubles ('#' header lines are skipped).  The file must be square.
  std::string line;
  while (std::getline(in, line)) {
    const size_t k = line.find_first_not_of(" \t");
    if (k != std::string::npos && line[k] == '#') {
      if (line.compare(k, 8, "#columns") == 0) {
        std::istringstream names(line.substr(k + 8));
        std::string name;
        while (names >> name) cov.names.push_back(name);
      }
      continue;
    }
    std::istringstream iss(line);
    std::vector<double> row;
    double v;
    while (iss >> v) row.push_back(v);
    if (!row.empty()) cov.M.push_back(row);
  }
  const int n = (int)cov.M.size();
  if (n <= 0) return false;
  for (int a = 0; a < n; a++)
    if ((int)cov.M[a].size() != n) {
      cov.M.clear();
      return false;
    }
  return true;
}

std::vector<std::vector<double>> RemapCovarianceToParamMap(const BandCovariance &saved,
                                                           const ParamIndexMap &pmap) {
  // Target columns are the current run's free band parameters (BandPackedColumns).
  const std::vector<int> rc = BandPackedColumns(pmap);
  const int m = (int)rc.size();
  std::vector<std::vector<double>> M(m, std::vector<double>(m, 0.0));
  if (saved.empty() || m <= 0) return M;

  // A covariance loaded from covariance.dat has no column identities, so its
  // columns are taken to be in BandPackedColumns order.  Copy it through when the
  // dimension matches the R-matrix count; a mismatch is reported and rejected by
  // BuildBandData, so here it simply leaves M zero.
  if (saved.cols.empty()) {
    if (saved.size() == m) M = saved.M;
    return M;
  }

  // Map each stored column's identity to its stored index.
  std::map<std::tuple<int, int, int, int>, int> savedIndex;
  for (int a = 0; a < saved.size(); a++) savedIndex[IdentityKey(saved.cols[a])] = a;

  // For each current R-matrix column, find the matching stored column (if any).
  std::vector<int> curToSaved(m, -1);
  for (int a = 0; a < m; a++) {
    auto it = savedIndex.find(IdentityKey(pmap.Desc(pmap.PackedToFull(rc[a]))));
    if (it != savedIndex.end()) curToSaved[a] = it->second;
  }

  for (int a = 0; a < m; a++) {
    if (curToSaved[a] < 0) continue;
    for (int b = 0; b < m; b++) {
      if (curToSaved[b] < 0) continue;
      M[a][b] = saved.M[curToSaved[a]][curToSaved[b]];
    }
  }
  return M;
}

double BandData::dXS(const std::vector<double> &g) const {
  const int n = (int)M.size();
  if ((int)g.size() != n) return 0.0;
  // v = g^T M g = sum_a g_a * (sum_b M_ab g_b).  Skip zero rows (norm/shift
  // columns and any parameter the point is insensitive to) for speed.
  double v = 0.0;
  for (int a = 0; a < n; a++) {
    if (g[a] == 0.0) continue;
    double Mg = 0.0;
    const std::vector<double> &Ma = M[a];
    for (int b = 0; b < n; b++) Mg += Ma[b] * g[b];
    v += g[a] * Mg;
  }
  return (v > 0.0) ? std::sqrt(v) : 0.0;
}

bool BuildBandData(const CompoundSystem *compound, LevelState &state, const LevelInputs &inputs, WorkingCopy *data, azure2::Results &results, const Config &config,
                   const BandCovariance &savedCov, BandData &out,
                   const std::vector<bool> *fixedMask, const vector_r *full) {
  out.compound = compound;
  out.M.clear();
  out.grad.clear();
  if (savedCov.empty()) return false;

  // Parameter-index map for the current run, using the same fixed mask (in
  // Minuit order) as the fitter: the caller's (param.par included), else the
  // .azr's -- mirrors AZURECalc::ResidualJacobian.
  AZUREParams tp;
  compound->FillMnParams(tp, state, inputs, &config);
  data->FillMnParams(tp);
  const int nMn = tp.GetMinuitParams().Params().size();
  std::vector<bool> fixed(nMn);
  for (int i = 0; i < nMn; i++) fixed[i] = tp.GetMinuitParams().Parameter(i).IsFixed();
  if (fixedMask && (int)fixedMask->size() == nMn) fixed = *fixedMask;

  ParamIndexMap pmap = BuildParamIndexMap(compound, data, fixed);

  // The band spans only the free R-matrix parameters (level energies and reduced
  // widths) and THM coherent-background ones; norms and energy shifts have zero
  // sensitivity and are excluded.
  const std::vector<int> rc = BandPackedColumns(pmap);
  const int m = (int)rc.size();

  // A covariance loaded from covariance.dat has no column identities; its
  // dimension must then equal the number of free band parameters, or its "#columns" header must name every band
  // column of this run (an extrapolation after a fit with a free target parameter, whose column this run has not:
  // its sensitivity here is zero, so dropping its row and column is exact).
  BandCovariance byName;
  if (savedCov.cols.empty() && savedCov.size() != m && (int)savedCov.names.size() == savedCov.size()) {
    std::map<std::string, int> savedIndex;
    for (int a = 0; a < savedCov.size(); a++) savedIndex[savedCov.names[a]] = a;
    std::vector<int> pick;
    for (int a = 0; a < m; a++) {
      std::map<std::string, int>::const_iterator it = savedIndex.find(tp.GetMinuitParams().GetName(pmap.PackedToFull(rc[a])));
      if (it == savedIndex.end()) break;
      pick.push_back(it->second);
    }
    if ((int)pick.size() == m) {
      byName.M.assign(m, std::vector<double>(m, 0.0));
      for (int a = 0; a < m; a++)
        for (int b = 0; b < m; b++) byName.M[a][b] = savedCov.M[pick[a]][pick[b]];
    }
  }
  const BandCovariance &useCov = byName.empty() ? savedCov : byName;
  if (useCov.cols.empty() && useCov.size() != m) {
    const bool coherent = data->Data().NumThmCoherentParams() > 0;
    config.outStream << "Data covariance size mismatch: covariance.dat has "
                     << savedCov.size() << " rows/columns but the model has " << m
                     << (coherent ? " free R-matrix and THM coherent-background parameters (level energies, "
                                    "reduced widths and cbkg values; "
                                  : " free R-matrix parameters (level energies and reduced widths; ")
                     << "with target and apparatus parameters where free; normalizations and energy shifts are "
                        "excluded), and its #columns header does not name each of them. "
                        "Skipping the uncertainty band."
                     << std::endl;
    return false;
  }

  vector_matrix_r shiftDeriv;
  const vector_matrix_r *sdp = nullptr;
  if (config.paramMask & Config::USE_BRUNE_FORMALISM) {
    compound->CalcShiftFunctions(config, state);
    shiftDeriv = BuildShiftDerivTable(compound, state, config);
    sdp = &shiftDeriv;
  }

  out.M = RemapCovarianceToParamMap(useCov, pmap);  // m x m, BandPackedColumns order

  // ComputeModelGradients yields full packed rows; reduce each to the band
  // columns so the sensitivities line up with the covariance.
  std::map<Unit *, vector_r> fullGrad;
  if (!ComputeModelGradients(compound, state, data, results, config, pmap, sdp, fullGrad, /*skipTHM=*/true))
    return false;

  // THM (HOES) points: their rows come from ComputeTHMRows (the HOES adjoint;
  // the T-matrix adjoint above does not cover them, state).  What the output file shows for a THM point is the model m
  // next to the data scaled by the profiled norm, d n*; the parameters move
  // both.  The band is therefore that of the model as it lies against the data,
  // q = s(p) m(p) / s(p0), s = 1/n*, whose gradient at the best fit is
  //   dq/dp = J_m + m (ds/dp)/s
  // (ComputeTHMRows' J_m and ds/dp; a fixed THM norm has ds/dp = 0 and the band
  // is that of m).  The overall scale of the THM model, arbitrary in THM, thus
  // gets no band: a change of the parameters that only rescales m leaves q put.
  const vector_r projectVector = tp.GetMinuitParams().Params();
  const vector_r &fullVector = (full && full->size() == projectVector.size()) ? *full : projectVector;
  {
    std::vector<THMRows> thm = ComputeTHMRows(compound, state, inputs, data, results, config, projectVector, pmap);
    const int nCols = pmap.NumPacked();
    for (const THMRows &tr : thm) {
      const Segment *seg = data->Data().GetSegment(tr.segment);
      size_t i = 0;
      for (int pid = 0; pid < seg->NumPoints(); pid++) {
        Unit *pt = seg->GetPoint(*data, pid + 1);
        if (!pt) continue;
        vector_r &row = fullGrad[pt];
        row.assign(nCols, 0.0);
        for (int c = 0; c < nCols; c++) {
          double g = tr.Jm[i * nCols + c];
          if (tr.profiled && tr.s != 0.0) g += tr.m[i] * tr.ds[c] / tr.s;
          // A THM experiment: through its shared norm and background.
          if (!tr.G.empty()) g = tr.G[i * nCols + c];
          row[c] = g;
        }
        i++;
      }
    }
  }
  // The apparatus columns (a fitted density, stopping scale, ...): central differences of the model at the best fit.
  AddApparatusSensitivities(compound, state, inputs, data, config, pmap, fullVector, fullGrad);
  for (std::map<Unit *, vector_r>::const_iterator it = fullGrad.begin();
       it != fullGrad.end(); ++it) {
    const vector_r &f = it->second;
    vector_r g(m, 0.0);
    for (int k = 0; k < m; k++)
      if (rc[k] < (int)f.size()) g[k] = f[rc[k]];
    out.grad[it->first] = g;
  }
  return true;
}
