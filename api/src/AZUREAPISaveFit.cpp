// A fit's values into its project (SaveFit.h).
#include "SaveFit.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

#include "AChannel.h"
#include "CompoundSystem.h"
#include "JGroup.h"
#include "PPair.h"
#include "ThmBlockEdits.h"
#include "ThmExperiment.h"
#include "azure2/experiment/LevelEdits.h"
#include "azure2/experiment/ProjectReader.h"
#include "azure2/experiment/ValueText.h"
#include "azure2/io/Document.h"

namespace ex = azure2::experiment;
namespace io = azure2::io;

std::string PlaceLevelValues(const std::string &projectText, const std::vector<LevelParameterValue> &values,
                             std::vector<std::string> &unplaced, int &written) {
  unplaced.clear();
  written = 0;
  io::Document doc = io::Document::Parse(projectText);
  // the rows that state a width of 0 (an active level's), by (group, level, pair key, l, 2s)
  std::set<std::tuple<int, int, int, int, int>> statedZero;
  {
    ex::LevelRowTable t;
    std::string why;
    if (!ex::ReadLevelRowTable(doc, t, why)) throw std::invalid_argument("the levels of the project: " + why);
    for (const ex::LevelEntry &l : t.levels) {
      if (!l.active) continue;
      for (int r : l.rows) {
        const ex::LevelRowLine &row = t.rows[r];
        if (row.width == 0.0) statedZero.insert({l.group, l.level, row.channel.pairKey, row.channel.l, row.channel.twoS});
      }
    }
  }
  std::vector<ex::LevelValue> edits;
  std::vector<const LevelParameterValue *> of;
  for (const LevelParameterValue &v : values) {
    // a fixed width whose row states 0 keeps its 0 (SaveFit.h)
    if (!v.energy && v.fixed && statedZero.count({v.group, v.level, v.pairKey, v.l, v.twoS})) continue;
    ex::LevelValue lv;
    lv.kind = v.energy ? ex::LevelValue::Kind::Energy : ex::LevelValue::Kind::Width;
    lv.group = v.group;
    lv.level = v.level;
    lv.channel = v.energy ? ex::LevelChannelInfo{0, 0, 0} : ex::LevelChannelInfo{v.pairKey, v.l, v.twoS};
    lv.value = v.value;
    edits.push_back(lv);
    of.push_back(&v);
  }
  const ex::LevelEdit e = ex::LevelValueEdits(doc, edits);
  if (!e.error.empty()) throw std::invalid_argument(e.error);
  for (const auto &u : e.unplaced)
    if (!of[u.first]->fixed) unplaced.push_back(of[u.first]->name + " (" + u.second + ")");
  if (!unplaced.empty()) return std::string();
  for (const ex::LineReplacement &r : e.replacements) doc.ReplaceLines(r.first, r.last, r.lines);
  written = (int)(edits.size() - e.unplaced.size());
  return doc.Write();
}

std::string PlaceCoherentValues(const std::string &projectText, const std::vector<CoherentValue> &values) {
  if (values.empty()) return projectText;
  // per experiment (in the order first named), per combination (J^pi, exit key, channels; in the order first named),
  // the value and fixed flag of each term given
  struct Combination {
    std::string jpi, channels;
    int exitKey = 0;
    std::map<int, std::pair<double, bool>> terms;
  };
  std::vector<std::pair<std::string, std::vector<Combination>>> experiments;
  for (const CoherentValue &v : values) {
    auto e = std::find_if(experiments.begin(), experiments.end(), [&](const auto &x) { return x.first == v.experiment; });
    if (e == experiments.end()) e = experiments.insert(experiments.end(), {v.experiment, {}});
    auto c = std::find_if(e->second.begin(), e->second.end(), [&](const Combination &x) {
      return x.jpi == v.jpi && x.exitKey == v.exitKey && x.channels == v.channels;
    });
    if (c == e->second.end()) c = e->second.insert(e->second.end(), Combination{v.jpi, v.channels, v.exitKey, {}});
    c->terms[v.term] = {v.value, v.fixed};
  }
  io::Document doc = io::Document::Parse(projectText);
  for (const auto &e : experiments) {
    std::string text;
    for (const Combination &c : e.second) {
      const int n = (c.terms.count(2) || c.terms.count(3)) ? 4 : 2;
      std::string vals;
      for (int k = 0; k < n; k++) {
        const auto t = c.terms.find(k);
        char number[40];
        std::snprintf(number, sizeof number, "%.17g", t == c.terms.end() ? 0.0 : t->second.first);
        vals += (k ? "," : "") + std::string(number) + (t != c.terms.end() && t->second.second ? "f" : "");
      }
      text += (text.empty() ? "" : ";") + c.jpi + ":" + std::to_string(c.exitKey) + ":" + c.channels +
              (n == 4 ? ":linear" : "") + "=" + vals;
    }
    // the engine's canonical text of the terms (as pyazr wrote it through parse_thm_cbackground)
    std::vector<ThmExperiment::CoherentTerm> terms;
    const std::string refused = ParseThmCoherentBackground(text, terms);
    if (!refused.empty()) throw std::invalid_argument("experiment[" + e.first + "] cbackground: " + refused);
    const io::Document::Section *s = doc.Find("thm");
    if (!s || s->close == io::Document::Section::npos)
      throw std::invalid_argument("the project has no closed <thm> section for experiment[" + e.first + "]");
    const std::vector<std::string> body = doc.Body(*s);
    std::vector<ThmLineEdit> edits;
    std::string why;
    if (!ThmExperimentEdits(body, e.first, "cbackground", FormatThmCoherentBackground(terms), ThmChange::Set, edits, why))
      throw std::invalid_argument("experiment[" + e.first + "]: " + why);
    doc.ReplaceLines(s->open + 1, s->close, ApplyThmLineEdits(body, edits));
  }
  return doc.Write();
}

FitPlacement PlaceFitValues(AZUREAPI &api, const std::string &projectText, const std::string &projectDir,
                            const vector_r &free, bool fittedNorms) {
  FitPlacement out;
  const std::vector<bool> fixed = api.params_fixed();
  const std::vector<ParameterRecord> &records = api.GetParameterRecords();
  vector_r full = api.params_all_rwa();
  {
    std::size_t k = 0;
    for (std::size_t i = 0; i < full.size(); i++)
      if (!fixed[i]) {
        if (k >= free.size()) throw std::invalid_argument("PlaceFitValues: fewer values than free parameters");
        full[i] = free[k++];
      }
    if (k != free.size()) throw std::invalid_argument("PlaceFitValues: more values than free parameters");
  }
  // the value of every parameter (a fixed one included) as <levels> states it: the physical one, as Session.transform;
  // with the option transform off the rows hold the formal parameters themselves, and physical widths written there
  // would be read back as amplitudes
  vector_r want = full;
  if (api.configure().paramMask & Config::TRANSFORM_PARAMETERS) {
    const vector_r rmatrix = api.TransformAllRWAParameters(full, true);
    for (std::size_t i = 0; i < rmatrix.size() && i < want.size(); i++) want[i] = rmatrix[i];
  }

  const CompoundSystem *nuc = api.compound();
  std::vector<LevelParameterValue> values;
  for (std::size_t i = 0; i < records.size() && i < want.size(); i++) {
    const ParameterRecord &r = records[i];
    const std::string kind = r.Row().key;
    if (kind == "cbkg") out.cbkg++;
    if (kind != "energy" && kind != "width") continue;
    LevelParameterValue v;
    v.name = api.params_names((int)i);
    v.energy = kind == "energy";
    v.group = r.jGroup;
    v.level = r.level;
    if (!v.energy) {
      const AChannel *c = nuc->GetJGroup(r.jGroup)->GetChannel(r.channel);
      v.pairKey = nuc->GetPair(c->GetPairNum())->GetPairKey();
      v.l = c->GetL();
      v.twoS = (int)std::lround(2.0 * c->GetS());
    }
    v.fixed = fixed[i];
    v.value = want[i];
    values.push_back(v);
  }
  const std::string placed = PlaceLevelValues(projectText, values, out.unplaced, out.levelValues);
  if (!out.unplaced.empty()) return out;
  // the THM coherent backgrounds into their experiments, at the fit's values (not transformed)
  std::vector<CoherentValue> coherent;
  for (std::size_t i = 0; i < records.size() && i < full.size(); i++) {
    const ParameterRecord &r = records[i];
    if (r.Row().key != std::string("cbkg")) continue;
    const JGroup *g = nuc->GetJGroup(r.jGroup);
    const AChannel *in = g->GetChannel(r.channel), *exit = g->GetChannel(r.exitChannel);
    CoherentValue v;
    v.experiment = r.thmExperiment;
    v.jpi = ThmSpinText(g->GetJ()) + (g->GetPi() > 0 ? "+" : "-");
    v.exitKey = nuc->GetPair(exit->GetPairNum())->GetPairKey();
    v.channels = ThmSpinText(in->GetS()) + "," + std::to_string(in->GetL()) + "," + ThmSpinText(exit->GetS()) + "," +
                 std::to_string(exit->GetL());
    v.term = r.thmTerm;
    v.value = full[i];
    v.fixed = fixed[i];
    coherent.push_back(v);
  }
  io::Document doc = io::Document::Parse(PlaceCoherentValues(placed, coherent));

  // the nuisances into the record fields they come from (Project._write_parameter_values)
  std::map<std::string, double> nuisances;
  {
    std::size_t k = 0;
    for (std::size_t i = 0; i < records.size(); i++) {
      const bool isFree = !fixed[i];
      // a coherent background is written into <thm> above, not into a record field
      if (fittedNorms && isFree && records[i].Row().key != std::string("cbkg")) nuisances[api.params_names((int)i)] = free[k];
      if (!fittedNorms && records[i].Row().key == std::string("abundance")) nuisances[api.params_names((int)i)] = want[i];
      if (isFree) k++;
    }
  }
  if (!nuisances.empty()) {
    ex::Format3ReadOptions read;
    read.projectDir = projectDir;
    const ex::Format3Project c = ex::ReadFormat3Text(doc.Write(), read);
    std::vector<ex::ValueEdit> edits;
    for (const auto &v : nuisances) {
      const auto source = c.built.parameterSources.find(v.first);
      std::string why = "no record field holds this parameter's value";
      ex::ValueEdit edit;
      if (source != c.built.parameterSources.end() && ex::ParameterValueEdit(c.validated, source->second, v.second, edit, why))
        edits.push_back(edit);
      else
        out.notWritten.push_back(v.first + " (" + why + ")");
    }
    std::sort(edits.begin(), edits.end(), [](const ex::ValueEdit &a, const ex::ValueEdit &b) {
      return a.line != b.line ? a.line < b.line : a.col > b.col;
    });
    for (const ex::ValueEdit &v : edits) {
      const std::string line = doc.Line(v.line - 1);
      if (line.compare(v.col - 1, v.old.size(), v.old) != 0)
        throw std::logic_error("PlaceFitValues: line " + std::to_string(v.line) + ": the value '" + v.old +
                               "' is not at column " + std::to_string(v.col));
      doc.ReplaceLines(v.line - 1, v.line, {line.substr(0, v.col - 1) + v.text + line.substr(v.col - 1 + v.old.size())});
    }
    out.nuisances = (int)edits.size();
  }
  out.text = doc.Write();
  return out;
}
