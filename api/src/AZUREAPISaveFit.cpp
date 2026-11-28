// A fit's values into its project (SaveFit.h).
#include "SaveFit.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

#include "AChannel.h"
#include "CompoundSystem.h"
#include "JGroup.h"
#include "PPair.h"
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
  // the physical value of every parameter (a fixed one included), as Session.transform
  vector_r want = full;
  {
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
  io::Document doc = io::Document::Parse(placed);

  // the nuisances into the record fields they come from (Project._write_parameter_values)
  std::map<std::string, double> nuisances;
  {
    std::size_t k = 0;
    for (std::size_t i = 0; i < records.size(); i++) {
      const bool isFree = !fixed[i];
      if (fittedNorms && isFree) nuisances[api.params_names((int)i)] = free[k];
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
