// azure2::front: what the window shows of the rate and MINOS commands' results, and a project saved into another folder
// (Engine.h; docs/upgrade/qt_gui.md section 21).
#include "azure2/front/Engine.h"
#include "azure2/support/ClassicNumeric.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>

#include "azure2/convert/Convert.h"
#include "azure2/experiment/ProjectPaths.h"
#include "azure2/io/ConfigSection.h"

namespace azure2 {
namespace front {

namespace ex = azure2::experiment;
namespace fs = std::filesystem;

namespace {

bool Number(const std::string &token, double &out) {
  char *end = nullptr;
  out = std::strtod(token.c_str(), &end);
  return !token.empty() && end && *end == '\0';
}

/// `path` as read from `from` (relative), written relative to `to`; an absolute or empty path is kept.
std::string Moved(const std::string &path, const fs::path &from, const fs::path &to) {
  if (path.empty() || ex::IsAbsolutePath(path)) return path;
  const fs::path target = (from / path).lexically_normal();
  const fs::path relative = target.lexically_relative(to);
  return relative.empty() ? target.generic_string() : relative.generic_string();
}

/// Every path of a value's pieces (a path, the file of a grid, the parts of a structured value) rewritten by `move`;
/// true when one changed.
bool MovePaths(ValueParts &parts, const std::function<std::string(const std::string &)> &move) {
  bool changed = false;
  if ((parts.type == "path" || (parts.type == "grid" && parts.gridKind == "file")) && !parts.text.empty()) {
    const std::string to = move(parts.text);
    if (to != parts.text) {
      parts.text = to;
      changed = true;
    }
  }
  for (NamedValue &p : parts.parts) changed = MovePaths(p.value, move) || changed;
  return changed;
}

}  // namespace

bool ReadReactionRates(const Project &project, RateTable &out, std::string &why) {
  const support::ClassicNumericScope numeric;  // the numbers of files in the "C" locale (ClassicNumeric.h)
  out = RateTable();
  std::string dir = ex::PathToOpen(project.Directory(), project.ConfigValue("output_dir"));
  if (!dir.empty() && dir.back() != '/') dir += '/';
  out.file = dir + "reactionrates.out";
  std::ifstream in(out.file);
  if (!in) {
    why = "no reaction rate yet (" + out.file + ")";
    return false;
  }
  std::string line;
  int n = 0;
  while (std::getline(in, line)) {
    n++;
    std::istringstream s(line);
    std::string a, b, more;
    if (!(s >> a)) continue;
    if (n == 1 && a == "T9") continue;  // the header the engine writes
    RatePoint p;
    if (!(s >> b) || (s >> more) || !Number(a, p.temperature) || !Number(b, p.rate)) {
      why = out.file + ":" + std::to_string(n) + ": not a temperature and a rate: " + line;
      out.points.clear();
      return false;
    }
    out.points.push_back(p);
  }
  if (out.points.empty()) {
    why = out.file + " holds no rate";
    return false;
  }
  return true;
}

bool ReadParameterErrors(const std::string &path, std::vector<ParameterInterval> &out, std::string &why) {
  const support::ClassicNumericScope numeric;
  out.clear();
  std::ifstream in(path);
  if (!in) {
    why = "cannot read " + path;
    return false;
  }
  std::string line;
  int n = 0;
  while (std::getline(in, line)) {
    n++;
    std::istringstream s(line);
    std::string name, v, lo, hi;
    if (!(s >> name) || name[0] == '#') continue;
    ParameterInterval p;
    p.name = name;
    if (!(s >> v >> lo >> hi) || !Number(v, p.value) || !Number(lo, p.lower) || !Number(hi, p.upper)) {
      why = path + ":" + std::to_string(n) + ": not a name, a value and two errors: " + line;
      out.clear();
      return false;
    }
    out.push_back(p);
  }
  return true;
}

bool RebasePaths(Project &project, const std::string &newDirectory, std::vector<std::string> *changed, std::string &why) {
  const support::ClassicNumericScope numeric;
  const fs::path from = fs::path(project.Directory()).lexically_normal();
  std::error_code ec;
  const fs::path to = fs::absolute(newDirectory, ec).lexically_normal();
  if (ec) {
    why = newDirectory + ": " + ec.message();
    return false;
  }
  if (from == to) return true;
  const auto move = [&](const std::string &p) { return Moved(p, from, to); };

  // every edit is made and checked first; the project is changed only when all of them read back
  struct RecordEdit {
    std::string section;
    Record record;
  };
  std::vector<RecordEdit> records;
  std::vector<std::pair<std::string, std::string>> config;
  std::vector<ThmEntry> thm;
  std::vector<std::string> said;

  std::map<std::string, const KindInfo *> kinds;
  const std::vector<KindInfo> table = RecordKinds();
  for (const KindInfo &k : table) kinds[k.kind] = &k;
  for (const auto &section : RecordSections()) {
    for (const Record &r : project.Records(section.first)) {
      const auto k = kinds.find(r.kind);
      if (k == kinds.end()) continue;
      Record edited = r;
      bool any = false;
      for (Field &f : edited.fields) {
        const FieldInfo *info = nullptr;
        for (const FieldInfo &fi : k->second->fields)
          if (fi.key == f.key) info = &fi;
        if (!info || (info->type != "path" && info->type != "grid" && info->type != "structured")) continue;
        ValueParts parts;
        std::string reason;
        if (!ParseFieldValue(r.kind, f.key, f.value, r.Value("quantity"), parts, reason)) continue;  // Validate says it
        if (!MovePaths(parts, move)) continue;
        const std::string text = FieldValueText(r.kind, f.key, parts);
        ValueParts back;
        if (!ParseFieldValue(r.kind, f.key, text, r.Value("quantity"), back, reason)) {
          why = r.name + "." + f.key + ": the rewritten value '" + text + "' does not read back: " + reason;
          return false;
        }
        said.push_back(r.name + "." + f.key + ": " + f.value + " -> " + text);
        f.value = text;
        any = true;
      }
      if (any) records.push_back({section.first, edited});
    }
  }
  for (const io::ConfigKey &key : io::ConfigKeys()) {
    if (key.kind != io::ConfigKey::Path) continue;
    const std::string value = project.ConfigValue(key.name);
    const std::string moved = move(value);
    if (moved == value) continue;
    config.push_back({key.name, moved});
    said.push_back(std::string(key.name) + ": " + value + " -> " + moved);
  }
  for (ThmEntry e : ThmEntries(project)) {
    const std::size_t at = e.value.find("table:");
    if (e.experiment.empty() || at == std::string::npos) continue;
    const std::string file = e.value.substr(at + 6), moved = move(file);
    if (moved == file) continue;
    said.push_back("experiment[" + e.experiment + "]." + e.key + ": " + e.value + " -> " + e.value.substr(0, at + 6) + moved);
    e.value = e.value.substr(0, at + 6) + moved;
    thm.push_back(e);
  }

  for (const RecordEdit &e : records)
    if (!project.SetRecord(e.section, e.record, why)) return false;
  for (const auto &c : config)
    if (!project.SetConfig(c.first, c.second, why)) return false;
  for (const ThmEntry &e : thm)
    if (!SetThmExperimentKey(project, e.experiment, e.key, e.value, why)) return false;
  if (changed) *changed = said;
  return true;
}

bool ConvertParameterFile(const std::string &oldParameterFile, const std::string &oldProject, const std::string &to,
                          std::vector<std::pair<std::string, std::string>> &renamed, std::string &why) {
  const support::ClassicNumericScope numeric;
  renamed.clear();
  auto read = [](const std::string &path, std::string &out) {
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    std::ostringstream s;
    s << in.rdbuf();
    out = s.str();
    return true;
  };
  std::string parameters, project;
  if (!read(oldParameterFile, parameters)) {
    why = "cannot read " + oldParameterFile;
    return false;
  }
  if (!read(oldProject, project)) {
    why = "cannot read the project " + oldProject;
    return false;
  }
  std::error_code ec;
  if (fs::exists(to, ec)) {
    why = to + " exists: not overwritten";
    return false;
  }
  const convert::ParameterFileConversion c =
      convert::ConvertParameterFile(parameters, project, fs::path(oldProject).parent_path().string().empty()
                                                             ? std::string(".")
                                                             : fs::path(oldProject).parent_path().string());
  if (!c.refusal.empty()) {
    why = oldProject + ": " + c.refusal;
    return false;
  }
  std::ofstream out(to, std::ios::binary);
  if (!(out << c.text) || !out.flush()) {
    why = "cannot write " + to;
    return false;
  }
  renamed = c.renamed;
  return true;
}

}  // namespace front
}  // namespace azure2
