// The reading path of a format-3 project (ProjectReader.h): records -> Validate -> pairs of <levels> -> Build.
#include "azure2/experiment/ProjectReader.h"

#include <algorithm>
#include <cstdio>
#include <functional>
#include <map>
#include <set>
#include <sstream>

#include "azure2/io/ConfigSection.h"
#include "azure2/io/Document.h"
#include "azure2/io/LevelRows.h"
#include "azure2/io/RecordReader.h"
#include "azure2/experiment/ThmSectionLines.h"

namespace azure2 {
namespace experiment {

bool Format3Project::Ok() const {
  for (const Diagnostic &d : diagnostics)
    if (d.severity == Severity::Error) return false;
  return true;
}

namespace {

// The <levels> section of a document read with io::ReadLevelSection; null when it is absent or not closed.
std::shared_ptr<const io::LevelSection> LevelSectionOf(const io::Document &doc) {
  const io::Document::Section *s = doc.Find("levels");
  if (!s || s->close == io::Document::Section::npos) return nullptr;
  std::ostringstream text;
  text << "<levels>\n";
  for (const std::string &line : doc.Body(*s)) text << line << "\n";
  text << "</levels>\n";
  std::istringstream in(text.str());
  return std::make_shared<const io::LevelSection>(io::ReadLevelSection(in));
}

// The names of the experiment[<name>] lines of <thm> (ReadThmSectionLine; the rest of the line is the THM block's
// grammar, read by the engine: src/ConfigThm.cpp).
std::set<std::string> ThmExperimentNames(const io::Document &doc) {
  std::set<std::string> names;
  const io::Document::Section *s = doc.Find("thm");
  if (!s) return names;
  for (const std::string &line : doc.Body(*s)) {
    const ThmSectionLine l = ReadThmSectionLine(line);
    if (l.experiment && l.text.find(']') != std::string::npos) names.insert(l.name);
  }
  return names;
}

// The old member and weight lists (segments= on an experiment line, weight[<k>]= / weightTest[<k>]=) do not exist in
// format 3 (project_format3.md section 3.9): the records say which data sets an experiment has and their weights.
// The engine would otherwise read such a list beside the members the records give.
void CheckThmOldLists(const io::Document &doc, std::vector<Diagnostic> &out) {
  const io::Document::Section *s = doc.Find("thm");
  if (!s) return;
  const std::vector<std::string> body = doc.Body(*s);
  for (std::size_t i = 0; i < body.size(); i++) {
    const ThmSectionLine l = ReadThmSectionLine(body[i]);
    std::string field;
    const std::string key = ThmOldListKey(l, field);
    if (key.empty()) continue;
    Diagnostic d;
    d.code = codes::kThmOldList;
    d.line = (int)(s->open + 2 + i);
    d.section = "thm";
    d.hasFound = true;
    d.found = key + "=";
    d.message = l.experiment ? "<thm> experiment[" + l.name + "]: segments= is the old member list; in format 3 a data set "
                                   "joins the experiment with its field '" + field + "'; remove segments= and set "
                                   "that field (AZURE2 --convert does it for an older project)"
                             : "<thm> " + key + "= is the old weight list; in format 3 the data set or extrapolation names "
                                   "its weight table with its field '" + field + "'; remove the line and set that "
                                   "field (AZURE2 --convert does it for an older project)";
    out.push_back(d);
  }
}

// Every `thm <name>` of an active data set or extrapolation names an experiment of <thm> (`global` names none):
// otherwise the engine's THM set-up would refuse the experiment it does have for having no data sets, not the name that
// is wrong.  An inactive record is checked when it is switched on (allRecordsActive), as its experiment's membership is
// (Build adds active members only).
void CheckThmExperimentNames(const io::Document &doc, const ValidationResult &validated, bool allRecordsActive,
                             std::vector<Diagnostic> &out) {
  const std::set<std::string> names = ThmExperimentNames(doc);
  for (const ValidatedRecord &r : validated.records) {
    const Value *active = r.Get("active");
    if (!allRecordsActive && active && active->word == "no") continue;
    for (const ValidatedField &f : r.fields) {
      if (f.key != "thm" || f.value.word == "global" || names.count(f.value.word)) continue;
      Diagnostic d;
      d.code = codes::kThmExperimentUnknown;
      d.line = f.line;
      d.column = f.col;
      d.section = r.section;
      d.recordKind = r.kind;
      d.record = r.name;
      d.field = "thm";
      d.hasFound = true;
      d.found = f.value.word;
      d.allowed.assign(names.begin(), names.end());
      d.allowed.push_back("global");
      d.message = "<thm> has no experiment[" + f.value.word + "] line" +
                  (names.empty() ? std::string(" (it has no experiment)") : "") +
                  "; name an experiment of <thm> or global, or add the line experiment[" + f.value.word + "] ...";
      out.push_back(d);
    }
  }
}

// A section the engine reads nothing of would leave the run as if it were absent: every section of the file must be a
// record section (Schema::Sections) or a section with a grammar of its own (Schema::GrammarSections), and a section
// inside another one that the outer section lists.  The old <potential> block has its own refusal (below); the
// sections that format 3 replaced are refused before this reader (io::NotFormat3Message), and here too for a caller
// that skipped that refusal.
/// The file's structure (io::Document::Problems): a section without its closing tag is refused, since the run reads
/// such a section to the end of the file while its records stay empty here, so nothing would check them; the other
/// problems (a repeated section, a stray closing tag, crossing tags) are warnings, as the run has always printed them.
void CheckStructure(const io::Document &doc, std::vector<Diagnostic> &out) {
  for (const io::Document::Section &s : doc.Sections()) {
    if (s.close != io::Document::Section::npos) continue;
    Diagnostic d;
    d.code = codes::kSectionNotClosed;
    d.line = (int)s.open + 1;
    d.section = s.name;
    d.message = "<" + s.name + "> is not closed: the run would read it to the end of the file, and no check sees its "
                "records.  Add </" + s.name + "> where the section ends";
    out.push_back(d);
  }
  for (const std::string &problem : doc.Problems()) {
    if (problem.find("is not closed") != std::string::npos) continue;  // above, as an error
    Diagnostic d;
    d.severity = Severity::Warning;
    d.code = codes::kSectionStructure;
    int line = 0;
    if (std::sscanf(problem.c_str(), "line %d:", &line) == 1) d.line = line;
    const std::size_t colon = problem.find(": ");
    d.message = (line > 0 && colon != std::string::npos) ? problem.substr(colon + 2) : problem;
    out.push_back(d);
  }
}

void CheckSections(const io::Document &doc, std::vector<Diagnostic> &out) {
  const std::vector<io::Document::Section> &all = doc.Sections();
  auto known = [](const std::string &name) {
    if (!Schema::KindsOfSection(name).empty()) return true;
    for (const GrammarSection &g : Schema::GrammarSections())
      if (g.name == name) return true;
    return false;
  };
  auto childrenOf = [](const std::string &name) {
    for (const GrammarSection &g : Schema::GrammarSections())
      if (g.name == name) return g.children;
    return std::vector<std::string>();
  };
  for (const io::Document::Section &s : all) {
    if (s.name == "potential" && s.depth == 0) continue;
    std::string parent;
    if (s.depth > 0) {
      const io::Document::Section &p = all[s.parent];
      if (p.depth > 0 || !known(p.name)) continue;  // inside a section already refused or itself nested: one refusal
      parent = p.name;
      const std::vector<std::string> children = childrenOf(parent);
      if (std::find(children.begin(), children.end(), s.name) != children.end()) continue;
    } else if (known(s.name)) {
      continue;
    }
    Diagnostic d;
    d.code = codes::kUnknownSection;
    d.line = (int)s.open + 1;
    d.section = parent.empty() ? s.name : parent;
    d.hasFound = true;
    d.found = "<" + s.name + ">";
    std::string newer;
    for (const auto &n : Schema::NewerSections())
      if (n.first == s.name) newer = n.second;
    if (!parent.empty()) {
      const std::vector<std::string> children = childrenOf(parent);
      for (const std::string &c : children) d.allowed.push_back("<" + c + ">");
      d.message = "<" + s.name + "> inside <" + parent + ">: <" + parent + "> holds " +
                  (children.empty() ? std::string("no section") : "no section but <" + children[0] + ">") +
                  ", and nothing reads this one; the run would go on as if it were absent.  Remove it, or move its "
                  "lines where they belong";
    } else if (!newer.empty()) {
      d.message = "<" + s.name + "> is a section of a newer AZURE2 (its dev branch: " + newer + ") that this build "
                  "does not compute yet; the run would go on as if it were absent and give other numbers than the "
                  "program that wrote it.  Remove the section only if those numbers may change, or run the project "
                  "with the AZURE2 that wrote it";
    } else {
      for (const auto &r : Schema::Sections()) d.allowed.push_back("<" + r.first + ">");
      for (const GrammarSection &g : Schema::GrammarSections()) d.allowed.push_back("<" + g.name + ">");
      d.message = "<" + s.name + "> is not a section of format 3: nothing reads it, and the run would go on as if it "
                  "were absent.  Remove it, or rename it if it is a section of format 3 written another way";
    }
    out.push_back(d);
  }
}

// A <config> line the engine reads nothing of: a key that is not one of io::ConfigKeys() (a newer program's key, a
// misspelt one), or a line after the eleven positional entries that is neither blank, a comment nor key=value.  The run
// would go on without it.  A key that was removed has its own refusal (E_CONFIG_KEY_REMOVED, below).
void CheckConfigLines(const io::Document &doc, std::vector<Diagnostic> &out) {
  std::size_t open = 0;
  const std::vector<std::string> lines = io::ConfigLinesOf(doc, open);
  const io::ConfigSection config = io::ReadConfigSection(lines);
  if (!config.closed) return;  // an unreadable <config> has its own refusal (the engine's)
  std::set<int> keyLines;
  int lastPositional = 0;
  for (const io::ConfigEntry &e : config.entries) {
    if (e.positional) {
      lastPositional = e.line;
      continue;
    }
    keyLines.insert(e.line);
    if (io::RemovedConfigKeyNamed(e.name) || io::ConfigKeyNamed(e.name)) continue;
    Diagnostic d;
    d.code = codes::kUnreadLine;
    d.line = (int)(open + e.line) + 1;
    d.section = "config";
    d.field = e.name;
    d.hasFound = true;
    d.found = e.name;
    for (const io::ConfigKey &k : io::ConfigKeys()) d.allowed.push_back(k.name);
    d.message = e.name + " is not a key of <config>: nothing reads it, and the run would go on without it.  Correct "
                "its spelling (the keys: AZURE2 --describe, or pyazr.kinds()[\"config\"]), or delete the line";
    out.push_back(d);
  }
  for (std::size_t i = (std::size_t)lastPositional + 1; i + 1 < lines.size(); i++) {
    const std::string &line = lines[i];
    const std::size_t a = line.find_first_not_of(" \t\r");
    if (a == std::string::npos || line[a] == '#' || keyLines.count((int)i)) continue;
    Diagnostic d;
    d.code = codes::kUnreadLine;
    d.line = (int)(open + i) + 1;
    d.section = "config";
    d.hasFound = true;
    d.found = line.substr(a);
    d.message = "'" + line.substr(a) + "' after the eleven entries of <config> is not key=value: nothing reads it, and "
                "the run would go on without it.  Write it as key=value, make it a comment with '#', or delete it";
    out.push_back(d);
  }
}

// <mcmc> holds its <parameters> block only (the converter removed the old run settings; the sampler's settings are
// options of the command): any other line of it would be read by nothing.
void CheckMcmcLines(const io::Document &doc, std::vector<Diagnostic> &out) {
  const io::Document::Section *m = doc.Find("mcmc");
  if (!m || m->close == io::Document::Section::npos) return;
  const io::Document::Section *p = doc.FindChild(*m, "parameters");
  for (std::size_t i = m->open + 1; i < m->close; i++) {
    if (p && i >= p->open && (p->close == io::Document::Section::npos || i <= p->close)) continue;
    const std::string &line = doc.Line(i);
    const std::size_t a = line.find_first_not_of(" \t\r");
    if (a == std::string::npos || line[a] == '#' || line[a] == '<') continue;  // a nested section: CheckSections
    Diagnostic d;
    d.code = codes::kUnreadLine;
    d.line = (int)i + 1;
    d.section = "mcmc";
    d.hasFound = true;
    d.found = line.substr(a);
    d.message = "'" + line.substr(a) + "' in <mcmc> outside its <parameters> block: nothing reads it (the sampler's "
                "settings are options of the command: AZURE2 mcmc --walkers=N ...).  Delete the line";
    out.push_back(d);
  }
}

// "use_brune=1 (this file)" or "(the default)": an option's value and where it came from, for a message.
std::string OptionWords(const char *name, bool on, bool written) {
  return std::string(name) + "=" + (on ? "1" : "0") + (written ? " (this file)" : " (the default)");
}

// The options of the calculation written in <config> (project_format3.md section 3.12): every value one the engine
// reads (E_CONFIG_OPTION_VALUE), and no two that cannot hold together, an option the file does not state taken at its
// default (E_CONFIG_OPTIONS_CONTRADICT).  A file without option keys gets no diagnostic here.
void CheckConfigOptions(const io::Document &doc, std::vector<Diagnostic> &out) {
  std::size_t open = 0;
  const io::ConfigSection config = io::ReadConfigSection(io::ConfigLinesOf(doc, open));
  struct Written {
    bool on;
    int line;
  };
  std::map<std::string, Written> written;  // the line that wins of each option the file states
  for (const io::ConfigEntry &e : config.entries) {
    if (e.positional || !io::ConfigOptionNamed(e.name)) continue;
    const int line = (int)(open + e.line) + 1;
    bool on = false;
    if (io::ConfigOptionValue(e.value, on)) {
      written[e.name] = {on, line};
      continue;
    }
    Diagnostic d;
    d.code = codes::kConfigOptionValue;
    d.line = line;
    d.section = "config";
    d.field = e.name;
    d.hasFound = true;
    d.found = e.value;
    d.allowed = {"0", "1", "true", "false"};
    d.message = e.name + "=" + e.value + ": an option of the calculation is 0, 1, true or false";
    out.push_back(d);
  }
  auto value = [&written](const char *name) {
    const auto w = written.find(name);
    return w != written.end() ? w->second.on : io::ConfigOptionNamed(name)->defaultOn;
  };
  for (const io::ConfigOptionContradiction &c : io::ConfigOptionContradictions()) {
    const auto a = written.find(c.a), b = written.find(c.b);
    const bool aWritten = a != written.end(), bWritten = b != written.end();
    if ((!aWritten && !bWritten) || value(c.a) != c.aValue || value(c.b) != c.bValue) continue;
    Diagnostic d;
    d.code = codes::kConfigOptionsContradict;
    d.line = aWritten ? a->second.line : b->second.line;
    d.section = "config";
    d.field = aWritten ? c.a : c.b;
    d.message = io::ConfigOptionContradictionText(c, OptionWords(c.a, c.aValue, aWritten),
                                                  OptionWords(c.b, c.bValue, bWritten), io::OptionSpelling::kKey,
                                                  aWritten, bWritten);
    out.push_back(d);
  }
}

// The nucleus_mode records against the options <config> states (an option it does not state at its default): the mode
// of each record's nucleus holds together as the project's options must (E_NUCLEUS_MODE_OPTIONS).
void CheckNucleusModeOptions(const io::Document &doc, const std::vector<NucleusModeEntry> &entries,
                             std::vector<Diagnostic> &out) {
  if (entries.empty()) return;
  std::size_t open = 0;
  const io::ConfigSection config = io::ReadConfigSection(io::ConfigLinesOf(doc, open));
  std::map<std::string, bool> written;
  for (const io::ConfigEntry &e : config.entries) {
    bool on = false;
    if (!e.positional && io::ConfigOptionNamed(e.name) && io::ConfigOptionValue(e.value, on)) written[e.name] = on;
  }
  auto value = [&written](const char *name) {
    const auto w = written.find(name);
    return w != written.end() ? w->second : io::ConfigOptionNamed(name)->defaultOn;
  };
  auto source = [&written](const char *name) { return written.count(name) ? "<config>" : "the default"; };
  for (const NucleusModeEntry &e : entries)
    for (const std::string &text : NucleusModeContradictions(e, value, source)) {
      Diagnostic d;
      d.code = codes::kNucleusModeOptions;
      d.line = e.line;
      d.section = "nucleusModes";
      d.record = e.record;
      d.message = text;
      out.push_back(d);
    }
}

}  // namespace

std::vector<std::string> NucleusModeContradictions(const NucleusModeEntry &entry,
                                                   const std::function<bool(const char *)> &projectValue,
                                                   const std::function<std::string(const char *)> &projectSource) {
  std::vector<std::string> out;
  auto value = [&](const char *name) { return entry.Stated(name) >= 0 ? entry.Stated(name) == 1 : projectValue(name); };
  auto words = [&](const char *name, bool on) {
    return std::string(name) + "=" + (on ? "1" : "0") + " (" +
           (entry.Stated(name) >= 0 ? "nucleus_mode " + entry.record : projectSource(name)) + ")";
  };
  for (const io::ConfigOptionContradiction &c : io::ConfigOptionContradictions()) {
    // a pair of the project's own options is E_CONFIG_OPTIONS_CONTRADICT's
    if (entry.Stated(c.a) < 0 && entry.Stated(c.b) < 0) continue;
    if (value(c.a) != c.aValue || value(c.b) != c.bValue) continue;
    // what a record can state to end it: the other value of either option, if the option is one a record states
    std::string fix;
    for (const auto &side : {std::make_pair(c.a, !c.aValue), std::make_pair(c.b, !c.bValue)})
      if (IsNucleusModeOption(side.first))
        fix += (fix.empty() ? "" : " or ") + std::string(side.first) + " " + (side.second ? "1" : "0");
    out.push_back(NuclideLabel(entry.Z, entry.A) + ": " + words(c.a, c.aValue) + " with " + words(c.b, c.bValue) +
                  " cannot hold together: " + c.why + "; fix: state " + fix + " in the record (use_brune and "
                  "transform are the project's for every nucleus)");
  }
  return out;
}

std::vector<io::LevelRow> LevelRowsOf(const io::Document &doc, bool &ok) {
  const std::shared_ptr<const io::LevelSection> levels = LevelSectionOf(doc);
  ok = levels && !levels->malformed;
  return levels ? levels->rows : std::vector<io::LevelRow>();
}

bool RelativisticFlag(const io::Document &doc) {
  std::size_t open = 0;
  const io::ConfigSection config = io::ReadConfigSection(io::ConfigLinesOf(doc, open));
  const io::ConfigEntry *e = config.Find("relativistic");
  return config.closed && e && !e->positional && (e->value == "1" || e->value == "true");  // as Config::ReadConfigFile
}

Format3Project ReadFormat3Project(const io::Document &doc, const Format3ReadOptions &options) {
  Format3Project p;
  std::vector<SectionRecords> sections;
  for (const io::Document::Section &s : doc.Sections()) {
    if (s.depth != 0 || Schema::KindsOfSection(s.name).empty()) continue;
    const io::RecordReadResult r = io::ReadRecords(doc, s, Schema::KindsOfSection(s.name));
    for (const io::RecordDiagnostic &d : r.diagnostics) p.diagnostics.push_back(FromRecordDiagnostic(d, s.name));
    sections.push_back({s.name, r.set.records});
  }
  p.validated = Schema::Validate(sections);
  p.diagnostics.insert(p.diagnostics.end(), p.validated.diagnostics.begin(), p.validated.diagnostics.end());
  CheckSections(doc, p.diagnostics);
  CheckStructure(doc, p.diagnostics);
  CheckConfigLines(doc, p.diagnostics);
  CheckMcmcLines(doc, p.diagnostics);
  CheckThmExperimentNames(doc, p.validated, options.allRecordsActive, p.diagnostics);
  CheckThmOldLists(doc, p.diagnostics);
  // The old <potential> block is not read in format 3 (its default section would give a potential to pairs the file
  // does not name): the converter writes one potential record per pair.
  if (const io::Document::Section *old = doc.Find("potential")) {
    Diagnostic d;
    d.code = codes::kOldPotentialBlock;
    d.line = (int)old->open + 1;
    d.section = "potential";
    d.message = "<potential> is the old block of the hybrid potentials; format 3 states them as potential records in "
                "<potentials>: convert the original with AZURE2 --convert OLD NEW --to 3";
    p.diagnostics.push_back(d);
  }
  // A key <config> had and has no more (io::RemovedConfigKeys(): useAdaptiveGrid, use_gsl_coul) would say nothing; a
  // file that still has it is refused with either value, and the line is deleted (the converter drops
  // useAdaptiveGrid from old files, which never held use_gsl_coul).
  {
    std::size_t open = 0;
    const io::ConfigSection config = io::ReadConfigSection(io::ConfigLinesOf(doc, open));
    for (const io::ConfigEntry &e : config.entries) {
      const io::RemovedConfigKey *removed = e.positional ? nullptr : io::RemovedConfigKeyNamed(e.name);
      if (!removed) continue;
      Diagnostic d;
      d.code = codes::kRemovedConfigKey;
      d.line = (int)(open + e.line) + 1;
      d.section = "config";
      d.field = e.name;
      d.message = io::RemovedConfigKeyText(*removed, io::OptionSpelling::kKey);
      p.diagnostics.push_back(d);
    }
  }
  CheckConfigOptions(doc, p.diagnostics);
  int buildChecks = 0;
  for (const ValidatedRecord &r : p.validated.records)
    if (r.quantity)
      for (const Refusal &x : r.quantity->refusals)
        if (x.checkedBy == "build") buildChecks++;
  p.levelSection = LevelSectionOf(doc);
  p.levelsRead = p.levelSection && !p.levelSection->malformed;
  if (p.levelSection) p.levels = LevelTablesOfRows(p.levelSection->rows);
  p.projectDir = options.projectDir;
  if (options.build && p.Ok() && p.levelsRead) {
    BuildOptions b;
    b.projectDir = options.projectDir;
    b.readDataFiles = options.readDataFiles;
    b.dataFiles = options.dataFiles;
    b.setUpChecks = options.setUpChecks;
    b.allRecordsActive = options.allRecordsActive;
    b.relativistic = RelativisticFlag(doc);
    p.built = Schema::Build(p.validated, p.levels, b);
    p.diagnostics.insert(p.diagnostics.end(), p.built.diagnostics.begin(), p.built.diagnostics.end());
    p.buildChecksSkipped = p.built.checksLeftToEngine;
    CheckNucleusModeOptions(doc, p.built.nucleusModes, p.diagnostics);
  } else {
    p.buildChecksSkipped = buildChecks;
  }
  for (Diagnostic &d : p.diagnostics) d.file = options.fileName;
  return p;
}

Format3Project ReadFormat3Text(const std::string &text, const Format3ReadOptions &options) {
  return ReadFormat3Project(io::Document::Parse(text), options);
}

}  // namespace experiment
}  // namespace azure2
