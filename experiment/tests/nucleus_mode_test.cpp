// The nucleus_mode records of <nucleusModes> through Schema::Build (experiment/src/NucleusModes.cpp): the entries of
// BuiltProject::nucleusModes, one case per refusal of the build (E_NUCLEUS_MODE_NUCLEUS, E_NUCLEUS_MODE_TWICE), and
// the rule of E_NUCLEUS_MODE_OPTIONS (NucleusModeContradictions, ProjectReader.h) on the options a project can have
// (check 24; the reading path with a <config> is tests/nucleus_mode/check.sh).
//   experiment_nucleus_mode_test
#include <cstdio>
#include <string>
#include <vector>

#include "azure2/experiment/ProjectReader.h"
#include "azure2/experiment/Schema.h"
#include "azure2/io/Document.h"
#include "azure2/io/RecordReader.h"

using namespace azure2::experiment;
using azure2::io::Document;

namespace {

int failures = 0;
int checks = 0;

void check(const std::string &what, bool ok) {
  checks++;
  if (!ok) {
    std::printf("  FAIL  %s\n", what.c_str());
    failures++;
  }
}

// n+58Ni (1, 59Ni), g+59Ni (2), n+60Ni (3, 61Ni), a beta pair whose parent is 16N (9): the pairs the cases name
LevelTables Tables() {
  auto pair = [](int key, int type, int z1, int a1, int z2, int a2) {
    PairInfo p;
    p.key = key;
    p.kind = type;
    p.lightZ = z1;
    p.lightA = a1;
    p.heavyZ = z2;
    p.heavyA = a2;
    return p;
  };
  LevelTables t;
  t.pairs = {pair(1, 0, 0, 1, 28, 58), pair(2, 10, 0, 0, 28, 59), pair(3, 0, 0, 1, 28, 60), pair(9, 20, -1, 0, 8, 16)};
  return t;
}

/// The records `body` of <nucleusModes>, validated and built against Tables().
BuiltProject build(const std::string &body) {
  const Document doc = Document::Parse("<nucleusModes>\n" + body + "</nucleusModes>\n");
  std::vector<SectionRecords> sections;
  for (const Document::Section &s : doc.Sections())
    sections.push_back({s.name, azure2::io::ReadRecords(doc, s, Schema::KindsOfSection(s.name)).set.records});
  const ValidationResult v = Schema::Validate(sections);
  BuiltProject b;
  if (!v.Ok()) {
    b.diagnostics = v.diagnostics;
    for (Diagnostic &d : b.diagnostics) d.message = "(validation) " + d.message;
    return b;
  }
  return Schema::Build(v, Tables(), BuildOptions());
}

void ExpectOne(const std::string &code, const BuiltProject &b) {
  const bool ok = b.diagnostics.size() == 1 && b.diagnostics[0].code == code;
  check(code + " alone", ok);
  if (!ok)
    for (const Diagnostic &d : b.diagnostics) std::printf("        got %s: %s\n", d.code.c_str(), d.message.c_str());
}

// The contradictions of `entry` in a project whose options are the defaults but for `set` (name -> value).
using Options = std::vector<std::pair<std::string, bool>>;
std::vector<std::string> Contradictions(const NucleusModeEntry &entry, const Options &set) {
  auto value = [&set](const char *name) {
    for (const auto &s : set)
      if (s.first == name) return s.second;
    const std::string n = name;  // the defaults of io::ConfigKeys()
    return n == "use_brune" || n == "transform" || n == "use_shift";
  };
  return NucleusModeContradictions(entry, value, [](const char *) { return std::string("<config>"); });
}

}  // namespace

int main() {
  const std::string m59 = "nucleus_mode m59\n    nucleus 59Ni\n    use_rmc 0\n    use_mlbw 1\n";
  const std::string m61 = "nucleus_mode m61\n    nucleus 61Ni\n    use_shift 0\n";
  const BuiltProject r = build(m59 + m61);
  const bool both = r.Ok() && r.diagnostics.empty() && r.nucleusModes.size() == 2;
  check("two records build", both);
  if (both) {
    const NucleusModeEntry &a = r.nucleusModes[0], &b = r.nucleusModes[1];
    check("the nucleus, the record and the stated values (-1: not stated)",
          a.Z == 28 && a.A == 59 && a.record == "m59" && a.Stated("use_rmc") == 0 && a.Stated("use_mlbw") == 1 &&
              a.Stated("use_shift") == -1 && a.Stated("use_slbw") == -1 && a.Stated("use_brune") == -1);
    check("the second record; NucleusModeFor finds each by (Z, A)",
          b.Z == 28 && b.A == 61 && b.Stated("use_shift") == 0 && NucleusModeFor(r.nucleusModes, 28, 61) == &b &&
              NucleusModeFor(r.nucleusModes, 28, 59) == &a && NucleusModeFor(r.nucleusModes, 28, 60) == nullptr);
  }
  check("a record that states no option builds (it changes nothing)",
        build("nucleus_mode m\n    nucleus 59Ni\n").nucleusModes.size() == 1);
  // the target in place of the compound nucleus; a beta pair's parent
  ExpectOne("E_NUCLEUS_MODE_NUCLEUS", build("nucleus_mode m\n    nucleus 58Ni\n    use_rmc 1\n"));
  ExpectOne("E_NUCLEUS_MODE_NUCLEUS", build("nucleus_mode m\n    nucleus 16N\n    use_rmc 1\n"));
  ExpectOne("E_NUCLEUS_MODE_TWICE", build(m59 + "nucleus_mode again\n    nucleus 59Ni\n    use_shift 0\n"));
  ExpectOne("E_NOT_IN_LIST", build("nucleus_mode m\n    nucleus 59Ni\n    use_rmc yes\n"));

  // E_NUCLEUS_MODE_OPTIONS: the rule (the reader gives it the options of <config>, the set-up those of the run)
  NucleusModeEntry e;
  e.Z = 28, e.A = 59, e.record = "m59";
  const Options formal = {{"use_brune", false}, {"transform", false}};
  auto with = [&e](int rmc, int shift, int mlbw, int slbw) {
    NucleusModeEntry x = e;
    x.stated[0] = rmc, x.stated[1] = shift, x.stated[2] = mlbw, x.stated[3] = slbw;
    return x;
  };
  check("no option stated: no contradiction, whatever the project's",
        Contradictions(e, {}).empty() && Contradictions(e, {{"use_rmc", true}}).empty());
  check("formal project: each mode alone holds", Contradictions(with(1, -1, -1, -1), formal).empty() &&
                                                     Contradictions(with(-1, 0, -1, -1), formal).empty() &&
                                                     Contradictions(with(-1, -1, 1, -1), formal).empty() &&
                                                     Contradictions(with(-1, -1, -1, 1), formal).empty() &&
                                                     Contradictions(with(1, 0, 0, 0), formal).empty());
  Options rmc = formal;
  rmc.push_back({"use_rmc", true});
  const std::vector<std::string> mixed = Contradictions(with(-1, -1, 1, -1), rmc);
  check("E_NUCLEUS_MODE_OPTIONS: use_mlbw 1 in a use_rmc=1 project without use_rmc 0: one text, both named, the fix",
        mixed.size() == 1 && mixed[0].find("59Ni") != std::string::npos &&
            mixed[0].find("use_mlbw=1 (nucleus_mode m59)") != std::string::npos &&
            mixed[0].find("use_rmc=1 (<config>)") != std::string::npos &&
            mixed[0].find("state use_mlbw 0 or use_rmc 0") != std::string::npos);
  check("the same with use_rmc 0 stated holds", Contradictions(with(0, -1, 1, -1), rmc).empty());
  check("use_mlbw 1 with use_slbw 1: refused", Contradictions(with(-1, -1, 1, 1), formal).size() == 1);
  check("Brune project (the default): use_rmc 1, use_shift 0, use_mlbw 1, use_slbw 1 each refused",
        Contradictions(with(1, -1, -1, -1), {}).size() == 1 && Contradictions(with(-1, 0, -1, -1), {}).size() == 1 &&
            Contradictions(with(-1, -1, 1, -1), {}).size() == 2 && Contradictions(with(-1, -1, -1, 1), {}).size() == 2);
  const std::vector<std::string> transformed = Contradictions(with(-1, -1, 1, -1), {{"use_brune", false}});
  check("formal with transform=1: a Breit-Wigner mode refused, the fix names the record's option only",
        transformed.size() == 1 && transformed[0].find("transform=1 (<config>)") != std::string::npos &&
            transformed[0].find("state use_mlbw 0 in the record") != std::string::npos);
  check("values that repeat a contradiction-free project's hold",
        Contradictions(with(1, 0, 0, 0), Options{{"use_brune", false}, {"transform", false}, {"use_rmc", true},
                                                 {"use_shift", false}})
            .empty());
  std::printf("experiment_nucleus_mode: %d checks, %d failed\n", checks, failures);
  return failures == 0 ? 0 : 1;
}
