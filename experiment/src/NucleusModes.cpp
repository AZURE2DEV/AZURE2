// The `nucleus_mode` records of <nucleusModes> (NucleusModeEntry.h; BuildContext.h, BuildNucleusModes): each names a
// compound nucleus of the project and states some of the options use_rmc, use_shift, use_mlbw, use_slbw for it
// (docs/upgrade/endf.md section 13.22).  Whether the stated values hold together with the project's options is the
// reader's check (ProjectReader.cpp, which has <config>) and the set-up's (the engine's NucleusModes, which has the
// flags and keywords).
#include "azure2/experiment/NucleusModeEntry.h"

#include "azure2/experiment/BuildContext.h"

namespace azure2 {
namespace experiment {

const std::vector<std::string> &NucleusModeOptions() {
  static const std::vector<std::string> names = {"use_rmc", "use_shift", "use_mlbw", "use_slbw"};
  return names;
}

bool IsNucleusModeOption(const std::string &name) {
  for (const std::string &n : NucleusModeOptions())
    if (n == name) return true;
  return false;
}

int NucleusModeEntry::Stated(const std::string &name) const {
  const std::vector<std::string> &names = NucleusModeOptions();
  for (std::size_t i = 0; i < names.size(); i++)
    if (names[i] == name) return stated[i];
  return -1;
}

const NucleusModeEntry *NucleusModeFor(const std::vector<NucleusModeEntry> &entries, int Z, int A) {
  for (const NucleusModeEntry &e : entries)
    if (e.Z == Z && e.A == A) return &e;
  return nullptr;
}

namespace build {

void BuildNucleusModes(Context &c) {
  for (const ValidatedRecord &r : c.v_.records) {
    if (r.kind != "nucleus_mode") continue;
    const Value *nucleus = r.Get("nucleus");
    if (!nucleus) continue;  // reported by the validator
    NucleusModeEntry e;
    e.Z = nucleus->nucleus.Z;
    e.A = nucleus->nucleus.A;
    e.record = r.name;
    e.line = r.line;
    const std::vector<std::string> &names = NucleusModeOptions();
    for (std::size_t i = 0; i < names.size(); i++)
      if (const Value *v = r.Get(names[i])) e.stated[i] = v->word == "1" ? 1 : 0;
    // The compound nuclei of the project: what its particle, photon and fission pairs form (a beta pair's parent is
    // not one).
    bool formed = false;
    std::string nuclei;
    for (const PairInfo &p : c.pairs_) {
      if (p.kind == 20) continue;
      const int z = p.lightZ + p.heavyZ, a = p.lightA + p.heavyA;
      formed = formed || (z == e.Z && a == e.A);
      const std::string label = NuclideLabel(z, a);
      if ((", " + nuclei + ", ").find(", " + label + ", ") == std::string::npos)
        nuclei += (nuclei.empty() ? "" : ", ") + label;
    }
    if (!formed) {
      c.Error(codes::kNucleusModeNucleus, r, "nucleus",
              NuclideLabel(e.Z, e.A) + " is not a compound nucleus of the project (the pairs of <levels> form " +
                  (nuclei.empty() ? "none" : nuclei) + "): a nucleus_mode record names the compound nucleus, the "
                  "target plus the projectile");
      continue;
    }
    if (const NucleusModeEntry *first = NucleusModeFor(c.out_.nucleusModes, e.Z, e.A)) {
      c.Error(codes::kNucleusModeTwice, r, "nucleus",
              NuclideLabel(e.Z, e.A) + " has a nucleus_mode record already (" + first->record + ", line " +
                  std::to_string(first->line) + "); one record per compound nucleus");
      continue;
    }
    c.out_.nucleusModes.push_back(e);
  }
}

}  // namespace build
}  // namespace experiment
}  // namespace azure2
