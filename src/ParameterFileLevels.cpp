// The level list of a parameter file: which level each level number names (ParameterFileLevels.h).
#include "ParameterFileLevels.h"

#include <cstdlib>
#include <map>
#include <sstream>

namespace parameter_file_levels {

std::string LevelKey(const std::vector<int> &ids, double j, int parity, int nucleus) {
  std::ostringstream s;
  for (size_t i = 0; i < ids.size(); i++) s << (i ? "+" : "") << ids[i];
  s << ":" << j << (parity < 0 ? "-" : "+") << ":" << nucleus;
  return s.str();
}

std::string LevelsLine(const std::vector<std::string> &keys) {
  if (keys.empty()) return "";
  std::ostringstream s;
  s << "#levels " << keys.size();
  for (const std::string &k : keys) s << " " << k;
  return s.str();
}

bool ParseLevelsLine(const std::vector<std::string> &tokens, std::vector<std::string> &keys) {
  keys.clear();
  if (tokens.empty()) return false;
  char *end = nullptr;
  const long count = std::strtol(tokens[0].c_str(), &end, 10);
  if (!end || *end != '\0' || count < 0) return false;
  keys.assign(tokens.begin() + 1, tokens.end());
  return (long)keys.size() == count;
}

bool SplitLevelName(const std::string &name, std::string &head, int &number, std::string &tail) {
  for (const char *h : {"energy_", "width_"}) {
    const std::string prefix = h;
    if (name.compare(0, prefix.size(), prefix) != 0) continue;
    size_t i = prefix.size(), k = i;
    while (k < name.size() && name[k] >= '0' && name[k] <= '9') k++;
    if (k == i) return false;
    const std::string rest = name.substr(k);
    if (prefix == "energy_" && !rest.empty()) return false;
    if (prefix == "width_") {  // "_<c>", c digits
      if (rest.size() < 2 || rest[0] != '_') return false;
      for (size_t c = 1; c < rest.size(); c++)
        if (rest[c] < '0' || rest[c] > '9') return false;
    }
    head = prefix;
    number = std::atoi(name.substr(i, k - i).c_str());
    tail = rest;
    return number > 0;
  }
  return false;
}

Renumbered Renumber(const std::vector<std::string> &names, const std::vector<std::string> &fileKeys,
                    const std::vector<std::string> &runKeys) {
  Renumbered r;
  r.names = names;
  r.drop.assign(names.size(), false);
  std::map<std::string, int> runNumber;  // key -> this run's number; -1 when two levels share it
  for (size_t n = 0; n < runKeys.size(); n++) {
    auto it = runNumber.find(runKeys[n]);
    if (it == runNumber.end()) runNumber[runKeys[n]] = (int)n + 1;
    else it->second = -1;
  }
  std::map<int, int> counted;  // file level number -> 1 moved, 2 missing (each level counted once)
  for (size_t i = 0; i < names.size(); i++) {
    std::string head, tail;
    int n = 0;
    if (!SplitLevelName(names[i], head, n, tail) || n > (int)fileKeys.size()) continue;
    const std::string &key = fileKeys[n - 1];
    auto it = runNumber.find(key);
    if (it == runNumber.end()) {
      r.drop[i] = true;
      if (!counted.count(n)) {
        counted[n] = 2;
        r.missing++;
        if (r.firstMissing.empty()) r.firstMissing = "energy_" + std::to_string(n) + " (" + key + ")";
      }
      continue;
    }
    if (it->second < 0 || it->second == n) continue;  // ambiguous key: by number, as without a list
    r.names[i] = head + std::to_string(it->second) + tail;
    if (!counted.count(n)) {
      counted[n] = 1;
      r.moved++;
      if (r.firstMoved.empty())
        r.firstMoved = "energy_" + std::to_string(n) + " -> energy_" + std::to_string(it->second) + " (" + key + ")";
    }
  }
  return r;
}

std::vector<std::string> LevelNumbersBeyond(const std::vector<std::string> &names, int runLevels) {
  std::vector<std::string> out;
  for (const std::string &name : names) {
    std::string head, tail;
    int n = 0;
    if (SplitLevelName(name, head, n, tail) && head == "energy_" && n > runLevels) out.push_back(name);
  }
  return out;
}

int LargestLevelNumber(const std::vector<std::string> &names) {
  int largest = 0;
  for (const std::string &name : names) {
    std::string head, tail;
    int n = 0;
    if (SplitLevelName(name, head, n, tail) && head == "energy_" && n > largest) largest = n;
  }
  return largest;
}

}  // namespace parameter_file_levels
