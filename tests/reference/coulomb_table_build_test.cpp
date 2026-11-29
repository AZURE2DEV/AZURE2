// CoulombTable::BuildFile, the build behind AZURE2 --build-coulomb-table and the GUI's
// Run > Build the Coulomb Table... (front::BuildCoulombTable): it writes a loadable table (creating the directory),
// counts its rows for the progress display, leaves nothing behind when cancelled, and
// ForgetMissing() lets a running process pick up a table built after it first looked, and a damaged file (cut short,
// a header written over) is refused by Load with a reason instead of loading.
#include "CoulombTable.h"

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

namespace fs = std::filesystem;
static int failures = 0;
static void check(bool ok, const char *what) {
  std::printf("  %s  %s\n", ok ? "ok  " : "FAIL", what);
  if (!ok) failures++;
}

int main() {
  const fs::path dir = fs::temp_directory_path() / ("azure2_ctable_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  fs::remove_all(dir);
  const std::string file = (dir / "sub" / "table.bin").string();

  CoulombTable::BuildSpec spec;  // a small table: seconds, not minutes
  spec.lMax = 1;
  spec.etaMin = 0.1, spec.etaMax = 10.0;
  spec.rhoMin = 0.1, spec.rhoMax = 10.0;
  spec.perDecade = 4.0;
  spec.threads = 2;

  // cancelled before it starts: false, "cancelled", no file and no .new
  std::atomic<bool> cancel{true};
  spec.cancel = &cancel;
  std::string error;
  check(!CoulombTable::BuildFile(file, spec, error) && error == "cancelled", "a cancelled build returns false");
  check(!fs::exists(file) && !fs::exists(file + ".new"), "a cancelled build leaves no file");

  // the running process looks for the table before it exists
  check(CoulombTable::Shared(file) == nullptr, "no table before the build");

  // the build: rows counted, directory created, file loadable, no .new left
  cancel = false;
  std::atomic<int> done{0};
  spec.rowsDone = &done;
  check(CoulombTable::BuildFile(file, spec, error), "the build succeeds");
  check(done.load() == CoulombTable::BuildRows(spec), "rowsDone reaches BuildRows");
  check(!fs::exists(file + ".new"), "no .new file left");
  CoulombTable t;
  check(t.Load(file, error) && t.LMax() == 1, "the file loads");

  // Shared() remembers the miss until ForgetMissing()
  check(CoulombTable::Shared(file) == nullptr, "Shared still remembers the miss");
  CoulombTable::ForgetMissing();
  const CoulombTable *shared = CoulombTable::Shared(file);
  check(shared != nullptr && shared->LMax() == 1, "Shared loads it after ForgetMissing");

  // Damaged copies (a file cut short, a header written over): each refused by Load with a reason, none loaded, no
  // crash.  Before 2026-11-28 a node count or l_max of 2^30 in the header overflowed the int sizes to a table of no
  // values, which loaded and gave a segmentation fault at the first lookup (AZURE2_COULOMB_TABLE at such a file).
  // Header layout: magic 8, format int32 @8, 1.0 @12, lmax int32 @20, eta axis x0 @24 dx @32 n int32 @40, rho axis
  // x0 @44 dx @52 n int32 @60, generator 128 @64, eta*rho limit @192, values from 200.
  {
    std::string bytes;
    {
      std::ifstream in(file, std::ios::binary);
      std::ostringstream all;
      all << in.rdbuf();
      bytes = all.str();
    }
    check(bytes.size() > 200, "the small table has its header and values");
    auto put32 = [](std::string b, std::size_t at, std::int32_t v) {
      return b.replace(at, sizeof v, reinterpret_cast<const char *>(&v), sizeof v);
    };
    auto put64 = [](std::string b, std::size_t at, double v) {
      return b.replace(at, sizeof v, reinterpret_cast<const char *>(&v), sizeof v);
    };
    const struct {
      const char *what;
      std::string data;
    } damaged[] = {
        {"cut after the header", bytes.substr(0, 200)},
        {"cut in the values", bytes.substr(0, bytes.size() - 8)},
        {"one value too many", bytes + std::string(8, '\0')},
        {"eta and rho node counts 2^30 (their product overflows int)", put32(put32(bytes, 40, 1 << 30), 60, 1 << 30)},
        {"l_max 2^31 - 1", put32(bytes, 20, 2147483647)},
        {"rho node count 70000", put32(bytes, 60, 70000)},
        {"eta spacing 0", put64(bytes, 32, 0.0)},
        {"rho origin NaN", put64(bytes, 44, std::nan(""))},
        {"eta*rho limit infinite", put64(bytes, 192, HUGE_VAL)},
    };
    int k = 0;
    for (const auto &d : damaged) {
      const std::string bad = (dir / ("damaged" + std::to_string(k++) + ".bin")).string();
      {
        std::ofstream out(bad, std::ios::binary);
        out << d.data;
      }
      CoulombTable broken;
      std::string why;
      const bool loaded = broken.Load(bad, why);
      check(!loaded && why.find(bad) == 0, (std::string("refused, with a reason: ") + d.what + " (" + why + ")").c_str());
      check(CoulombTable::Shared(bad) == nullptr, (std::string("Shared gives no table: ") + d.what).c_str());
    }
  }

  fs::remove_all(dir);
  std::printf(failures ? "FAILED: %d\n" : "PASS\n", failures);
  return failures ? 1 : 0;
}
