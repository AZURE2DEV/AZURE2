#!/usr/bin/env bash
#
# Physics regression tests.
#
# Runs every evaluation in this directory through AZURE2 and compares the
# resulting chi-squared against a recorded reference. This is what catches a
# change that still compiles and still runs but quietly moves the numbers --
# the smoke test only proves the binary starts.
#
#   ./tests/run_tests.sh [path/to/AZURE2]
#
# Adding a case: create tests/<name>/ containing <name>.azr, its data/, and
# expected/chiSquared.out from a run you trust. Nothing here needs editing --
# every directory holding an .azr is picked up automatically, and so is every
# executable tests/<name>/check.sh (see the end of this script).
#
# TOL is the relative tolerance on chi-squared (default 1e-3). It has to absorb
# genuine cross-platform floating-point differences -- GCC, Clang and MinGW
# vectorise and contract differently, and libm results differ in the last bits --
# while still catching a real physics regression, which moves chi-squared by
# far more than a tenth of a percent.
#
# A project whose numbers are legitimately less reproducible than that can put
# its own relative tolerance in tests/<name>/tolerance, one number, which
# overrides TOL for that project alone. Use it only with a reason written next
# to it: the point of the suite is that the numbers do not move.

set -uo pipefail

# Fixed locale: awk parses and prints numbers according to it, and a
# comma-decimal locale turns "24.335" into 24 on some awk implementations. The
# comparison below would then silently succeed against the wrong value.
export LC_ALL=C

. "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/lib/guard.sh"

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
AZURE2_BIN="${1:-}"
TOL="${TOL:-1e-3}"

# Several build directories may coexist (build/, build-py/, ...) and an old one
# testing green while the source has moved on is worse than no test at all, so
# take the newest binary rather than the first one found.
if [ -z "$AZURE2_BIN" ]; then
  newest=""
  for candidate in "$REPO_ROOT"/build*/src/AZURE2 "$REPO_ROOT"/build*/src/AZURE2.exe; do
    [ -x "$candidate" ] || continue
    if [ -z "$newest" ] || [ "$candidate" -nt "$newest" ]; then
      newest="$candidate"
    fi
  done
  AZURE2_BIN="$newest"
fi

if [ -z "$AZURE2_BIN" ] || [ ! -x "$AZURE2_BIN" ]; then
  echo "ERROR: AZURE2 binary not found. Pass it as the first argument." >&2
  exit 1
fi
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"

echo "AZURE2: $AZURE2_BIN"
echo "relative tolerance: $TOL"

# The newest-binary rule picks the right build only if the builds are kept up
# to date; say so when they are not.  (The rule itself stays: an argument wins,
# else the newest.)  mtime in seconds, GNU stat or BSD stat.
mtime() { stat -c %Y "$1" 2>/dev/null || stat -f %m "$1" 2>/dev/null || echo 0; }
# GNU date -r takes a file; BSD date -r takes seconds since the epoch.
stamp() { date -r "$1" '+%Y-%m-%d %H:%M' 2>/dev/null || date -r "$(mtime "$1")" '+%Y-%m-%d %H:%M' 2>/dev/null || echo "?"; }
bins=()
for candidate in "$REPO_ROOT"/build*/src/AZURE2 "$REPO_ROOT"/build*/src/AZURE2.exe; do
  [ -x "$candidate" ] && bins+=("$candidate")
done
if [ "${#bins[@]}" -gt 1 ]; then
  lo="" hi=""
  for b in "${bins[@]}"; do
    t="$(mtime "$b")"
    { [ -z "$lo" ] || [ "$t" -lt "$lo" ]; } && lo="$t"
    { [ -z "$hi" ] || [ "$t" -gt "$hi" ]; } && hi="$t"
  done
  if [ $((hi - lo)) -gt 3600 ]; then
    echo "WARNING: ${#bins[@]} AZURE2 builds differ in age by $(((hi - lo) / 3600)) h:"
    for b in "${bins[@]}"; do
      mark=" "; [ "$b" = "$AZURE2_BIN" ] && mark="*"
      echo "  $mark $(stamp "$b")  ${b#"$REPO_ROOT"/}"
    done
    echo "  (* = tested.)  A stale build is still what a script or pyazr may run;"
    echo "  rebuild it or remove it."
  fi
fi
# A binary older than the engine sources it is built from tests old code.
newer_src="$(find "$REPO_ROOT/src" "$REPO_ROOT/include" -type f \( -name '*.cpp' -o -name '*.h' \) \
               -newer "$AZURE2_BIN" 2>/dev/null | sed -n '1,3p')"
if [ -n "$newer_src" ]; then
  echo "WARNING: the tested binary is older than engine sources, e.g.:"
  echo "$newer_src" | sed "s|^$REPO_ROOT/|    |"
  echo "  Rebuild it (make in its build directory) or these results test old code."
fi
echo

# A test directory that holds a file `local_only` is not run by the CI (GitHub sets GITHUB_ACTIONS): the owner's word
# of 2026-11-29, the CI already takes long.  Everywhere else it runs like the others.
local_only_skipped() {
  [ -n "${GITHUB_ACTIONS:-}" ] && [ -f "$1/local_only" ] || return 1
  echo "SKIP $(basename "$1"): local only (not run by the CI)"
}

pass=0
fail=0

for project_dir in "$REPO_ROOT"/tests/*/; do
  azr="$(find "$project_dir" -maxdepth 1 -name '*.azr' | sed -n 1p)"
  [ -n "$azr" ] || continue
  local_only_skipped "${project_dir%/}" && continue

  name="$(basename "$project_dir")"
  expected="$project_dir/expected/chiSquared.out"

  # Per-project tolerance, if it declares one.  Blank lines and # comments are
  # allowed so the reason can live in the file.
  project_tol="$TOL"
  if [ -f "$project_dir/tolerance" ]; then
    project_tol="$(grep -vE '^[[:space:]]*(#|$)' "$project_dir/tolerance" | sed -n 1p | tr -d '[:space:]')"
    if [ -z "$project_tol" ]; then
      echo "  WARNING: $name/tolerance holds no number; using $TOL"
      project_tol="$TOL"
    fi
  fi
  # awk compares a tolerance that is not a number ("2e-2#why") as text, and every error passes it.
  if ! [[ "$project_tol" =~ ^[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$ ]]; then
    echo "=== $name ==="
    echo "  FAIL: tolerance '$project_tol' is not a number (TOL or $name/tolerance)"
    fail=$((fail + 1))
    continue
  fi

  if [ ! -f "$expected" ]; then
    echo "SKIP $name: no expected/chiSquared.out"
    continue
  fi

  echo "=== $name ==="
  [ "$project_tol" = "$TOL" ] || echo "  (tolerance $project_tol, from $name/tolerance)"

  # The .azr stores output/, checks/ and data paths relative to itself, so the
  # run has to happen from the project directory.
  (
    cd "$project_dir" || exit 1

    # Start clean: stale external-capture integral caches in output/ are reused
    # silently and would mask a real change.
    rm -rf output checks
    mkdir -p output checks

    # Menu: 1 = Calculate Segments From Data, then the external parameter file
    # and external capture amplitude file prompts (blank = build from the .azr),
    # then 7 = Exit. The prompt loops used to spin on EOF (they stop with an
    # error since tests/cli_eof); the output stays capped as a backstop --
    # SIGPIPE from head then stops the process.
    # A hang must FAIL, not stall the suite (tests/lib/guard.sh: GNU timeout,
    # gtimeout, or a shell watchdog where neither exists, as on macOS).
    RUN="$(guard_command "${TEST_TIMEOUT:-1800}")"
    $RUN "$AZURE2_BIN" calculate --no-gui "$(basename "$azr")" 2>&1 \
      | head -c 2000000 > run.log
  )

  actual="$project_dir/output/chiSquared.out"
  if [ ! -f "$actual" ]; then
    echo "  FAIL: no output/chiSquared.out produced"
    echo "  --- last 20 lines of run.log ---"
    tail -20 "$project_dir/run.log" 2>/dev/null | sed 's/^/  /'
    fail=$((fail + 1))
    continue
  fi

  # Compare the total, the per-segment chi-squared, and the per-segment point
  # counts. The point counts are integers and must match exactly: a change there
  # means data was dropped or misread, not a rounding difference.
  if awk -v tol="$project_tol" '
    function relerr(a, b) { return (b == 0) ? ((a == 0) ? 0 : 1) : ((a - b) / b < 0 ? -(a - b) / b : (a - b) / b) }
    FNR == NR {
      if ($0 ~ /^Total-Chi-Squared:/) { split($0, t, " "); exp_total = t[2]; next }
      if ($0 ~ /^Segment#/) next
      split($0, f, ",")
      if (f[1] != "") { exp_chi[f[1]] = f[2]; exp_n[f[1]] = f[3] }
      next
    }
    {
      if ($0 ~ /^Total-Chi-Squared:/) { split($0, t, " "); act_total = t[2]; next }
      if ($0 ~ /^Segment#/) next
      split($0, f, ",")
      if (f[1] != "") { act_chi[f[1]] = f[2]; act_n[f[1]] = f[3] }
    }
    END {
      bad = 0
      for (s in exp_chi) {
        if (!(s in act_chi)) { printf "  segment %s missing from output\n", s; bad = 1; continue }
        if (act_n[s] != exp_n[s]) {
          printf "  segment %s: N %s, expected %s\n", s, act_n[s], exp_n[s]; bad = 1
        }
        e = relerr(act_chi[s], exp_chi[s])
        if (e > tol) {
          printf "  segment %s: chi2 %s, expected %s (rel err %.3g)\n", s, act_chi[s], exp_chi[s], e
          bad = 1
        }
      }
      for (s in act_chi) if (!(s in exp_chi)) { printf "  unexpected segment %s in output\n", s; bad = 1 }
      e = relerr(act_total, exp_total)
      printf "  total chi2 %s, expected %s (rel err %.3g)\n", act_total, exp_total, e
      if (e > tol) { print "  total chi-squared outside tolerance"; bad = 1 }
      exit bad
    }
  ' "$expected" "$actual"; then
    echo "  PASS"
    pass=$((pass + 1))
  else
    echo "  FAIL"
    fail=$((fail + 1))
  fi
  echo
done

# Behavioural checks.  Some regressions are not a chi-squared of one project
# but a sequence of runs -- a cache written by one and read by the next, say.
# A test directory can carry an executable check.sh for that: it is run with
# the binary as its argument, does its own work in a temporary directory, and
# passes when it exits 0.
# Its log is check.log: a directory with an .azr as well (18O_p_a_thm) keeps
# the project's run.log from the loop above.
for check in "$REPO_ROOT"/tests/*/check.sh; do
  local_only_skipped "$(dirname "$check")" && continue
  name="$(basename "$(dirname "$check")")"
  if [ ! -x "$check" ]; then
    echo "WARNING: $name/check.sh is not executable; not run"
    echo
    continue
  fi
  echo "=== $name (check.sh) ==="
  log="$(dirname "$check")/check.log"
  if "$check" "$AZURE2_BIN" > "$log" 2>&1; then
    tail -1 "$log"
    pass=$((pass + 1))
  else
    # the failing lines above the tail first: a check that fails early in a long script is not in the last 30 lines
    awk '{ L[NR] = $0 } END { for (i = 1; i <= NR - 30; i++) if (L[i] ~ /FAIL/ && L[i] !~ /^ *ok / && ++k <= 12) print "  " L[i] }' "$log"
    sed 's/^/  /' "$log" | tail -30
    echo "  FAIL"
    fail=$((fail + 1))
  fi
  echo
done

echo "======================================"
echo "passed: $pass   failed: $fail"
[ "$fail" -eq 0 ] || exit 1
