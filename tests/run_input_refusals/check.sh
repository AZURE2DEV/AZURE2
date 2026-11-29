#!/usr/bin/env bash
#
# Inputs of a run that do not read are refused with a sentence, never dropped or turned into NaN.
#
# Found 2026-11-28 by fuzzing the rate's temperature file and the data files (robustness review):
#   - a line of the temperature file that did not read ("nan", "1,5", a word, 1e400) was dropped without a word, the
#     second number of a line ignored, an empty file gave no rate, and T9 <= 0 (in the file or --temperature-min=0)
#     wrote a rate of NaN to reactionrates.out -- all with exit 0;
#   - --temperature-max below --temperature-min ended the program in std::terminate (exit 134: a vector of negative
#     size); a step of 0 with max > min gave one temperature without a word;
#   - a data line that did not read ("1,5" as the angle) dropped the whole data set ("WARNING: Could Not Fill
#     Segment") and the run ended with exit 0 on the other data sets.
#
#   (a) the temperature file of T1 with a good line, then each bad line (nan, 1,5, a word, 1e400, -1, 0, two numbers):
#       refused, exit 1, the line named, no reactionrates.out; blank lines and '#' comments still read, and the good
#       file gives one rate per temperature;
#   (b) an empty temperature file (only a comment): refused, exit 1;
#   (c) the range: --temperature-min=0, max < min, step 0 with max > min: refused before the set-up, exit 2;
#       max = min with step 0: one temperature;
#   (d) T1 with the angle of one data line written "1,5": calculate names the line, leaves that data set out with a
#       warning and goes on with the others (exit 0; the owner's word of 2026-11-29).
# Before the fixes (a) and (b) gave exit 0, (c) max < min exit 134 and the others exit 0.
#
#   ./tests/run_input_refusals/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
. "$HERE/../lib/edit_guard.sh"
RUN="$(guard_command 300)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/run_input_refusals.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
T1="$HERE/../upgrade/T1"
P="$WORK/p"
mkdir -p "$P/output" "$P/checks"
cp -r "$T1/T1.azr" "$T1/data" "$P/"
RATE=(rate --rate-entrance=1 --rate-exit=2)

# rate FILECONTENT -> sets rc, log; rows = data rows of reactionrates.out (-1 when there is none)
rate_file() {
  printf "$1" > "$P/temps.dat"
  rm -f "$P/output/reactionrates.out"
  log="$(cd "$P" && $RUN "$AZURE2_BIN" "${RATE[@]}" --temperature-file=temps.dat T1.azr < /dev/null 2>&1)"
  rc=$?
  rows=-1
  [ -f "$P/output/reactionrates.out" ] && rows=$(($(wc -l < "$P/output/reactionrates.out") - 1))
}

# ---- (a), (b) the temperature file ---------------------------------------------------------------------------
rate_file '# T9 in GK\n0.1\n\n0.3\n1.0\n'
if [ "$rc" -eq 0 ] && [ "$rows" -eq 3 ] && ! grep -qi "nan" "$P/output/reactionrates.out"; then
  ok "(a) a file of three temperatures with a comment and a blank line: three rates"
else
  bad "(a) good file: exit $rc, $rows rows"
fi
for line in nan 1,5 hot 1e400 -1 0 "0.2 0.3"; do
  rate_file "0.1\n$line\n1.0\n"
  if [ "$rc" -eq 1 ] && grep -q "line 2: '$line' is not a temperature" <<< "$log" && [ "$rows" -eq -1 ]; then
    ok "(a) the line '$line': refused, the line named, no reactionrates.out"
  else
    bad "(a) the line '$line': exit $rc, $rows rows, $(grep -m1 -E 'ERROR' <<< "$log")"
  fi
done
rate_file '# nothing\n'
if [ "$rc" -eq 1 ] && grep -q "holds no temperature" <<< "$log"; then ok "(b) a file without a temperature: refused"
else bad "(b) a file without a temperature: exit $rc, $rows rows"; fi

# ---- (c) the range -------------------------------------------------------------------------------------------
range() {
  rm -f "$P/output/reactionrates.out"
  log="$(cd "$P" && $RUN "$AZURE2_BIN" "${RATE[@]}" "$@" T1.azr < /dev/null 2>&1)"
  rc=$?
}
range --temperature-min=0 --temperature-max=0.2 --temperature-step=0.1
[ "$rc" -eq 2 ] && ok "(c) --temperature-min=0: refused (exit 2)" || bad "(c) --temperature-min=0: exit $rc"
range --temperature-min=0.5 --temperature-max=0.1 --temperature-step=0.1
if [ "$rc" -eq 2 ] && grep -q "highest temperature is below the lowest" <<< "$log"; then ok "(c) max < min: refused (exit 2)"
else bad "(c) max < min: exit $rc, $(grep -m1 -E 'ERROR|terminate' <<< "$log")"; fi
range --temperature-min=0.1 --temperature-max=0.5 --temperature-step=0
[ "$rc" -eq 2 ] && ok "(c) step 0 with max > min: refused (exit 2)" || bad "(c) step 0 with max > min: exit $rc"
range --temperature-min=0.3 --temperature-max=0.3 --temperature-step=0
rows=-1; [ -f "$P/output/reactionrates.out" ] && rows=$(($(wc -l < "$P/output/reactionrates.out") - 1))
[ "$rc" -eq 0 ] && [ "$rows" -eq 1 ] && ok "(c) max = min, step 0: one temperature" || bad "(c) max = min: exit $rc, $rows rows"

# ---- (d) a data line that does not read ------------------------------------------------------------------------
D="$WORK/d"
mkdir -p "$D/output" "$D/checks"
cp -r "$T1/T1.azr" "$T1/data" "$D/"
f="$(ls "$D/data" | sed -n 1p)"
edited "$T1/data/$f" "$D/data/$f" awk 'NR == 3 { $2 = "1,5" } { print }'
log="$(cd "$D" && $RUN "$AZURE2_BIN" calculate T1.azr < /dev/null 2>&1)"
rc=$?
if [ "$rc" -eq 0 ] && grep -q "Cannot parse line 3 of data/$f" <<< "$log" && grep -q "WARNING: Could Not Fill Segment" <<< "$log" \
   && grep -q AZUREOut <<< "$(ls "$D/output")"; then
  ok "(d) a data line with the angle '1,5': the line is named, the data set left out with a warning, the others calculated"
else
  bad "(d) a data line with the angle '1,5': exit $rc, $(grep -m2 -E 'ERROR|WARNING' <<< "$log" | tr '\n' ' ')"
fi

echo
if [ "$failures" -eq 0 ]; then echo "run_input_refusals: all checks passed"; else echo "run_input_refusals: $failures check(s) FAILED"; fi
[ "$failures" -eq 0 ]
