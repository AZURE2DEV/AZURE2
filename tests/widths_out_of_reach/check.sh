#!/usr/bin/env bash
#
# A level whose observed widths no reduced width reproduces is named, not only warned of among the set-up's lines
# (W_WIDTHS_OUT_OF_REACH, 2026-11-28).
#
# Brune's transformation of an observed width needs 1 - sum_c Gamma_c (dS_c/dE)/(2 P_c) > 0 (level_parameters.md
# section 2); when the sum is negative no real reduced width gives the input, and the engine goes on with
# sqrt(|gamma^2|), a width the user did not enter (physics/src/LevelParameters.cpp).  The arithmetic is kept (real
# projects carry such levels); before 2026-11-28 a console warning at the set-up was all.  Model:
# tests/ec_e1m1_phase/models/p_1.azr (16O(p,g)17F to a 1/2- state at E_x = 0.4996 MeV) with its p + 16O ANC raised
# from 20 to 84 fm^-1/2 (README there: 130 % of the state outside 5 fm).
#   (a) calculate: the set-up's warning, and at the end of the run the summary "WARNING: W_WIDTHS_OUT_OF_REACH: 1
#       level(s) ..." with the level and its channel, after the parameter transformation;
#   (b) --validate names the level without a run: a warning on its first <levels> line (16), J^pi and E_x as found;
#   (c) the project as it is (ANC 20): neither the summary nor the diagnostic.
#
#   ./tests/widths_out_of_reach/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
. "$HERE/../lib/edit_guard.sh"
RUN="$(guard_command 300)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/widths_out_of_reach.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
SRC="$HERE/../ec_e1m1_phase/models"

for c in anc84 anc20; do
  mkdir -p "$WORK/$c/output" "$WORK/$c/checks"
  ln -s "$SRC/data" "$WORK/$c/data"
done
cp "$SRC/p_1.azr" "$WORK/anc20/m.azr"
edited "$SRC/p_1.azr" "$WORK/anc84/m.azr" awk '$1 == "0.5" && $2 == "-1" && $3 == "0.4996" && $6 == "1" && $12 == "20.0" { $12 = "84.0" } { print }' \
  || bad "the ANC was not raised"
line="$(awk '$1 == "0.5" && $2 == "-1" && $3 == "0.4996" { print NR; exit }' "$WORK/anc84/m.azr")"

# (a)
(cd "$WORK/anc84" && $RUN "$AZURE2_BIN" calculate m.azr < /dev/null > run.log 2>&1); rc=$?
log="$WORK/anc84/run.log"
tail_part="$(awk '/^Performing final parameter transformation/ { on = 1 } on' "$log")"
if [ "$rc" = 0 ] && grep -q "Denominator less than zero while transforming" "$log" &&
   grep -q "^WARNING: W_WIDTHS_OUT_OF_REACH: 1 level(s) with widths no reduced width gives" <<< "$tail_part" &&
   grep -q "^  the 1/2- level at E_x = 0.4996 MeV: no reduced width gives these widths (1 - sum Gamma dS/dE / 2P = .* < 0; largest: channel 1: p+16O, L=1, S=1/2); the run uses |gamma^2|, a width the file does not state$" <<< "$tail_part"; then
  ok "calculate: the set-up's warning, and the level named again at the run's end"
else
  bad "calculate: exit $rc; end of the run: $(tail -n 6 "$log" | tr '\n' '|' | cut -c1-400)"
fi

# (b)
v="$("$AZURE2_BIN" --validate "$WORK/anc84/m.azr" 2>&1)"
j="$("$AZURE2_BIN" --validate "$WORK/anc84/m.azr" --json 2>/dev/null)"
if grep -q "m.azr:$line: warning W_WIDTHS_OUT_OF_REACH: the 1/2- level at E_x = 0.4996 MeV: no reduced width gives these widths" <<< "$v" &&
   grep -q "1 diagnostic(s), valid" <<< "$v" && grep -q '"found": *"1/2- 0.4996' <<< "$j"; then
  ok "--validate: the level on its <levels> line ($line), J^pi and E_x as found"
else
  bad "--validate: $(grep -E 'W_|diagnostic' <<< "$v" | cut -c1-300)"
fi

# (c)
(cd "$WORK/anc20" && $RUN "$AZURE2_BIN" calculate m.azr < /dev/null > run.log 2>&1); rc=$?
v="$("$AZURE2_BIN" --validate "$WORK/anc20/m.azr" 2>&1)"
if [ "$rc" = 0 ] && ! grep -q "W_WIDTHS_OUT_OF_REACH\|Denominator less than zero" "$WORK/anc20/run.log" &&
   ! grep -q "W_WIDTHS_OUT_OF_REACH" <<< "$v"; then
  ok "ANC 20: no warning, no summary, no diagnostic"
else
  bad "ANC 20: exit $rc, $(grep -c W_WIDTHS "$WORK/anc20/run.log") summary line(s), validate: $(grep W_ <<< "$v")"
fi

if [ "$failures" -ne 0 ]; then echo "  FAIL ($failures)"; exit 1; fi
echo "  PASS"
