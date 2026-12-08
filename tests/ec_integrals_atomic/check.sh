#!/usr/bin/env bash
#
# intEC.dat is written under a temporary name and renamed into place when complete.
#
# Two runs writing into one output directory -- a pyazr session opened on a fit directory while a CLI calculate wrote
# there -- once garbled output/intEC.dat with interleaved lines (15N+a, 2026-12-07): the file was opened in place, and a
# second writer truncated it under the first.  Since then the data segments' amplitudes go to a temporary beside it
# (WorkingCopy::ECTemporaryPath), the component segments' are appended to a copy, and only a complete file is renamed
# onto intEC.dat (ECReplaceFile); the signature intEC.dat.sig likewise.
#
# Model: tests/13N cut down to its gas-target capture segment, as in tests/ec_integrals_signature.
#
#   (a) a run leaves intEC.dat and intEC.dat.sig and no temporary beside them;
#   (b) two grids (10 and 20 sub-points per width: files of different length) run together in one directory, the
#       short one on 1 thread and the long one on 4, so that the short file is written later at every line it has:
#       the intEC.dat left is byte-identical to one of the two single runs' files, and no temporary is left.  On the
#       unfixed engine the file came out as the short grid's lines followed by the long one's tail.  Identical writers
#       (the first version of this case) test nothing: interleaved writes of the same bytes give the same file back,
#       and so do two grids written at the same rate;
#   (c) the file is reused by a later run of its own grid without a warning, with the same chi2.
#
#   ./tests/ec_integrals_atomic/check.sh path/to/AZURE2
#
# Exit status 0 when every check passes.

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="$HERE/../13N"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/ec_atomic.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
. "$HERE/../lib/guard.sh"
. "$HERE/../lib/check_common.sh"
RUN="$(guard_command "${TEST_TIMEOUT:-900}")"

failures=0
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

# make_variant DIR PER_WIDTH: a copy of the model as DIR/g<PER_WIDTH>.azr with only data set 1 (Artemov, external
# capture with a target integration) active and PER_WIDTH sub-points per width, as tests/ec_integrals_signature makes it.
make_variant() {
  local dir="$WORK/$1"
  mkdir -p "$dir/output" "$dir/checks"
  [ -d "$dir/data" ] || cp -R "$SRC/data" "$dir/data"
  awk -v pw="$2" '
    /^dataset / { n++; if (n > 1) { print; print "    active         no"; next } }
    $1 == "quadrature" && $NF == 50 && $(NF - 1) == "per_width" { $NF = pw; $0 = "    " $0 }
    { print }' "$SRC/13N.azr" > "$dir/g$2.azr"
}

run() {  # run DIR GRID LOG [FLAGS...]
  local dir="$WORK/$1" grid="$2" log="$3"
  shift 3
  (cd "$dir" && $RUN "$AZURE2_BIN" calculate --no-gui "$@" "g$grid.azr" > "$log" 2>&1)
}
chi2() { awk '/^Total-Chi-Squared:/ { print $2 }' "$WORK/$1/output/chiSquared.out" 2>/dev/null; }
leftovers() { find "$WORK/$1/output" -name '*.tmp-*' | wc -l | tr -d ' '; }

make_variant s10 10
make_variant s20 20
make_variant shared 10
make_variant shared 20

echo "(a) one run of each grid"
run s10 10 run.log
run s20 20 run.log
A10="$(chi2 s10)"
A20="$(chi2 s20)"
[ -n "$A10" ] && [ -n "$A20" ] || { echo "  FAIL  a run produced no chi-squared: $(tail -3 "$WORK/s10/run.log")"; exit 1; }
[ -s "$WORK/s10/output/intEC.dat" ] && [ -s "$WORK/s10/output/intEC.dat.sig" ] \
  && ok "intEC.dat and intEC.dat.sig are written" || bad "intEC.dat or its signature is missing"
[ "$(leftovers s10)" = 0 ] && [ "$(leftovers s20)" = 0 ] && ok "no temporary is left beside them" \
  || bad "temporaries left: $(ls "$WORK/s10/output" "$WORK/s20/output" | grep tmp-)"
N10="$(wc -l < "$WORK/s10/output/intEC.dat" | tr -d ' ')"
N20="$(wc -l < "$WORK/s20/output/intEC.dat" | tr -d ' ')"
[ "$N10" != "$N20" ] && ok "the two grids give files of different length ($N10 and $N20 amplitudes)" \
  || bad "the two grids give files of the same length; (b) cannot tell an interleaved file from a whole one"

echo "(b) the two grids together in one directory, the short one slower"
OMP_NUM_THREADS=1 run shared 10 run10.log &
p10=$!
OMP_NUM_THREADS=4 run shared 20 run20.log &
p20=$!
wait "$p10"
wait "$p20"
F="$WORK/shared/output/intEC.dat"
if cmp -s "$F" "$WORK/s10/output/intEC.dat"; then
  ok "intEC.dat is the 10-per-width file, whole"; G=10
elif cmp -s "$F" "$WORK/s20/output/intEC.dat"; then
  ok "intEC.dat is the 20-per-width file, whole"; G=20
else
  G=""
  bad "intEC.dat is neither file whole ($(wc -l < "$F" | tr -d ' ') lines, $(tr -cd '\000' < "$F" | wc -c | tr -d ' ') NUL bytes; $N10 and $N20 expected)"
fi
[ "$(leftovers shared)" = 0 ] && ok "no temporary is left" || bad "temporaries left: $(ls "$WORK/shared/output" | grep tmp-)"

echo "(c) a later run of its grid reuses it"
if [ -n "$G" ]; then
  cp "$WORK/s$G/output/intEC.dat.sig" "$WORK/shared/output/intEC.dat.sig"  # (b) may pair one grid's file with the other's
  run shared "$G" reuse.log --capture-amplitudes=output/intEC.dat
  grep -q "WARNING: .*intEC\|Could not open external capture file" "$WORK/shared/reuse.log" \
    && bad "the file was rejected: $(grep -m1 'WARNING' "$WORK/shared/reuse.log")" || ok "the file is reused without a warning"
  want="$A10"; [ "$G" = 20 ] && want="$A20"
  [ "$(chi2 shared)" = "$want" ] && ok "with the same chi2 ($want)" || bad "chi2 $(chi2 shared), single run $want"
fi

[ "$failures" -eq 0 ] && echo "  PASS" || echo "  FAIL ($failures)"
[ "$failures" -eq 0 ]
