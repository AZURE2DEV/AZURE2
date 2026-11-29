#!/usr/bin/env bash
#
# A THM binding energy written as the 32nd number of a <levels> line without the 33rd (the gammaIsRWA flag): the line
# reads its last number as the light particle's excitation e1 (io/src/LevelRowText.cpp), so the data set's entrance
# names no pair (E_UNKNOWN_PAIR).  The refusal names the cause: the pair whose light particle is excited, the field
# e1, and that B_xs is the 32nd of 33 numbers.  Before 2026-11-29 it only listed the pairs (p[2.224566]+18O).
#   (a) examples/verify_thm_hoes with the trailing flag removed: --validate refuses, the message names e1 and gammaIsRWA;
#   (b) the example as it is validates (the hint is not given where nothing is wrong).
#
#   ./tests/thm_binding_field/check.sh path/to/AZURE2
set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
. "$HERE/../lib/edit_guard.sh"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/thm_binding_field.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
EX="$HERE/../../examples/verify_thm_hoes"
cp -r "$EX/data" "$WORK/"
cp "$EX/verify_thm_hoes.azr" "$WORK/good.azr"
edited "$WORK/good.azr" "$WORK/bad.azr" sed 's/ 2\.224566 0$/ 2.224566/' || bad "the edit"
out="$(cd "$WORK" && "$AZURE2_BIN" --validate bad.azr 2>&1)"; rc=$?
if [ "$rc" -ne 0 ] && grep -q "E_UNKNOWN_PAIR" <<< "$out" && grep -q "e1" <<< "$out" && grep -q "gammaIsRWA" <<< "$out"; then
  ok "(a) a 32-number entrance line: refused, the message names e1 and the gammaIsRWA flag"
else
  bad "(a) rc $rc: $(grep -m1 E_UNKNOWN_PAIR <<< "$out")"
fi
out="$(cd "$WORK" && "$AZURE2_BIN" --validate good.azr 2>&1)"; rc=$?
if [ "$rc" -eq 0 ] && ! grep -q "gammaIsRWA" <<< "$out"; then ok "(b) the example as it is: valid, no hint"; else bad "(b) rc $rc"; fi
if [ "$failures" -eq 0 ]; then echo "thm_binding_field: all checks passed"; else echo "thm_binding_field: $failures FAILED"; fi
[ "$failures" -eq 0 ]
