#!/usr/bin/env bash
#
# A level too narrow for mesh nodes of its own, at a binary-round energy, must not change a folded data set.
#
# tests/beam_spread_ay (A_y with a 30 keV beam spread, folded on the shared mesh) is run as it is and with one more
# 1- level whose only width is 1e-9 eV, at E_x = 19.25 and at 19.1875 MeV: multiples of every ladder step, so a mesh
# node lay exactly on the level, where the resonance term is its peak whatever the width, and the fold weighed it
# with the node's whole interval (the model A_y moved by up to 2e-4, chi2 by +0.19 and -0.06).  The mesh now keeps
# its nodes 1e-9 MeV off such a level (MeshPlanner.h, kMeshAvoidReach): every model value within 1e-6 of the run
# without the level.  The same level at 19.2501 MeV (on no node) is the control: it never moved anything.
#
#   ./tests/narrow_level_node/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
WORK="$(mktemp -d "${TMPDIR:-/tmp}/narrow_level_node.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT
fail=0
. "$HERE/../lib/check_common.sh"
SRC="$HERE/../beam_spread_ay"
OUT="AZUREOut_aa=5_R=5.out"

# The level lines of the extra 1- level (id 99) at energy $1: the p + 7Li l = 0 channel alone has a width, 1e-9 eV.
level() {
  awk -v e="$1" 'BEGIN {
    t = " 0 4 22.28 18.898 0 0 0.0 0 4.15 0 0 0"; u = " 1 3 22.28 17.25 0 0 0.0 0 4.15 0 0 0"
    g = " 0 1 0 2 6 1 3 22.28 22.28 0 0 0.0 0 6.4639 0 0 0"
    print "1 -1 " e " 0 1 1 2 2 99 1 0 0 1 1" g
    print "1 -1 " e " 0 1 2 2 0 99 1 0 1e-9 0.5 1 1.5 -1 0 1 7" t
    print "1 -1 " e " 0 1 2 2 4 99 1 0 0 0.5 1 1.5 -1 0 1 7" t
    print "1 -1 " e " 0 1 2 4 4 99 1 0 0 0.5 1 1.5 -1 0 1 7" t
    print "1 -1 " e " 0 1 3 2 0 99 1 0 0 0.5 1 0.5 -1 0.429 1 7 0 4 22.28 18.898 0 0 0.0 0 5 0 0 0"
    print "1 -1 " e " 0 1 3 2 4 99 1 0 0 0.5 1 0.5 -1 0.429 1 7 0 4 22.28 18.898 0 0 0.0 0 5 0 0 0"
    print "1 -1 " e " 0 1 5 2 0 99 1 0 0 0.5 1 1.5 -1 0 1 7" u
    print "1 -1 " e " 0 1 5 2 4 99 1 0 0 0.5 1 1.5 -1 0 1 7" u
    print "1 -1 " e " 0 1 5 4 4 99 1 0 0 0.5 1 1.5 -1 0 1 7" u
    print "1 -1 " e " 0 1 6 2 0 99 1 0 0 0.5 1 0.5 -1 0.477 1 7 1 3 22.28 17.25 0 0 0.0 0 5 0 0 0"
    print "1 -1 " e " 0 1 6 2 4 99 1 0 0 0.5 1 0.5 -1 0.477 1 7 1 3 22.28 17.25 0 0 0.0 0 5 0 0 0"
    print "1 -1 " e " 0 1 1 0 2 99 1 0 0 1 1" g
    print "1 -1 " e " 0 1 1 4 2 99 1 0 0 1 1" g
    print ""
  }'
}

run() {  # NAME [ENERGY]: the project, with the extra level at ENERGY when given
  local dir="$WORK/$1"; mkdir -p "$dir/output" "$dir/checks"; cp -r "$SRC/data" "$dir/data"
  if [ -n "${2:-}" ]; then
    level "$2" > "$dir/level"
    awk -v f="$dir/level" '/^<\/levels>/ { while ((getline line < f) > 0) print line } { print }' \
      "$SRC/beam_spread_ay.azr" > "$dir/t.azr"
  else
    cp "$SRC/beam_spread_ay.azr" "$dir/t.azr"
  fi
  (cd "$dir" && run_limited 900 "$AZURE2_BIN" calculate --no-gui t.azr > log 2>&1; echo $? > status)
}

# worst NAME: the largest relative difference of a model value from the run without the level, and the points compared
worst() {
  paste <(model base) <(model "$1") | awk 'NF == 4 { d = $2 - $4; if (d < 0) d = -d; s = $2 < 0 ? -$2 : $2
    if (s > 0) d /= s; if (d > w) w = d; n++ } END { printf "%.2e %d\n", w, n }'
}

echo "narrow_level_node: $AZURE2_BIN"
run base & run on_node 19.25 & run on_node2 19.1875 & run off_node 19.2501 & wait
ran base || { echo "narrow_level_node: FAIL"; exit 1; }
for c in on_node on_node2 off_node; do
  ran "$c" || continue
  grep -q "99" "$WORK/$c/output/parameters.out" || bad "$c: the extra level is not in the run"
  set -- $(worst "$c")
  if counted "$2" && awk -v w="$1" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w <= 1e-6) }'; then
    ok "$c: $2 model values within 1e-6 of the run without the level (worst $1)"
  else
    bad "$c: a level of 1e-9 eV moved a folded model value by $1 (> 1e-6; $2 points)"
  fi
done
if [ "$fail" -eq 0 ]; then echo "narrow_level_node: PASS"; else echo "narrow_level_node: FAIL"; exit 1; fi
