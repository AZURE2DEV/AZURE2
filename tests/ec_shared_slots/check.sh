#!/usr/bin/env bash
#
# Folded external-capture data sets that share slots, written in an order where a leaf writes a slot that a data set
# reads (SlotGroup.h; src/ExternalCaptureSetup.cpp, ECSlotLine).
#
# Two folded points of one reaction share the sites of the nodes their ranges have in common; the first point in data
# order whose range holds a node writes it.  A [total] capture data set is a sum of one leaf per capture pair, and its
# ground-state leaf shares its slots with a ground-state data set at the same energy.  The external-capture amplitudes
# of the leaves are calculated after those of the data sets are written to intEC.dat, and until 2026-12-12 the data
# sets' write-out read every slot of each point: with the [total] set first, a slot its leaf writes was still empty,
# and the program crashed (SIGSEGV in Site::GetECAmplitude; found on a 12C(a,g) fit).  A slot the point does not write
# now goes into the file as 0, which the reader skips as before.
#
# Models (models/): 12C+a with the 0+ ground state and one 1- level at 17.09 MeV, capture to the ground state and
# three excited states of 16O; one point at E_lab 2.982 MeV in each of two data sets, 12C(a,g)16O[total] and
# 12C(a,g)16O, both folded with a 3 keV Gaussian beam spread (the same node mesh):
#   total_first.azr  the [total] set first (crashed);
#   gs_first.azr     the same two sets, the ground-state one first (ran before the fix too).
# Checks:
#   (a) total_first runs;
#   (b) each data set's chi^2 is the same in both orders, and the same as with the other set inactive (no sharing);
#   (c) a second run of total_first that reads its intEC.dat back (--capture-amplitudes) gives the same chi^2 to 1e-4
#       relative (a read-back is not bit-exact on every platform: the Windows runner gave 7e-6, as
#       ec_integrals_signature allows), and the two orders' intEC.dat files have the same number of lines.
#
#   ./tests/ec_shared_slots/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
RUN="$(guard_command 600)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/ec_shared_slots.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

# setup <dir> <model> [<data set to make inactive>]
setup() {
  mkdir -p "$WORK/$1/output" "$WORK/$1/checks"
  cp -r "$HERE/models/data" "$WORK/$1/"
  if [ -n "${3:-}" ]; then
    awk -v s="dataset $3" '{ sub(/\r$/, ""); print } $0 == s { print "    active         no" }' "$HERE/models/$2.azr" > "$WORK/$1/m.azr"
  else
    cp "$HERE/models/$2.azr" "$WORK/$1/m.azr"
  fi
}
# run <dir> [options]: calculate; the exit status goes to <dir>/status
run() {
  local d="$1"; shift
  (cd "$WORK/$d" && $RUN "$AZURE2_BIN" calculate --no-gui "$@" m.azr < /dev/null > run.log 2>&1)
  echo "$?" > "$WORK/$d/status"
}
# chi <dir> <segment key>: that data set's chi^2 from chiSquared.out
chi() { awk -F, -v k="$2" '$1 == k { print $2 }' "$WORK/$1/output/chiSquared.out" 2>/dev/null; }
# same <a> <b>: equal to 1e-9 relative (and both numbers)
same() {
  awk -v a="$1" -v b="$2" 'BEGIN { if (!(a ~ /^ *[-+]?\.?[0-9]/ && b ~ /^ *[-+]?\.?[0-9]/)) exit 1
    d = a - b; if (d < 0) d = -d; s = (a < 0 ? -a : a); exit !(d <= 1e-9 * s + 1e-300) }'
}
# close <a> <b>: equal to 1e-4 relative (and both numbers), for a run that reads its amplitudes back
close() {
  awk -v a="$1" -v b="$2" 'BEGIN { if (!(a ~ /^ *[-+]?\.?[0-9]/ && b ~ /^ *[-+]?\.?[0-9]/)) exit 1
    d = a - b; if (d < 0) d = -d; s = (a < 0 ? -a : a); exit !(d <= 1e-4 * s + 1e-300) }'
}

setup total_first total_first; run total_first
setup gs_first gs_first; run gs_first
setup total_alone total_first gs; run total_alone
setup gs_alone gs_first total; run gs_alone

# (a)
if [ "$(cat "$WORK/total_first/status")" = 0 ] && [ -s "$WORK/total_first/output/chiSquared.out" ]; then
  ok "(a) total_first runs (the [total] set first; before the fix SIGSEGV in Site::GetECAmplitude)"
else
  bad "(a) total_first: exit $(cat "$WORK/total_first/status"), chiSquared.out $( [ -s "$WORK/total_first/output/chiSquared.out" ] && echo written || echo missing)"
  tail -3 "$WORK/total_first/run.log"
fi
for d in gs_first total_alone gs_alone; do
  [ "$(cat "$WORK/$d/status")" = 0 ] || { bad "$d: exit $(cat "$WORK/$d/status")"; tail -3 "$WORK/$d/run.log"; }
done

# (b) segment keys: total_first 1 = total, 2 = gs; gs_first 1 = gs, 2 = total; alone runs keep the keys of their model
t1="$(chi total_first 1)"; g1="$(chi total_first 2)"
g2="$(chi gs_first 1)"; t2="$(chi gs_first 2)"
ta="$(chi total_alone 1)"; ga="$(chi gs_alone 1)"
if same "$t1" "$t2" && same "$t1" "$ta"; then ok "(b) [total]: chi^2 $t1 in both orders and alone"
else bad "(b) [total]: chi^2 total_first '$t1', gs_first '$t2', alone '$ta'"; fi
if same "$g1" "$g2" && same "$g1" "$ga"; then ok "(b) ground state: chi^2 $g1 in both orders and alone"
else bad "(b) ground state: chi^2 total_first '$g1', gs_first '$g2', alone '$ga'"; fi

# (c) read the amplitudes back
mkdir -p "$WORK/reread/output" "$WORK/reread/checks"
cp -r "$HERE/models/data" "$WORK/reread/"; cp "$WORK/total_first/m.azr" "$WORK/reread/"
cp "$WORK/total_first/output/intEC.dat" "$WORK/reread/saved_intEC.dat" 2>/dev/null
cp "$WORK/total_first/output/intEC.dat.sig" "$WORK/reread/saved_intEC.dat.sig" 2>/dev/null
run reread --capture-amplitudes=saved_intEC.dat
t3="$(chi reread 1)"; g3="$(chi reread 2)"
if [ "$(cat "$WORK/reread/status")" = 0 ] && close "$t1" "$t3" && close "$g1" "$g3"; then
  ok "(c) total_first with its intEC.dat read back: the same chi^2 to 1e-4 ($t3, $g3)"
else
  bad "(c) read back: exit $(cat "$WORK/reread/status"), chi^2 '$t3' '$g3', want '$t1' '$g1'"; tail -3 "$WORK/reread/run.log"
fi
n1="$( { wc -l < "$WORK/total_first/output/intEC.dat"; } 2>/dev/null | tr -d ' ')"
n2="$( { wc -l < "$WORK/gs_first/output/intEC.dat"; } 2>/dev/null | tr -d ' ')"
if [ -n "$n1" ] && [ "$n1" = "$n2" ] && [ "$n1" -gt 0 ]; then ok "(c) intEC.dat: $n1 lines in both orders"
else bad "(c) intEC.dat lines: total_first '$n1', gs_first '$n2'"; fi

if [ "$failures" = 0 ]; then echo "  PASS"; exit 0; fi
echo "  FAIL: $failures check(s)"
exit 1
