#!/usr/bin/env bash
#
# External-capture amplitudes that do not depend on what changed are taken from earlier runs (README.md here,
# include/CaptureColumns.h).  Model: tests/absorptive_interior/models/capture.azr (3He + 4He -> 7Be, one hybrid pair)
# with captures into both final states, and in its potential the s, p1/2, p3/2, d3/2 and d5/2 waves.
# Every comparison is of the whole intEC file with that of a run that computes everything, byte for byte.
#   1. a run that does not ask for reuse writes no columns; one that asks and finds none computes all and writes them;
#   2. each number of the potential changed in turn: the amplitudes are those of a fresh run, and exactly the columns
#      that do not read the changed wave are reused;
#   3. the versions before the last change are found again: base, up, down, base;
#   4. the same with capture inside the radius and with an unbound final state; then a channel radius, a final-state
#      energy, another energy, the exact operator (--no-long-wavelength): nothing wrong is reused;
#   5. a damaged or cut file of columns is not used, and is replaced;
#   6. 1 and 3 threads: the same amplitudes.
#
#   ./tests/ec_columns/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
. "$HERE/../lib/guard.sh"
. "$HERE/../lib/check_common.sh"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/ec_columns.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT
fail=0

awk '
  /^extrapolation gs/ { copy = 1 }
  /<\/extrapolations>/ {
    copy = 0
    n = split(block, line, "\n")
    for (i = 1; i < n; i++) {
      sub(/^extrapolation gs/, "extrapolation first", line[i])
      sub(/7Be$/, "7Be[0.4177109916]", line[i])
      print line[i]
    }
  }
  copy { block = block $0 "\n" }
  /<\/levels>/ { printf "%s", dwave }
  { print }
  /^0.5 1 40 / {  # the same level in the d wave: 3/2+
    sub(/^0.5 1 /, "1.5 1 "); if ($6 == 1) $8 = 4; $9 = 4
    dwave = dwave $0 "\n"
  }
  /wave .* l 0 J 1\/2/ {
    print "    wave            l 1 J 1/2 depth 81.8 MeV background interior boundary 0.1"
    print "    wave            l 1 J 3/2 depth 83.6 MeV background interior boundary 0.2"
    print "    wave            l 2 J 3/2 depth 66 MeV background interior boundary 0.3"
    print "    wave            l 2 J 5/2 depth 69 MeV background interior boundary 0.4"
  }' "$HERE/../absorptive_interior/models/capture.azr" | tr -d '\r' > "$WORK/base.azr"

# run NAME PROJECT [STORE] [flags ...]: in $WORK/NAME, with the integrals and columns of the run STORE ("-": none)
run() {
  local name="$1" project="$2" store="${3:--}" flags=() f
  shift; shift; [ $# -gt 0 ] && shift
  mkdir -p "$WORK/$name/output" "$WORK/$name/checks"
  cp "$project" "$WORK/$name/m.azr"
  if [ "$store" != - ]; then
    flags=(--capture-amplitudes=output/intEC.extrap)
    for f in intEC.extrap intEC.extrap.sig intEC.extrap.columns; do
      [ -f "$WORK/$store/output/$f" ] && cp "$WORK/$store/output/$f" "$WORK/$name/output/$f"
    done
  fi
  (cd "$WORK/$name" && $(guard_command 600) "$AZURE2_BIN" extrapolate --no-gui ${flags[@]+"${flags[@]}"} "$@" m.azr \
     > log 2>&1 < /dev/null)
  echo $? > "$WORK/$name/status"
}
amps() { echo "$WORK/$1/output/intEC.extrap"; }
columns() { echo "$WORK/$1/output/intEC.extrap.columns"; }
# reused NAME: "R of T" of the run's report, "0" without one
reused() { awk '/^External capture: / { print $3, $4, $5; f = 1; exit } END { if (!f) print 0 }' "$WORK/$1/log"; }
# edit NAME WAVE FROM TO: the base with FROM -> TO on the line that holds WAVE
edit() {
  awk -v wave="$2" -v from="$3" -v to="$4" '
    index($0, wave) && (i = index($0, from)) && !done {
      $0 = substr($0, 1, i - 1) to substr($0, i + length(from)); done = 1 }
    { print }' "$WORK/base.azr" > "$WORK/$1.azr"
  same "$WORK/$1.azr" "$WORK/base.azr" && bad "the edit $1 changed nothing"
}
# as_fresh NAME PROJECT STORE EXPECTED TEXT: with the store's columns the amplitudes are those of a fresh run
as_fresh() {
  local n
  run "$1" "$2" "$3"
  run "$1_fresh" "$2"
  n="$(reused "$1")"
  if [ "$(cat "$WORK/$1/status")" = 0 ] && [ -s "$(amps "$1")" ] && same "$(amps "$1")" "$(amps "$1_fresh")" &&
     [ "$n" = "$4" ]; then
    ok "$5 (reused $n)"
  else
    bad "$5: status $(cat "$WORK/$1/status"), reused '$n', expected '$4', amplitudes $(same "$(amps "$1")" "$(amps "$1_fresh")" && echo equal || echo differ)"
    tail -4 "$WORK/$1/log" | sed 's/^/        /'
  fi
}

run fresh "$WORK/base.azr"
[ "$(cat "$WORK/fresh/status")" = 0 ] && [ ! -f "$(columns fresh)" ] && ok "a run that does not ask writes no columns" ||
  bad "the fresh run failed or wrote columns: $(tail -3 "$WORK/fresh/log")"
mkdir -p "$WORK/none/output"
echo "(0,0)" > "$(amps none)"  # integrals of something else: the program reads the named file, refuses it and computes
run base "$WORK/base.azr" none
[ -s "$(columns base)" ] && same "$(amps base)" "$(amps fresh)" && [ "$(reused base)" = 0 ] &&
  ok "asked for without a file: all computed, the columns written" || bad "the first run with reuse"

total=$(wc -l < "$(amps fresh)" | awk '{ print $1 / 6 }')  # columns: amplitudes per energy
echo "$total columns"
counted "$total" || bad "no columns"

# Expected: of the 8 columns (2 final states, s and d3/2 entrance waves, 2 each) those that do not read the wave.  No
# column reads the d5/2 wave, nor the background of a bound final state's wave.  The central term, R_C, r_m and the
# step belong to every wave.
while read -r name wave from to expected; do
  edit "$name" "${wave//\~/ }" "${from//\~/ }" "${to//\~/ }"
  as_fresh "$name" "$WORK/$name.azr" base "${expected//\~/ }" "${wave//\~/ }: ${from//\~/ } -> ${to//\~/ }"
  case "$name" in
    d5_depth | p3_boundary) same "$(amps "$name")" "$(amps base)" || bad "$name: the amplitudes moved" ;;
    central) ;;  # its depth is that of no wave here: recomputed all the same
    *) same "$(amps "$name")" "$(amps base)" && bad "$name: the amplitudes did not move" ;;
  esac
done <<LIST
s_depth l~0~J~1/2 depth~67.5 depth~67.6 4~of~8
s_boundary l~0~J~1/2 boundary~0.0 boundary~0.05 4~of~8
absorption l~0~J~1/2 boundary~0.0 boundary~0.0~absorption~3~MeV 4~of~8
p1_depth l~1~J~1/2 depth~81.8 depth~81.9 4~of~8
p3_depth l~1~J~3/2 depth~83.6 depth~83.7 4~of~8
p3_boundary l~1~J~3/2 boundary~0.2 boundary~0.25 8~of~8
d3_depth l~2~J~3/2 depth~66 depth~66.1 4~of~8
d3_boundary l~2~J~3/2 boundary~0.3 boundary~0.35 4~of~8
d5_depth l~2~J~5/2 depth~69 depth~69.1 8~of~8
central central depth~67.5 depth~67.6 0
central_width central width~2.52 width~2.53 0
coulomb coulomb_radius 3.095 3.1 0
matching matching_radius 15 15.5 0
step step 0.0275 0.03 0
LIST

# what the run says of the stale intEC file: with columns to take from, a note in place of "Recalculating the integrals"
grep -q "^NOTE: .* was computed for different inputs" "$WORK/s_depth/log" &&
  ! grep -q "Recalculating the integrals" "$WORK/s_depth/log" &&
  ok "a stale intEC file with columns beside it: the note, not the recalculation warning" ||
  bad "the report of the stale intEC file: $(awk '/^(NOTE|WARNING)/ && n++ < 2' "$WORK/s_depth/log")"

# base, up, down, base: the third version does not push the first out
edit up "l 0 J 1/2" "depth 67.5" "depth 67.7"
edit down "l 0 J 1/2" "depth 67.5" "depth 67.3"
run v1 "$WORK/up.azr" base
run v2 "$WORK/down.azr" v1
as_fresh v3 "$WORK/base.azr" v2 "8 of 8" "base after a change up and down"

# capture inside the radius, where the final state's wave enters as phi_f(r), and an unbound final state (which
# may not have a background): tests/potential_capture's models at a few energies
other() { sed 's/^\( *energies *\)list .*$/\1list 3.5 4.5 5.5 MeV cm/' "$HERE/../potential_capture/models/$1.azr.in" | tr -d '\r'; }
other capture_a40 > "$WORK/inside.azr"
other unbound > "$WORK/unbound.azr"
for model in inside unbound; do
  run "${model}_base" "$WORK/$model.azr" none
  [ "$(cat "$WORK/${model}_base/status")" = 0 ] && [ -s "$(columns "${model}_base")" ] || bad "$model: $(tail -4 "$WORK/${model}_base/log")"
done
sed 's/depth 67.5 MeV background/depth 67.6 MeV background/' "$WORK/inside.azr" > "$WORK/inside_s.azr"
as_fresh inside_s "$WORK/inside_s.azr" inside_base "6 of 10" "inside the radius: the s wave's depth"
sed 's/depth 83.589554 MeV/depth 83.5896 MeV/' "$WORK/inside.azr" > "$WORK/inside_p.azr"
as_fresh inside_p "$WORK/inside_p.azr" inside_base "4 of 10" "inside the radius: the depth of the ground state's wave"
sed 's/depth 83.589554 MeV/& background interior boundary 0.1 subtract 1/' "$WORK/inside.azr" > "$WORK/inside_b.azr"
as_fresh inside_b "$WORK/inside_b.azr" inside_base "10 of 10" "inside the radius: a background in the ground state's wave"
sed '/l 2 /s/boundary 0 /boundary 0.1 /' "$WORK/unbound.azr" > "$WORK/unbound_2.azr"
as_fresh unbound_2 "$WORK/unbound_2.azr" unbound_base "2 of 4" "an unbound final state: the boundary of the l = 2 wave"
sed '/l 4 /s/boundary 0 /boundary 0.1 /' "$WORK/unbound.azr" > "$WORK/unbound_4.azr"
as_fresh unbound_4 "$WORK/unbound_4.azr" unbound_base "2 of 4" "an unbound final state: the boundary of the l = 4 wave"
for name in inside_s inside_p unbound_2 unbound_4; do
  same "$(amps $name)" "$(amps "${name%_*}_base")" && bad "$name: the amplitudes did not move"
done

# inputs that are not the potential's
awk '{ if ($0 ~ /^[01][.]5 -?1 / && $6 == 1) $28 = 3.6; print }' "$WORK/base.azr" > "$WORK/radius.azr"
same "$WORK/radius.azr" "$WORK/base.azr" && bad "the radius did not change"
as_fresh radius "$WORK/radius.azr" base "0" "another channel radius"
sed 's/0[.]4177109916/0.4277109916/g' "$WORK/base.azr" > "$WORK/final.azr"
as_fresh final "$WORK/final.azr" base "4 of 8" "another energy of the excited final state"
sed 's/list 0[.]3 0[.]5/list 0.3 0.6/' "$WORK/base.azr" > "$WORK/energy.azr"
as_fresh energy "$WORK/energy.azr" base "0" "another energy of the points"

run exact "$WORK/base.azr" base --no-long-wavelength
run exact_fresh "$WORK/base.azr" - --no-long-wavelength
same "$(amps exact)" "$(amps exact_fresh)" && ! same "$(amps exact)" "$(amps base)" && [ "$(reused exact)" = 0 ] &&
  ok "the exact operator (reused 0)" || bad "the exact operator: reused $(reused exact)"

# a damaged file of columns: one byte changed in the middle, the end cut off, another file altogether
size=$(wc -c < "$(columns base)" | tr -d ' ')
for damage in byte cut other; do
  mkdir -p "$WORK/bad_$damage/output"
  cp "$(amps none)" "$(amps "bad_$damage")"
  python3 -I - "$(columns base)" "$(columns "bad_$damage")" "$damage" <<'PY'
import sys
data = bytearray(open(sys.argv[1], "rb").read())
if sys.argv[3] == "byte": data[len(data) // 2] ^= 1
if sys.argv[3] == "cut": data = data[:-20]
if sys.argv[3] == "other": data = b"not columns\n"
open(sys.argv[2], "wb").write(data)
PY
  as_fresh "after_$damage" "$WORK/base.azr" "bad_$damage" 0 "columns damaged ($damage)"
  [ "$(wc -c < "$(columns "after_$damage")" | tr -d ' ')" = "$size" ] || bad "the damaged file ($damage) was not replaced"
done

OMP_NUM_THREADS=1 run one "$WORK/s_depth.azr" base
OMP_NUM_THREADS=3 run three "$WORK/s_depth.azr" base
same "$(amps one)" "$(amps three)" && [ "$(cksum < "$(columns one)")" = "$(cksum < "$(columns s_depth)")" ] && [ -s "$(amps one)" ] &&
  ok "1 and 3 threads: the same amplitudes" || bad "threads change the amplitudes or the columns"

[ "$fail" = 0 ] && echo "ec_columns: passed" || echo "ec_columns: FAILED"
exit "$fail"
