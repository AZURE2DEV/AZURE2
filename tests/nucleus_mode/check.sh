#!/usr/bin/env bash
#
# The calculation mode of a compound nucleus (nucleus_mode records: use_rmc, use_shift, use_mlbw, use_slbw for one
# nucleus of a project; what a record does not state, and the level basis, are <config>'s).  Models (make_models.py):
# 59Ni from n + 58Ni (pair keys 1, 2) and 61Ni from n + 60Ni (pair keys 3, 4) in one project, a target `natural` with
# 58Ni 0.7 and 60Ni 0.3, 57 lab energies from 5 to 200 keV.
#
#   (a) a_mixed: <config> use_rmc=1 and a record of 61Ni with use_rmc 0, use_mlbw 1 (Reich-Moore with multilevel
#       Breit-Wigner).  The elastic, capture and total cross section of each nucleus against the one-nucleus project
#       with that mode in <config> (a_59Ni, a_61Ni), and the three sums on the natural target against
#       0.7 sigma(58Ni) + 0.3 sigma(60Ni) of those two projects: 1e-9, the digits of the output files (the session
#       values agree to 1e-12: tests/pyazr/nucleus_mode_test.py);
#   (b) b_mixed: no mode option in <config> (the formal R-matrix) and a record of 61Ni with use_shift 0: the same
#       against b_59Ni and b_61Ni (use_shift=0);
#   (c) c_mixed: <config> use_rmc=1, use_shift=0 and a record of 59Ni with use_shift 1: against a_59Ni and c_61Ni;
#   (d) the record acts, and on its nucleus only: each mixed project without its <nucleusModes> gives other files for
#       the record's nucleus and the same elastic and capture cross sections for the other one;
#   (e) repeated.azr (a record of 61Ni that states the four options with <config>'s values) writes the files of
#       plain.azr (no record), byte for byte;
#   (f) refused: a nucleus no pair forms (E_NUCLEUS_MODE_NUCLEUS); two records of one nucleus (E_NUCLEUS_MODE_TWICE);
#       a record whose mode contradicts itself or the project (use_mlbw 1 under use_rmc=1; use_shift 0 with the Brune
#       basis: E_NUCLEUS_MODE_OPTIONS); a differential cross section of the Breit-Wigner nucleus (of the Reich-Moore
#       nucleus it is computed); a boundary_condition record on a channel of the nucleus with use_shift 0 (on the
#       other nucleus it is read, and only that nucleus's cross sections move); a datum of <modelData> in a project
#       whose nuclei have different modes (with a record that changes nothing it is not refused for that).
#
#   ./tests/nucleus_mode/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/nucleus_mode.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
pass=0
fail=0
same() { "$PY" -I -c 'import sys; sys.exit(0 if open(sys.argv[1], "rb").read() == open(sys.argv[2], "rb").read() else 1)' "$1" "$2"; }
ok() { echo "  ok    $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }

# run NAME: extrapolate WORK/NAME/NAME.azr (copied from models/ unless it is there already)
run() {
  local m=$1
  mkdir -p "$WORK/$m/output" "$WORK/$m/checks"
  [ -f "$WORK/$m/$m.azr" ] || cp "$HERE/models/$m.azr" "$WORK/$m/$m.azr"
  (cd "$WORK/$m" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui "$m.azr" > run.log 2>&1)
}
# edit NAME SOURCE PYTHON-EXPRESSION-ON-s: WORK/NAME/NAME.azr = the model SOURCE with its text s changed (it must change)
edit() {
  mkdir -p "$WORK/$1"
  "$PY" -I -c "import sys; t = open(sys.argv[1]).read(); s = t; s = $3; sys.exit('the edit changed nothing') if s == t else open(sys.argv[2], 'w').write(s)" \
    "$HERE/models/$2.azr" "$WORK/$1/$1.azr" || bad "the edit of $2 for $1 failed"
}
# out NAME ENTRANCE-KEY EXIT-KEY: the output file of those pairs
out() { echo "$WORK/$1/output/AZUREOut_aa=$2_R=$3.extrap"; }
# agree LABEL TOL FILE:BLOCK WEIGHT:FILE:BLOCK...
agree() {
  local label=$1 line
  shift
  if line="$("$PY" -I "$HERE/verify.py" "$@")"; then ok "$label: $line"; else bad "$label: ${line:-no output}"; fi
}

for m in a_mixed a_59Ni a_61Ni b_mixed b_59Ni b_61Ni c_mixed c_61Ni plain repeated; do
  run "$m" || bad "$m did not run: $(grep -m1 ERROR "$WORK/$m/run.log" | cut -c1-200)"
done

# The blocks of a mixed project's files, in the order of <extrapolations> (el1 cap1 tot1 el2 cap2 tot2 s_el s_cap
# s_tot): aa=1_R=1 el1, tot1, s_el, s_tot; aa=1_R=2 cap1, s_cap; aa=3_R=3 el2, tot2; aa=3_R=4 cap2.  A one-nucleus
# project: el, tot in the file of its neutron pair, cap in its capture file.
# against LABEL MIXED ALONE-59Ni ALONE-61Ni
against() {
  local label=$1 mx=$2 n1=$3 n2=$4
  agree "$label $mx: 58Ni elastic = $n1" 1e-9 "$(out "$mx" 1 1):0" "1:$(out "$n1" 1 1):0"
  agree "$label $mx: 58Ni capture = $n1" 1e-9 "$(out "$mx" 1 2):0" "1:$(out "$n1" 1 2):0"
  agree "$label $mx: 58Ni total = $n1" 1e-9 "$(out "$mx" 1 1):1" "1:$(out "$n1" 1 1):1"
  agree "$label $mx: 60Ni elastic = $n2" 1e-9 "$(out "$mx" 3 3):0" "1:$(out "$n2" 3 3):0"
  agree "$label $mx: 60Ni capture = $n2" 1e-9 "$(out "$mx" 3 4):0" "1:$(out "$n2" 3 4):0"
  agree "$label $mx: 60Ni total = $n2" 1e-9 "$(out "$mx" 3 3):1" "1:$(out "$n2" 3 3):1"
  agree "$label $mx: natural elastic = 0.7 $n1 + 0.3 $n2" 1e-9 "$(out "$mx" 1 1):2" "0.7:$(out "$n1" 1 1):0" "0.3:$(out "$n2" 3 3):0"
  agree "$label $mx: natural capture = 0.7 $n1 + 0.3 $n2" 1e-9 "$(out "$mx" 1 2):1" "0.7:$(out "$n1" 1 2):0" "0.3:$(out "$n2" 3 4):0"
  agree "$label $mx: natural total = 0.7 $n1 + 0.3 $n2" 1e-9 "$(out "$mx" 1 1):3" "0.7:$(out "$n1" 1 1):1" "0.3:$(out "$n2" 3 3):1"
  # the sum with the abundances exchanged is not it: the comparison can tell
  if ! line="$("$PY" -I "$HERE/verify.py" 1e-3 "$(out "$mx" 1 1):3" "0.3:$(out "$n1" 1 1):1" "0.7:$(out "$n2" 3 3):1")"; then
    ok "$label $mx: natural total is not 0.3 $n1 + 0.7 $n2: $line"
  else
    bad "$label $mx: natural total matches the sum with exchanged abundances: the check cannot tell"
  fi
}
echo "(a) Reich-Moore 59Ni with multilevel Breit-Wigner 61Ni"
against "(a)" a_mixed a_59Ni a_61Ni
echo "(b) the formal R-matrix: 59Ni with the shift function, 61Ni with use_shift 0"
against "(b)" b_mixed b_59Ni b_61Ni
echo "(c) Reich-Moore: 59Ni with use_shift 1, 61Ni with use_shift=0"
against "(c)" c_mixed a_59Ni c_61Ni

echo "(d) without the record"
# norecord MIXED RECORD-ENTRANCE-KEY OTHER-ENTRANCE-KEY
norecord() {
  local mx=$1 n="${1}_norecord" k=$2 o=$3
  edit "$n" "$mx" "s.split('<nucleusModes>')[0] + s.split('</nucleusModes>\n')[1]"
  run "$n" || { bad "(d) $n did not run: $(grep -m1 ERROR "$WORK/$n/run.log" | cut -c1-200)"; return; }
  if [ -s "$(out "$n" "$k" "$k")" ] && ! same "$(out "$n" "$k" "$k")" "$(out "$mx" "$k" "$k")" &&
     ! same "$(out "$n" "$k" $((k + 1)))" "$(out "$mx" "$k" $((k + 1)))"; then
    ok "(d) $mx without its record: the files of the record's nucleus (pair $k) differ"
  else
    bad "(d) $mx without its record gives the same files for pair $k: the record does nothing"
  fi
  # (the other nucleus's files hold the sums too: its own blocks are the first of each)
  agree "(d) $mx without its record: the elastic cross section of the other nucleus (pair $o) is the same" 0 \
    "$(out "$n" "$o" "$o"):0" "1:$(out "$mx" "$o" "$o"):0"
  agree "(d) $mx without its record: the capture cross section of the other nucleus (pair $o) is the same" 0 \
    "$(out "$n" "$o" $((o + 1))):0" "1:$(out "$mx" "$o" $((o + 1))):0"
}
norecord a_mixed 3 1
norecord b_mixed 3 1
norecord c_mixed 1 3

echo "(e) a record that repeats <config>"
n=0
files=0
for f in "$WORK"/plain/output/AZUREOut_*.extrap; do
  files=$((files + 1))
  [ -s "$f" ] && same "$f" "$WORK/repeated/output/$(basename "$f")" && n=$((n + 1))
done
# four files of the pairs and three of the sums' terms (AZUREOut_sample_seg=<n>.extrap)
if [ "$n" -eq 7 ] && [ "$files" -eq 7 ]; then ok "(e) repeated.azr writes plain.azr's seven output files, byte for byte"
else bad "(e) repeated.azr and plain.azr: $n of $files output files identical (7 expected)"; fi

echo "(f) refusals"
# refused NAME PATTERN: the run of WORK/NAME fails with PATTERN in its log and writes no output
refused() {
  if ! run "$1" && grep -q "$2" "$WORK/$1/run.log" && [ -z "$(ls "$WORK/$1/output" | grep AZUREOut)" ]; then
    ok "(f) $1: $(grep -m1 "$2" "$WORK/$1/run.log" | cut -c1-150)"
  else
    bad "(f) $1 not refused with \"$2\": $(grep -m2 -E "ERROR|WARN" "$WORK/$1/run.log" | cut -c1-240)"
  fi
}
edit no_nucleus a_mixed "s.replace('nucleus 61Ni', 'nucleus 62Ni')"
refused no_nucleus "E_NUCLEUS_MODE_NUCLEUS"
edit twice a_mixed "s.replace('</nucleusModes>', 'nucleus_mode again\n    nucleus 61Ni\n    use_shift 0\n</nucleusModes>')"
refused twice "E_NUCLEUS_MODE_TWICE"
edit mlbw_rmc a_mixed "s.replace('    use_rmc 0\n', '')"
refused mlbw_rmc "E_NUCLEUS_MODE_OPTIONS"
grep -q "use_mlbw=1 (nucleus_mode mode_61Ni)" "$WORK/mlbw_rmc/run.log" && grep -q "use_rmc=1 (<config>)" "$WORK/mlbw_rmc/run.log" ||
  bad "(f) mlbw_rmc: the message does not name use_mlbw=1 of the record and use_rmc=1 of <config>"
edit shift0_brune b_mixed "s.replace('use_brune=0\n', '')"
refused shift0_brune "E_NUCLEUS_MODE_OPTIONS"
# differential NAME EXTRAPOLATION REACTION: a_mixed with that elastic extrapolation as dsigma/dOmega at 90 deg
differential() {
  edit "$1" a_mixed "s.replace('extrapolation $2\n    reaction $3\n    quantity sigma\n    unit b\n', 'extrapolation $2\n    reaction $3\n    quantity dsigma_domega\n    angles list 90 deg cm\n    unit b/sr\n')"
}
differential diff_bw el2 "60Ni(n,n)60Ni"
refused diff_bw "is a differential cross section"
differential diff_rm el1 "58Ni(n,n)58Ni"
if run diff_rm && [ -s "$(out diff_rm 3 3)" ] && same "$(out diff_rm 3 4)" "$(out a_mixed 3 4)"; then
  ok "(f) a differential cross section of the Reich-Moore nucleus of a_mixed is computed (61Ni's capture file unchanged)"
else
  bad "(f) diff_rm: $(grep -m2 -E "ERROR|WARN" "$WORK/diff_rm/run.log" | cut -c1-240)"
fi
BOUNDARY="'</levels>\n<boundaryConditions>\nboundary_condition b1\n    pair PAIR\n    l 1\n    value -1\n</boundaryConditions>\n'"
edit bnd_shift0 b_mixed "s.replace('</levels>\n', $BOUNDARY.replace('PAIR', 'n+60Ni'), 1)"
refused bnd_shift0 "use_shift=0 sets S_c - B_c = 0"
grep -q "nucleus Z=28 A=61" "$WORK/bnd_shift0/run.log" || bad "(f) bnd_shift0: the message does not name the nucleus"
edit bnd_shift1 b_mixed "s.replace('</levels>\n', $BOUNDARY.replace('PAIR', 'n+58Ni'), 1)"
if run bnd_shift1 && [ -s "$(out bnd_shift1 1 1)" ] && ! same "$(out bnd_shift1 1 1)" "$(out b_mixed 1 1)" &&
   same "$(out bnd_shift1 3 3)" "$(out b_mixed 3 3)" && same "$(out bnd_shift1 3 4)" "$(out b_mixed 3 4)"; then
  ok "(f) the same record on 58Ni's pair (use_shift 1) is read: 59Ni's files move, 61Ni's do not"
else
  bad "(f) bnd_shift1: $(grep -m2 -E "ERROR|WARN" "$WORK/bnd_shift1/run.log" | cut -c1-240)"
fi
DATUM="'</levels>\n<modelData>\ndatum a0\n    quantity scattering_length\n    pair n+58Ni\n    s 1/2\n    value 5.0 fm\n    error 0.5 fm\n</modelData>\n'"
edit datum_mixed b_mixed "s.replace('</levels>\n', $DATUM, 1)"
refused datum_mixed "is not implemented in a project whose compound nuclei have different calculation modes"
edit datum_same repeated "s.replace('use_rmc=1\n', '').replace('    use_rmc 1\n', '    use_rmc 0\n').replace('</levels>\n', $DATUM, 1)"
run datum_same
if ! grep -q "different calculation modes" "$WORK/datum_same/run.log" && [ -s "$(out datum_same 1 1)" ]; then
  ok "(f) the datum with a record that changes no mode is not refused"
else
  bad "(f) datum_same: $(grep -m2 -E "ERROR|WARN" "$WORK/datum_same/run.log" | cut -c1-240)"
fi

echo "nucleus_mode: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
