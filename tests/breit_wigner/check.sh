#!/usr/bin/env bash
#
# The Breit-Wigner calculation mode (use_mlbw=1 / --use-mlbw, use_slbw=1 / --use-slbw): ENDF's multilevel (LRF=2)
# and single-level (LRF=1) Breit-Wigner cross sections from formal levels and amplitudes (ENDF-102 Appendix D.1.1-
# D.1.2).  Models (make_models.py): n + 56Fe (I = 0) with three (l, J) groups (1/2+, 1/2-, 3/2-), a bound s-wave
# level, two levels in each l = 1 group, a fission width, competitive widths on an inelastic pair (14 keV), the phase
# at AP and P, S at eq. D.14's radius; 38 lab energies from 1 eV to 40 keV.
#
#   (a) use_mlbw=1: sigma_el, sigma_gamma, sigma_f, sigma_n' and sigma_total against verify.py (ENDF-102 D.2-D.15
#       written out in lab eV from the resonance table), 5e-8;
#   (b) use_slbw=1: the same, against the single-level form;
#   (c) use_mlbw=1 with use_shift=0: E'_r = E_r (SAMMY's MLBW), against verify.py without the shift of eq. D.9;
#   (d) the flag --use-mlbw on the project without the key writes (a)'s files; without the flag the same project is
#       the formal R-matrix, whose files differ;
#   (e) the truth with a wrong ingredient does not match (a): no E' shift, the single-level form, no competitive
#       width in Gamma, the phase at a instead of AP;
#   (f) refused: use_mlbw=1 with Brune (E_CONFIG_OPTIONS_CONTRADICT), a differential extrapolation, use_mlbw with
#       use_slbw.
#
#   ./tests/breit_wigner/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/breit_wigner.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
pass=0
fail=0
same() { "$PY" -c 'import sys; sys.exit(0 if open(sys.argv[1], "rb").read() == open(sys.argv[2], "rb").read() else 1)' "$1" "$2"; }
ok() { echo "  ok    $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }

# run NAME FILE [flags...]: extrapolate FILE (a path) in WORK/NAME
run() {
  local name=$1 file=$2
  shift 2
  mkdir -p "$WORK/$name/output" "$WORK/$name/checks"
  cp "$file" "$WORK/$name/model.azr"
  (cd "$WORK/$name" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui "$@" model.azr > run.log 2>&1)
}
# against NAME FORM CONVENTION LABEL [verify options]: the five extrapolations of WORK/NAME against verify.py
QUANTITIES="el:1:0 cap:2:0 fis:3:0 inel:4:0 tot:1:1"
against() {
  local name=$1 form=$2 conv=$3 label=$4 q line
  shift 4
  for q in $QUANTITIES; do
    IFS=: read -r kind r block <<< "$q"
    local f="$WORK/$name/output/AZUREOut_aa=1_R=$r.extrap"
    line=""
    if [ -s "$f" ] && line="$("$PY" "$HERE/verify.py" "$f" "$kind" "$form" "$conv" 5e-8 --block "$block" "$@")"; then
      ok "$label $line"
    else
      bad "$label ${line:-no output}; $(grep -m1 ERROR "$WORK/$name/run.log")"
    fi
  done
}

run mlbw "$HERE/models/mlbw.azr"
run slbw "$HERE/models/slbw.azr"
run shift0 "$HERE/models/mlbw_shift0.azr"
run flag "$HERE/models/formal.azr" --use-mlbw
run formal "$HERE/models/formal.azr"

echo "(a) use_mlbw=1"
against mlbw mlbw shift1 "(a)"
echo "(b) use_slbw=1"
against slbw slbw shift1 "(b)"
echo "(c) use_mlbw=1, use_shift=0"
against shift0 mlbw shift0 "(c)"

echo "(d) the flag"
if [ -s "$WORK/flag/output/AZUREOut_aa=1_R=1.extrap" ] &&
   same "$WORK/flag/output/AZUREOut_aa=1_R=1.extrap" "$WORK/mlbw/output/AZUREOut_aa=1_R=1.extrap" &&
   same "$WORK/flag/output/AZUREOut_aa=1_R=2.extrap" "$WORK/mlbw/output/AZUREOut_aa=1_R=2.extrap"; then
  ok "(d) --use-mlbw = use_mlbw=1: elastic, total and capture files identical"
else
  bad "(d) --use-mlbw differs from use_mlbw=1: $(grep -m1 ERROR "$WORK/flag/run.log")"
fi
if [ -s "$WORK/formal/output/AZUREOut_aa=1_R=1.extrap" ] &&
   ! same "$WORK/formal/output/AZUREOut_aa=1_R=1.extrap" "$WORK/mlbw/output/AZUREOut_aa=1_R=1.extrap"; then
  ok "(d) without the key or the flag the project is the formal R-matrix: its files differ"
else
  bad "(d) the project without the key gave the Breit-Wigner files (or nothing)"
fi

echo "(e) mutations of the truth"
for m in noshift:el:1:0 slbw:el:1:0 gx:cap:2:0 phase:tot:1:1; do
  IFS=: read -r mut kind r block <<< "$m"
  f="$WORK/mlbw/output/AZUREOut_aa=1_R=$r.extrap"
  if [ -s "$f" ] && ! line="$("$PY" "$HERE/verify.py" "$f" "$kind" mlbw shift1 5e-8 --block "$block" --mutate "$mut")"; then
    ok "(e) $line: fails, as it must"
  else
    bad "(e) the truth with mutation $mut matches the engine: the check cannot tell"
  fi
done

echo "(f) refusals"
# written here, not committed: a project refused when it is read cannot sit in tests/ (physics_pathway_table loads
# every .azr there)
grep -v '^use_brune=0' "$HERE/models/mlbw.azr" > "$WORK/brune.azr"
run brune "$WORK/brune.azr"
if [ $? -ne 0 ] && grep -q "E_CONFIG_OPTIONS_CONTRADICT" "$WORK/brune/run.log" && grep -q "use_mlbw" "$WORK/brune/run.log" &&
   [ ! -s "$WORK/brune/output/AZUREOut_aa=1_R=1.extrap" ]; then
  ok "(f) use_mlbw=1 with Brune refused: $(grep -m1 "use_mlbw" "$WORK/brune/run.log" | cut -c1-120)"
else
  bad "(f) use_mlbw=1 with Brune not refused: $(grep -m2 -E "ERROR|WARN" "$WORK/brune/run.log")"
fi
TO_DIFF='import sys; t = open(sys.argv[1]).read(); sys.stdout.write(t.replace("    quantity sigma_total\n    unit b\n", "    quantity dsigma_domega\n    angles list 90 deg cm\n    unit b/sr\n"))'
"$PY" -c "$TO_DIFF" "$HERE/models/mlbw.azr" > "$WORK/diff.azr"
run diff "$WORK/diff.azr"
if [ $? -ne 0 ] && grep -q "is a differential cross section" "$WORK/diff/run.log"; then
  ok "(f) a differential extrapolation refused: $(grep -m1 "differential" "$WORK/diff/run.log" | cut -c1-120)"
else
  bad "(f) a differential extrapolation was not refused: $(grep -m2 -E "ERROR|WARN" "$WORK/diff/run.log")"
fi
run both "$HERE/models/mlbw.azr" --use-slbw
if [ $? -ne 0 ] && grep -q "use_slbw" "$WORK/both/run.log" && [ ! -s "$WORK/both/output/AZUREOut_aa=1_R=1.extrap" ]; then
  ok "(f) use_mlbw=1 with --use-slbw refused"
else
  bad "(f) use_mlbw=1 with --use-slbw not refused: $(grep -m2 -E "ERROR|WARN" "$WORK/both/run.log")"
fi

echo "breit_wigner: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
