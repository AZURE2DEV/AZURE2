#!/usr/bin/env bash
#
# boundary_condition records (<boundaryConditions>): a fixed boundary value B_c of the formal level matrix,
# L_c = S_c(E) - B_c + i P_c, for the channels a record names, in place of B_c = S_c at the group's lowest level.
# Models (make_models.py): n + 58Ni, formal basis, levels at 30 to 120 keV in l = 0, 1 and 2.
#
#   (a) fixed B (l = 1: -1; l = 1, J = 3/2: -0.5; l = 2: -2) against verify.py (the one-channel formal R-matrix written
#       out; one level: denominator E_l - E - gamma^2 (S - B) - i (gamma^2 P + Gamma_g/2)), Reich-Moore and without an
#       eliminated width, 5e-8 (measured 4e-9 to 1.1e-8: the 11 printed digits of E_cm, 1e-6 eV, on the slope of
#       the 50 eV wide l = 2 level); the same output does NOT match the truth with B = S(lowest level), with S - B = 0, or
#       with B = -l for J = 3/2 (the record with J is the one used): the check can tell;
#   (b) the default is unchanged: the same levels without records against the truth with B = S(lowest level), 5e-8,
#       and that output does not match the fixed-B truth;
#   (c) limit: a group of l = 0 neutron levels (one bound) with B = 0 fixed is use_shift=0 (S_0 = 0 above threshold),
#       1e-12, while the default (B = -kappa a) differs;
#   (d) refused: use_brune=1, transform=1, use_shift=0, a record on the photon pair, two records for one selection,
#       the Breit-Wigner mode (tests/breit_wigner's mlbw with a record), external capture (tests/13N in the formal
#       basis with a record).
#
#   ./tests/fixed_boundary/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/fixed_boundary.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
pass=0
fail=0
ok() { echo "  ok    $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }

# run NAME: extrapolate WORK/NAME/NAME.azr (copied from models/ unless it is there already)
run() {
  local m=$1
  mkdir -p "$WORK/$m/output" "$WORK/$m/checks"
  [ -f "$WORK/$m/$m.azr" ] || cp "$HERE/models/$m.azr" "$WORK/$m/$m.azr"
  (cd "$WORK/$m" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui "$m.azr" > run.log 2>&1)
}
out() { echo "$WORK/$1/output/AZUREOut_aa=1_R=$2.extrap"; }
# matches LABEL MODEL R KIND CONVENTION TOL: the output of MODEL against verify.py
matches() {
  local line
  if [ -s "$(out "$2" "$3")" ] && line="$("$PY" "$HERE/verify.py" "$HERE/models/$2.azr" "$(out "$2" "$3")" "$4" "$5" "$6")"; then
    ok "$1 $2: $line"
  else
    bad "$1 $2: ${line:-no output; $(grep -m1 ERROR "$WORK/$2/run.log")}"
  fi
}
# differs LABEL MODEL R KIND CONVENTION: the output of MODEL must NOT match that truth to 1e-3
differs() {
  local line
  if [ -s "$(out "$2" "$3")" ] && ! line="$("$PY" "$HERE/verify.py" "$HERE/models/$2.azr" "$(out "$2" "$3")" "$4" "$5" 1e-3)"; then
    ok "$1 $2 is not the truth with B $5: $line"
  else
    bad "$1 $2 matches the truth with B $5 to 1e-3: the check cannot tell (${line:-no output})"
  fi
}

for m in rm_fixed rm_default el_fixed s_fixed s_shift0 s_default; do
  run "$m" || { bad "$m did not run: $(grep -m1 ERROR "$WORK/$m/run.log")"; }
done

echo "(a) fixed boundary values"
matches "(a)" rm_fixed 1 el fixed 5e-8
matches "(a)" rm_fixed 2 cap fixed 5e-8
matches "(a)" el_fixed 1 el fixed 5e-8
for conv in lowest noshift minus-l; do
  differs "(a)" rm_fixed 1 el "$conv"
  differs "(a)" rm_fixed 2 cap "$conv"
  differs "(a)" el_fixed 1 el "$conv"
done
echo "(b) the default"
matches "(b)" rm_default 1 el lowest 5e-8
matches "(b)" rm_default 2 cap lowest 5e-8
differs "(b)" rm_default 2 cap minus-l
echo "(c) l = 0 neutrons: B = 0 is use_shift=0"
for k in 1 2; do
  if line="$("$PY" "$HERE/verify.py" --same "$(out s_fixed $k)" "$(out s_shift0 $k)" 1e-12)"; then ok "(c) s_fixed = s_shift0, R=$k: $line"
  else bad "(c) s_fixed against s_shift0, R=$k: $line"; fi
  if ! line="$("$PY" "$HERE/verify.py" --same "$(out s_default $k)" "$(out s_shift0 $k)" 1e-3)"; then ok "(c) s_default differs, R=$k: $line"
  else bad "(c) s_default = s_shift0, R=$k: the bound level does not tell the conventions apart ($line)"; fi
done
matches "(c)" s_fixed 2 cap noshift 5e-8

echo "(d) refusals"
# edit NAME PYTHON-EXPRESSION-ON-s: the project of rm_fixed with its text s changed
edit() {
  mkdir -p "$WORK/$1"
  "$PY" -I -c "import sys; s = open(sys.argv[1]).read(); s = $2; open(sys.argv[2], 'w').write(s)" \
    "$HERE/models/rm_fixed.azr" "$WORK/$1/$1.azr"
}
refused() {
  if ! run "$1" && grep -q "$2" "$WORK/$1/run.log" && [ ! -s "$(out "$1" 1)" ]; then
    ok "(d) $1: $(grep -m1 "$2" "$WORK/$1/run.log" | cut -c1-140)"
  else
    bad "(d) $1 not refused with \"$2\": $(grep -m2 -E "ERROR|WARN" "$WORK/$1/run.log" | cut -c1-200)"
  fi
}
edit brune "s.replace('use_rmc=1\nuse_brune=0\n', '')"
refused brune "the Brune (and Park) level matrix has no boundary value"
edit transform "s.replace('transform=0\n', 'transform=1\n')"
refused transform "observed input (transform=1) is not implemented with a fixed boundary value"
edit shift0 "s.replace('transform=0\n', 'transform=0\nuse_shift=0\n')"
refused shift0 "use_shift=0 sets S_c - B_c = 0"
edit photon "s.replace('pair n+58Ni\n    l 0\n', 'pair g+59Ni\n    l 0\n')"
refused photon "E_BOUNDARY_CONDITION_PAIR_KIND"
edit twice "s.replace('    l 2\n    value -2', '    l 1\n    value -2')"
refused twice "E_BOUNDARY_CONDITION_TWICE"
# the Breit-Wigner mode and external capture: other suites' models with a record added
other() {   # other NAME SOURCE.azr MODE PATTERN PYTHON-EXPRESSION-ON-s
  mkdir -p "$WORK/$1/output" "$WORK/$1/checks"
  "$PY" -I -c "import sys; s = open(sys.argv[1]).read(); s = $5; open(sys.argv[2], 'w').write(s)" "$2" "$WORK/$1/$1.azr"
  (cd "$WORK/$1" && run_limited 300 "$AZURE2_BIN" "$3" --no-gui "$1.azr" > run.log 2>&1)
  if grep -q "$4" "$WORK/$1/run.log" && [ -z "$(ls "$WORK/$1/output" | grep AZUREOut)" ]; then
    ok "(d) $1: $(grep -m1 "$4" "$WORK/$1/run.log" | cut -c1-140)"
  else
    bad "(d) $1 not refused with \"$4\": $(grep -m2 -E "ERROR|WARN" "$WORK/$1/run.log" | cut -c1-200)"
  fi
}
RECORD="'</levels>\n<boundaryConditions>\nboundary_condition b0\n    pair PAIR\n    l 0\n    value 0\n</boundaryConditions>\n'"
other breit_wigner "$HERE/../breit_wigner/models/mlbw.azr" extrapolate "the Breit-Wigner formulas (use_mlbw, use_slbw) have no boundary value" \
  "s.replace('</levels>\n', $RECORD.replace('PAIR', 'n+' + s.split('reaction ')[1].split('(')[0]), 1)"
mkdir -p "$WORK/capture" && cp -r "$HERE/../13N/data" "$WORK/capture/data"
other capture "$HERE/../13N/13N.azr" calculate "a fixed boundary value is not implemented with external capture" \
  "s.replace('</config>', 'use_brune=0\n</config>', 1).replace('</levels>\n', $RECORD.replace('PAIR', 'p+12C'), 1)"

echo "fixed_boundary: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
