#!/usr/bin/env bash
#
# use_shift=0 (--no-shift): S_c - B_c = 0 at every energy, the convention of SAMMY and of ENDF Reich-Moore files, so
# L_c = i P_c in the formal level matrix and Gamma = 2 P gamma^2 in the transformations.  Models (make_models.py):
# n + 238U in formal Reich-Moore with a bound s-wave level (-413.3 eV), two s-wave resonances and a p-wave level, so
# that the default boundary conditions (B = -kappa a for 1/2+, S_1(15 eV) for 1/2-) and S - B = 0 differ (up to 65 %).
#
#   (a) use_shift=0: sigma_el and sigma_cap against verify.py (the one-channel formal R-matrix with eliminated capture,
#       written out) with S - B = 0, 5e-8 (the printed digits of E_cm on a 25 meV wide resonance);
#   (b) the default is unchanged: the same amplitudes without the key against verify.py with B = S(lowest level), 5e-8;
#   (c) observed input (transform=1) with use_shift=0: E_lambda = E_r and gamma^2 = Gamma_n/(2P), against verify.py, 5e-8;
#   (d) the flag --no-shift on the model of (b) gives (a);
#   (e) refused: use_shift=0 with use_brune=1 (E_CONFIG_OPTIONS_CONTRADICT).
#
#   ./tests/no_shift/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/no_shift.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
pass=0
fail=0
ok() { echo "  ok    $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }

# run NAME MODEL [flags...]: extrapolate MODEL in WORK/NAME
run() {
  local name=$1 m=$2
  shift 2
  mkdir -p "$WORK/$name/output" "$WORK/$name/checks"
  cp "$HERE/models/$m.azr" "$WORK/$name/"
  (cd "$WORK/$name" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui "$@" "$m.azr" > run.log 2>&1) || true
}
# against NAME MODEL CONVENTION FORM LABEL: both extrapolations of WORK/NAME against verify.py
against() {
  local line k r
  for k in el:1 cap:2; do
    r="$WORK/$1/output/AZUREOut_aa=1_R=${k#*:}.extrap"
    line=""
    if [ -s "$r" ] && line="$("$PY" "$HERE/verify.py" "$HERE/models/$2.azr" "$r" "${k%:*}" "$3" "$4" 5e-8)"; then
      ok "$5: $line"
    else
      bad "$5: ${line:-no output}; $(grep -m1 ERROR "$WORK/$1/run.log")"
    fi
  done
}

run f0 f_shift0
run f1 f_shift1
run t0 t_shift0
run flag f_shift1 --no-shift
# (e) is written here, not committed: a project refused when its <config> is read cannot sit in tests/
# (physics_pathway_table loads every .azr there).  f_shift0 without use_rmc=1 and use_brune=0: Brune, the default.
mkdir -p "$WORK/brune/output" "$WORK/brune/checks"
grep -v -e '^use_rmc=1$' -e '^use_brune=0$' "$HERE/models/f_shift0.azr" > "$WORK/brune/brune.azr"
(cd "$WORK/brune" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui brune.azr > run.log 2>&1) || true

echo "(a) use_shift=0"
against f0 f_shift0 shift0 formal "(a)"
echo "(b) the default"
against f1 f_shift1 shift1 formal "(b)"
echo "(c) observed input, use_shift=0"
against t0 t_shift0 shift0 observed "(c)"
echo "(d) --no-shift"
against flag f_shift1 shift0 formal "(d)"
echo "(e) refused with Brune"
if grep -q "E_CONFIG_OPTIONS_CONTRADICT" "$WORK/brune/run.log" && grep -q "use_shift" "$WORK/brune/run.log" &&
   [ ! -s "$WORK/brune/output/AZUREOut_aa=1_R=1.extrap" ]; then
  ok "(e) $(grep -m1 "use_shift" "$WORK/brune/run.log" | cut -c1-150)"
else
  bad "(e) no refusal: $(grep -m2 -E "ERROR|WARN" "$WORK/brune/run.log")"
fi

echo "no_shift: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
