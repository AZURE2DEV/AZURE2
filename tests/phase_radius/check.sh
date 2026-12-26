#!/usr/bin/env bash
#
# phase_radius of channel_radius: the hard-sphere phase of a channel at a radius of its own (ENDF's APE != APT,
# SAMMY's effective radius), the penetrability, shift and boundary condition at the channel radius.  Models
# (models/, n + 238U formal Reich-Moore with the levels of tests/no_shift, includeAllJPi=1 maxOrbitalMomentum=1, so a
# 3/2- group scatters with no level): l = 0 at radius 9.42848 fm with phase_radius 8.0 fm, l = 1 at 7.0 fm with
# phase_radius 10.0 fm; 27 energies from 1 eV to 100 keV.
#
#   (a) use_shift=0: sigma_el and sigma_cap against verify.py (the one-channel formal R-matrix, P and S at the radius,
#       phi at the phase radius), 5e-8;
#   (b) use_shift=1 (B = S at the group's lowest level, at the radius): the same, 5e-8;
#   (c) phase_radius equal to radius gives files identical to no phase_radius;
#   (d) capture does not depend on the phase radius (|U| does not): identical with and without it, while the
#       elastic moves (by more than 1e-3 somewhere);
#   (e) the truth is sensitive: verify.py with the phase at the radius fails on the output of (a).
# Fails on builds before phase_radius (2026-12-19): the record's field is unknown and the project is refused.
#
#   ./tests/phase_radius/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/phase_radius.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
pass=0
fail=0
ok() { echo "  ok    $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }

# run MODEL: extrapolate models/MODEL.azr in WORK/MODEL; 0 when both output files exist
run() {
  local m=$1
  mkdir -p "$WORK/$m/output" "$WORK/$m/checks"
  cp "$HERE/models/$m.azr" "$WORK/$m/"
  (cd "$WORK/$m" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui "$m.azr" > run.log 2>&1)
  local rc=$?
  [ $rc -eq 0 ] && [ -s "$WORK/$m/output/AZUREOut_aa=1_R=1.extrap" ] && [ -s "$WORK/$m/output/AZUREOut_aa=1_R=2.extrap" ]
}
el() { echo "$WORK/$1/output/AZUREOut_aa=1_R=1.extrap"; }
cap() { echo "$WORK/$1/output/AZUREOut_aa=1_R=2.extrap"; }

echo "=== phase_radius: n + 238U, hard-sphere phase at a radius of its own"
for m in two_shift0 two_shift1 same_shift0 none_shift0 table_shift0 flat_table_shift0; do
  if run "$m"; then ok "$m ran"; else bad "$m did not run"; tail -3 "$WORK/$m/run.log"; fi
done

for conv in shift0 shift1; do
  m=two_$conv
  [ -s "$(el "$m")" ] || continue
  for kind in el cap; do
    f=$(el "$m"); [ "$kind" = cap ] && f=$(cap "$m")
    if line=$("$PY" "$HERE/verify.py" "$HERE/models/$m.azr" "$f" "$kind" "$conv" 5e-8); then ok "($([ $conv = shift0 ] && echo a || echo b)) $line"
    else bad "($([ $conv = shift0 ] && echo a || echo b)) $line"; fi
  done
done

if [ -s "$(el same_shift0)" ] && [ -s "$(el none_shift0)" ] && cmp -s "$(el same_shift0)" "$(el none_shift0)" &&
  cmp -s "$(cap same_shift0)" "$(cap none_shift0)"; then ok "(c) phase_radius = radius: files identical to no phase_radius"
else bad "(c) phase_radius = radius changed the result"; fi

moved=$(awk 'FNR == 1 { f++ } NF >= 4 { if (f == 1) a[FNR] = $4; else if (FNR in a && a[FNR] > 0) { d = $4 / a[FNR] - 1; if (d < 0) d = -d; if (d > m) m = d } }
             END { printf "%.3e\n", m + 0 }' "$(el none_shift0)" "$(el two_shift0)" 2>/dev/null)
if [ -s "$(cap two_shift0)" ] && cmp -s "$(cap two_shift0)" "$(cap none_shift0)" &&
  awk -v v="$moved" 'BEGIN { exit !(v ~ /^ *[0-9]/ && v + 0 > 1e-3) }'; then
  ok "(d) capture identical with and without phase_radius; the elastic moves (max $moved)"
else bad "(d) capture changed with phase_radius, or the elastic did not move (max $moved)"; fi

if [ -s "$(el two_shift0)" ] && ! "$PY" "$HERE/verify.py" "$HERE/models/none_shift0.azr" "$(el two_shift0)" el shift0 5e-8 > /dev/null; then
  ok "(e) the truth with the phase at the radius does not match: the check can fail"
else bad "(e) the truth without phase radii matches the output of (a): the check cannot tell"; fi

# phase_radius_table: the l = 0 phase radius against the channel energy (8 fm at 1 eV, 9 at 10 eV, 7.5 at 1 keV, 10.5
# at 50 keV; the grid has points below, between and above the table's)
if [ -s "$(el table_shift0)" ]; then
  for kind in el cap; do
    f=$(el table_shift0); [ "$kind" = cap ] && f=$(cap table_shift0)
    if line=$("$PY" "$HERE/verify.py" "$HERE/models/table_shift0.azr" "$f" "$kind" shift0 5e-8); then ok "(f) table: $line"
    else bad "(f) table: $line"; fi
  done
  if ! "$PY" "$HERE/verify.py" "$HERE/models/two_shift0.azr" "$(el table_shift0)" el shift0 5e-8 > /dev/null; then
    ok "(f) the truth with the constant phase radius does not match the table's output"
  else bad "(f) the table's output matches the constant phase radius: the table is not used"; fi
else bad "(f) table_shift0 has no output"; fi
if [ -s "$(el flat_table_shift0)" ] && cmp -s "$(el flat_table_shift0)" "$(el two_shift0)" &&
  cmp -s "$(cap flat_table_shift0)" "$(cap two_shift0)"; then
  ok "(g) a table of one radius: files identical to the constant phase_radius"
else bad "(g) a table of one radius differs from the constant phase_radius"; fi

echo "phase_radius: passed $pass, failed $fail"
[ $fail -eq 0 ]
