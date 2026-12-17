#!/usr/bin/env bash
#
# The total cross section of a neutral entrance pair by the optical theorem with the Reich-Moore (R-matrix-for-capture)
# formalism, and the transmission and the self-shielded capture yield built on it.  With --use-rmc the photon channels
# enter the level matrix as i gamma_g^2, so U is sub-unitary over the particle channels and 2 Re T_cc counts the
# eliminated capture: sigma_tot = (2 pi/k^2) g (1 - Re U) is elastic + capture, as in SAMMY.  Models (make_models.py):
# n + 238U, two s-wave 1/2+ levels (the 6.674 and 20.871 eV resonances), formal Reich-Moore (use_rmc=1, use_brune=0,
# transform=0), one extrapolation each, 35 energies from 1 to 30 eV, a sample 2e-4 atoms/b thick.
#
#   (a) sigma_el, sigma_cap and sigma_tot against verify.py (the Reich-Moore R-function written out; s wave, so
#       S = B = 0), 2e-8 (the 11 digits of the printed E_cm on a 25 meV resonance);
#   (b) sigma_tot = sigma_el + sigma_cap of the engine's own runs, 1e-9;
#   (c) the transmission exp(-n sigma_tot) and the yield (sigma_cap/sigma_tot)(1 - exp(-n sigma_tot)) on the sample
#       against verify.py, 2e-8.
#
#   ./tests/rmc_total/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/rmc_total.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
pass=0
fail=0
ok() { echo "  ok    $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }

pair_of() { case "$1" in cap|yield) echo 2 ;; *) echo 1 ;; esac; }
for m in tot el cap trans yield; do
  mkdir -p "$WORK/$m/output" "$WORK/$m/checks"
  cp "$HERE/models/$m.azr" "$WORK/$m/"
  (cd "$WORK/$m" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui "$m.azr" > run.log 2>&1) || true
done
out() { echo "$WORK/$1/output/AZUREOut_aa=1_R=$(pair_of "$1").extrap"; }

echo "(a) sigma against the Reich-Moore R-function"
for m in el cap tot; do
  line=""
  if [ -s "$(out $m)" ] && line="$("$PY" "$HERE/verify.py" "$HERE/models/$m.azr" "$(out $m)" "$m" 2e-8)"; then
    ok "$line"
  else
    bad "$m: ${line:-no output}; $(grep -m1 ERROR "$WORK/$m/run.log")"
  fi
done

echo "(b) sigma_tot = sigma_el + sigma_cap of the engine"
if [ -s "$(out tot)" ] && [ -s "$(out el)" ] && [ -s "$(out cap)" ]; then
  worst="$(paste "$(out tot)" "$(out el)" "$(out cap)" | awk '
    NF >= 15 && $4 + 0 == $4 && $9 + 0 == $9 && $14 + 0 == $14 {
      d = $4 - $9 - $14; if (d < 0) d = -d; r = d / $4; if (r > w) w = r; n++ }
    END { printf "%d %.2e", n, w }')"
  read -r rows w <<< "$worst"
  if [ "$rows" -gt 20 ] && awk -v w="$w" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 <= 1e-9) }'; then
    ok "$rows energies, max |tot - el - cap|/tot $w"
  else
    bad "$rows energies, max |tot - el - cap|/tot $w"
  fi
else
  bad "missing output"
fi

echo "(c) transmission and yield on a sample"
for m in trans yield; do
  line=""
  if [ -s "$(out $m)" ] && line="$("$PY" "$HERE/verify.py" "$HERE/models/$m.azr" "$(out $m)" "$m" 2e-8)"; then
    ok "$line"
  else
    bad "$m: ${line:-no output}; $(grep -m1 ERROR "$WORK/$m/run.log")"
  fi
done

echo "rmc_total: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
