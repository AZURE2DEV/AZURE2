#!/usr/bin/env bash
#
# Free-gas Doppler broadening of a neutron cross section below 1 keV.  The grids of folded points start at 1 keV
# above the entrance threshold, and a point whose kernel lies under that floor was refused (8688104a); a free-gas
# Doppler window at eV energies now takes a floor relative to the point and the fine zero width of the mesh (as a
# time-of-flight window, energy_grid.md section 13).  Models (make_models.py): n + 238U, the 6.674 and 20.871 eV
# s-wave resonances in formal Reich-Moore, capture and elastic at 44 energies from 25 meV to 30 eV, 300 K.
#
#   (a) capture and elastic under free-gas Doppler against verify.py (SAMMY's FGM integral of the Reich-Moore cross
#       section written out, scipy quad, the full tail), TOL_DOPPLER; the broadening moves the peaks by 70 % and the wings by 3x;
#   (b) the unbroadened capture against verify.py, 1e-7 (the truth's cross section is the engine's);
#   (c) a Gaussian beam spread (10 meV lab) with the Doppler from 0.1 eV up: computed (a neutral point's kernels all
#       take the relative floor; refused before), against verify.py spread: the Gaussian fold of the FGM integral,
#       TOL_SPREAD; with a point at 25.3 meV, where the kernel reaches zero energy: refused, said so;
#   (d) the transmission through a sample (kind sample, 1e-4 atoms/b) with the Doppler, exp(-N sigma_D), TOL_DOPPLER
#       (Gamma_gamma = 0, so sigma_tot = sigma_el here; tests/rmc_total has the total with capture);
#   (e) capture across the floor, E_lab 995-1015 eV, with a level 0.3 eV above it, TOL_STEP, against the integral
#       over the engine's +-5 sigma window (verify.py window; the full-tail difference is printed: 3.7e-4 where the
#       window's edge falls on the level, 2.4 eV from it, as for any narrow level at any energy): a point just above
#       1 keV has a window reaching under the floor (the engine before 2026-12-15 cut it there: -2.1 % at E_cm
#       1000.16 eV, -4.4e-4 at 1001.76 eV).
#
#   ./tests/doppler_low_energy/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"
TOL_DOPPLER="${TOL_DOPPLER:-2e-4}"
TOL_STEP="${TOL_STEP:-3e-5}"
# the two folds on 400 sub-points: 2.6e-4 on the flank of the 20.9 eV level, 7.1e-5 with twice and 2.1e-5 with four
# times the nodes (AZURE_REFINE_QUADRATURE)
TOL_SPREAD="${TOL_SPREAD:-5e-4}"

if ! "$PY" -c "import scipy" 2> /dev/null; then
  echo "doppler_low_energy: SKIP (no scipy for the truth)"
  exit 0
fi
WORK="$(mktemp -d "${TMPDIR:-/tmp}/doppler_low_energy.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
pass=0
fail=0
ok() { echo "  ok    $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }

pair_of() { case "$1" in el | trans) echo 1 ;; *) echo 2 ;; esac; }
for m in cap el cap_bare spread spread_ev trans step; do
  mkdir -p "$WORK/$m/output" "$WORK/$m/checks"
  cp "$HERE/models/$m.azr" "$WORK/$m/"
  (cd "$WORK/$m" && run_limited 600 "$AZURE2_BIN" extrapolate --no-gui "$m.azr" > run.log 2>&1) || true
done
out() { echo "$WORK/$1/output/AZUREOut_aa=1_R=$(pair_of "$1").extrap"; }
verify() {
  local line=""
  if [ -s "$(out "$1")" ] && line="$("$PY" "$HERE/verify.py" "$HERE/models/$1.azr" "$(out "$1")" "$2" 300 "$3" ${4:-})"; then
    ok "$line"
  else
    bad "$1: ${line:-no output}; $(grep -m1 ERROR "$WORK/$1/run.log" | cut -c1-200)"
  fi
}

echo "(a) free-gas Doppler at 300 K below 1 keV"
verify cap cap "$TOL_DOPPLER"
verify el el "$TOL_DOPPLER"
echo "(b) the unbroadened capture"
verify cap_bare cap 1e-7 bare
echo "(c) Doppler and a Gaussian beam spread below 1 keV"
verify spread_ev cap "$TOL_SPREAD" spread:1e-8
if grep -q "reaches down to zero energy" "$WORK/spread/run.log" && [ ! -s "$(out spread)" ]; then
  ok "with a point at 25.3 meV, as wide as the kernel: refused, $(grep -m1 ERROR "$WORK/spread/run.log" | cut -c1-90)"
else
  bad "the 25.3 meV point not refused: $(grep -m2 -E "ERROR|WARN" "$WORK/spread/run.log" | cut -c1-200)"
fi
echo "(d) transmission through a sample, Doppler below 1 keV"
verify trans trans:1e-4 "$TOL_DOPPLER"
echo "(e) across the 1 keV floor, a level 0.3 eV above it"
verify step cap "$TOL_STEP" window

echo "doppler_low_energy: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
