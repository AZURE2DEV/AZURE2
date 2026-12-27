#!/usr/bin/env bash
#
# Finite-geometry attenuation coefficients (Q_K, <targetInt> line) on a PARTICLE exit (EPoint::CalcLegendreP):
# the detector averages the LAB angular distribution, so Q_K multiplies its lab Legendre coefficients.  Models from
# make_models.py (deleted; README.md: how the models were made): 13C(a,n)16O*(6.13) near threshold (g = v_cm/v_n* = 0.33-0.37), c.m. differential test segment.
#
#   (a) 40 coefficients all 1 (q1.azr) give output byte-identical to no coefficients (plain.azr);
#   (b) 40 coefficients of a uniform 15-degree cone (q.azr) agree with a brute-force average of the lab distribution
#       over that cone (verify.py, numpy) -- no Legendre algebra of the attenuation in the reference;
#   (c) only Q_0..Q_4 of the cone (q5.azr, as archive fits give them) agree with W* + J sum_K (Q_K - 1) b_K P_K(x_lab),
#       b_K projected in the lab variable.
#   (d) data given at c.m. angles, 12C(a,a')12C*, behind a 6 eV foil (fold.azr): the values without the foil.  Until
#       2026-12-26 the folded points read an angle past the end of a one-entry table (-3 % to +35 %, or nan).
# Before 2026-10-25 (a) failed (the B = U Q vector changed the result with every Q_K = 1), (b) was off by up to a few
# per cent and more than 20 coefficients read past the end of an array.
#
#   ./tests/q_attenuation/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PYTHON="$(command -v python3 || command -v python || true)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/q_attenuation.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT
OUT=output/AZUREOut_aa=2_R=5.extrap

# Byte-identical files without cmp (not in every MSYS2 image); 
 stripped so a
# CRLF-writing Windows build compares like the others.
same_file() { [ -f "$2" ] && [ "$(tr -d '
' < "$1")" = "$(tr -d '
' < "$2")" ]; }

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

run() {   # run MODEL: extrapolate (mode 3) in $WORK/MODEL
  local dir="$WORK/$1"
  mkdir -p "$dir/output" "$dir/checks"
  cp "$HERE/models/$1.azr" "$dir/t.azr"
  cp -r "$HERE/models/data" "$dir/"
  (cd "$dir" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui t.azr > run.log 2>&1)
}

echo "q_attenuation: $AZURE2_BIN"
for m in plain q q1 q5; do
  run "$m"
  [ -s "$WORK/$m/$OUT" ] || { bad "$m: no output"; tail -15 "$WORK/$m/run.log"; }
done
[ "$failures" -eq 0 ] || { echo "q_attenuation: FAIL ($failures)"; exit 1; }

if same_file "$WORK/plain/$OUT" "$WORK/q1/$OUT"; then
  ok "(a) every Q_K = 1 leaves the output byte-identical"
else
  bad "(a) every Q_K = 1 changes the output"
fi

if [ -n "$PYTHON" ] && "$PYTHON" -c "import numpy" > /dev/null 2>&1; then
  "$PYTHON" "$HERE/verify.py" "$WORK" || failures=$((failures + $?))
else
  echo "  skip  (b), (c): no python3 with numpy"
fi

# (d) the same coefficients on data folded over a 6 eV foil = the data without the foil
dir="$WORK/fold"
mkdir -p "$dir/output" "$dir/checks"
cp "$HERE/models/fold.azr" "$dir/t.azr"
cp -r "$HERE/models/data" "$dir/"
(cd "$dir" && run_limited 300 "$AZURE2_BIN" calculate --no-gui t.azr > run.log 2>&1)
worst="$(awk 'NF > 3 { v[++n] = $4 } END { m = n / 2; w = (n == 10) ? 0 : 9
    for (i = 1; i <= m; i++) { a = v[i] + 0; b = v[m + i] + 0; if (!(a > 0 && b > 0)) { w = 9; continue }
      r = b / a - 1; if (r < 0) r = -r; if (r > w) w = r } printf "%.1e", w }' "$dir"/output/AZUREOut_*.out)"
if awk -v w="$worst" 'BEGIN { exit !(w ~ /^[0-9.]+e[-+]?[0-9]+$/ && w + 0 < 1e-4) }'; then
  ok "(d) Q_K at c.m. angles behind a 6 eV foil = without the foil (max rel. $worst)"
else
  bad "(d) Q_K at c.m. angles behind a 6 eV foil differ from the values without it (max rel. $worst)"
fi

if [ "$failures" -eq 0 ]; then echo "q_attenuation: PASS"; else echo "q_attenuation: FAIL ($failures)"; exit 1; fi
