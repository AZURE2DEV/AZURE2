#!/usr/bin/env bash
#
# A secondary PARTICLE after an unobserved primary (secondary_particle: l, channel spin s, delta of l + 2), the
# particle analogue of tests/secondary_gamma, on the same single-level 13C + alpha models (README.md):
#
#   (a) W(theta) of the secondary particle in the rest frame of the emitter against a substate sum that uses neither
#       the statistical tensors nor R_k (make_expected.py): s = 0, 1 and 1/2, two exit channel spins with both signs,
#       l' = 1 and 3 together, and l = 2 / 4 mixed with delta = 0.4;
#   (b) refusals: l and s that do not couple to the decaying state's J, a delta whose l + 2 does not couple, a
#       laboratory angle (the two-step kinematics of the moving emitter is not built), and secondary_gamma together
#       with secondary_particle;
#   (c) analytic gradient and Jacobian-path gradient = finite differences (AZURE_GRAD_CHECK).
#
#   ./tests/secondary_particle/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PYTHON="$(command -v python3 || command -v python || true)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/secondary_particle.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

# run BIN DIR MODEL MODE [FLAGS] [ENV...] -> $WORK/DIR; a model file in $WORK (variants) is taken before models/
run() {
  local bin="$1" dir="$WORK/$2" model="$3" command="$4" flags="${5:-}"
  shift 5 2> /dev/null || shift $#
  mkdir -p "$dir/output" "$dir/checks"
  if [ -f "$WORK/$model.azr" ]; then cp "$WORK/$model.azr" "$dir/t.azr"; else cp "$HERE/models/$model.azr" "$dir/t.azr"; fi
  cp -r "$HERE/models/data" "$dir/"
  # shellcheck disable=SC2086
  (cd "$dir" && for kv in "$@"; do export "$kv"; done
   run_limited 300 "$bin" "$command" $flags --no-gui t.azr > run.log 2>&1)
}

for m in spin2_plus spin2_minus spin2_multil mixing; do
  run "$AZURE2_BIN" "$m" "$m" calculate ""
  ls "$WORK/$m/output/"AZUREOut_* > /dev/null 2>&1 || { bad "$m: no output"; tail -15 "$WORK/$m/run.log"; }
done

# ---- (a) ---------------------------------------------------------------------------------------------------------
if [ -n "$PYTHON" ] && "$PYTHON" -c "import numpy" > /dev/null 2>&1; then
  "$PYTHON" "$HERE/verify.py" "$WORK" || failures=$((failures + $?))
else
  echo "  skip  (a): no python3 with numpy"
fi

# ---- (b) refusals -------------------------------------------------------------------------------------------------
# refused NAME SED-EXPRESSION TEXT: the variant of spin2_plus must stop with TEXT in its log and write no output
refused() {
  sed -e "$2" "$HERE/models/spin2_plus.azr" > "$WORK/$1.azr"
  if [ "$(cat "$WORK/$1.azr")" = "$(cat "$HERE/models/spin2_plus.azr")" ]; then  # no cmp on the Windows runners
    bad "(b) $1: the variant did not change the model"; return
  fi
  run "$AZURE2_BIN" "$1" "$1" calculate ""
  if grep -q -- "$3" "$WORK/$1/run.log" && ! ls "$WORK/$1/output/"AZUREOut_* > /dev/null 2>&1; then
    ok "(b) $1 refused: $3"
  else
    bad "(b) $1: not refused with \"$3\""; tail -5 "$WORK/$1/run.log"
  fi
}
refused no_coupling 's/^    secondary_particle l 3 s 0$/    secondary_particle l 1 s 0/' "do not couple to the decaying state's J = 3"
refused half_spin 's/^    secondary_particle l 3 s 0$/    secondary_particle l 3 s 1\/2/' "do not couple to the decaying state's J = 3"
refused delta_no_coupling 's/^    secondary_particle l 3 s 0$/    secondary_particle l 3 s 0 delta 0.2/' "delta mixes l + 2 = 5"
refused lab_angle '/^dataset spin2_plus_upos$/,/^$/s/theta_cm\[deg\]/theta_lab[deg]/' "a laboratory angle needs the two-step kinematics"
refused both_secondaries 's/^    secondary_particle l 3 s 0$/    secondary_particle l 3 s 0\
    secondary_gamma L 3 Ic 0 delta 0/' "secondary_gamma and secondary_particle together"

# ---- (c) gradients ------------------------------------------------------------------------------------------------
run "$AZURE2_BIN" grad grad fit "--use-gradient" AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_H=1e-7
awk '/^\[grad-check\] idx / { idx = $3; a = f = ""; j = "-"
       for (i = 4; i <= NF; i++) { if ($i == "analytic") a = $(i + 1); if ($i == "fd") f = $(i + 1); if ($i == "jacobian") j = $(i + 1) }
       print idx, a, f, j }' "$WORK/grad/run.log" | sort -n > "$WORK/grad.rows"
nrows="$(wc -l < "$WORK/grad.rows" | tr -d ' ')"
if [ "$nrows" -lt 10 ]; then
  bad "(c) gradient check listed $nrows parameters"; grep -i "grad\|error" "$WORK/grad/run.log" | sed -n '1,5p'
else
  worst="$(awk '{ a = $2 < 0 ? -$2 : $2; if (a > m) m = a; g[NR] = $2; f[NR] = $3; j[NR] = $4 }
             END { for (i = 1; i <= NR; i++) { d = g[i] - f[i]; if (d < 0) d = -d; e = j[i] - f[i]; if (e < 0) e = -e
                                               if (d > w) w = d; if (j[i] != "-" && e > w) w = e }
                   printf "%.2e", w / m }' "$WORK/grad.rows")"
  if awk -v w="$worst" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 <= 1e-5) }'; then
    ok "(c) adjoint and Jacobian-path gradients = finite differences, $nrows parameters, worst $worst of the largest"
  else
    bad "(c) gradient vs finite differences, worst $worst of the largest (> 1e-5)"
  fi
fi

echo
[ "$failures" -eq 0 ] && echo "secondary_particle: PASS" || echo "secondary_particle: $failures FAILURE(S)"
exit "$failures"
