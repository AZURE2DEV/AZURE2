#!/usr/bin/env bash
#
# Spin observables of radiative capture: the vector and tensor analysing powers of a polarized beam of spin 1/2, 1 or
# 3/2 (quantity spin_observable on a photon exit; Seyler and Weller, Phys. Rev. C 20 (1979) 453).  README.md has the
# models and the truths.
#
#   (a) spin1 (a neutral spin-1 projectile on a 1/2- target, three l = 1 levels in channel spins 1/2 and 3/2 decaying
#       by E1 to a 1/2- state): nine beam operators (b:y, b:iT11, b:T20, b:T21, b:T22, b:yy, b:xx, b:zz, b:xz) against
#       the trace of a magnetic-substate amplitude (verify.py; no Seyler-Weller sum in it), 1e-8;
#   (b) dt_quartet (d + t s-wave E1 into the 5He 3/2- state, channel spin 3/2 only): the closed form of the pure 4S3/2
#       capture (A_yy = 0.2 at every angle, T_20 = -(sqrt 2/5) P_2, ...; Balbes et al., PRC 49 (1994) 912) from the
#       substate code, and the line-window integration over the unbound 3/2- state equal to the narrow value (every
#       node has the same ratio without external capture; a sum of the nodes' ratios would be off by the line
#       fraction);
#   (c) dt_line (the same with a 1/2+ level in channel spin 1/2): windowed = narrow for every operator;
#   (d) the analytic gradient (--use-gradient, AZURE_GRAD_CHECK) against finite differences on spin1_fit (five spin-
#       observable data sets of capture), 1e-6; on dt_line_fit (the same with line_window) the run takes the finite
#       differences ("analytic block BAILED": an analysing power is the ratio of the line-integrated sums, which the
#       per-node adjoint does not give), two step sizes agreeing to 1e-4;
#   (e) refused: an operator on the target (t:y, b:y*t:y) and a rank above 2 (b:T30 for a spin-3/2 beam is not
#       reachable here; b:T30 on the spin-1 beam is refused by its rank 3 > 2j).
#
#   ./tests/capture_tensor_ap/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
PYTHON="$(command -v python3 || command -v python || true)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/capture_tensor_ap.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
have_python() { [ -n "$PYTHON" ] && "$PYTHON" -c "import numpy, sympy" > /dev/null 2>&1; }

# run DIR MODEL COMMAND [VAR=VALUE ...] -> $WORK/DIR (the model and the data directory)
run() {
  local dir="$WORK/$1" model="$2" command="$3"
  shift 3
  mkdir -p "$dir/output" "$dir/checks"
  cp "$HERE/models/$model.azr" "$dir/t.azr"
  cp -r "$HERE/models/data" "$dir/"
  # shellcheck disable=SC2086
  (cd "$dir" && env "$@" $(guard_command 600) "$AZURE2_BIN" $command --use-brune --no-gui t.azr < /dev/null > run.log 2>&1)
}

# ---- (a) nine beam operators against the substate truth ---------------------------------------------------------
run spin1 spin1 extrapolate
if [ ! -s "$WORK/spin1/output/AZUREOut_aa=1_R=2.extrap" ]; then
  bad "(a) spin1 wrote no output"; tail -5 "$WORK/spin1/run.log"
elif have_python; then
  "$PYTHON" "$HERE/verify.py" "$WORK/spin1" || failures=$((failures + $?))
else
  echo "  skip  (a): no python3 with numpy and sympy"
fi

# ---- (b), (c) the line window over the unbound 5He 3/2- state -------------------------------------------------------
# block b of the d+t models: 1..5 narrow, 6..10 the same operators with line_window 1500 keV
for m in dt_quartet dt_line; do
  run "$m" "$m" extrapolate
  F="$WORK/$m/output/AZUREOut_aa=1_R=3.extrap"
  if [ ! -s "$F" ]; then bad "($m) no output"; tail -5 "$WORK/$m/run.log"; continue; fi
  grep -q "integrated over its line shape" "$WORK/$m/run.log" || bad "($m) no line-window note in the log"
  for b in 1 2 3 4 5; do
    res=$(awk -v nb="$b" -v wb=$((b + 5)) '
      NF == 0 { if (prev) blk++; prev = 0; next }
      { prev = 1 }
      blk + 1 == nb { n[++a] = $4 }
      blk + 1 == wb { w[++c] = $4 }
      END { if (a == 0 || a != c) { print "count", a, c; exit }
            m = 0; s = 0
            for (i = 1; i <= a; i++) { d = n[i] - w[i]; if (d < 0) d = -d; if (d > m) m = d
                                       x = n[i]; if (x < 0) x = -x; if (x > s) s = x }
            printf "%.3e %.4f\n", m, s }' "$F")
    set -- $res
    if [ "$1" = count ]; then bad "($m) block $b: point counts $2 and $3"
    elif awk -v d="$1" 'BEGIN { exit !(d ~ /^ *[-+]?\.?[0-9]/ && d + 0 <= 1e-12) }'; then
      ok "($m) operator $b: line window = narrow value (max |diff| $1, max |value| $2)"
    else bad "($m) operator $b: line window vs narrow value, max |diff| $1"
    fi
  done
done
if have_python && [ -s "$WORK/dt_quartet/output/AZUREOut_aa=1_R=3.extrap" ]; then
  "$PYTHON" - "$HERE" "$WORK/dt_quartet/output/AZUREOut_aa=1_R=3.extrap" <<'EOF' || failures=$((failures + 1))
import sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import verify as v
v.M.X, v.M.A, v.M.IF = 1.0, 0.5, 1.5
blocks = v.blocks(sys.argv[2])
bad = 0
for i, op in enumerate(["b:y", "b:T20", "b:T21", "b:T22", "b:yy"]):
    worst = 0.0
    for rows in (blocks[i], blocks[i + 5]):
        for _, theta, value in rows[:, [0, 2, 3]]:
            # one pathway: s = 3/2, l = 0, E1 to 3/2-; its amplitude drops out
            truth = v.observable(v.amplitude_matrix([dict(J=1.5, s=1.5, l=0, L=1, T=1.0)], np.radians(theta)), op)
            worst = max(worst, abs(value - truth))
    good = worst <= 1e-9
    bad += not good
    print(f"  {'ok  ' if good else 'FAIL'}  (b) pure 4S3/2 {op}: engine = substate closed form, worst {worst:.2e}")
yy = np.concatenate([blocks[4][:, 3], blocks[9][:, 3]])
print(f"  {'ok  ' if np.all(np.abs(yy - 0.2) < 1e-12) else 'FAIL'}  (b) A_yy = 0.2 at every angle and energy")
sys.exit(bad + (not np.all(np.abs(yy - 0.2) < 1e-12)))
EOF
fi

# ---- (d) the analytic gradient ----------------------------------------------------------------------------------
gradient() {  # NAME EXPECT: EXPECT "used" (the analytic block) or "bailed" (finite differences)
  local d="$WORK/grad_$1"
  run "grad_$1" "$1" "fit --use-gradient" AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_H=1e-7
  awk '/^\[grad-check\] idx / { a = f = ""
         for (i = 1; i < NF; i++) { if ($i == "analytic") a = $(i + 1); if ($i == "fd") f = $(i + 1) }
         print a, f }' "$d/run.log" > "$d/grad.rows"
  local nrows worst
  nrows="$(wc -l < "$d/grad.rows" | tr -d ' ')"
  if [ "$nrows" -lt 5 ]; then
    bad "$1: the gradient check listed $nrows parameters"; grep -i "grad\|error" "$d/run.log" | sed -n '1,5p'
    return
  fi
  if [ "$2" = used ]; then
    grep -q "analytic block used" "$d/run.log" || { bad "$1: the analytic block was not used"; return; }
  else
    grep -q "analytic block BAILED" "$d/run.log" || { bad "$1: expected the finite-difference path"; return; }
  fi
  worst="$(awk '{ x = $1 + 0; y = $2 + 0; d = x - y; if (d < 0) d = -d; if (y < 0) y = -y; if (y > m) m = y; if (d > w) w = d }
               END { printf "%.2e", w / m }' "$d/grad.rows")"
  # the analytic gradient to 1e-6; on the finite-difference path the check compares two difference quotients
  local tol=1e-6
  [ "$2" = used ] || tol=1e-4
  if awk -v w="$worst" -v t="$tol" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 < t + 0) }'; then
    ok "$1: gradient ($2) = finite differences, $nrows parameters, worst $worst of the largest"
  else
    bad "$1: gradient ($2) vs finite differences, worst $worst of the largest (> $tol)"
  fi
}
gradient spin1_fit used
gradient dt_line_fit bailed

# ---- (e) refusals ---------------------------------------------------------------------------------------------------
refuse() {  # LABEL OPERATOR MESSAGE: the first operator of spin1 replaced
  local d="$WORK/bad_$1"
  mkdir -p "$d/output" "$d/checks"
  awk -v new="$2" '!done && $1 == "operator" { sub(/b:y$/, new); done = 1 } { print }' "$HERE/models/spin1.azr" > "$d/t.azr"
  grep -qF "operator       $2" "$d/t.azr" || bad "operator $2 was not written into the project"
  (cd "$d" && $(guard_command 300) "$AZURE2_BIN" extrapolate --use-brune --no-gui t.azr < /dev/null > run.log 2>&1)
  if grep -qF "$3" "$d/run.log" && [ ! -s "$d/output/AZUREOut_aa=1_R=2.extrap" ]; then ok "(e) refused $2 ($3)"
  else bad "(e) operator $2 was not refused with \"$3\""; grep -i "error\|E_" "$d/run.log" | sed -n '1,3p'
  fi
}
refuse target 't:y' 'an operator on the target or on an outgoing particle is not computed'
refuse corr 'b:y*t:y' 'an operator on the target or on an outgoing particle is not computed'
refuse rank 'b:T30' 'rank 3 exceeds 2j'

echo
if [ "$failures" -eq 0 ]; then echo "capture_tensor_ap: PASS"; else echo "capture_tensor_ap: FAIL ($failures)"; exit 1; fi
