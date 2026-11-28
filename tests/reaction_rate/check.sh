#!/usr/bin/env bash
#
# The reaction rate (mode 5) equals N_A <sigma v> integrated from a dense extrapolation of
# the same model (expected/rates_*.dat, from make_truth.sh; mode 3 does not go through
# ReactionRate.cpp).  Five temperatures, T9 = 0.01 to 1, relative tolerance 1e-3:
#
#   (a) p12C       charged entrance (the Gamow tail): the spline of sigma against E lay
#                  0.9 % low at T9 = 0.01 (now ln sigma against ln E; audit F1);
#   (b) n12C       neutron entrance, sigma ~ 1/v: sigma was zero below 1 keV, 49 % low at
#                  T9 = 0.01 (now from 0.1 eV; audit F2);
#   (c) p12C_closed the per-temperature quadrature, the fallback of a grid with fewer than three points of
#                  sigma > 0: made from p12C by closed_model.py, p12C with an exit pair 3, p + 12C in a
#                  (fictitious) state at 48 MeV, which opens at E_cm = 48 MeV, between the grid's last
#                  two nodes (47.66 and 50 MeV), so the grid has one point of sigma > 0; the rate into
#                  pair 3 at T9 = 2 to 10 (temperatures_closed.dat) equals the integral of the dense
#                  extrapolation (closed_model.py --truth) to 1e-5, and the run says it fell back;
#   (d) moved      a 22 eV wide 1/2+ level at E_x = 2.0935 MeV in the .azr, evaluated with the
#                  parameter file of the same model at 2.0985 MeV (expected/moved.par): the grid
#                  clusters followed the .azr value, the resonance fell between backbone nodes
#                  and the rate lost it (99.5 % low at T9 = 0.1 to 1; audit F3);
#   (e) moved_azr  the model with 2.0985 MeV in the .azr and no parameter file gives the same
#                  rates as (d) to 1e-9: the grid depends on the parameters, not on the file.
#
# Total radiative capture, exit key -1 (2026-11-04; older builds refuse the key at the prompt):
#   (f) p12C       one capture pair: the rate with exit -1 equals the rate into pair 2 (1e-12);
#   (g) p12C_2g    a second capture pair (key 3, to a fictitious bound 3/2- state): the rate with
#                  exit -1 equals the sum of the rates into pairs 2 and 3 (2e-5, the 6 digits of
#                  reactionrates.out), and pair 3 carries a real share of it;
#   (h) went with (c);
#   (i) exit -1 with a capture pair as the entrance is refused, with no rate file.
#
# The Boltzmann constant moved from 8.6171e-2 to the CODATA 8.617333262e-2 MeV/GK in the
# same change (audit F6); the truth uses CODATA throughout.
#
#   ./tests/reaction_rate/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }

WORK="$(mktemp -d "${TMPDIR:-/tmp}/reaction_rate.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

# rate <model> <parameter file or ""> [exit key, default 2] [entrance key, default 1]
#   -> $WORK/<model>[.x<exit>]/output/reactionrates.out
rate() {
  local model="$1" par="$2" exit_key="${3:-2}" entrance_key="${4:-1}" d="$WORK/$1"
  [ -n "${3:-}" ] && d="$WORK/$1.x$exit_key"
  mkdir -p "$d/output" "$d/checks"
  if [ "$model" = p12C_closed ]; then python3 "$HERE/closed_model.py" "$HERE/models/p12C.azr" > "$d/t.azr"
  else cp "$HERE/models/$model.azr" "$d/t.azr"; fi
  cp "$HERE/${TEMPERATURES:-temperatures.dat}" "$d/temperatures.dat"
  [ -n "$par" ] && cp "$HERE/expected/$par" "$d/"
  (cd "$d" &&
     run_limited 600 "$AZURE2_BIN" rate ${par:+--parameter-file="$par"} --rate-entrance="$entrance_key" \
       --rate-exit="$exit_key" --temperature-file=temperatures.dat --no-gui t.azr > run.log 2>&1)
  local status=$?
  if [ "$status" -ne 0 ] || [ ! -s "$d/output/reactionrates.out" ]; then
    bad "$model: the rate run failed (exit status $status)"; tail -5 "$d/run.log"; return 1
  fi
  return 0
}

# compare <label> <rates.out> <truth> <tol>: every temperature within tol
compare() {
  local label="$1" got="$2" want="$3" tol="$4"
  local worst
  worst="$(paste <(awk 'NR > 1 && NF >= 2 { print $1, $2 }' "$got") <(awk 'NR > 1 && NF >= 2 { print $2 }' "$want") |
    awk -v tol="$tol" 'BEGIN { w = 0; n = 0 }
         NF == 3 { d = ($2 - $3) / $3; if (d < 0) d = -d; if (d > w) { w = d; wt = $1; wg = $2; ww = $3 }; n++ }
         END { if (n != 5) { print "nrows", n; exit } printf "%.2e T9=%s got %s want %s\n", w, wt, wg, ww }')"
  case "$worst" in
    nrows*) bad "$label: $worst temperature rows (want 5)"; return ;;
  esac
  if awk -v w="${worst%% *}" -v tol="$tol" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w <= tol) }'; then
    ok "$label: largest deviation $worst (tol $tol)"
  else
    bad "$label: largest deviation $worst (tol $tol)"
  fi
}

TOL=1e-3
rate p12C ""      && compare "(a) p12C, charged entrance"              "$WORK/p12C/output/reactionrates.out"      "$HERE/expected/rates_p12C.dat" $TOL
rate n12C ""      && compare "(b) n12C, 1/v neutron entrance"          "$WORK/n12C/output/reactionrates.out"      "$HERE/expected/rates_n12C.dat" $TOL
rate moved moved.par && compare "(d) moved, narrow level from the parameter file" "$WORK/moved/output/reactionrates.out" "$HERE/expected/rates_moved_azr.dat" $TOL
rate moved_azr ""    && compare "(e) moved_azr, the same level in the .azr"      "$WORK/moved_azr/output/reactionrates.out" "$WORK/moved/output/reactionrates.out" 1e-9

# (c) the per-temperature quadrature: 1e-5 is the 6 printed digits of reactionrates.out (5e-6) with room; the
# truth's trapezoid on 0.125 keV steps is good to 1e-8 against kT >= 0.17 MeV
if TEMPERATURES=temperatures_closed.dat rate p12C_closed "" 3; then
  grep -qF "Grid too small for spline; using per-temperature integration." "$WORK/p12C_closed.x3/run.log" &&
    ok "(c) p12C_closed: the rate fell back to the per-temperature quadrature (said)" ||
    bad "(c) p12C_closed: the rate did not take the per-temperature quadrature"
  compare "(c) p12C_closed, the per-temperature quadrature" "$WORK/p12C_closed.x3/output/reactionrates.out" \
    "$HERE/expected/rates_p12C_closed.dat" 1e-5
fi

# ---- total radiative capture (exit key -1) -----------------------------------
# sum_check <label> <total.out> <part.out>... <tol>: total = sum of the parts at every temperature
sum_check() {
  local label="$1" total="$2"; shift 2
  local tol="${@: -1}" parts=("${@:1:$#-1}")
  local worst
  worst="$(paste "$total" "${parts[@]}" | awk -v np="${#parts[@]}" 'NR > 1 {
      s = 0; for (k = 1; k <= np; k++) s += $(2 * k + 2); n++
      d = ($2 - s) / s; if (d < 0) d = -d; if (d > w) { w = d; wt = $1 } }
    END { if (n != 5) { print "nrows", n; exit } printf "%.2e T9=%s\n", w, wt }')"
  case "$worst" in nrows*) bad "$label: $worst temperature rows (want 5)"; return ;; esac
  if awk -v w="${worst%% *}" -v tol="$tol" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w <= tol) }'; then ok "$label: largest deviation $worst (tol $tol)"
  else bad "$label: largest deviation $worst (tol $tol)"; fi
}
if rate p12C "" 2 && rate p12C "" -1; then
  grep -q "Total radiative capture: the rate sums the capture pairs 2 of" "$WORK/p12C.x-1/run.log" &&
    ok "(f) p12C: exit -1 is the total capture over pair 2" || bad "(f) p12C: no total-capture line in the log"
  compare "(f) p12C, total capture = pair 2" "$WORK/p12C.x-1/output/reactionrates.out" "$WORK/p12C.x2/output/reactionrates.out" 1e-12
fi
for m in p12C_2g; do
  lab="(g)"
  if rate $m "" 2 && rate $m "" 3 && rate $m "" -1; then
    sum_check "$lab $m, total capture = pair 2 + pair 3" "$WORK/$m.x-1/output/reactionrates.out" \
      "$WORK/$m.x2/output/reactionrates.out" "$WORK/$m.x3/output/reactionrates.out" 2e-5
    share="$(paste "$WORK/$m.x3/output/reactionrates.out" "$WORK/$m.x-1/output/reactionrates.out" |
      awk 'NR > 1 { f = $2 / $4; if (n == 0 || f < m) m = f; n++ } END { printf "%.3f", m }')"
    awk -v f="$share" 'BEGIN { exit !(f > 0.1) }' && ok "$lab $m: pair 3 carries at least $share of the total" ||
      bad "$lab $m: pair 3 carries only $share of the total"
  fi
done
d="$WORK/refuse"; mkdir -p "$d/output" "$d/checks"; cp "$HERE/models/p12C.azr" "$d/t.azr"; cp "$HERE/temperatures.dat" "$d/"
(cd "$d" && run_limited 120 "$AZURE2_BIN" rate --rate-entrance=2 --rate-exit=-1 --temperature-file=temperatures.dat --no-gui t.azr > run.log 2>&1)
if [ ! -s "$d/output/reactionrates.out" ] && grep -q "is not a particle pair" "$d/run.log"; then
  ok "(i) exit -1 from a capture pair refused, no rate file"
else bad "(i) exit -1 from a capture pair: not refused as expected"; tail -3 "$d/run.log"; fi

# (j) a temperature file without a final newline: every temperature gets its rate, the last one too (before
#     2026-11-28 the reader dropped the last line of such a file: 4 rates for 5 temperatures).
d="$WORK/nonl"; mkdir -p "$d/output" "$d/checks"; cp "$HERE/models/p12C.azr" "$d/t.azr"
printf '0.01\n0.03\n0.1\n0.3\n1' > "$d/temperatures.dat"
(cd "$d" && run_limited 600 "$AZURE2_BIN" rate --rate-entrance=1 --rate-exit=2 --temperature-file=temperatures.dat --no-gui t.azr > run.log 2>&1)
rows="$(awk 'NR > 1 && NF >= 2 { n++ } END { print n + 0 }' "$d/output/reactionrates.out" 2>/dev/null)"
last="$(awk 'NR > 1 && NF >= 2 { t = $1 } END { print t }' "$d/output/reactionrates.out" 2>/dev/null)"
if [ "$rows" = 5 ] && awk -v t="$last" 'BEGIN { exit !(t ~ /^ *[0-9]/ && t + 0 == 1) }'; then
  ok "(j) a temperature file without a final newline: 5 rates, the last at T9 = $last"
else bad "(j) a temperature file without a final newline: $rows rates, the last at T9 = '$last'"; fi

if [ "$failures" -eq 0 ]; then echo "reaction_rate: PASS"; else echo "reaction_rate: FAIL ($failures)"; exit 1; fi
