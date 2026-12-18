#!/usr/bin/env bash
#
# line_shape group: capture into a broad unbound final state whose line shape is the level matrix of the final level's
# whole J^pi group (background poles included), each level of the group fed through a capture pair of its own
# (src/LineWindow.cpp).  README.md has the models and the truths.
#
#   (a) one_group (one level in the final group) = one_level (line_window alone), and bg_level (a background pole in
#       the group, one-level shape) = one_level: the group construction reduces to the one-level line shape, 1e-9;
#   (b) bg_group (the pole in the level matrix, the level alone fed) and bg_feed_p, bg_feed_m (the pole also fed,
#       through pair 4, with either sign) against the multi-level feeding form sigma ~ E_g^3 P |c.A~.g~|^2 integrated
#       over the window (verify.py, scipy), as ratios to one_level, 2e-5;
#   (c) a fit over the group line shape (--use-gradient): the analytic gradient declines (finite differences), two
#       step sizes agree to 1e-4;
#   (d) refused: a capture pair into the group's J^pi that names no level of it; line_shape group with --no-brune;
#       line_shape without line_window.
#
#   ./tests/line_window_group/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
PYTHON="$(command -v python3 || command -v python || true)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/line_window_group.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
OUT="output/AZUREOut_aa=1_R=3.extrap"

# run DIR MODEL "COMMAND FLAGS" [VAR=VALUE ...] -> $WORK/DIR
run() {
  local dir="$WORK/$1" model="$2" command="$3"
  shift 3
  mkdir -p "$dir/output" "$dir/checks" "$dir/data"
  cp "$HERE/models/$model.azr" "$dir/t.azr"
  [ -s "$WORK/feed_fit.dat" ] && cp "$WORK/feed_fit.dat" "$dir/data/"
  # shellcheck disable=SC2086
  (cd "$dir" && env "$@" $(guard_command 600) "$AZURE2_BIN" $command --no-gui --ignore-externals t.azr < /dev/null > run.log 2>&1)
}

# ---- (a), (b) the line shapes --------------------------------------------------------------------------------------
for m in one_level one_group bg_level bg_group bg_feed_p bg_feed_m; do
  run "$m" "$m" "extrapolate --use-brune"
  [ -s "$WORK/$m/$OUT" ] || { bad "($m) wrote no output"; tail -5 "$WORK/$m/run.log"; }
done
grep -q "line_shape group" "$WORK/bg_group/run.log" || bad "(b) no line_shape note in the log of bg_group"
if [ -n "$PYTHON" ] && "$PYTHON" -c "import numpy, scipy" > /dev/null 2>&1; then
  "$PYTHON" "$HERE/verify.py" "$WORK" || failures=$((failures + $?))
else
  echo "  skip  (a), (b): no python3 with numpy and scipy"
fi

# ---- (c) the gradient over a group line shape ----------------------------------------------------------------------
# data: bg_feed_p's cross sections, 3 % off in alternating directions, 3 % errors
awk 'NF >= 4 && $1 + 0 == $1 { f = (n++ % 2) ? 0.97 : 1.03; printf "%s %.10e %.10e\n", $2, $4 * f, 0.03 * $4 }' \
  "$WORK/bg_feed_p/$OUT" > "$WORK/feed_fit.dat.ecm"
# the data file takes E_lab: d on t, E_lab = E_cm (m_d + m_t)/m_t
awk '{ printf "%.10f 0 %s %s\n", $1 * (2.014101777844 + 3.01604928132) / 3.01604928132, $2, $3 }' "$WORK/feed_fit.dat.ecm" \
  > "$WORK/feed_fit.dat"
d="$WORK/grad"
run grad feed_fit "fit --use-brune --use-gradient" AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_H=1e-7
awk '/^\[grad-check\] idx / { a = f = ""
       for (i = 1; i < NF; i++) { if ($i == "analytic") a = $(i + 1); if ($i == "fd") f = $(i + 1) }
       print a, f }' "$d/run.log" > "$d/grad.rows"
nrows="$(wc -l < "$d/grad.rows" | tr -d ' ')"
if [ "$nrows" -lt 5 ]; then
  bad "(c) the gradient check listed $nrows parameters"; grep -i "grad\|error" "$d/run.log" | sed -n '1,5p'
elif ! grep -q "analytic block BAILED" "$d/run.log"; then
  bad "(c) expected the finite-difference path over the group line shape"
else
  worst="$(awk '{ x = $1 + 0; y = $2 + 0; d = x - y; if (d < 0) d = -d; if (y < 0) y = -y; if (y > m) m = y; if (d > w) w = d }
               END { printf "%.2e", w / m }' "$d/grad.rows")"
  if awk -v w="$worst" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 < 1e-4) }'; then
    ok "(c) gradient over the group line shape: finite differences, $nrows parameters, two steps agree to $worst"
  else
    bad "(c) the two difference quotients differ by $worst of the largest (> 1e-4)"
  fi
fi

# ---- (d) refusals -------------------------------------------------------------------------------------------------
refused() {  # NAME MODEL "FLAGS" TEXT
  run "$1" "$2" "$3"
  if grep -qF "$4" "$WORK/$1/run.log" && [ ! -s "$WORK/$1/$OUT" ]; then ok "(d) refused: $1 (\"$4\")"
  else bad "(d) $1 was not refused with \"$4\""; grep -i "error\|E_" "$WORK/$1/run.log" | sed -n '1,3p'; fi
}
refused bad_pair bad_pair "extrapolate --use-brune" "names no level of the final J^pi group"
refused formal bg_group "extrapolate --no-brune" "line_shape group is built for the Brune parametrization only"
sed '/line_window/d' "$HERE/models/bg_group.azr" > "$WORK/no_window.azr"
mkdir -p "$WORK/no_window/output" "$WORK/no_window/checks"
cp "$WORK/no_window.azr" "$WORK/no_window/t.azr"
(cd "$WORK/no_window" && $(guard_command 600) "$AZURE2_BIN" extrapolate --use-brune --no-gui t.azr < /dev/null > run.log 2>&1)
if grep -q "E_FIELD_NOT_APPLICABLE" "$WORK/no_window/run.log" && grep -q "line_shape" "$WORK/no_window/run.log"; then
  ok "(d) refused: line_shape without line_window (E_FIELD_NOT_APPLICABLE)"
else
  bad "(d) line_shape without line_window was not refused"; sed -n '1,3p' "$WORK/no_window/run.log"
fi

if [ "$failures" -eq 0 ]; then echo "line_window_group: all checks passed"; else echo "line_window_group: $failures FAILED"; fi
exit "$failures"
