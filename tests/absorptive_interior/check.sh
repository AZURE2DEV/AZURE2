#!/usr/bin/env bash
#
# Absorption and a depth slope inside the channel radius of a partial wave with an interior background
# (docs/upgrade/potential_background.md section 15; README.md here).  models/absorb.azr is
# tests/potential_background/models/identity_a35.azr (3He + 4He, the Gaussian potential VD in both halves, a_c = 3.5 fm,
# levels without widths) with, inside a_c: an absorption of 3 MeV in the s wave (its own width), a depth slope in the
# p1/2 wave, and an absorption in the d5/2 wave that switches on above 1.5 MeV with a rise of 1 MeV.
#   1. the phase shifts (half the argument of U) of the seven waves and dsigma/dOmega at 40, 90, 140 deg equal those of
#      the complex potential integrated by scipy (data/reference.csv, make_reference.py: not the engine), to 1e-4 deg
#      and 1e-4 relative; the cross section is what sees |U| < 1;
#   2. the terms act: without them (identity_a35's waves) every cross section above 1.5 MeV differs;
#   3. terms that do not act change nothing: `absorption 0 MeV` and `depth_slope 0` on every wave give the rows of
#      the project without them, digit for digit; and below its onset (rows at 0.5 and 1 MeV) the run with only the
#      d5/2 absorption equals the run without it;
#   4. a level on top of the absorptive s wave: (a) a 1/2+ level given by its observed energy (E_x = 4.0 MeV) and
#      observed width (0.5 MeV) in Brune's parameters (the default): phases and cross sections equal
#      data/reference_level.csv (make_reference.py --level: the level's shift, penetrability and dS/dE are those of the
#      folded channel) to 1e-4 deg and 1e-4; (b) a free level: the analytic gradient equals finite differences
#      (AZURE_GRAD_CHECK);
#   5. 1 and 3 threads: the same rows;
#   6. what is not built is refused with E_POTENTIAL_WAVE and the reason: the R-matrix route (reached with
#      --no-ignore-externals; with the default the program takes the A-matrix route itself), use_shift=0, a run that
#      computes external capture; and the
#      record's own mistakes at --validate: absorption without background, absorption_rise without an onset,
#      absorption_above with absorption_onset, a negative W0, with `subtract`.
#   7. absorption_above <pair>: the onset is the named pair's threshold seen from this pair (here the pair itself: 0).
#
#   ./tests/absorptive_interior/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
. "$HERE/../lib/guard.sh"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/absorptive_interior.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

# run NAME MODEL COMMAND THREADS [env ...] [-- flags]: in $WORK/NAME; returns the program's exit status
run() {
  local name="$1" model="$2" command="$3" threads="$4"; shift 4
  local envs=() flags=()
  while [ $# -gt 0 ] && [ "$1" != "--" ]; do envs+=("$1"); shift; done
  [ $# -gt 0 ] && shift && flags=("$@")
  mkdir -p "$WORK/$name/output" "$WORK/$name/checks" "$WORK/$name/data"
  cp "$HERE/../potential_background/models/data/swave.dat" "$WORK/$name/data/swave.dat"
  cp "$model" "$WORK/$name/m.azr"
  (cd "$WORK/$name" && env OMP_NUM_THREADS="$threads" ${envs[@]+"${envs[@]}"} $(guard_command 600) "$AZURE2_BIN" \
     "$command" ${flags[@]+"${flags[@]}"} m.azr > run.log 2>&1)
}
extrap() { echo "$WORK/$1/output/AZUREOut_aa=1_R=1.extrap"; }
edit() { python3 -I "$HERE/edit.py" "$@"; }
compare() { python3 -I "$HERE/compare.py" "$@" 2>&1; }

S0='wave            l 0 J 1/2 depth 67.5 MeV background interior boundary 0.0'
P1='wave            l 1 J 1/2 depth 81.815179 MeV background interior boundary 0.0'
D5='wave            l 2 J 5/2 depth 69.0 MeV background interior boundary 0.0'
S_TERMS=' absorption 3 MeV absorption_width 1.8 fm'
P_TERMS=' depth_slope -0.5 depth_reference 1 MeV'
D_TERMS=' absorption 5 MeV absorption_onset 1.5 MeV absorption_rise 1 MeV'

# ---- 1. against the complex potential
run absorb "$HERE/models/absorb.azr" extrapolate 1
if res="$(compare "$(extrap absorb)" "$HERE/data/reference.csv" 1e-4 1e-4)"; then
  ok "absorption and depth slope = the complex potential (make_reference.py): $res"
else
  bad "against make_reference.py: $res"; tail -3 "$WORK/absorb/run.log"
fi

# ---- 2. and 3. the project without the terms; terms that do not act
edit "$HERE/models/absorb.azr" "$WORK/plain.azr" "$S0$S_TERMS" "$S0" "$P1$P_TERMS" "$P1" "$D5$D_TERMS" "$D5"
edit "$HERE/models/absorb.azr" "$WORK/zero.azr" "$S0$S_TERMS" "$S0 absorption 0 MeV depth_slope 0" \
  "$P1$P_TERMS" "$P1 depth_slope 0 depth_reference 1 MeV" "$D5$D_TERMS" "$D5 absorption 0 MeV absorption_onset 1.5 MeV"
edit "$HERE/models/absorb.azr" "$WORK/donly.azr" "$S0$S_TERMS" "$S0" "$P1$P_TERMS" "$P1"
for n in plain zero donly; do run "$n" "$WORK/$n.azr" extrapolate 1; done
if res="$(compare "$(extrap absorb)" "$(extrap plain)" --differ 1.5)"; then
  ok "the terms act: $res"
else
  bad "the terms should change the cross sections above 1.5 MeV: $res"
fi
if res="$(compare "$(extrap zero)" "$(extrap plain)" --same)"; then
  ok "absorption 0 and depth_slope 0 change nothing: $res"
else
  bad "absorption 0 / depth_slope 0 against the project without them: $res"; tail -3 "$WORK/zero/run.log"
fi
if res="$(compare "$(extrap donly)" "$(extrap plain)" --same 1.25)" &&
   res2="$(compare "$(extrap donly)" "$(extrap plain)" --differ 1.5)"; then
  ok "below the onset nothing changes ($res); above it: $res2"
else
  bad "the onset at 1.5 MeV: ${res:-} ${res2:-}"
fi

# ---- 4. a level on top of the absorptive s wave: (a) in Brune's parameters against the reference
edit "$HERE/models/absorb.azr" "$WORK/level.azr" '0.5 1        40 1 1 1 1 0 2 1 1             0 0.5' \
  '0.5 1        4.0 1 1 1 1 0 2 1 1        5e+05 0.5'
run level "$WORK/level.azr" extrapolate 1
if res="$(compare "$(extrap level)" "$HERE/data/reference_level.csv" 1e-4 1e-4)" &&
   res2="$(compare "$(extrap level)" "$(extrap absorb)" --differ 0)"; then
  ok "a level by observed energy and width on the absorptive wave = make_reference.py --level: $res"
else
  bad "the level in Brune's parameters: ${res:-} ${res2:-}"; tail -3 "$WORK/level/run.log"
fi

# ---- 4. (b) gradient: a free 1/2+ level on top of the absorptive s wave
edit "$HERE/../potential_background/models/fit_level.azr" "$WORK/fit.azr" \
  'wave            l 0 J 1/2 depth 77.0 MeV background interior boundary 0.0' \
  'wave            l 0 J 1/2 depth 77.0 MeV background interior boundary 0.0 absorption 3 MeV absorption_width 1.8 fm depth_slope 0.2'
run grad "$WORK/fit.azr" fit 2 AZURE_GRAD_CHECK=exit -- --use-gradient
worst="$(awk '/^\[grad-check\] idx / { for (i = 1; i <= NF; i++) if ($i == "rel") print $(i + 1) }' "$WORK/grad/run.log" |
         sort -g | tail -1)"
n="$(grep -c '^\[grad-check\] idx ' "$WORK/grad/run.log")"
if [ "$n" = 2 ] && awk -v w="$worst" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 < 1e-6) }'; then
  ok "analytic gradient = finite differences on 2 parameters of a level on the absorptive wave (worst relative $worst)"
else
  bad "gradient check: $n parameters, worst relative ${worst:-none}"; tail -3 "$WORK/grad/run.log"
fi

# ---- 5. threads
run t3 "$HERE/models/absorb.azr" extrapolate 3
if res="$(compare "$(extrap absorb)" "$(extrap t3)" --same)"; then
  ok "1 and 3 threads: $res"
else
  bad "1 and 3 threads: $res"
fi

# ---- 6. refusals
edit "$HERE/models/absorb.azr" "$WORK/rroute.azr" 'true #Perform A-Matrix Calculation' 'false #Perform A-Matrix Calculation'
run rroute "$WORK/rroute.azr" extrapolate 1 -- --no-ignore-externals; st=$?
if [ "$st" -ne 0 ] && grep -q "ERROR (E_POTENTIAL_WAVE): .*absorption or depth_slope inside the channel radius, and the R-matrix route" "$WORK/rroute/run.log"; then
  ok "the R-matrix route is refused with the reason"
else
  bad "the R-matrix route should be refused (status $st): $(grep -m1 ERROR "$WORK/rroute/run.log")"
fi
edit "$HERE/models/absorb.azr" "$WORK/noshift.azr" 'format=3' 'format=3
use_brune=0
use_shift=0'
run noshift "$WORK/noshift.azr" extrapolate 1; st=$?
if [ "$st" -ne 0 ] && grep -q "ERROR (E_POTENTIAL_WAVE): .*use_shift=0" "$WORK/noshift/run.log"; then
  ok "use_shift=0 is refused with the reason"
else
  bad "use_shift=0 should be refused (status $st): $(grep -m1 ERROR "$WORK/noshift/run.log")"
fi
# a run that computes external capture (the capture model of tests/potential_capture, one entrance wave absorptive)
edit "$HERE/../potential_capture/models/capture_a40.azr.in" "$WORK/ec.azr" \
  'wave            l 2 J 3/2 depth 66.0 MeV background interior boundary 0.0 capture interior' \
  'wave            l 2 J 3/2 depth 66.0 MeV background interior boundary 0.0 absorption 1 MeV'
mkdir -p "$WORK/ec/data" && cp "$HERE/../potential_capture/models/data/gs_pseudo.dat" "$WORK/ec/data/"
run ec "$WORK/ec.azr" extrapolate 1; st=$?
if [ "$st" -ne 0 ] && grep -q "ERROR (E_POTENTIAL_WAVE): .*the run computes external capture" "$WORK/ec/run.log"; then
  ok "a run with external capture is refused with the reason"
else
  bad "external capture with an absorptive wave should be refused (status $st): $(grep -m1 ERROR "$WORK/ec/run.log")"
fi
refused() {  # refused LABEL WORDS OLD NEW: --validate of the edited project names E_POTENTIAL_WAVE with WORDS
  edit "$HERE/models/absorb.azr" "$WORK/v.azr" "$3" "$4"
  local out; out="$("$AZURE2_BIN" --validate "$WORK/v.azr" 2>&1)"
  if grep -q "E_POTENTIAL_WAVE" <<< "$out" && grep -q "$2" <<< "$out"; then ok "--validate refuses $1"
  else bad "--validate should refuse $1: $(grep -m1 -i "error" <<< "$out")"; fi
}
refused "absorption without background" "needs background interior" "$S0$S_TERMS" \
  'wave            l 0 J 1/2 depth 67.5 MeV absorption 3 MeV'
refused "absorption_rise without an onset" "absorption_rise is the width of the rise above an onset" "$S0$S_TERMS" \
  "$S0 absorption 3 MeV absorption_rise 1 MeV"
refused "absorption_above together with absorption_onset" "both give the onset" "$S0$S_TERMS" \
  "$S0 absorption 3 MeV absorption_above h+4He absorption_onset 1 MeV"
refused "a negative W0" "must not be negative" "$S0$S_TERMS" "$S0 absorption -3 MeV"
refused "absorption with subtract" "not built together with subtract" "$S0$S_TERMS" \
  "$S0 subtract 0 absorption 3 MeV"
refused "absorption_width without absorption" "belongs to an absorption" "$S0$S_TERMS" "$S0 absorption_width 1.8 fm"

# ---- 7. absorption_above: the onset from a pair's threshold (here the wave's own pair: channel energy 0)
edit "$HERE/models/absorb.azr" "$WORK/above.azr" "$S0$S_TERMS" "$S0$S_TERMS absorption_above h+4He"
run above "$WORK/above.azr" extrapolate 1
if res="$(compare "$(extrap above)" "$(extrap absorb)" --same)"; then
  ok "absorption_above the wave's own pair = no onset at positive energies: $res"
else
  bad "absorption_above h+4He: $res"; tail -3 "$WORK/above/run.log"
fi

[ "$failures" -eq 0 ] && echo "absorptive_interior: PASS" || echo "absorptive_interior: $failures FAILED"
exit $((failures > 0))
