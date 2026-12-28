#!/usr/bin/env bash
#
# Secondary gamma rays following particle emission (UPOS segments; Brune and deBoer, PRC 102, 024628 (2020)),
# 13C + alpha in 17O (models from make_models.py (deleted; README.md: how the models were made)):
#
#   (a) n + 16O(6.13, 3-): two exit channel spins (5/2, 7/2).  The E3 gamma angular distribution of a single level
#       against a substate calculation that uses neither Eq. (22) nor R_k (truth.py): the 5/2-7/2 interference with
#       both signs of the 7/2 amplitude, a zero 7/2 width, and l' = 1 and 3 together;
#   (b) alpha + 13C(3.68, 3/2-), M1/E2 mixing (delta = -0.094): Eqs. (4) and (7);
#   (c) two levels into one exit channel spin (J1 != J2 interference): unchanged from the engine before the fix
#       of the channel-spin pairing (expected/twolevel_pre_fix.out, dev 6c6932d);
#   (d) analytic gradient and Jacobian-path gradient = finite differences on a two-level model with UPOS data in
#       both channel spins (AZURE_GRAD_CHECK);
#   (e) with a second binary: the non-UPOS segments of the same models (angle-integrated and particle angular
#       distributions) are byte-identical between the two builds.
#
#   ./tests/secondary_gamma/check.sh path/to/AZURE2 [path/to/reference/AZURE2]

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2 [reference AZURE2]}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
REF_BIN="${2:-}"
[ -n "$REF_BIN" ] && REF_BIN="$(cd "$(dirname "$REF_BIN")" && pwd)/$(basename "$REF_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PYTHON="$(command -v python3 || command -v python || true)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/secondary_gamma.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

# run BIN DIR MODEL MODE [FLAGS] [ENV...] -> $WORK/DIR
run() {
  local bin="$1" dir="$WORK/$2" model="$3" command="$4" flags="${5:-}"
  shift 5 2> /dev/null || shift $#
  mkdir -p "$dir/output" "$dir/checks"
  cp "$HERE/models/$model.azr" "$dir/t.azr"
  cp -r "$HERE/models/data" "$dir/"
  # shellcheck disable=SC2086
  (cd "$dir" && for kv in "$@"; do export "$kv"; done
   run_limited 300 "$bin" "$command" $flags --no-gui t.azr > run.log 2>&1)
}

MODELS="spin2_plus spin2_minus spin2_zero spin2_multil mixing twolevel"
for m in $MODELS; do
  run "$AZURE2_BIN" "$m" "$m" calculate ""
  ls "$WORK/$m/output/"AZUREOut_* > /dev/null 2>&1 || { bad "$m: no output"; tail -15 "$WORK/$m/run.log"; }
done

# ---- (a)-(c) ---------------------------------------------------------------------------------------------------
if [ -n "$PYTHON" ] && "$PYTHON" -c "import numpy" > /dev/null 2>&1; then
  "$PYTHON" "$HERE/verify.py" "$WORK" || failures=$((failures + $?))
else
  echo "  skip  (a)-(c): no python3 with numpy"
fi

# ---- (d) gradients ---------------------------------------------------------------------------------------------
run "$AZURE2_BIN" grad grad fit "--use-gradient" AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_H=1e-7
awk '/^\[grad-check\] idx / { idx = $3; a = f = ""; j = "-"
       for (i = 4; i <= NF; i++) { if ($i == "analytic") a = $(i + 1); if ($i == "fd") f = $(i + 1); if ($i == "jacobian") j = $(i + 1) }
       print idx, a, f, j }' "$WORK/grad/run.log" | sort -n > "$WORK/grad.rows"
nrows="$(wc -l < "$WORK/grad.rows" | tr -d ' ')"
if [ "$nrows" -lt 10 ]; then
  bad "(d) gradient check listed $nrows parameters"; grep -i "grad\|error" "$WORK/grad/run.log" | sed -n '1,5p'
else
  worst="$(awk '{ a = $2 < 0 ? -$2 : $2; if (a > m) m = a; g[NR] = $2; f[NR] = $3; j[NR] = $4 }
             END { for (i = 1; i <= NR; i++) { d = g[i] - f[i]; if (d < 0) d = -d; e = j[i] - f[i]; if (e < 0) e = -e
                                               if (d > w) w = d; if (j[i] != "-" && e > w) w = e }
                   printf "%.2e", w / m }' "$WORK/grad.rows")"
  if awk -v w="$worst" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 <= 1e-5) }'; then
    ok "(d) adjoint and Jacobian-path gradients = finite differences, $nrows parameters, worst $worst of the largest"
  else
    bad "(d) gradient vs finite differences, worst $worst of the largest (> 1e-5)"
  fi
fi

# ---- (e) non-UPOS segments byte-identical to a reference build ----------------------------------------------
if [ -n "$REF_BIN" ]; then
  for m in spin2_plus spin2_multil mixing; do
    run "$REF_BIN" "ref_$m" "$m" calculate ""
    f="$(basename "$(ls "$WORK/$m/output/"AZUREOut_* | sed -n 1p)")"
    if [ "$(tail -n +14 "$WORK/$m/output/$f" | tr -d '\r')" = "$(tail -n +14 "$WORK/ref_$m/output/$f" | tr -d '\r')" ]; then  # no cmp on the Windows runners
      ok "(e) $m: angle-integrated and particle angular distribution byte-identical to the reference build"
    else
      bad "(e) $m: non-UPOS segments differ from the reference build"
    fi
  done
fi

# ---- (f) a multipolarity that cannot connect the two spins is refused ------------------------------------------
# twolevel: 13C(3.68, 3/2-) -> 1/2-, so L = 1 and 2 couple and nothing else does.  Before the check every R_k was 0
# and the data set 0 at every angle without a word (with delta, the L + 1 part vanished silently).
variant() {  # <dir> <secondary_gamma value> -> $WORK/<dir>/t.azr, run with calculate
  mkdir -p "$WORK/$1/output" "$WORK/$1/checks"
  cp -r "$HERE/models/data" "$WORK/$1/"
  awk -v v="$2" '/secondary_gamma/ { print "    secondary_gamma " v; next } { print }' "$HERE/models/twolevel.azr" \
    > "$WORK/$1/t.azr"
  (cd "$WORK/$1" && run_limited 300 "$AZURE2_BIN" calculate --no-gui t.azr > run.log 2>&1)
}
refused() {  # <dir> <secondary_gamma value> <text of the ERROR>
  variant "$1" "$2"
  if grep -q "^ERROR: segment #1 (secondary_gamma, exit pair 6): $3" "$WORK/$1/run.log" &&
    [ -z "$(ls "$WORK/$1/output")" ]; then
    ok "(f) secondary_gamma $2: refused"
  else
    bad "(f) secondary_gamma $2: not refused ('$3' missing, or output written)"
    tail -n 5 "$WORK/$1/run.log" | sed 's/^/        /'
  fi
}
refused f_L3 "L 3 Ic 1/2 delta 0" "L = 3 does not couple the decaying state's J = 1.5 to Ic = 0.5"
refused f_L2d "L 2 Ic 1/2 delta 0.5" "delta mixes L + 1 = 3, which does not couple J = 1.5 to Ic = 0.5"
refused f_Ic "L 1 Ic 1 delta 0" "L = 1 does not couple the decaying state's J = 1.5 to Ic = 1"
variant f_L2 "L 2 Ic 1/2 delta 0"
if [ -s "$WORK/f_L2/output/chiSquared.out" ] && ! grep -q "^ERROR" "$WORK/f_L2/run.log"; then
  ok "(f) secondary_gamma L 2 Ic 1/2 delta 0 (allowed) runs"
else
  bad "(f) the allowed L 2 did not run"
fi

# ---- (g) a sum whose terms have their own secondary gamma rays -------------------------------------------------
# twolevel with the n + 16O(6.13, 3-) channels of spin2_multil on its 5/2+ level: two residual states whose gamma
# rays have different multipolarities (3/2- -> 1/2-, M1/E2; 3- -> 0+, E3).  A sum with `secondary_gamma term <n>`
# must be the two data sets added; one secondary_gamma for both terms cannot describe it and is refused.
G="$WORK/g"
mkdir -p "$G"
cp "$HERE/models/data/twolevel_upos2.dat" "$G/t.dat"
awk 'NR == FNR { if (NF > 20 && $6 == 5) extra[++n] = $0; next }
     /^<data>/ { exit }
     { print }
     NF > 20 && $1 == 2.5 && $6 == 6 && $8 == 6 && !done { for (i = 1; i <= n; i++) print extra[i]; done = 1 }' \
  "$HERE/models/spin2_multil.azr" "$HERE/models/twolevel.azr" > "$G/head.txt"
RA='13C(a,a)13C[3.6845]'
RB='13C(a,n)16O[6.12989]'
GA='secondary_gamma L 1 Ic 1/2 delta -0.094'
GB='secondary_gamma L 3 Ic 0 delta 0'
dataset() {  # <name> <reaction> <secondary line> [<secondary line>]
  printf 'dataset %s\n    reaction %s\n    quantity dsigma_domega\n    unit b/sr\n    %s\n' "$1" "$2" "$3"
  [ -n "${4:-}" ] && printf '    %s\n' "$4"
  printf '    file t.dat\n    columns E_lab[MeV] theta_cm[deg] value error\n    energy_window 5.904580 6.366143 MeV\n'
  printf '    angle_window 0 180 deg\n    norm 1 fixed\n\n'
}
project() {  # <dir> <data sets...>: $WORK/<dir>/t.azr
  local dir="$WORK/$1"
  shift
  mkdir -p "$dir/output" "$dir/checks"
  cp "$G/t.dat" "$dir/"
  { cat "$G/head.txt"; echo "<data>"; cat; echo "</data>"
    printf '<extrapolations>\n</extrapolations>\n<targets>\n</targets>\n'; } > "$dir/t.azr"
  (cd "$dir" && run_limited 300 "$AZURE2_BIN" calculate --no-gui t.azr > run.log 2>&1)
}
{ dataset a "$RA" "$GA"; dataset b "$RB" "$GB"
  dataset s "$RA + $RB" "${GA/secondary_gamma/secondary_gamma term 1}" "${GB/secondary_gamma/secondary_gamma term 2}"
  dataset s_shared "$RA + $RB" "$GA" "${GB/secondary_gamma/secondary_gamma term 2}"
  dataset s_rev "$RB + 0.5 * $RA" "$GB" "${GA/secondary_gamma/secondary_gamma term 2}"; } | project g_sum
if [ -s "$WORK/g_sum/output/AZUREOut_aa=2_R=6.out" ] && [ -s "$WORK/g_sum/output/AZUREOut_aa=2_R=5.out" ]; then
  # the file of exit pair 6 holds a, s, s_shared in that order; that of pair 5 holds b, s_rev (blank lines between)
  worst="$(awk 'function isnum(x) { return x ~ /^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$/ }
    FNR == 1 { f++; blk = 0; row = 0; open = 0 }
    NF > 5 && isnum($4) { if (!open) { blk++; row = 0; open = 1 } v[f, blk, ++row] = $4; rows = row; next }
    { open = 0 }
    function rel(x, y) { d = (x - y) / y; return d < 0 ? -d : d }
    END { w = 0
      for (i = 1; i <= rows; i++) {
        a = v[1, 1, i]; s = v[1, 2, i]; sh = v[1, 3, i]; b = v[2, 1, i]; r = v[2, 2, i]
        if (!(a > 0 && b > 0 && s > 0 && sh > 0 && r > 0)) { print "nan"; exit }
        if (rel(s, a + b) > w) w = rel(s, a + b)
        if (rel(sh, a + b) > w) w = rel(sh, a + b)
        if (rel(r, b + 0.5 * a) > w) w = rel(r, b + 0.5 * a)
      }
      printf "%.2e %d", w, rows }' "$WORK/g_sum/output/AZUREOut_aa=2_R=6.out" \
    "$WORK/g_sum/output/AZUREOut_aa=2_R=5.out")"
  if awk -v w="${worst% *}" 'BEGIN { exit !(w ~ /^[0-9.]+e[-+][0-9]+$/ && w + 0 < 1e-9) }'; then
    ok "(g) sums with a secondary gamma ray per term = the terms added (${worst#* } points, worst ${worst% *})"
  else
    bad "(g) sums with a secondary gamma ray per term differ from the terms added (worst, points: $worst)"
  fi
else
  bad "(g) the sums with a secondary gamma ray per term did not run"
  tail -n 5 "$WORK/g_sum/run.log" | sed 's/^/        /'
fi
g_refused() {  # <dir> <text the log must hold> <what>; the data sets on stdin
  project "$1"
  if grep -q "$2" "$WORK/$1/run.log" && [ -z "$(ls "$WORK/$1/output")" ]; then ok "(g) $3: refused"
  else
    bad "(g) $3: not refused ('$2' missing, or output written)"
    tail -n 5 "$WORK/$1/run.log" | sed 's/^/        /'
  fi
}
dataset s "$RA + $RB" "$GA" | g_refused g_one "(secondary_gamma, exit pair 5): L = 1 does not couple" \
  "one secondary_gamma that the second term's spins cannot take"
dataset s "$RA + $RB" "$GA" "${GB/secondary_gamma/secondary_gamma term 3}" | g_refused g_three \
  "E_OUT_OF_RANGE.*term 3: the reaction has 2 terms" "a term the reaction has not"
dataset s "$RA + $RB" "${GB/secondary_gamma/secondary_gamma term 2}" "${GB/secondary_gamma/secondary_gamma term 2}" |
  g_refused g_twice "E_FIELD_TWICE.*two secondary_gamma lines for term 2" "two lines for one term"
dataset s "$RA + $RB" "${GB/secondary_gamma/secondary_gamma term 2}" | g_refused g_missing \
  "E_NOT_BUILT.*term 1 has no secondary gamma ray" "a term left without a secondary gamma ray"

# ---- (h) the gamma ray of a lower state fed through an unobserved gamma ray --------------------------------------
# spin2_plus, 16O(6.13, 3-): the observed gamma ray is that of a state of spin via_J which the 3- state feeds by a
# photon of multipolarity via_L (the statistical tensors times the deorientation coefficient U_k).
feeding() {  # <dir> <secondary_gamma value>: spin2_plus with it, run with calculate
  mkdir -p "$WORK/$1/output" "$WORK/$1/checks"
  cp -r "$HERE/models/data" "$WORK/$1/"
  awk -v v="$2" '/secondary_gamma/ { print "    secondary_gamma " v; next } { print }' "$HERE/models/spin2_plus.azr" \
    > "$WORK/$1/t.azr"
  (cd "$WORK/$1" && run_limited 300 "$AZURE2_BIN" calculate --no-gui t.azr > run.log 2>&1)
}
feeding h_pure "L 2 Ic 0 delta 0 via_J 2 via_L 1"
feeding h_fed_mixed "L 2 Ic 0 delta 0 via_J 2 via_L 1 via_delta 0.7"
feeding h_observed_mixed "L 1 Ic 2 delta 0.3 via_J 3 via_L 1"
if [ -n "$PYTHON" ] && "$PYTHON" -c "import numpy" > /dev/null 2>&1; then
  "$PYTHON" "$HERE/verify.py" "$WORK" cascade || failures=$((failures + $?))
else
  echo "  skip  (h) distributions: no python3 with numpy"
fi
h_refused() {  # <dir> <secondary_gamma value> <text the log must hold>
  feeding "$1" "$2"
  if grep -q "$3" "$WORK/$1/run.log" && [ -z "$(ls "$WORK/$1/output")" ]; then ok "(h) secondary_gamma $2: refused"
  else
    bad "(h) secondary_gamma $2: not refused ('$3' missing, or output written)"
    tail -n 5 "$WORK/$1/run.log" | sed 's/^/        /'
  fi
}
h_refused h_no_feed "L 2 Ic 0 delta 0 via_J 1 via_L 1" \
  "via_L = 1 does not couple the residual state's J = 3 to via_J = 1"
h_refused h_no_mix "L 2 Ic 0 delta 0 via_J 2 via_L 5 via_delta 0.2" \
  "via_delta mixes via_L + 1 = 6, which does not couple J = 3"
h_refused h_no_decay "L 3 Ic 0 delta 0 via_J 2 via_L 1" "L = 3 does not couple the decaying state's J = 2 to Ic = 0"
h_refused h_half "L 2 Ic 0 delta 0 via_J 2" "E_PART_MISSING.*via_J and via_L go together"
# a line also fed from above: the direct gamma ray plus a branching times the fed one, two terms of one exit pair
{ dataset direct "$RB" "$GB"
  dataset fed "$RB" "secondary_gamma L 2 Ic 0 delta 0 via_J 2 via_L 1"
  dataset both "$RB + 0.363 * $RB" "$GB" "secondary_gamma term 2 L 2 Ic 0 delta 0 via_J 2 via_L 1"; } | project h_sum
if [ -s "$WORK/h_sum/output/AZUREOut_aa=2_R=5.out" ]; then
  worst="$(awk 'function isnum(x) { return x ~ /^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$/ }
    NF > 5 && isnum($4) { if (!open) { blk++; row = 0; open = 1 } v[blk, ++row] = $4; rows = row; next }
    { open = 0 }
    END { w = 0
      for (i = 1; i <= rows; i++) {
        want = v[1, i] + 0.363 * v[2, i]
        if (!(want > 0 && v[3, i] > 0)) { print "nan"; exit }
        d = (v[3, i] - want) / want; if (d < 0) d = -d
        if (d > w) w = d
      }
      printf "%.2e", w }' "$WORK/h_sum/output/AZUREOut_aa=2_R=5.out")"
  if awk -v w="$worst" 'BEGIN { exit !(w ~ /^[0-9.]+e[-+][0-9]+$/ && w + 0 < 1e-9) }'; then
    ok "(h) a line and 0.363 of the same line fed from above, in one sum = the two added (worst $worst)"
  else
    bad "(h) the sum of a line and its fed part differs from the two added (worst $worst)"
  fi
else
  bad "(h) the sum of a line and its fed part did not run"
  tail -n 5 "$WORK/h_sum/run.log" | sed 's/^/        /'
fi

echo
[ "$failures" -eq 0 ] && echo "secondary_gamma: PASS" || echo "secondary_gamma: $failures FAILURE(S)"
exit "$failures"
