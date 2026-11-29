#!/usr/bin/env bash
#
# x errors of the data (the field energy_error of a dataset record; user guide x_errors.rst, src/EffectiveVariance.cpp):
# the residual of a point with an energy uncertainty sigma_E is divided by sqrt(dy^2 + V_x), V_x the variance of the
# prediction over a Gaussian of width sigma_E by the three-point rule (inference/EffectiveVariance.h), frozen inside a
# fit pass.  Model: tests/upgrade/T1 (12C(p,g) capture cap_g0 across the 1/2+ resonance at E_lab = 0.46 MeV).
#   (a) an energy_error[keV] column without the field is not read: every output byte for byte that of the file
#       without the column (the switch is off by default);
#   (b) energy_error constant 3 keV: the capture rows of AZUREOut gain three columns (sigma_E c.m., sqrt(V_x), the
#       effective error), the other data sets keep nine, the data set's chi^2 falls;
#   (c) V_x against the model at E -+ sqrt3 sigma computed another way: two runs with the data set shifted by a fixed
#       offset -+ sqrt3 x 3 keV, the three-point variance formed here from their AZUREOut columns (1e-6);
#   (d) the same sigma as a column of the file and as percent of E (a column holding p E) give the chi^2 of the
#       constant and of the percent form (1e-9);
#   (e) frames: the data given as E_cm with sigma_cm, and as E_lab with sigma_lab = sigma_cm (m1 + m2)/m2, give one
#       chi^2 (1e-7);
#   (f) refusals of E_ENERGY_ERROR (--validate): 'column' without the column, a covariance file, a negative sigma;
#   (g) the analytic gradient with the variances frozen agrees with finite differences (AZURE_GRAD_CHECK, a free norm);
#   (h) one thread and four give the same outputs;
#   (i) a fit runs passes, says how many and the last change; --x-error-passes=1 runs one.
# Shown to fail: with the outer node of both sides taken as E - sqrt3 sigma (Segment::UpdatePointEnergyWithShift)
# (c) fails; with LabError in place of FitError in PointResidual (b) and (d) fail and (g) reports the norm.
#
#   ./tests/x_errors/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
SRC="$HERE/../upgrade/T1"
. "$HERE/../lib/edit_guard.sh"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/x_errors.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
total() { awk '/^Total-Chi-Squared:/ { print $2 }' "$1/output/chiSquared.out" 2>/dev/null; }
segchi() { awk -F, -v s="$2" '$1 == s { print $2 }' "$1/output/chiSquared.out" 2>/dev/null; }
close() { awk -v a="$1" -v b="$2" -v t="$3" 'BEGIN { if (a !~ /^ *[-+]?[.0-9]/ || b !~ /^ *[-+]?[.0-9]/) exit 1; d = a - b; if (d < 0) d = -d; s = (a < 0 ? -a : a); exit !(d <= t * (s > 1e-300 ? s : 1)) }'; }

# new DIR: a copy of T1 to edit
new() { mkdir -p "$WORK/$1/output" "$WORK/$1/checks"; cp -r "$SRC/data" "$WORK/$1/"; cp "$SRC/T1.azr" "$WORK/$1/t.azr"; }
# capfield FIELD FILE: FIELD added to the record cap_g0 (after its norm line)
capfield() { awk -v f="$1" '{ print } /^dataset cap_g0$/ { c = 1 } c && /^    norm / { print "    " f; c = 0 }' "$2"; }
# capsub OLD NEW FILE: a line of the record cap_g0 replaced
capsub() { awk -v o="$1" -v n="$2" '/^dataset / { c = ($2 == "cap_g0") } c && $0 == o { print n; next } { print }' "$3"; }
run() { (cd "$WORK/$1" && "$AZURE2_BIN" "$2" --no-gui ${3:-} t.azr > run.log 2>&1); }
# capout DIR: the rows of cap_g0, the first block of its AZUREOut file (the capture data sets to the ground state share it)
capout() { awk 'NF == 0 { if (n) done = 1; next } !done { print; n++ }' "$WORK/$1/output/AZUREOut_aa=1_R=2.out" > "$WORK/$1/cap.out"; echo "$WORK/$1/cap.out"; }

echo "x_errors: $AZURE2_BIN"
new base; run base calculate

# (a) a column that is not switched on
new col_off
awk 'NR > 2 && $0 !~ /^#/ && NF >= 4 { printf "%s %s %s %s 0.003\n", $1, $2, $3, $4; next } { print }' "$SRC/data/cap_g0.dat" > "$WORK/col_off/data/cap_g0.dat"
edited "$WORK/col_off/t.azr" "$WORK/col_off/t.azr" capsub '    columns        E_lab[MeV] _ value error' '    columns        E_lab[MeV] _ value error energy_error[MeV]' || bad "(a) edit"
run col_off calculate
same=1; for f in "$WORK/base/output/"*; do cmp -s "$f" "$WORK/col_off/output/$(basename "$f")" || { same=0; echo "    differs: $(basename "$f")"; }; done
[ "$same" = 1 ] && [ -n "$(total "$WORK/base")" ] && ok "(a) an energy_error column without the field changes no output" || bad "(a) outputs differ"

# (b) constant
new const
edited "$WORK/const/t.azr" "$WORK/const/t.azr" capfield 'energy_error   constant 3 keV' || bad "(b) edit"
run const calculate
c12="$(capout const)"; n12="$(awk 'NF > 0 && NF != 12' "$c12" | wc -l)"; n9="$(awk 'NF > 0 && NF != 9' "$WORK/const/output/AZUREOut_aa=1_R=1_angle=90.out" 2>/dev/null | wc -l)"
cb="$(segchi "$WORK/base" 7)"; cc="$(segchi "$WORK/const" 7)"
if [ "$n12" = 0 ] && [ "$(wc -l < "$c12")" -ge 40 ] && [ "$n9" = 0 ] && grep -q "x errors: effective variances of 48 point" "$WORK/const/run.log" &&
   awk -v a="$cb" -v b="$cc" 'BEGIN { exit !(a ~ /^ *[-+]?[.0-9]/ && b ~ /^ *[-+]?[.0-9]/ && b + 0 > 0 && b + 0 < a + 0) }'; then
  ok "(b) constant 3 keV: 12 columns for cap_g0, 9 elsewhere; its chi^2 $cb -> $cc"
else bad "(b) rows not of 12 ($n12) or 9 ($n9) columns, or chi^2 $cb -> $cc"; fi

# (c) V_x from two shifted runs (a fixed offset of the lab energy, the energy-shift path)
d="$(awk 'BEGIN { printf "%.15g", sqrt(3) * 0.003 }')"
for side in lo hi; do
  new "$side"; s=$([ "$side" = lo ] && echo "-$d" || echo "$d")
  edited "$WORK/$side/t.azr" "$WORK/$side/t.azr" capfield "shift          offset $s MeV fixed" || bad "(c) edit"
  run "$side" calculate
done
worst="$(paste "$(capout base)" "$(capout lo)" "$(capout hi)" "$(capout const)" | awk '
  NF == 0 { next }
  { f0 = $4 / 1; fl = $13 / 1; fh = $22 / 1; m = (4 * f0 + fl + fh) / 6   # weights 2/3, 1/6, 1/6
    v = (4 * (f0 - m)^2 + (fl - m)^2 + (fh - m)^2) / 6; x = $38   # col 11 of the const file: sqrt(V_x), c.m.
    r = (sqrt(v) - x) / (sqrt(v) > 0 ? sqrt(v) : 1); if (r < 0) r = -r; if (r > w) w = r; n++ }
  END { if (n < 40) print "few"; else printf "%.3g", w }')"
awk -v w="$worst" 'BEGIN { exit !(w ~ /^ *[-+]?[.0-9]/ && w + 0 <= 1e-6) }' && ok "(c) sqrt(V_x) = the three-point spread of the model shifted by -+ sqrt3 sigma (worst $worst)" || bad "(c) worst relative difference $worst"

# (d) column and percent
new column
awk 'NR > 2 && $0 !~ /^#/ && NF >= 4 { printf "%s %s %s %s 3\n", $1, $2, $3, $4; next } { print }' "$SRC/data/cap_g0.dat" > "$WORK/column/data/cap_g0.dat"
edited "$WORK/column/t.azr" "$WORK/column/t.azr" capsub '    columns        E_lab[MeV] _ value error' '    columns        E_lab[MeV] _ value error energy_error[keV]' || bad "(d) edit"
edited "$WORK/column/t.azr" "$WORK/column/t.azr" capfield 'energy_error   column' || bad "(d) edit"
run column calculate
new pct; edited "$WORK/pct/t.azr" "$WORK/pct/t.azr" capfield 'energy_error   percent 0.8' || bad "(d) edit"; run pct calculate
new pctcol
awk 'NR > 2 && $0 !~ /^#/ && NF >= 4 { printf "%s %s %s %s %.15g\n", $1, $2, $3, $4, 0.008 * $1; next } { print }' "$SRC/data/cap_g0.dat" > "$WORK/pctcol/data/cap_g0.dat"
edited "$WORK/pctcol/t.azr" "$WORK/pctcol/t.azr" capsub '    columns        E_lab[MeV] _ value error' '    columns        E_lab[MeV] _ value error energy_error[MeV]' || bad "(d) edit"
edited "$WORK/pctcol/t.azr" "$WORK/pctcol/t.azr" capfield 'energy_error   column' || bad "(d) edit"
run pctcol calculate
if close "$(segchi "$WORK/column" 7)" "$cc" 1e-9 && close "$(segchi "$WORK/pctcol" 7)" "$(segchi "$WORK/pct" 7)" 1e-9 &&
   ! close "$(segchi "$WORK/pct" 7)" "$cc" 1e-3; then
  ok "(d) column = constant ($(segchi "$WORK/column" 7)), column p E = percent ($(segchi "$WORK/pct" 7))"
else bad "(d) column $(segchi "$WORK/column" 7) vs $cc, percent $(segchi "$WORK/pct" 7) vs $(segchi "$WORK/pctcol" 7)"; fi

# (e) frames: E_cm and sigma_cm against E_lab and sigma_lab (non-relativistic, T1's masses 1.00782503223 u, 12 u)
new cm
awk 'NR > 2 && $0 !~ /^#/ && NF >= 4 { printf "%.15g %s %s %s\n", $1 * 12 / 13.00782503223, $2, $3, $4; next } { print }' "$SRC/data/cap_g0.dat" > "$WORK/cm/data/cap_g0.dat"
scm="$(awk 'BEGIN { printf "%.15g", 3 * 12 / 13.00782503223 }')"
edited "$WORK/cm/t.azr" "$WORK/cm/t.azr" capsub '    columns        E_lab[MeV] _ value error' '    columns        E_cm[MeV] _ value error' || bad "(e) edit"
edited "$WORK/cm/t.azr" "$WORK/cm/t.azr" capsub '    energy_window  0.119999 2.000001 MeV' '    energy_window  0.1 1.9 MeV' || bad "(e) edit"
edited "$WORK/cm/t.azr" "$WORK/cm/t.azr" capfield "energy_error   constant $scm keV" || bad "(e) edit"
run cm calculate
close "$(segchi "$WORK/cm" 7)" "$cc" 1e-7 && ok "(e) E_cm with sigma_cm = E_lab with sigma_lab ($(segchi "$WORK/cm" 7))" || bad "(e) c.m. $(segchi "$WORK/cm" 7) vs lab $cc"

# (f) refusals
new ref1; edited "$WORK/ref1/t.azr" "$WORK/ref1/t.azr" capfield 'energy_error   column' || bad "(f) edit"
new ref2; edited "$WORK/ref2/t.azr" "$WORK/ref2/t.azr" capfield 'energy_error   constant 3 keV' || bad "(f) edit"
edited "$WORK/ref2/t.azr" "$WORK/ref2/t.azr" capfield 'covariance     data/none.cov' || bad "(f) edit"
new ref3; cp "$WORK/column/t.azr" "$WORK/ref3/t.azr"
awk 'NR > 2 && $0 !~ /^#/ && NF >= 4 { printf "%s %s %s %s %s\n", $1, $2, $3, $4, (n++ == 5 ? -1 : 3); next } { print }' "$SRC/data/cap_g0.dat" > "$WORK/ref3/data/cap_g0.dat"
r=0
for k in 1 2 3; do
  out="$(cd "$WORK/ref$k" && "$AZURE2_BIN" --validate t.azr 2>&1)"
  if grep -q "E_ENERGY_ERROR" <<< "$out"; then r=$((r + 1)); else echo "    ref$k: $(sed -n '1,3p' <<< "$out")"; fi
done
[ "$r" = 3 ] && ok "(f) E_ENERGY_ERROR for a missing column, a covariance file and a negative sigma" || bad "(f) $r of 3 refusals"

# (g) gradient with a free norm started off 1
new grad; cp "$WORK/const/t.azr" "$WORK/grad/t.azr"
edited "$WORK/grad/t.azr" "$WORK/grad/t.azr" awk '{ if (c && /^    norm           1 fixed$/) { print "    norm           1.05 fit"; c = 0; next } print } /^dataset cap_g0$/ { c = 1 }' || bad "(g) edit"
(cd "$WORK/grad" && AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=60 "$AZURE2_BIN" fit --use-gradient --no-gui t.azr > grad.log 2>&1)
line="$(grep -m1 'components with relative' "$WORK/grad/grad.log")"
if grep -q "norm 0/1" <<< "$line" && grep -q "energy 0/" <<< "$line" && grep -q "gamma 0/" <<< "$line"; then
  ok "(g) analytic gradient = finite differences with x errors ($(grep -o 'idx [0-9]* norm.*rel [-0-9.e+]*' "$WORK/grad/grad.log" | awk '{ print "norm rel", $NF }'))"
else bad "(g) ${line:-no grad-check line}"; fi

# (h) threads
new t1; cp "$WORK/const/t.azr" "$WORK/t1/t.azr"; (cd "$WORK/t1" && OMP_NUM_THREADS=1 "$AZURE2_BIN" calculate --no-gui t.azr > run.log 2>&1)
new t4; cp "$WORK/const/t.azr" "$WORK/t4/t.azr"; (cd "$WORK/t4" && OMP_NUM_THREADS=4 "$AZURE2_BIN" calculate --no-gui t.azr > run.log 2>&1)
same=1; for f in "$WORK/t1/output/"*; do cmp -s "$f" "$WORK/t4/output/$(basename "$f")" || same=0; done
[ "$same" = 1 ] && [ -s "$(capout t1)" ] && ok "(h) one thread and four: the same outputs" || bad "(h) outputs differ between 1 and 4 threads"

# (i) passes
run grad fit --use-gradient
p3="$(grep -o 'x errors: [0-9]* fit pass(es)' "$WORK/grad/run.log")"
new one; cp "$WORK/grad/t.azr" "$WORK/one/t.azr"; run one fit "--use-gradient --x-error-passes=1"
p1="$(grep -o 'x errors: [0-9]* fit pass(es)' "$WORK/one/run.log")"
if [ -n "$p3" ] && grep -q "last change of chi^2" "$WORK/grad/run.log" && [ "$p1" = "x errors: 1 fit pass(es)" ]; then
  ok "(i) '$p3' (default at most 3), '$p1' with --x-error-passes=1"
else bad "(i) passes: '$p3' / '$p1'"; fi

[ "$failures" = 0 ] && echo "x_errors: passed" || echo "x_errors: $failures failure(s)"
exit $((failures > 0))
