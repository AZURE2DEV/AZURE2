#!/usr/bin/env bash
#
# One effective temperature shared by several targets: a 'temperature' record in <targets>, named by the targets'
# Doppler field ('doppler free_gas <record>'), as a data set's norm names a 'normalization' record.  The targets that
# name it have ONE temperature parameter, <record>.value, with one prior; a target may still carry its own.
#
# Models (make_models.py, written into the work directory): the nuclei and levels of tests/sample_mixture_doppler;
# four samples of different areal densities (S1 a 238U + 12C mixture with a spread of its areal density, S2 the
# mixture under a beam spread, S3 238U alone, S4 238U alone under a capture yield).
#
#   (a) fixed: the record at 300 K = every target with its own 300 K (the largest relative difference of all output
#       numbers <= 1e-10; byte for byte here), also with two targets naming the record and two carrying their own;
#       the temperature matters (150 K moves the outputs); a temperature record nobody names is accepted without a
#       word, as a normalization record nobody names; with REF_AZURE2 (a build from before the record) the outputs
#       of the project without a record are byte-identical to it, and it refuses the record;
#   (b) fitted (310 K, prior 300 +- 5 K): the parameter file has one temperature row, TS.value (three rows
#       S<k>.doppler with own temperatures); the data chi^2 of each data set is the same, and
#       Total-Doppler-Chi-Squared is 4 = ((310 - 300)/5)^2 once, against 12 for three own temperatures and 8 for
#       two naming the record plus one own; AZURE_GRAD_CHECK (grids held): one doppler row, analytic = finite
#       differences, chi^2 with priors 8 below that of the own temperatures, and
#       d chi2/d TS.value = the sum of the three own derivatives minus the two priors' (2 x 0.8);
#       a target naming the record may be folded two ways (with and without the beam: two effects, one parameter),
#       which a target with its own fitted temperature may not (E_FOLD_CONFLICT, as before);
#       a fit of data made at 330 K with own fixed temperatures, one free record from 300 K without a prior,
#       converges to 330 K (0.5 K; the data's quadrature has 400 points, the fit's 100);
#   (c) refusals, the same from --validate, --describe and the run: a name no temperature record has, the name of
#       a beam, a record in MeV, a record at 0 K, a grid_max below the value, 'fit' after the record's name, a
#       value left out ('free_gas K fixed' is E_NOT_A_NUMBER as before, not a record named K), a temperature record
#       in <data>.
#
#   ./tests/shared_doppler_temperature/check.sh path/to/AZURE2
#   REF_AZURE2=path/to/reference/AZURE2 ./tests/shared_doppler_temperature/check.sh path/to/AZURE2

set -uo pipefail
# Byte-identical files without cmp (not in every MSYS2 image); \r stripped so a CRLF-writing build compares alike.
same_file() { [ -f "$2" ] && [ "$(tr -d '\r' < "$1")" = "$(tr -d '\r' < "$2")" ]; }
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
RUN="$(guard_command 900)"
PY="$(command -v python3 || command -v python)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/shared_doppler_temperature.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
# a must be a number: an empty string (a step failed) or nan is a failure, never 0
num='^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$'
le() { awk -v a="$1" -v b="$2" -v re="$num" 'BEGIN { exit !(a ~ re && a + 0 <= b + 0) }'; }
gt() { awk -v a="$1" -v b="$2" -v re="$num" 'BEGIN { exit !(a ~ re && a + 0 > b + 0) }'; }
# near A B TOL: |A - B| <= TOL, both numbers
near() { awk -v a="$1" -v b="$2" -v t="$3" -v re="$num" 'BEGIN { d = a - b; if (d < 0) d = -d; exit !(a ~ re && b ~ re && d <= t + 0) }'; }

"$PY" -I "$HERE/make_models.py" "$WORK/models" || { bad "models not built"; exit 1; }

# run NAME MODE [BIN [DIR]] -> $WORK/DIR (the status of the run)
run() {
  local dir="$WORK/${4:-$1}" bin="${3:-$AZURE2_BIN}" src="$WORK/models/$1.azr"
  [ -f "$src" ] || src="$src.in"
  mkdir -p "$dir/output" "$dir/checks"
  cp "$src" "$dir/t.azr"
  [ -d "$dir/data" ] || cp -r "$WORK/models/data" "$dir/data"
  (cd "$dir" && $RUN "$bin" "$2" --no-gui t.azr < /dev/null > run.log 2>&1)
}
cmp_() { "$PY" -I "$HERE/analyze.py" "$@" 2>&1; }

# ---------------------------------------------------------------- (a) fixed
for m in own_fixed shared_fixed mixed_fixed own_cold unused_fixed unused_norm; do
  run "$m" extrapolate || bad "$m: the run failed: $(grep -m1 ERROR "$WORK/$m/run.log" | cut -c1-200)"
done
equal() {  # equal WHAT A B
  local w files n identical
  read -r w files n identical <<< "$(cmp_ same "$WORK/$2" "$WORK/$3")"
  if le "$w" 1e-10 && gt "$n" 400; then ok "$1 (max rel $w over $n numbers of $files files; $identical byte-identical)"
  else bad "$1: max rel ${w:-?} (want <= 1e-10) over ${n:-0} numbers"; fi
}
equal "(a) the record at 300 K = every target with its own 300 K" shared_fixed own_fixed
equal "(a) two targets naming the record, two with their own 300 K: the same" mixed_fixed own_fixed
read -r w rest <<< "$(cmp_ same "$WORK/own_cold" "$WORK/own_fixed")"
if gt "$w" 1e-3; then ok "(a) the temperature is in what is compared: 150 K moves the outputs by up to $w"
else bad "(a) 150 K should move the outputs by more than 1e-3, not ${w:-nothing}"; fi
# the fixed record is no parameter, as a fixed own temperature
if same_file "$WORK/own_fixed/output/param.par" "$WORK/shared_fixed/output/param.par" &&
   ! grep -qE "TS[.]value|doppler" "$WORK/shared_fixed/output/param.par"; then
  ok "(a) a fixed record is not a parameter (param.par = that of the own fixed temperatures)"
else bad "(a) param.par of the fixed record differs from that of the own fixed temperatures"; fi
verdict="$(cd "$WORK/shared_fixed" && "$AZURE2_BIN" --validate t.azr 2>&1)"
described="$(cd "$WORK/shared_fixed" && "$AZURE2_BIN" --describe t.azr 2>&1)"; described_rc=$?
if grep -q "0 diagnostic(s), valid" <<< "$verdict" && [ "$described_rc" -eq 0 ]; then ok "(a) --validate and --describe accept the record"
else bad "(a) --validate: $(tail -1 <<< "$verdict"); --describe exit $described_rc"; fi
# a record nobody names: accepted, as a normalization record nobody names; the outputs are those without it
vt="$(cd "$WORK/unused_fixed" && "$AZURE2_BIN" --validate t.azr 2>&1)"
vn="$(cd "$WORK/unused_norm" && "$AZURE2_BIN" --validate t.azr 2>&1)"
if grep -q "0 diagnostic(s), valid" <<< "$vt" && grep -q "0 diagnostic(s), valid" <<< "$vn"; then
  ok "(a) a temperature record nobody names is valid without a diagnostic, as a normalization record nobody names"
else bad "(a) unused records: temperature '$(tail -1 <<< "$vt")', normalization '$(tail -1 <<< "$vn")'"; fi
equal "(a) the unused record (77 K, fit) changes nothing" unused_fixed own_fixed
if ! grep -q "TU.value" "$WORK/unused_fixed/output/param.par"; then ok "(a) the unused record is not a parameter"
else bad "(a) the unused record TU is in param.par"; fi

# ---------------------------------------------------------------- (b) fitted
for m in fit_own fit_shared fit_mixed fit_two_folds; do
  run "$m" calculate || bad "$m: the run failed: $(grep -m1 ERROR "$WORK/$m/run.log" | cut -c1-200)"
done
field() { awk -v key="$2" '{ sub(/\r$/, ""); for (i = 1; i < NF; i++) if ($i == key) print $(i + 1) }' "$WORK/$1/output/chiSquared.out"; }
rows() { awk -F, '{ sub(/\r$/, "") } /^[0-9]+,/ { printf "%s:%s:%s ", $1, $2, $3 }' "$WORK/$1/output/chiSquared.out"; }
temps() { awk '{ sub(/\r$/, "") } $1 ~ /[.]doppler$/ || $1 ~ /^T[A-Z][.]value$/ { printf "%s ", $1 }' "$WORK/$1/output/param.par"; }
if [ "$(temps fit_shared)" = "TS.value " ] && [ "$(temps fit_own)" = "S1.doppler S2.doppler S3.doppler " ] &&
   [ "$(temps fit_mixed)" = "TS.value S3.doppler " ]; then
  ok "(b) param.par: one row TS.value for the three samples (own: S1.doppler S2.doppler S3.doppler; mixed: TS.value S3.doppler)"
else bad "(b) temperature rows of param.par: shared '$(temps fit_shared)', own '$(temps fit_own)', mixed '$(temps fit_mixed)'"; fi
if [ -n "$(rows fit_own)" ] && [ "$(rows fit_own)" = "$(rows fit_shared)" ] && [ "$(rows fit_own)" = "$(rows fit_mixed)" ]; then
  ok "(b) the chi^2 of every data set is that of the own temperatures ($(rows fit_shared))"
else bad "(b) data chi^2: own '$(rows fit_own)', shared '$(rows fit_shared)', mixed '$(rows fit_mixed)'"; fi
ds="$(field fit_shared Total-Doppler-Chi-Squared:)"; do_="$(field fit_own Total-Doppler-Chi-Squared:)"
dm="$(field fit_mixed Total-Doppler-Chi-Squared:)"; d2="$(field fit_two_folds Total-Doppler-Chi-Squared:)"
if near "$ds" 4 1e-9 && near "$do_" 12 1e-9 && near "$dm" 8 1e-9; then
  ok "(b) ONE prior: Total-Doppler-Chi-Squared $ds = ((310 - 300)/5)^2 (three own temperatures $do_, two naming the record and one own $dm)"
else bad "(b) Total-Doppler-Chi-Squared: shared '$ds' (want 4), own '$do_' (want 12), mixed '$dm' (want 8)"; fi
if near "$d2" 4 1e-9 && [ "$(temps fit_two_folds)" = "TS.value " ] && [ "$(field fit_two_folds Total-N:)" = "24" ]; then
  ok "(b) a target naming the record folded two ways (with and without the beam): four data sets, one parameter, one prior"
else bad "(b) fit_two_folds: Doppler chi^2 '$d2' (want 4), temperature rows '$(temps fit_two_folds)', N '$(field fit_two_folds Total-N:)'"; fi

# the gradient: grad NAME -> $WORK/NAME/grows: "<analytic> <fd> <kind>" per parameter, and $WORK/NAME/gchi2
grad() {
  (cd "$WORK/$1" && AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_ROWS=100000 \
     $RUN "$AZURE2_BIN" fit --use-gradient --no-grid-replacement --no-gui t.azr < /dev/null > grad.log 2>&1)
  awk '{ sub(/\r$/, "") }
       /^\[grad-check\] idx / { a = f = ""
         for (i = 4; i <= NF; i++) { if ($i == "analytic") a = $(i + 1); if ($i == "fd") f = $(i + 1) }
         print a, f, $4 }' "$WORK/$1/grad.log" > "$WORK/$1/grows"
  awk '{ sub(/\r$/, "") } /^\[grad-check\] chi2 / { sub(/,$/, "", $3); print $3 }' "$WORK/$1/grad.log" > "$WORK/$1/gchi2"
}
for m in fit_own fit_shared fit_mixed; do grad "$m"; done
count() { awk -v k="$2" '$3 == k { n++ } END { print n + 0 }' "$WORK/$1/grows"; }
dsum() { awk '$3 == "doppler" { s += $1 } END { printf "%.12g", s }' "$WORK/$1/grows"; }
dworst() { awk '$3 == "doppler" { d = ($1 - $2) / $2; if (d < 0) d = -d; if (d > w) w = d } END { printf "%.2e", w }' "$WORK/$1/grows"; }
if [ "$(count fit_shared doppler)" = 1 ] && [ "$(count fit_own doppler)" = 3 ] && [ "$(count fit_mixed doppler)" = 2 ] &&
   [ "$(count fit_shared gamma)" = 10 ]; then
  ok "(b) the gradient check lists one temperature (own: 3, mixed: 2) beside the 10 widths"
  w="$(dworst fit_shared)"
  if le "$w" 1e-6; then ok "(b) d chi2 / d TS.value = finite differences, grids held ($w; own temperatures $(dworst fit_own))"
  else bad "(b) d chi2 / d TS.value vs finite differences: $w (want <= 1e-6)"; fi
  # the two priors the record does not have: 2 x d/dT ((T - 300)/5)^2 at 310 K = 2 x 0.8
  s="$(dsum fit_shared)"; o="$(dsum fit_own)"; m="$(dsum fit_mixed)"
  if near "$(awk -v o="$o" -v s="$s" 'BEGIN { printf "%.10g", o - s }')" 1.6 1e-8 &&
     near "$(awk -v o="$o" -v m="$m" 'BEGIN { printf "%.10g", o - m }')" 0.8 1e-8; then
    ok "(b) d chi2 / d TS.value ($s) = the sum of the three own derivatives ($o) minus the two priors' 1.6; mixed: the sums differ by one prior's 0.8"
  else bad "(b) shared $s, own sum $o (want a difference of 1.6), mixed sum $m (want 0.8 below the own sum)"; fi
  cs="$(cat "$WORK/fit_shared/gchi2")"; co="$(cat "$WORK/fit_own/gchi2")"
  if near "$(awk -v o="$co" -v s="$cs" 'BEGIN { printf "%.10g", o - s }')" 8 1e-2; then
    ok "(b) chi^2 with the priors: $cs, 8 below that of three own temperatures ($co): two priors fewer"
  else bad "(b) chi^2 with the priors: shared '$cs', own '$co' (want a difference of 8)"; fi
else
  bad "(b) gradient check rows: shared $(count fit_shared doppler) temperature(s) and $(count fit_shared gamma) widths, own $(count fit_own doppler), mixed $(count fit_mixed doppler) (want 1 and 10, 3, 2)"
  tail -5 "$WORK/fit_shared/grad.log" | sed 's/^/          /'
fi

# a fit finds the temperature the data were made at
run recover_own extrapolate || bad "recover_own: the run failed"
mkdir -p "$WORK/recover/output" "$WORK/recover/checks"
npoints="$(cmp_ data "$WORK/recover_own" "$WORK/recover" 4)"
(cd "$WORK/recover" && $RUN "$AZURE2_BIN" fit --use-gradient --no-gui t.azr < /dev/null > run.log 2>&1); rc=$?
tfit="$(awk '{ sub(/\r$/, "") } $1 == "TS.value" { print $2 }' "$WORK/recover/output/param.sav" 2>/dev/null)"
nrow="$(awk '$1 ~ /[.]doppler$/ || $1 == "TS.value" { n++ } END { print n + 0 }' "$WORK/recover/output/param.sav" 2>/dev/null)"
chi="$(field recover Total-Chi-Squared:)"
if [ "$rc" -eq 0 ] && near "$tfit" 330 0.5 && [ "$nrow" = 1 ] && le "$chi" 1 && grep -q "^status  *converged" "$WORK/recover/output/fitStatus.out"; then
  ok "(b) data of three samples made at 330 K, one free record from 300 K: the fit converges to $tfit K (chi^2 $chi over $npoints points)"
else
  bad "(b) the fit of the shared temperature: exit $rc, TS.value '${tfit:-none}' (want 330 +- 0.5), $nrow temperature row(s), chi^2 '${chi:-none}'"
  tail -5 "$WORK/recover/run.log" | sed 's/^/          /'
fi

# ---------------------------------------------------------------- (c) refusals
refused() {  # refused NAME WHERE CODE WHAT
  local dir="$WORK/$1" verdict described rc_d rc_r
  run "$1" calculate; rc_r=$?
  verdict="$(cd "$dir" && "$AZURE2_BIN" --validate t.azr 2>&1)"
  described="$(cd "$dir" && "$AZURE2_BIN" --describe t.azr 2>&1)"; rc_d=$?
  if grep -q "$2: error $3" <<< "$verdict" && grep -q "not valid" <<< "$verdict" && [ "$rc_d" -eq 2 ] &&
     grep -q "$2: error $3" <<< "$described" &&
     [ "$rc_r" -ne 0 ] && grep -q "$2: error $3" "$dir/run.log" && [ ! -s "$dir/output/chiSquared.out" ]; then
    ok "(c) refused by --validate, --describe and the run ($3): $4"
  else
    bad "(c) $4: want '$2: error $3' from --validate ($(grep -c "$2: error $3" <<< "$verdict")), --describe exit $rc_d (want 2), run exit $rc_r (want not 0)"
  fi
}
refused r_unknown "S2.doppler" E_UNKNOWN_REFERENCE "a name no temperature record has"
refused r_kind "S2.doppler" E_REFERENCE_KIND "the name of a beam record"
refused r_unit "TS.value" E_UNIT_NOT_ALLOWED "a temperature record in MeV"
refused r_zero "TS.value" E_OUT_OF_RANGE "a temperature record at 0 K"
refused r_grid "TS.value" E_OUT_OF_RANGE "a grid_max below the record's value"
refused r_extra "S1.doppler" E_TOO_MANY_TOKENS "'fit' after the record's name (the mode is the record's)"
refused r_novalue "S1.doppler" E_NOT_A_NUMBER "a value left out ('free_gas K fixed'): the unit is not read as a record's name"
refused r_section "t.azr:[0-9]*" E_UNKNOWN_KIND "a temperature record in <data> (its section is <targets>)"
refused r_fold_own "S1" E_FOLD_CONFLICT "its OWN fitted temperature on a target folded two ways (the record is the way to share it)"

# ---------------------------------------------------------------- against a build from before the record (optional)
if [ -n "${REF_AZURE2:-}" ]; then
  REF_AZURE2="$(cd "$(dirname "$REF_AZURE2")" && pwd)/$(basename "$REF_AZURE2")"
  same=0; diff=0
  run own_fixed extrapolate "$REF_AZURE2" ref_own_fixed
  run fit_own calculate "$REF_AZURE2" ref_fit_own
  for pair in "own_fixed ref_own_fixed" "fit_own ref_fit_own"; do
    read -r new old <<< "$pair"
    for f in "$WORK/$old"/output/*; do
      [ -e "$f" ] || continue
      if same_file "$f" "$WORK/$new/output/$(basename "$f")"; then same=$((same + 1)); else diff=$((diff + 1)); fi
    done
  done
  if [ "$diff" -eq 0 ] && [ "$same" -ge 12 ]; then ok "(ref) without a record: $same output files byte-identical to $REF_AZURE2"
  else bad "(ref) without a record: $diff of $((same + diff)) output files differ from $REF_AZURE2"; fi
  run shared_fixed extrapolate "$REF_AZURE2" ref_shared_fixed
  if grep -q "error E_" "$WORK/ref_shared_fixed/run.log" && [ ! -s "$WORK/ref_shared_fixed/output/AZUREOut_aa=1_R=1.extrap" ]; then
    ok "(ref) the reference build refuses the record (this test fails on it)"
  else bad "(ref) the reference build does not refuse the record: it is not a build from before it"; fi
fi

if [ "$failures" -eq 0 ]; then echo "PASS: a Doppler temperature shared by several targets"
else echo "FAIL: $failures check(s)"; exit 1; fi
