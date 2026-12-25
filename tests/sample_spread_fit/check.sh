#!/usr/bin/env bash
#
# The width of the distribution of a sample's areal density as a fit parameter (target field
# 'areal_density_spread gaussian|uniform <value> atoms/b|atoms/cm2|% fit|fixed [prior <centre> <width>[%]]'; one
# parameter <target>.areal_density_spread of kind thickness_spread per sample, in the unit the width is written
# in: atoms/b, or a fraction of the areal density for '%').  The transmission average itself is tested in
# tests/sample_thickness_spread; here, what a fitted width adds.  Models: make_models.py.
#
#   (a) the mode left out = 'fixed', byte for byte, and no parameter; with REF_AZURE2 (a build from before the
#       fitted width) the outputs and the parameter files of the fixed projects are byte-identical to it;
#   (b) AZURE_GRAD_CHECK on two transmissions of a 238U + 12C sample (Doppler; Doppler + a Gaussian resolution),
#       the Gaussian and the uniform width, each in % and in atoms/b (atoms/cm2), on both: d chi2 / d width =
#       the program's finite differences to 2e-5 of each (their step error; tests/pyazr/spread_fit_test.py compares
#       the Jacobian's column with extrapolated central differences, 1e-7), with the two widths alone and together
#       with both areal densities (to 1e-5 of each: a relative width moves with n), both temperatures and both
#       abundances (and every level width, once); the Jacobian path to 1e-8 of the largest;
#   (c) recovery, MIGRAD on the gradient and the Levenberg-Marquardt fitter: a transmission calculated with
#       'gaussian 12 %' (and 'uniform 0.15 atoms/b') as data, the fit started at 5 % (0.03 atoms/b; 6e22
#       atoms/cm2) returns 0.12 (0.072 atoms/b; 0.15 atoms/b) to 1e-4 of it; two data sets on the sample share
#       the parameter; with the areal density free as well (start 10 % low) both come back;
#   (d) a prior: 'fit prior 5 1' on data with 5 % errors holds the width between 5 % and 12 %, and
#       Total-Thickness-Spread-Chi-Squared of chiSquared.out = ((d - 0.05)/0.01)^2 of the param.sav value; a prior
#       of 0.001 keeps it at 5 %; 'fixed prior' is a fixed parameter without a penalty;
#   (e) round trip: 'calculate --parameter-file' of the fit's param.sav on the project (which still says 5 %)
#       gives the fit's chi-squared and output file byte for byte (without the file: the start's chi-squared); a
#       fit started from the file ends where it started (tests/pyazr/spread_fit_test.py: the vector of the
#       reopened project, element by element);
#   (f) limits: a sample entered a third too thick drives the Gaussian width to its limit n/3 (1/3 for '%',
#       n/3 atoms/b for an absolute width) and no further; the uniform half-width stays below n;
#   (g) refusals, the same from --validate, --describe and the run: a start above the limit (gaussian 40 %,
#       uniform 1.2 n), a start of exactly 0 with 'fit' or a prior (the transmission is even in the width: no
#       slope there), grid_max, a prior without a mode, an unknown mode, a unit that is not an areal density, a
#       prior width below 0, a fitted width on a neutron_yield's sample and on a target that is not a sample.
#
#   ./tests/sample_spread_fit/check.sh path/to/AZURE2
#   REF_AZURE2=path/to/reference/AZURE2 ./tests/sample_spread_fit/check.sh path/to/AZURE2

set -uo pipefail
# Byte-identical files without cmp (not in every MSYS2 image); \r stripped so a CRLF-writing build compares alike.
same_file() { [ -f "$1" ] && [ -f "$2" ] && [ "$(tr -d '\r' < "$1")" = "$(tr -d '\r' < "$2")" ]; }
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
RUN="$(guard_command 900)"
PY="$(command -v python3 || command -v python)"
N12C="$HERE/../reaction_rate/models/n12C.azr"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/sample_spread_fit.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
# a must be a number: an empty string (a run failed) or nan is a failure, never 0
num='^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$'
le() { awk -v a="$1" -v b="$2" -v re="$num" 'BEGIN { exit !(a ~ re && a + 0 <= b + 0) }'; }
gt() { awk -v a="$1" -v b="$2" -v re="$num" 'BEGIN { exit !(a ~ re && a + 0 > b + 0) }'; }
# near A B TOL: |A - B| <= TOL |B|
near() { awk -v a="$1" -v b="$2" -v t="$3" -v re="$num" 'BEGIN { d = a - b; if (d < 0) d = -d; s = b < 0 ? -b : b; exit !(a ~ re && d <= t * s) }'; }

"$PY" -I "$HERE/make_models.py" "$N12C" "$WORK/models" || { bad "models not built"; exit 1; }
OUT=AZUREOut_aa=1_R=1.out
P=S.areal_density_spread

# run DIR MODEL [BIN] COMMAND...: the model in $WORK/DIR; the status of the run
run() {
  local dir="$WORK/$1" src="$WORK/models/$2.azr" bin="${3:-$AZURE2_BIN}"; shift 3
  [ -f "$src" ] || src="$src.in"
  mkdir -p "$dir/output" "$dir/checks"
  [ -e "$dir/data" ] || cp -r "$WORK/models/data" "$dir/data"
  cp "$src" "$dir/t.azr"
  (cd "$dir" && $RUN "$bin" "$@" --no-gui t.azr < /dev/null > run.log 2>&1)
}
par() { awk -v n="$2" '{ sub(/\r$/, "") } $1 == n { print $2; exit }' "$WORK/$1/output/${3:-param.sav}" 2>/dev/null; }
chi() { tr -d '\r' < "$WORK/$1/output/chiSquared.out" 2>/dev/null | sed -n "s/.*$2: \([^ ]*\).*/\1/p" | sed -n 1p; }
total() { tr -d '\r' < "$WORK/$1/run.log" | sed -n 's/^Total Chi-Squared: //p' | sed -n '$p'; }

# (a) fixed widths
for m in truth_g truth_gfixed truth_u; do
  run "$m" "$m" "" calculate || bad "(a) $m: the run failed: $(grep -m1 ERROR "$WORK/$m/run.log" | cut -c1-200)"
done
if [ -s "$WORK/truth_g/output/$OUT" ] && same_file "$WORK/truth_g/output/$OUT" "$WORK/truth_gfixed/output/$OUT" &&
   same_file "$WORK/truth_g/output/param.par" "$WORK/truth_gfixed/output/param.par" &&
   ! grep -q "areal_density_spread" "$WORK/truth_g/output/param.par"; then
  ok "(a) 'gaussian 12 %' = 'gaussian 12 % fixed', byte for byte (output and param.par); a fixed width is no parameter"
else bad "(a) 'gaussian 12 %' and 'gaussian 12 % fixed' differ, or a fixed width is in param.par"; fi
if [ -n "${REF_AZURE2:-}" ]; then
  same=0; diff=0
  for m in truth_g truth_u; do
    run "ref_$m" "$m" "$REF_AZURE2" calculate
    for f in "$OUT" param.par chiSquared.out; do
      if same_file "$WORK/ref_$m/output/$f" "$WORK/$m/output/$f"; then same=$((same + 1)); else diff=$((diff + 1)); fi
    done
  done
  if [ "$diff" -eq 0 ] && [ "$same" -eq 6 ]; then ok "(a) fixed widths: $same files (output, param.par, chiSquared.out) byte-identical to $REF_AZURE2"
  else bad "(a) fixed widths: $diff of $((same + diff)) files differ from $REF_AZURE2"; fi
  run ref_fit fit_refused_by_ref "$REF_AZURE2" calculate 2> /dev/null
  cp "$WORK/models/r_g40.azr.in" "$WORK/ref_fit/t.azr"
  sed 's/gaussian 40 % fit/gaussian 5 % fit/' "$WORK/models/r_g40.azr.in" > "$WORK/ref_fit/t.azr"
  (cd "$WORK/ref_fit" && $RUN "$REF_AZURE2" calculate --no-gui t.azr < /dev/null > run.log 2>&1)
  if grep -q "areal_density_spread: error" "$WORK/ref_fit/run.log" && [ ! -s "$WORK/ref_fit/output/$OUT" ]; then
    ok "(a) the reference build refuses 'fit' on the width (this test fails on it)"
  else bad "(a) the reference build does not refuse 'fit' on the width: it is not a build from before it"; fi
fi

# (b) the gradient
grad() {  # grad NAME: $WORK/NAME/rows = "<analytic> <fd> <jacobian> <kind>" per parameter
  mkdir -p "$WORK/$1/output" "$WORK/$1/checks"
  cp -r "$WORK/models/data" "$WORK/$1/data"; cp "$WORK/models/$1.azr" "$WORK/$1/t.azr"
  (cd "$WORK/$1" && AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_ROWS=100000 \
     $RUN "$AZURE2_BIN" fit --use-gradient --no-grid-replacement --no-gui t.azr < /dev/null > run.log 2>&1)
  awk '{ sub(/\r$/, "") }
       /^\[grad-check\] idx / { a = f = j = ""
         for (i = 4; i <= NF; i++) { if ($i == "analytic") a = $(i + 1); if ($i == "fd") f = $(i + 1); if ($i == "jacobian") j = $(i + 1) }
         print a, f, j, $4 }' "$WORK/$1/run.log" > "$WORK/$1/rows"
}
own() {  # own NAME KIND: the largest |analytic - fd| / |fd| of the rows of KIND, and the smallest |fd|
  awk -v k="$2" '$4 == k { d = ($1 - $2) / $2; if (d < 0) d = -d; if (d > w) w = d; a = $2 < 0 ? -$2 : $2; if (!n++ || a < m) m = a }
                 END { printf "%.2e %.3g", (n ? w : "nan"), m }' "$WORK/$1/rows"
}
for c in A B C D; do
  for pre in j_ jn_; do
    m="$pre$c"; grad "$m"
    kinds="$(awk '{ n[$4]++ } END { printf "%d %d %d %d %d", n["thickness_spread"], n["thickness"], n["doppler"], n["abundance"], n["gamma"] }' "$WORK/$m/rows")"
    case "$m" in j_*) want="2 0 0 0 0";; jn_A) want="2 2 2 2 10";; *) want="2 2 2 2 0";; esac
    if [ "$kinds" != "$want" ]; then
      bad "(b) $m: the gradient check listed '$kinds' widths of the distribution, areal densities, temperatures, abundances, level widths (want '$want')"
      tail -3 "$WORK/$m/run.log" | sed 's/^/          /'; continue
    fi
    read -r w small <<< "$(own "$m" thickness_spread)"
    read -r fd jac <<< "$(awk '{ a = $1 < 0 ? -$1 : $1; if (a > m) m = a
                                 d = $1 - $2; if (d < 0) d = -d; if (d > w) w = d
                                 e = $1 - $3; if (e < 0) e = -e; if (e > v) v = e }
                               END { printf "%.2e %.2e", w / m, v / m }' "$WORK/$m/rows")"
    if le "$w" 2e-5 && gt "$small" 1 && le "$fd" 1e-4 && le "$jac" 1e-8; then
      ok "(b) $m ($want): d chi2 / d width = finite differences to $w of each (the smaller is $small); all rows $fd of the largest; Jacobian path $jac"
    else bad "(b) $m: widths $w of each (want <= 2e-5; smallest derivative $small, want > 1), all rows $fd of the largest (1e-4), Jacobian path $jac (1e-8)"; fi
    if [ "$pre" = jn_ ]; then
      read -r t _ <<< "$(own "$m" thickness)"
      if le "$t" 1e-5; then ok "(b) $m: d chi2 / d areal density with the width free = finite differences ($t of each)"
      else bad "(b) $m: d chi2 / d areal density vs finite differences: $t of each (want <= 1e-5)"; fi
    fi
  done
done

# (c) recovery
if "$PY" -I "$HERE/make_models.py" fitdata "$N12C" "$WORK/truth_g" "$WORK/truth_u" "$WORK/models"; then
  for flags in --use-gradient --use-lm; do
    for v in "fit_g:0.12:gaussian 5 % -> 12 %" "fit_gabs:0.072:gaussian 0.03 -> 0.072 atoms/b" "fit_u:0.15:uniform 6e22 atoms/cm2 -> 0.15 atoms/b" \
             "fit_shared:0.12:two data sets, one parameter"; do
      m="${v%%:*}"; rest="${v#*:}"; want="${rest%%:*}"; what="${rest#*:}"
      run "$m$flags" "$m" "" fit "$flags"; d="$(par "$m$flags" $P)"; start="$(par "$m$flags" $P param.par)"
      rows="$(grep -c "areal_density_spread" "$WORK/$m$flags/output/param.sav" 2>/dev/null)"
      if near "$d" "$want" 1e-4 && ! near "$start" "$want" 0.3 && [ "$rows" = 1 ]; then ok "(c) $flags, $what: $P = $d from $start (data made at $want)"
      else bad "(c) $flags, $what: $P '$d' from '$start' (want $want; $rows parameter rows)"; tail -3 "$WORK/$m$flags/run.log"; fi
    done
    if grep -q "sample 'S': the transmissions of data sets #1 #2 are averaged over a Gaussian distribution" "$WORK/fit_shared$flags/run.log"; then
      ok "(c) $flags: the run names the two data sets of the one parameter"
    else bad "(c) $flags: no note naming data sets #1 #2 of sample S"; fi
    run "fit_n$flags" fit_n "" fit "$flags"; d="$(par "fit_n$flags" $P)"; n="$(par "fit_n$flags" S.areal_density)"
    if near "$d" 0.12 2e-3 && near "$n" 0.6 1e-4; then ok "(c) $flags, areal density and width both free: n = $n (start 0.54, data at 0.6), width $d (start 0.05, data at 0.12)"
    else bad "(c) $flags, areal density and width both free: n '$n' (want 0.6), width '$d' (want 0.12)"; tail -3 "$WORK/fit_n$flags/run.log"; fi

    # (d) priors
    run "fit_prior$flags" fit_prior "" fit "$flags"; d="$(par "fit_prior$flags" $P)"; pc="$(chi "fit_prior$flags" Total-Thickness-Spread-Chi-Squared)"
    if awk -v d="$d" -v s="$pc" -v re="$num" 'BEGIN { p = ((d - 0.05) / 0.01)^2; e = s - p; if (e < 0) e = -e
           exit !(d ~ re && s ~ re && d > 0.055 && d < 0.10 && e <= 1e-4 * p) }'; then
      ok "(d) $flags, prior 5 +- 1 %: the width is held at $d (data alone: 0.12); Total-Thickness-Spread-Chi-Squared $pc = ((d - 0.05)/0.01)^2"
    else bad "(d) $flags, prior 5 +- 1 %: width '$d', Total-Thickness-Spread-Chi-Squared '$pc'"; tail -3 "$WORK/fit_prior$flags/run.log"; fi
    run "fit_tight$flags" fit_tight "" fit "$flags"; d="$(par "fit_tight$flags" $P)"
    if near "$d" 0.05 1e-5; then ok "(d) $flags, prior 5 +- 0.001 %: the width stays at $d"
    else bad "(d) $flags, prior 5 +- 0.001 %: width '$d' (want 0.05)"; fi
    run "fixed_prior$flags" fixed_prior "" fit "$flags"; d="$(par "fixed_prior$flags" $P)"
    pc="$(chi "fixed_prior$flags" Total-Thickness-Spread-Chi-Squared)"
    if [ "$d" = "5.0000000000000003e-02" ] && [ -z "$pc" ] && near "$(total "fixed_prior$flags")" "$(total "fit_tight$flags")" 1e-6; then
      ok "(d) $flags, 'fixed prior': a parameter held at its start, no penalty line (chi2 $(total "fixed_prior$flags"), that of the tight prior)"
    else bad "(d) $flags, 'fixed prior': value '$d', penalty '$pc', chi2 '$(total "fixed_prior$flags")' vs '$(total "fit_tight$flags")'"; fi

    # (f) limits
    for v in "limit_g:0.3333333333:1/3 (gaussian, %)" "limit_gabs:0.2666666667:n/3 = 0.2667 atoms/b (gaussian, absolute)"; do
      m="${v%%:*}"; rest="${v#*:}"; want="${rest%%:*}"; what="${rest#*:}"
      run "$m$flags" "$m" "" fit "$flags"; d="$(par "$m$flags" $P)"
      if near "$d" "$want" 1e-6 && le "$d" "$(awk -v w="$want" 'BEGIN { printf "%.12g", w * (1 + 1e-9) }')" && gt "$(total "$m$flags")" 100; then
        ok "(f) $flags: a sample entered too thick drives the width to its limit $what and no further: $d"
      else bad "(f) $flags, $m: width '$d' (want the limit $want), chi2 '$(total "$m$flags")'"; fi
    done
    run "limit_u$flags" limit_u "" fit "$flags"; d="$(par "limit_u$flags" $P)"
    if gt "$d" 0.9 && le "$d" 1 && gt "$(total "limit_u$flags")" 100; then ok "(f) $flags: the uniform half-width stays below n: $d of it"
    else bad "(f) $flags, limit_u: width '$d' (want in (0.9, 1]), chi2 '$(total "limit_u$flags")'"; fi
  done

  # (e) round trip through the parameter file
  for m in fit_g fit_u fit_n fit_prior; do
    src="$WORK/$m--use-lm"
    run "back_$m" "$m" "" calculate "--parameter-file=$src/output/param.sav"
    run "again_$m" "$m" "" fit --use-lm "--parameter-file=$src/output/param.sav"
    run "start_$m" "$m" "" calculate
    a="$(total "$m--use-lm")"; b="$(total "back_$m")"; c="$(total "start_$m")"
    if same_file "$src/output/$OUT" "$WORK/back_$m/output/$OUT" && [ -n "$b" ] && [ "$a" = "$b" ] &&
       gt "$c" "$(awk -v b="$b" 'BEGIN { print b + 1 }')"; then
      ok "(e) $m: calculate --parameter-file=param.sav gives the fit back (chi2 $b, output byte for byte); without the file $c"
    else bad "(e) $m: fit chi2 '$a', read back '$b' (start '$c')"; fi
    # a fit started from the file stays there
    d="$(par "$m--use-lm" $P)"; e="$(total "again_$m")"
    if near "$(par "again_$m" $P)" "$d" 1e-6 && { near "$e" "$a" 1e-6 || { le "$e" 1e-10 && le "$a" 1e-10; }; }; then
      ok "(e) $m: a fit started from param.sav ends where it started (width $d -> $(par "again_$m" $P), chi2 $a -> $e)"
    else bad "(e) $m: saved width '$d', after a fit started from it '$(par "again_$m" $P)'; chi2 '$a' -> '$e'"; fi
  done
else bad "(c) fit data not built"; fi

# --describe and --validate of a fitted width
verdict="$(cd "$WORK/fit_prior--use-lm" 2> /dev/null && "$AZURE2_BIN" --validate t.azr 2>&1)"
described="$(cd "$WORK/fit_prior--use-lm" 2> /dev/null && "$AZURE2_BIN" --describe t.azr 2>&1)"
if grep -q "0 diagnostic(s), valid" <<< "$verdict" && grep -q "S.areal_density_spread (thickness spread, fit)" <<< "$described" &&
   grep -q "rms 5 % of it (the start of a fit parameter)" <<< "$described"; then
  ok "(d) --validate accepts 'fit prior'; --describe lists S.areal_density_spread (thickness spread, fit) and the start"
else bad "(d) --validate: $(tail -1 <<< "$verdict"); --describe: $(grep -c "areal_density_spread" <<< "$described") lines name the parameter"; fi

# (g) refusals: --validate, --describe and the run agree
refused() {  # refused NAME CODE WHAT
  local dir="$WORK/$1" verdict described rc_d rc_r
  run "$1" "$1" "" calculate; rc_r=$?
  verdict="$(cd "$dir" && "$AZURE2_BIN" --validate t.azr 2>&1)"
  described="$(cd "$dir" && "$AZURE2_BIN" --describe t.azr 2>&1)"; rc_d=$?
  if grep -q "areal_density_spread: error $2" <<< "$verdict" && grep -q "not valid" <<< "$verdict" && [ "$rc_d" -eq 2 ] &&
     grep -q "areal_density_spread: error $2" <<< "$described" &&
     [ "$rc_r" -ne 0 ] && grep -q "areal_density_spread: error $2" "$dir/run.log" && [ ! -s "$dir/output/$OUT" ]; then
    ok "(g) refused by --validate, --describe and the run ($2): $3"
  else
    bad "(g) $3: want $2 from --validate ($(grep -m1 -o "areal_density_spread: error [A-Z_]*" <<< "$verdict")), --describe exit $rc_d (want 2), run exit $rc_r (want not 0)"
  fi
}
refused r_g40 E_OUT_OF_RANGE "a fitted Gaussian rms starting at 40 % (limit n/3)"
refused r_u120 E_OUT_OF_RANGE "a fitted uniform half-width starting at 1.2 n"
refused r_zero E_OUT_OF_RANGE "'gaussian 0 % fit': a start of exactly 0"
refused r_zeroprior E_OUT_OF_RANGE "a start of exactly 0 with a prior"
refused r_gridmax E_OUT_OF_RANGE "grid_max on the width"
refused r_nomode E_TOO_MANY_TOKENS "a prior without fit|fixed"
refused r_mode E_TOO_MANY_TOKENS "the mode 'free'"
refused r_unit E_UNIT_NOT_ALLOWED "a width in b"
refused r_width E_PRIOR_SYNTAX "a prior width below 0"
refused r_yield E_FIELD_NOT_APPLICABLE "a fitted width on the sample of a neutron_yield"
refused r_none E_FIELD_NOT_APPLICABLE "a fitted width on a target that is not a sample"

if [ "$failures" -eq 0 ]; then echo "PASS: the spread of a sample's areal density as a fit parameter"
else echo "FAIL: $failures check(s)"; exit 1; fi
