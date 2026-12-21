#!/usr/bin/env bash
#
# The spread of a neutron sample's areal density in a transmission (target field areal_density_spread;
# experiment/ThicknessSpread.h): every neutron crosses one areal density n', so at each energy the transmission is
# the average of exp(-n' sigma) over the distribution of n' -- after the Doppler broadening of sigma, before the
# resolution fold.  Gaussian (rms d, cut at n' = 0 and renormalised) or uniform (n -+ h); a constant, not fitted.
#
# Models (make_models.py, written into the work directory): the nuclei and levels of tests/sample_mixture_doppler.
# Nothing the engine's average is compared with uses it: sigma comes from runs WITHOUT the field, and the average
# over n' is written out in analyze.py (closed forms, and a Gauss-Legendre quadrature over n').
#
#   (a) no field = 'gaussian 0 %', byte for byte; with REF_AZURE2 (a build from before the field) the spread-free
#       outputs are byte-identical to it, and it refuses the field;
#   (b) no Doppler, no resolution, n sigma up to 8.6: T = exp(-n s + (d s)^2/2) (gaussian 5.4 %, in % and in atoms/b)
#       and exp(-n s) sinh(h s)/(h s) (uniform 9 %, in % and in atoms/cm2) with s = -ln(T0)/n of the spread-free run,
#       to 1e-9 of T (the effect is 10 %); against the quadrature over n', 1e-9;
#       the cut at zero thickness: gaussian 30 % against the quadrature of the cut Gaussian, 1e-9, where the uncut
#       closed form is off by more than 0.1; a black resonance (n sigma 1081 > (n/d)^2 = 343, where the uncut form
#       exceeds 1e300), gaussian 5.4 % and uniform 50 %, 1e-7 (sigma from the thin run);
#   (c) the order: with a Gaussian resolution on top (238U at 2 keV, n sigma 19, uniform 60 %), T = the Gaussian
#       average, done here on a 0.02 eV grid, of the average over n' at each energy, to 3e-4; the other order (the
#       average over n' applied to the folded spread-free T) is off by more than 3e-3; without and with Doppler;
#   (d) two nuclei: sigma is sum_k w_k sigma_k^D from one-nucleus Doppler runs (closed form 1e-9; the product of
#       per-nucleus averages is not it); under Doppler + the resolution, 3e-4 against 3e-3 for the other order;
#   (e) AZURE_GRAD_CHECK on two mixture data sets with the field (gaussian 8 %; uniform, absolute) and every width,
#       both thicknesses, both 12C abundances and both temperatures free: analytic = finite differences to 1e-4 of
#       the largest, the Jacobian path to 1e-8 (tests/pyazr/thickness_spread_test.py has the Jacobian's columns);
#   (f) refusals, the same from --validate, --describe and the run: a Gaussian rms above n/3, a uniform half-width
#       above n, a negative width, 'fit', a unit that is not an areal density, the field on a neutron_yield's sample
#       and on a target that is not a sample.
#
#   ./tests/sample_thickness_spread/check.sh path/to/AZURE2
#   REF_AZURE2=path/to/reference/AZURE2 ./tests/sample_thickness_spread/check.sh path/to/AZURE2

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

WORK="$(mktemp -d "${TMPDIR:-/tmp}/sample_thickness_spread.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
# a must be a number: an empty string (analyze.py failed) or nan is a failure, never 0
num='^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$'
le() { awk -v a="$1" -v b="$2" -v re="$num" 'BEGIN { exit !(a ~ re && a + 0 <= b + 0) }'; }
gt() { awk -v a="$1" -v b="$2" -v re="$num" 'BEGIN { exit !(a ~ re && a + 0 > b + 0) }'; }

# the numbers of make_models.py
N_P=4.0e-4; N_BLACK=0.05; N_ORDER=0.015; N_MIX=0.02; N_LOW=4.0e-4; SIGMA=3.0e-6
"$PY" -I "$HERE/make_models.py" "$WORK/models" || { bad "models not built"; exit 1; }

# run NAME [BIN [DIR]] -> $WORK/DIR (an extrapolation; the status of the run)
run() {
  local dir="$WORK/${3:-$1}" bin="${2:-$AZURE2_BIN}" src="$WORK/models/$1.azr"
  [ -f "$src" ] || src="$src.in"
  mkdir -p "$dir/output" "$dir/checks"
  cp "$src" "$dir/t.azr"
  (cd "$dir" && $RUN "$bin" extrapolate --no-gui t.azr < /dev/null > run.log 2>&1)
}
cmp_() { "$PY" -I "$HERE/analyze.py" "$@" 2>&1; }
dirs() { local d out=""; for d in "$@"; do out="$out $WORK/$d"; done; echo "$out"; }

for m in p_none p_zero p_g54 p_gabs p_g30 p_u9 p_ucm2 p_black_none p_black_g54 p_black_u50 o_res o_res_none o_fine \
         od_res od_fine m_low mu_low mc_low m_res mu_fine mc_fine; do
  run "$m" || { bad "$m: the run failed: $(grep -m1 ERROR "$WORK/$m/run.log" | cut -c1-200)"; }
done

# (a) no field = a width of 0
out=AZUREOut_aa=1_R=1.extrap
if [ -s "$WORK/p_none/output/$out" ] && same_file "$WORK/p_none/output/$out" "$WORK/p_zero/output/$out"; then
  ok "(a) 'areal_density_spread gaussian 0 %' = no field, byte for byte"
else bad "(a) a width of 0 does not give the output of the project without the field"; fi
verdict="$(cd "$WORK/p_g54" && "$AZURE2_BIN" --validate t.azr 2>&1)"
described="$(cd "$WORK/p_g54" && "$AZURE2_BIN" --describe t.azr 2>&1)"; described_rc=$?
tree="$(cd "$WORK/p_g54" && "$AZURE2_BIN" --print-predictions t.azr 2>&1)"
if grep -q "0 diagnostic(s), valid" <<< "$verdict" && [ "$described_rc" -eq 0 ] && ! grep -q "ERROR" "$WORK/p_g54/run.log" &&
   grep -q "effect: sample areal density Gaussian (cut at zero thickness) of rms 5.4 % of it" <<< "$described" &&
   grep -q "transmission(n=0.0004, gaussian rms 5.4%, sigma_total(1->1))" <<< "$tree"; then
  ok "(a) --validate, --describe and the run accept the field; --describe and --print-predictions show it"
else bad "(a) --validate: $(tail -1 <<< "$verdict"); --describe exit $described_rc; tree: $tree; run: $(grep -m1 ERROR "$WORK/p_g54/run.log" | cut -c1-160)"; fi

# (b) the closed forms and the quadrature over n', no Doppler, no resolution
closed() {  # closed WHAT RUN N SHAPE WIDTH N0 PLAIN... : the closed form to 1e-9, an effect above 0.05
  local what="$1" w effect rest; shift
  read -r w effect _ rest <<< "$(cmp_ closed "$WORK/$1" "$2" "$3" "$4" "$5" $(dirs "${@:6}"))"
  if le "$w" 1e-9 && gt "$effect" 0.02; then ok "$what (max rel $w; the spread moves T by up to $effect; $rest)"
  else bad "$what: $w (want <= 1e-9), effect $effect (want > 0.02) ($rest)"; fi
}
closed "(b) gaussian 5.4 %: T = exp(-n s + (d s)^2/2)" p_g54 $N_P gaussian 2.16e-5 $N_P p_none
closed "(b) gaussian, the rms in atoms/b: the same" p_gabs $N_P gaussian 2.16e-5 $N_P p_none
closed "(b) uniform 9 %: T = exp(-n s) sinh(h s)/(h s)" p_u9 $N_P uniform 3.6e-5 $N_P p_none
closed "(b) uniform, the half-width in atoms/cm2: the same" p_ucm2 $N_P uniform 3.6e-5 $N_P p_none
brute() {  # brute WHAT TOL RUN N SHAPE WIDTH N0 PLAIN -> sets $cut (closed form vs quadrature), $top (n s), $zmin
  local what="$1" tol="$2" w rest; shift 2
  read -r w cut top zmin rest <<< "$(cmp_ brute "$WORK/$1" "$2" "$3" "$4" "$5" $(dirs "${@:6}"))"
  if le "$w" "$tol"; then ok "$what (max rel $w; n s up to $top, z down to $zmin; closed form vs quadrature $cut; $rest)"
  else bad "$what: $w, want <= $tol (n s up to $top; $rest)"; cut=""; fi
}
brute "(b) gaussian 5.4 % = the quadrature over n'" 1e-9 p_g54 $N_P gaussian 2.16e-5 $N_P p_none
le "$cut" 1e-12 || bad "(b) gaussian 5.4 %, n s < 9: the cut at zero should not matter here (closed form vs quadrature $cut)"
brute "(b) uniform 9 % = the quadrature over n'" 1e-9 p_u9 $N_P uniform 3.6e-5 $N_P p_none
brute "(b) gaussian 30 % = the quadrature of the Gaussian cut at zero thickness" 1e-9 p_g30 $N_P gaussian 1.2e-4 $N_P p_none
if gt "$cut" 0.1; then ok "(b) gaussian 30 %: the uncut closed form is off by $cut there (the cut is part of the model)"
else bad "(b) gaussian 30 %: the uncut closed form should differ by more than 0.1, not ${cut:-nothing}"; fi
brute "(b) black resonance, gaussian 5.4 % = the quadrature" 1e-7 p_black_g54 $N_BLACK gaussian 2.7e-3 $N_P p_none
if gt "$top" 700 && gt "$cut" 1e100; then ok "(b) black resonance: n s reaches $top, where the uncut closed form is beyond 1e100 of the truth"
else bad "(b) black resonance: n s $top (want > 700), uncut closed form off by ${cut:-nothing} (want > 1e100)"; fi
brute "(b) black resonance, uniform 50 % = the quadrature" 1e-7 p_black_u50 $N_BLACK uniform 0.025 $N_P p_none

# (c), (d) the order of operations: the average over n' at each energy, then the resolution
order() {  # order WHAT RUN N SHAPE WIDTH FINE...
  local what="$1" right wrong effect rest; shift
  read -r right wrong effect rest <<< "$(cmp_ fold "$WORK/$1" "$2" "$3" "$4" $SIGMA $(dirs "${@:5}"))"
  if le "$right" 3e-4 && gt "$wrong" 3e-3; then
    ok "$what: T = the resolution fold of the average over n' (max rel $right); the other order is off by $wrong (effect of the spread $effect; $rest)"
  else bad "$what: against the fold of the average $right (want <= 3e-4), against the average of the fold $wrong (want > 3e-3) ($rest)"; fi
}
order "(c) uniform 60 % under a Gaussian resolution" o_res $N_ORDER uniform 0.009 o_fine
order "(c) the same after Doppler broadening" od_res $N_ORDER uniform 0.009 od_fine
read -r w rest <<< "$(cmp_ same $(dirs o_res o_res_none))"
if gt "$w" 0.01; then ok "(c) the field moves the folded T by up to $w"
else bad "(c) the field should move the folded T by more than 0.01, not $w"; fi

# (d) two nuclei: sigma = sum_k w_k sigma_k^D
read -r w effect separate rest <<< "$(cmp_ closed "$WORK/m_low" $N_LOW gaussian 4.0e-5 $N_LOW $(dirs mu_low mc_low))"
if le "$w" 1e-9 && gt "$effect" 0.02; then ok "(d) mixture under Doppler, gaussian 10 %: the closed form of sum_k w_k sigma_k^D (max rel $w; effect $effect; $rest)"
else bad "(d) mixture under Doppler: $w (want <= 1e-9), effect $effect (want > 0.02) ($rest)"; fi
# what it is not: the product of the closed forms of each nuclide alone (a spread of each nuclide's own areal
# density), and the closed form of the 238U term alone
read -r wu rest <<< "$(cmp_ closed "$WORK/m_low" $N_LOW gaussian 4.0e-5 $N_LOW $(dirs mu_low))"
if gt "$separate" 1e-6 && gt "$wu" 1e-3; then ok "(d) the spread is of the sample's n, common to both nuclei: the product of per-nuclide averages is off by $separate, the 238U term alone by $wu"
else bad "(d) the mixture's T is not told from the product of per-nuclide averages ($separate, want > 1e-6) or from the 238U term alone ($wu, want > 1e-3)"; fi
order "(d) mixture, Doppler + Gaussian resolution, uniform 40 %" m_res $N_MIX uniform 0.008 mu_fine mc_fine

# (e) the gradient
mkdir -p "$WORK/grad/output" "$WORK/grad/checks"
cp -r "$WORK/models/data" "$WORK/grad/data"; cp "$WORK/models/grad.azr" "$WORK/grad/t.azr"
(cd "$WORK/grad" && AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_ROWS=100000 \
   $RUN "$AZURE2_BIN" fit --use-gradient --no-grid-replacement --no-gui t.azr < /dev/null > run.log 2>&1)
awk '{ sub(/\r$/, "") }
     /^\[grad-check\] idx / { a = f = j = ""
       for (i = 4; i <= NF; i++) { if ($i == "analytic") a = $(i + 1); if ($i == "fd") f = $(i + 1); if ($i == "jacobian") j = $(i + 1) }
       print a, f, j, $4 }' "$WORK/grad/run.log" > "$WORK/grad/rows"
nrow="$(awk 'END { print NR }' "$WORK/grad/rows")"
kinds="$(awk '{ n[$4]++ } END { printf "%d widths, %d thicknesses, %d abundances, %d temperatures", n["gamma"], n["thickness"], n["abundance"], n["doppler"] }' "$WORK/grad/rows")"
if [ "$kinds" != "10 widths, 2 thicknesses, 2 abundances, 2 temperatures" ]; then
  bad "(e) the gradient check listed $nrow parameters ($kinds; want 10, 2, 2, 2)"
  tail -5 "$WORK/grad/run.log" | sed 's/^/          /'
else
  read -r fd jac <<< "$(awk '{ a = $1 < 0 ? -$1 : $1; if (a > m) m = a
                               d = $1 - $2; if (d < 0) d = -d; if (d > w) w = d
                               e = $1 - $3; if (e < 0) e = -e; if (e > v) v = e }
                             END { printf "%.2e %.2e", w / m, v / m }' "$WORK/grad/rows")"
  if le "$fd" 1e-4; then ok "(e) with the field: gradient = finite differences for $kinds ($fd of the largest)"
  else bad "(e) gradient vs finite differences: $fd of the largest"; fi
  if le "$jac" 1e-8; then ok "(e) Jacobian-path gradient = adjoint gradient ($jac of the largest)"
  else bad "(e) Jacobian-path vs adjoint gradient: $jac of the largest"; fi
  # each thickness row against its own finite difference (a relative width moves with n: 1 % of this derivative)
  thick="$(awk '$4 == "thickness" { d = ($1 - $2) / $2; if (d < 0) d = -d; if (d > w) w = d } END { printf "%.2e", w }' "$WORK/grad/rows")"
  if le "$thick" 1e-5; then ok "(e) d chi2 / d thickness = finite differences ($thick of each)"
  else bad "(e) d chi2 / d thickness vs finite differences: $thick of each (want <= 1e-5)"; fi
fi

# (f) refusals: --validate, describe and the run agree
refused() {  # refused NAME CODE WHAT
  local dir="$WORK/$1" verdict described rc_d rc_r
  run "$1"; rc_r=$?
  verdict="$(cd "$dir" && "$AZURE2_BIN" --validate t.azr 2>&1)"
  described="$(cd "$dir" && "$AZURE2_BIN" --describe t.azr 2>&1)"; rc_d=$?
  if grep -q "areal_density_spread: error $2" <<< "$verdict" && grep -q "not valid" <<< "$verdict" && [ "$rc_d" -eq 2 ] &&
     grep -q "areal_density_spread: error $2" <<< "$described" &&
     [ "$rc_r" -ne 0 ] && grep -q "areal_density_spread: error $2" "$dir/run.log" && [ ! -s "$dir/output/$out" ]; then
    ok "(f) refused by --validate, --describe and the run ($2): $3"
  else
    bad "(f) $3: want $2 from --validate ($(grep -c "areal_density_spread: error $2" <<< "$verdict")), --describe exit $rc_d (want 2), run exit $rc_r (want not 0)"
  fi
}
refused r_g40 E_OUT_OF_RANGE "a Gaussian rms of 40 % (limit n/3)"
refused r_u120 E_OUT_OF_RANGE "a uniform half-width of 120 % (below zero thickness)"
refused r_neg E_OUT_OF_RANGE "a negative width"
refused r_fit E_TOO_MANY_TOKENS "'fit' (the spread is a constant in this version)"
refused r_unit E_NOT_IN_LIST "a width in b"
refused r_yield E_FIELD_NOT_APPLICABLE "the field on the sample of a neutron_yield"
refused r_none E_FIELD_NOT_APPLICABLE "the field on a target that is not a sample"
# the yield is refused for the field alone: without it the same project is valid and runs
grep -v areal_density_spread "$WORK/models/r_yield.azr.in" > "$WORK/models/yield_plain.azr"
run yield_plain; rc=$?
verdict="$(cd "$WORK/yield_plain" && "$AZURE2_BIN" --validate t.azr 2>&1)"
if [ "$rc" -eq 0 ] && grep -q "0 diagnostic(s), valid" <<< "$verdict"; then ok "(f) the same neutron_yield without the field is valid and runs"
else bad "(f) the neutron_yield without the field: run exit $rc, --validate $(tail -1 <<< "$verdict")"; fi

# (g) against a build from before the field (optional)
if [ -n "${REF_AZURE2:-}" ]; then
  same=0; diff=0
  for m in p_none p_black_none o_res_none o_fine od_fine mu_low mc_low mu_fine mc_fine; do
    run "$m" "$REF_AZURE2" "ref_$m"
    for f in "$WORK/ref_$m"/output/AZUREOut_*.extrap; do
      [ -e "$f" ] || continue
      if same_file "$f" "$WORK/$m/output/$(basename "$f")"; then same=$((same + 1)); else diff=$((diff + 1)); fi
    done
  done
  if [ "$diff" -eq 0 ] && [ "$same" -ge 9 ]; then ok "(g) without the field: $same output files byte-identical to $REF_AZURE2"
  else bad "(g) without the field: $diff of $((same + diff)) output files differ from $REF_AZURE2"; fi
  run p_g54 "$REF_AZURE2" ref_p_g54
  if grep -q "areal_density_spread" "$WORK/ref_p_g54/run.log" && [ ! -s "$WORK/ref_p_g54/output/$out" ]; then
    ok "(g) the reference build refuses the field (this test fails on it)"
  else bad "(g) the reference build does not refuse the field: it is not a build from before it"; fi
fi

if [ "$failures" -eq 0 ]; then echo "PASS: the spread of a sample's areal density in a transmission"
else echo "FAIL: $failures check(s)"; exit 1; fi
