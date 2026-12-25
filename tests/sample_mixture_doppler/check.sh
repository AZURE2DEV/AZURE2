#!/usr/bin/env bash
#
# The transmission of a sample that holds several nuclei, under a sub-point effect: free-gas Doppler broadening of
# each nucleus's cross section with ITS OWN mass, the transform T = exp(-n sum_k w_k sigma_k^D), then the resolution
# fold over T (include/TermGridFold.h).  Refused before ("its terms do not share the base point's sub-point grid"):
# the terms of different compound nuclei sit on different sub-point grids.
#
# Models (make_models.py, written into the work directory): n + 238U and n + 12C in one project, formal Reich-Moore,
# three narrow 238U levels (6.674, 20.871, 2000 eV) and two invented 12C levels (11.5, 2030 eV); a sample of 0.6 238U
# + 0.4 12C.  The Doppler widths of the two nuclei differ by sqrt(238/12) = 4.5.  LOW = the eV levels, Doppler alone;
# HIGH = the keV levels, Doppler and a resolution kernel.
#
#   (a) --validate and the run agree on the mixture (both accept it);
#   (b) Doppler alone: T of the mixture = the product of the transmissions of two ONE-nucleus projects (238U alone on
#       a sample n w_U thick, 12C alone on n w_C; the one-nucleus path of tests/doppler_low_energy and
#       tests/transmission_yield), to 1e-9 of T and 1e-7 of the exponent (the outputs have 11 digits);
#   (c) the mass matters: T_mix / T_U around the 12C level = exp(-n w_C sigma_D) with sigma_D the free-gas integral of
#       the bare 12C cross section written out in analyze.py for the 12C mass, to 1e-4; the same integral with the
#       238U mass (what broadening every term with the base nucleus's mass gives) is off by more than 0.1;
#   (d) a resolution on top, against a fold done here of prod_k T_k from one-nucleus Doppler runs on a 0.1 eV grid:
#       a Gaussian beam spread (3 eV), 2e-4; the same without Doppler (the terms interpolated onto common rows), 2e-4;
#       a time-of-flight channel (UDR, 100 ns at 20 m, a uniform average in flight time here), 1e-3 (the one-nucleus
#       path differs from the same average by the same 2.9e-4: the table's 0.2 ns line shape is not in it);
#   (e) limits: a 12C abundance of 0 gives the 238U-alone sample (Doppler alone 1e-10; under the Gaussian 1e-4, the
#       rows being the union of both nuclei's nodes); the two terms in the other order, 12C the active nucleus, give
#       the same T (1e-10 and 1e-6);
#   (f) AZURE_GRAD_CHECK on two mixture data sets (Doppler alone; Doppler + Gaussian) with every width, both
#       thicknesses, both 12C abundances and both temperatures free: analytic = finite differences to 1e-4 of the
#       largest, the Jacobian path to 1e-8;
#   (h) doppler_rows N: the broadened values at N energies per Doppler width, linear in between, against the rows at
#       every node (4 and 8 rows, falling; more rows than nodes: identical), one nucleus too, the gradient, the refusal;
#   (g) with REF_AZURE2 set (a build from before the change): the one-nucleus outputs are byte-identical to it, and
#       it refuses the mixture.
#
#   ./tests/sample_mixture_doppler/check.sh path/to/AZURE2
#   REF_AZURE2=path/to/reference/AZURE2 ./tests/sample_mixture_doppler/check.sh path/to/AZURE2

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

WORK="$(mktemp -d "${TMPDIR:-/tmp}/sample_mixture_doppler.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
# a must be a number: an empty string (analyze.py failed) or nan is a failure, never 0
num='^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$'
le() { awk -v a="$1" -v b="$2" -v re="$num" 'BEGIN { exit !(a ~ re && a + 0 <= b + 0) }'; }
gt() { awk -v a="$1" -v b="$2" -v re="$num" 'BEGIN { exit !(a ~ re && a + 0 > b + 0) }'; }

N_LOW=4.0e-4; W_C=0.4; T_K=300; SIGMA=3.0e-6; PATH_M=20; CHANNEL=100
"$PY" -I "$HERE/make_models.py" "$WORK/models" || { bad "models not built"; exit 1; }

# run NAME [BIN] -> $WORK/NAME (an extrapolation; the status of the run)
run() {
  local dir="$WORK/${3:-$1}" bin="${2:-$AZURE2_BIN}"
  mkdir -p "$dir/output" "$dir/checks"
  cp "$WORK/models/$1.azr" "$dir/t.azr"
  cp "$HERE/../udr_low_energy/udr_delta.dat" "$dir/"
  (cd "$dir" && $RUN "$bin" extrapolate --no-gui t.azr < /dev/null > run.log 2>&1)
}
cmp_() { "$PY" -I "$HERE/analyze.py" "$@" 2>&1; }
dirs() { local d out=""; for d in "$@"; do out="$out $WORK/$d"; done; echo "$out"; }

for m in mix_low u_low c_low c_bare swap_low zero_low u_full_low mix_gauss mix_udr u_fine c_fine swap_gauss zero_gauss \
         u_full_gauss mix_plain_gauss u_plain_fine c_plain_fine mix_gauss_r4 mix_gauss_r8 mix_gauss_r64 mix_udr_r64 \
         u_full_gauss_r8 u_full_gauss_r64; do
  run "$m" || { bad "$m: the run failed: $(grep -m1 ERROR "$WORK/$m/run.log" | cut -c1-200)"; }
done

# (a) --validate and the run agree
verdict="$(cd "$WORK/mix_low" && "$AZURE2_BIN" --validate t.azr 2>&1)"
if grep -q "0 diagnostic(s), valid" <<< "$verdict" && [ -s "$WORK/mix_low/output/AZUREOut_aa=1_R=1.extrap" ] &&
   ! grep -q "ERROR" "$WORK/mix_low/run.log"; then
  ok "(a) the mixture under Doppler broadening: --validate accepts it and the run computes it"
else bad "(a) --validate: $(tail -1 <<< "$verdict"); run: $(grep -m1 ERROR "$WORK/mix_low/run.log" | cut -c1-160)"; fi

# (b) Doppler alone: the product of the one-nucleus transmissions
read -r w wexp rest <<< "$(cmp_ product $(dirs mix_low u_low c_low))"
if le "$w" 1e-9 && le "$wexp" 1e-7; then ok "(b) Doppler alone: T_mix = T_U T_C of the one-nucleus runs (max rel $w of T, $wexp of the exponent; $rest)"
else bad "(b) Doppler alone: T_mix vs T_U T_C: $w of T, $wexp of the exponent ($rest)"; fi

# (c) each nucleus with its own mass
read -r right wrong rest <<< "$(cmp_ mass $(dirs mix_low u_low c_bare) $N_LOW $W_C $T_K)"
if le "$right" 1e-4 && gt "$wrong" 0.1; then
  ok "(c) the 12C term is broadened with the 12C mass (max |dT| $right against the free-gas integral; $wrong with the 238U mass; $rest)"
else bad "(c) the 12C term against the free-gas integral: $right with the 12C mass (want <= 1e-4), $wrong with the 238U mass (want > 0.1) ($rest)"; fi

# (d) a resolution kernel over the transmission
read -r w rest <<< "$(cmp_ gauss $(dirs mix_gauss u_fine c_fine) $SIGMA)"
if le "$w" 2e-4; then ok "(d) Doppler + Gaussian spread: T = the Gaussian average of T_U T_C (max rel $w; $rest)"
else bad "(d) Doppler + Gaussian spread vs the fold of T_U T_C: $w ($rest)"; fi
read -r w rest <<< "$(cmp_ gauss $(dirs mix_plain_gauss u_plain_fine c_plain_fine) $SIGMA)"
if le "$w" 2e-4; then ok "(d) Gaussian spread without Doppler: T = the Gaussian average of T_U T_C (max rel $w; $rest)"
else bad "(d) Gaussian spread without Doppler vs the fold of T_U T_C: $w ($rest)"; fi
read -r w rest <<< "$(cmp_ udr $(dirs mix_udr u_fine c_fine) $PATH_M $CHANNEL)"
if le "$w" 1e-3; then ok "(d) Doppler + time-of-flight channel: T = the average of T_U T_C over the channel (max rel $w; $rest)"
else bad "(d) Doppler + time-of-flight channel vs the fold of T_U T_C: $w ($rest)"; fi

# (e) limits
limit() {  # limit WHAT A B TOL
  local w rest
  read -r w rest <<< "$(cmp_ same $(dirs "$2" "$3"))"
  if le "$w" "$4"; then ok "(e) $1 (max rel $w; $rest)"; else bad "(e) $1: $w, want <= $4 ($rest)"; fi
}
limit "12C abundance 0, Doppler alone = the 238U sample" zero_low u_full_low 1e-10
limit "12C abundance 0, Doppler + Gaussian = the 238U sample" zero_gauss u_full_gauss 1e-4
limit "terms swapped (12C active), Doppler alone: the same T" swap_low mix_low 1e-10
limit "terms swapped (12C active), Doppler + Gaussian: the same T" swap_gauss mix_gauss 1e-6

# (f) the gradient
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
  bad "(f) the gradient check listed $nrow parameters ($kinds; want 10, 2, 2, 2)"
  tail -5 "$WORK/grad/run.log" | sed 's/^/          /'
else
  read -r fd jac <<< "$(awk '{ a = $1 < 0 ? -$1 : $1; if (a > m) m = a
                               d = $1 - $2; if (d < 0) d = -d; if (d > w) w = d
                               e = $1 - $3; if (e < 0) e = -e; if (e > v) v = e }
                             END { printf "%.2e %.2e", w / m, v / m }' "$WORK/grad/rows")"
  if le "$fd" 1e-4; then ok "(f) gradient = finite differences for $kinds ($fd of the largest)"
  else bad "(f) gradient vs finite differences: $fd of the largest"; fi
  if le "$jac" 1e-8; then ok "(f) Jacobian-path gradient = adjoint gradient ($jac of the largest)"
  else bad "(f) Jacobian-path vs adjoint gradient: $jac of the largest"; fi
fi

# (h) doppler_rows: the broadened values at N energies per Doppler width, taken linearly between them
rows() {  # rows WHAT A B TOL -> the difference in $rows_w
  local rest
  read -r rows_w rest <<< "$(cmp_ same $(dirs "$2" "$3"))"
  if le "$rows_w" "$4"; then ok "(h) $1 (max rel $rows_w; $rest)"; else bad "(h) $1: $rows_w, want <= $4 ($rest)"; fi
}
rows "doppler_rows 8, Doppler + Gaussian: the T of the rows at every node" mix_gauss_r8 mix_gauss 2e-4; r8="$rows_w"
rows "doppler_rows 4: within 1e-3" mix_gauss_r4 mix_gauss 1e-3; r4="$rows_w"
if gt "$r4" "$r8" && gt "$r8" 0; then ok "(h) the difference falls with the number of rows ($r4 at 4, $r8 at 8): the rows are in use"
else bad "(h) the difference does not fall with the number of rows ($r4 at 4, $r8 at 8)"; fi
rows "doppler_rows 64 would be more rows than the nodes: the rows at every node are kept" mix_gauss_r64 mix_gauss 1e-12
rows "doppler_rows 64, Doppler + time-of-flight channel" mix_udr_r64 mix_udr 1e-6
rows "one nucleus, doppler_rows 8" u_full_gauss_r8 u_full_gauss 2e-4
rows "one nucleus, more rows asked than nodes: the T without the field" u_full_gauss_r64 u_full_gauss 1e-12
mkdir -p "$WORK/rows_no_doppler"; cp "$WORK/models/rows_no_doppler.azr" "$WORK/rows_no_doppler/t.azr"
verdict="$(cd "$WORK/rows_no_doppler" && "$AZURE2_BIN" --validate t.azr 2>&1)"
if grep -q "doppler_rows: error E_FIELD_NOT_APPLICABLE" <<< "$verdict"; then ok "(h) doppler_rows without a doppler line is refused"
else bad "(h) doppler_rows without a doppler line: $(tail -1 <<< "$verdict")"; fi
mkdir -p "$WORK/grad_rows/output" "$WORK/grad_rows/checks"
cp -r "$WORK/models/data" "$WORK/grad_rows/data"; cp "$WORK/models/grad_rows.azr" "$WORK/grad_rows/t.azr"
(cd "$WORK/grad_rows" && AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_ROWS=100000 \
   $RUN "$AZURE2_BIN" fit --use-gradient --no-grid-replacement --no-gui t.azr < /dev/null > run.log 2>&1)
read -r nrow fd jac <<< "$(awk '{ sub(/\r$/, "") }
     /^\[grad-check\] idx / { a = f = j = ""
       for (i = 4; i <= NF; i++) { if ($i == "analytic") a = $(i + 1); if ($i == "fd") f = $(i + 1); if ($i == "jacobian") j = $(i + 1) }
       n++; x = a < 0 ? -a : a; if (x > m) m = x
       d = a - f; if (d < 0) d = -d; if (d > w) w = d
       e = a - j; if (e < 0) e = -e; if (e > v) v = e }
     END { if (n > 0 && m > 0) printf "%d %.2e %.2e", n, w / m, v / m; else print "0 nan nan" }' "$WORK/grad_rows/run.log")"
if [ "$nrow" = 16 ] && le "$fd" 1e-4 && le "$jac" 1e-8; then
  ok "(h) with doppler_rows 16: gradient = finite differences for 16 parameters ($fd of the largest; Jacobian path $jac)"
else bad "(h) with doppler_rows 16: gradient check of $nrow parameters (want 16): $fd vs finite differences, $jac vs the Jacobian path"; fi

# (g) against a build from before the change (optional)
if [ -n "${REF_AZURE2:-}" ]; then
  same=0; diff=0
  for m in u_low c_low u_fine u_full_gauss u_plain_fine; do
    run "$m" "$REF_AZURE2" "ref_$m"
    for f in "$WORK/ref_$m"/output/AZUREOut_*.extrap; do
      [ -e "$f" ] || continue
      if same_file "$f" "$WORK/$m/output/$(basename "$f")"; then same=$((same + 1)); else diff=$((diff + 1)); fi
    done
  done
  if [ "$diff" -eq 0 ] && [ "$same" -ge 5 ]; then ok "(g) one nucleus: $same output files byte-identical to $REF_AZURE2"
  else bad "(g) one nucleus: $diff of $((same + diff)) output files differ from $REF_AZURE2"; fi
  run mix_low "$REF_AZURE2" ref_mix_low
  if grep -q "ERROR: .*do not share the base point's sub-point grid" "$WORK/ref_mix_low/run.log"; then
    ok "(g) the reference build refuses the mixture (this test fails on it)"
  else bad "(g) the reference build does not refuse the mixture: it is not a build from before the change"; fi
fi

if [ "$failures" -eq 0 ]; then echo "PASS: transmission of a sample of several nuclei under Doppler broadening and a resolution"
else echo "FAIL: $failures check(s)"; exit 1; fi
