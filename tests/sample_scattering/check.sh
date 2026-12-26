#!/usr/bin/env bash
#
# The single- and multiple-scattering terms of a neutron capture yield ("scattering single|multiple" on a target of
# kind sample; SAMMY manual III.D, infinite slab): Y = Y0 + Y1 + Y2.  Truth independent of the engine (truth.py: its
# own Reich-Moore cross sections, the elastic distribution from U, scipy quad on the exact cross sections at E', a
# Nystrom solution of the y equation, E_3 from scipy) on four levels of n + 28Si (make_models.py), and SAMMY 2 itself
# on its test case tr039 (58Ni + n, 125 levels; sammy_58ni.py, sammy_tr039.dat):
#
#   (a) the truth's own sigma_c, sigma_t and sigma_el equal the engine's to 1e-6 (the truth's cross sections are the
#       model's);
#   (b) "scattering none" is byte-identical to no field (the default is today's Y0), and Y0 equals the truth to 1e-8;
#   (c) Y0, Y1 (single - y0) and Y2 (multiple - single, F = 1) term by term against the truth, each to 2e-5 of Y
#       (Y1 and Y2 up to 0.8 and 0.9 of Y0); multiple with thickness 0.5 cm, radius 2 cm (F = 1.25) to 2e-5 of Y.
#       The truth takes the cross sections at E' exactly, the engine from its table (linear between nodes to 2e-5):
#       the agreement bounds the interpolation error;
#   (d) mutations the truth tells apart (each must FAIL by more than 1e-3 of Y): an isotropic lab distribution, E' = E,
#       the manual's printed "+" in the backward kernel, Y2 left out, and (under the beam) the terms added after the
#       kernel instead of at every sub-point;
#   (e) a Gaussian beam spread of 0.8 keV: (Y with the terms) - (Y0) = the kernel average of the truth's Y1 + Y2, to
#       2e-5 of Y (the terms act at every sub-point, before the resolution kernel, as SAMMY orders them);
#   (f) refused with an ERROR naming the field and no output: scattering on a transmission, thickness without radius,
#       thickness and radius without "multiple", an unknown mode, scattering on a target of kind none;
#   (g) a fit of the 1/2+ neutron width from 10 % off to multiple-scattering yields of the model (1 % errors) returns
#       it to 1e-4, with MIGRAD and with --use-gradient (the analytic gradient bails to finite differences for these
#       data sets: "analytic BAILED");
#   (h) SAMMY tr039 (double scattering, infinite slab, 300 K free gas and 0 K, SAMMY run on a refined grid):
#       Y0, Y1, Y2 and Y of the engine against SAMMY's, 90th percentile of |difference| / Y below 5e-4 for every term
#       (and Y0 at 0 K below 1e-6 at every energy); Y1 at four energies where SAMMY and the engine differ most, by an
#       independent quadrature: the engine to 1e-4 of Y1 (SAMMY's own grid leaves it 0.3-0.6 % off there);
#   (i) with REF_AZURE2 set (a build of the base commit): the yields without the field are byte-identical to it;
#   (j) the finite disk ("geometry disk", III D.9-D.12): a disk 0.5 cm thick, 2 cm radius under a 1.5 cm beam --
#       Y0, Y1 (disk single - y0), Y2 (disk multiple - disk single, F = 1 + 0.5/1.5) and the disk's part of Y1
#       (disk single - slab single) against the truth's three-dimensional quadrature of the edge term, each to 2e-5
#       of Y; the beam as wide as the sample (the rim in the beam) to 2e-5 of Y; a beam of 3 cm byte-identical to the
#       beam = sample; radius 1e9 cm and thickness 1e-10 cm give the slab's Y1 to 1e-8 of Y; mutations the truth
#       tells apart: no edge term, R0 = the sample's radius under the 1.5 cm beam, the depth weights of forward and
#       backward exchanged, F = 1 + Z/R_sample; refused: a disk without its size, a beam radius on a slab;
#   (k) SAMMY tr039 in its finite-cylinder modes (1cl, 2cl of the case's input t039h_1cl.inp; 0.58 cm, radius 2.1 cm,
#       beam 1.8 cm), refined grid, 0 K: Y0, Y1, Y2, Y and the disk's parts of Y1 and Y2 against SAMMY's; the disk's
#       Y1 at three energies where the two differ most by an independent quadrature, the engine to 2e-5 of Y1 (SAMMY's
#       Q table leaves it 0.1-0.3 % off; README).
#
#   ./tests/sample_scattering/check.sh path/to/AZURE2
#   REF_AZURE2=path/to/reference/AZURE2 ./tests/sample_scattering/check.sh path/to/AZURE2

set -uo pipefail
same_file() { [ -f "$2" ] && [ "$(tr -d '\r' < "$1")" = "$(tr -d '\r' < "$2")" ]; }
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"
export PYTHONDONTWRITEBYTECODE=1  # sammy_58ni.py imports truth.py: no __pycache__ in the source tree
"$PY" -c "import numpy, scipy" 2> /dev/null || { echo "skip: the truth needs numpy and scipy"; exit 0; }

WORK="$(mktemp -d "${TMPDIR:-/tmp}/sample_scattering.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
# a python check: its line, ok when it exits 0
pycheck() {
  local label="$1" out rc=0; shift
  out="$("$PY" "$@" 2> /dev/null)" || rc=$?
  while IFS= read -r line; do [ -n "$line" ] && echo "        $line"; done <<< "$out"
  if [ "$rc" = 0 ] && [ -n "$out" ]; then ok "$label"; else bad "$label"; fi
}
# a mutation: the check must fail (exit 1, "told apart"), never pass or crash
mutant() {
  local label="$1" out rc=0; shift
  out="$("$PY" "$@" 2> /dev/null)" || rc=$?
  if [ "$rc" = 1 ] && grep -q "told apart" <<< "$out" && ! grep -q "not told apart" <<< "$out"; then ok "$label: $out"
  else bad "$label (exit $rc): $out"; fi
}
# the run's one extrapolation output (R=2 for capture, R=1 for the elastic; nothing when the run was refused)
X() { local f=("$WORK/$1"/output/AZUREOut_*.extrap); echo "${f[0]}"; }
run() { (cd "$WORK/$1" && run_limited 600 "$AZURE2_BIN" "${2:-extrapolate}" "$1.azr" < /dev/null > run.log 2>&1); }

"$PY" -I "$HERE/make_models.py" "$WORK" || { bad "models not built"; exit 1; }
for m in bare_c bare_t bare_e y0 y0_none single multi_inf multi spread0 spread disk_single disk_single_full \
         disk_beam_wide disk_multi disk_wide disk_thin; do
  run $m || bad "$m: the run failed ($(tail -2 "$WORK/$m/run.log" | tr '\n' ' '))"
done
TRUTH="$HERE/truth.py"

echo "(a) the truth's cross sections"
for k in c t e; do pycheck "(a) sigma_$k" "$TRUTH" xs "$WORK/bare_$k/bare_$k.azr" "$(X bare_$k)" $k 1e-6; done

echo "(b) the default"
if same_file "$(X y0)" "$(X y0_none)"; then ok "(b) scattering none = no field, byte for byte"
else bad "(b) scattering none differs from no field"; fi
pycheck "(b) Y0 = truth" "$TRUTH" yield "$WORK/y0/y0.azr" "$(X y0)" 0 1e-8

echo "(c) the terms against the truth"
pycheck "(c) Y0, Y1, Y2 term by term (F = 1)" "$TRUTH" terms "$WORK/multi_inf/multi_inf.azr" "$(X y0)" "$(X single)" \
  "$(X multi_inf)" 2e-5
pycheck "(c) Y0 + Y1 + Y2 with F = 1 + 0.5/2" "$TRUTH" yield "$WORK/multi/multi.azr" "$(X multi)" 2 2e-5

echo "(d) mutations"
for mu in iso eprime sign; do mutant "(d) $mu" "$TRUTH" yield "$WORK/single/single.azr" "$(X single)" 1 1e-3 $mu; done
mutant "(d) noy2" "$TRUTH" yield "$WORK/multi/multi.azr" "$(X multi)" 2 1e-3 noy2
mutant "(d) nofold" "$TRUTH" fold "$WORK/spread/spread.azr" "$(X spread)" "$(X spread0)" 0.0008 1e-3 nofold

echo "(e) under a Gaussian beam spread"
pycheck "(e) (Y - Y0) = kernel average of Y1 + Y2" "$TRUTH" fold "$WORK/spread/spread.azr" "$(X spread)" "$(X spread0)" \
  0.0008 2e-5

echo "(f) refusals"
refused() {
  local m="$1" field="$2"
  run "$m"; local rc=$?
  if [ "$rc" != 0 ] && grep -q "ERROR.*$field" "$WORK/$m/run.log" && [ ! -f "$(X "$m")" ]; then
    ok "(f) $m refused: $(grep -m1 "ERROR.*$field" "$WORK/$m/run.log" | cut -c1-150)"
  else bad "(f) $m not refused as expected (exit $rc)"; fi
}
refused refuse_trans "scattering"
refused refuse_radius "radius"
refused refuse_single_geometry "thickness"
refused refuse_mode "scattering"
refused refuse_kind "scattering"

echo "(g) fits"
"$PY" -I "$HERE/make_models.py" fitdata "$(X multi)" "$WORK" || bad "(g) fit model not built"
true_w="$(awk '$1 == "width_1_1" { print $2 }' "$WORK/multi/output/param.par")"
for opt in "" "--use-gradient"; do
  rm -f "$WORK/fit/output/param.sav"
  (cd "$WORK/fit" && run_limited 600 "$AZURE2_BIN" fit $opt fit.azr < /dev/null > "run$opt.log" 2>&1)
  w="$(awk '$1 == "width_1_1" { print $2 }' "$WORK/fit/output/param.sav" 2> /dev/null)"
  if awk -v a="$w" -v b="$true_w" 'BEGIN { exit !(a ~ /^[-+]?[0-9]/ && b ~ /^[-+]?[0-9]/ && (a - b) / b < 1e-4 && (b - a) / b < 1e-4) }'
  then ok "(g) fit ${opt:-(MIGRAD)}: width_1_1 $w, true $true_w"
  else bad "(g) fit ${opt:-(MIGRAD)}: width_1_1 '$w', true $true_w"; fi
done
(cd "$WORK/fit" && AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_ROWS=100000 \
   run_limited 600 "$AZURE2_BIN" fit --use-gradient fit.azr < /dev/null > gradcheck.log 2>&1)
if grep -q "analytic BAILED" "$WORK/fit/gradcheck.log"; then ok "(g) the analytic gradient bails to finite differences"
else bad "(g) no 'analytic BAILED' in the gradient check"; fi

echo "(h) SAMMY tr039"
REF="$HERE/sammy_tr039.dat"
"$PY" -I "$HERE/sammy_58ni.py" project "$REF" "$WORK/ni58" || bad "(h) 58Ni projects not built"
for t in 0K 300K; do
  for m in y0 single multi; do
    (cd "$WORK/ni58/${m}_$t" && run_limited 600 "$AZURE2_BIN" extrapolate "${m}_$t.azr" < /dev/null > run.log 2>&1) ||
      bad "(h) ${m}_$t: the run failed"
  done
done
N58="$WORK/ni58"
Xn() { local f=("$N58/$1"/output/AZUREOut_*.extrap); echo "${f[0]}"; }
pycheck "(h) 0 K: Y0, Y1, Y2, Y" "$HERE/sammy_58ni.py" compare "$REF" 4 "$(Xn y0_0K)" "$(Xn single_0K)" "$(Xn multi_0K)" 5e-4 \
  1e-6
pycheck "(h) 300 K free gas: Y0, Y1, Y2, Y" "$HERE/sammy_58ni.py" compare "$REF" 1 "$(Xn y0_300K)" "$(Xn single_300K)" \
  "$(Xn multi_300K)" 5e-4
pycheck "(h) Y1 where SAMMY and the engine differ most: independent quadrature" "$HERE/sammy_58ni.py" y1check "$REF" \
  "$(Xn y0_0K)" "$(Xn single_0K)" 1e-4 138006.5 137789.9 133983.4 141306

if [ -n "${REF_AZURE2:-}" ]; then
  echo "(i) the yields without the field against $REF_AZURE2"
  for m in y0 spread0; do
    mkdir -p "$WORK/ref_$m/output" "$WORK/ref_$m/checks"
    cp "$WORK/$m/$m.azr" "$WORK/ref_$m/ref_$m.azr"
    (cd "$WORK/ref_$m" && run_limited 600 "$REF_AZURE2" extrapolate "ref_$m.azr" < /dev/null > run.log 2>&1)
    if same_file "$(X $m)" "$(X ref_$m)"; then ok "(i) $m byte-identical to the reference build"
    else bad "(i) $m differs from the reference build"; fi
  done
fi

echo "(j) the finite disk"
pycheck "(j) Y0, Y1, Y2 and the disk's part of Y1 term by term" "$TRUTH" terms "$WORK/disk_multi/disk_multi.azr" \
  "$(X y0)" "$(X disk_single)" "$(X disk_multi)" 2e-5 "$(X single)"
TRUTH_STRIDE=4 pycheck "(j) beam = sample: Y0 + Y1" "$TRUTH" yield "$WORK/disk_single_full/disk_single_full.azr" \
  "$(X disk_single_full)" 1 2e-5
if same_file "$(X disk_beam_wide)" "$(X disk_single_full)"; then ok "(j) a beam wider than the sample = beam = sample"
else bad "(j) a beam wider than the sample differs from beam = sample"; fi
# max |a - b| / b over the rows of two extrapolations (fails on unequal row counts or no rows)
close() {
  awk -v tol="$3" 'BEGIN { if (tol !~ /^[0-9.eE+-]+$/) exit 2 }
    FNR == NR { if (NF >= 4 && $1 + 0 == $1) a[++n] = $4; next }
    NF >= 4 && $1 + 0 == $1 { m++; d = (a[m] - $4) / $4; if (d < 0) d = -d; if (d > w) w = d }
    END { printf "%.2e", w; exit !(n > 20 && n == m && w <= tol) }' "$1" "$2"
}
for m in disk_wide disk_thin; do
  if w="$(close "$(X $m)" "$(X single)" 1e-8)"; then ok "(j) $m = the slab's Y0 + Y1: max |difference| / Y $w"
  else bad "(j) $m differs from the slab's Y0 + Y1: $w"; fi
done
for mu in noedge r0 swap; do
  TRUTH_STRIDE=4 mutant "(j) $mu" "$TRUTH" yield "$WORK/disk_single/disk_single.azr" "$(X disk_single)" 1 1e-3 $mu
done
TRUTH_STRIDE=4 mutant "(j) f1" "$TRUTH" yield "$WORK/disk_multi/disk_multi.azr" "$(X disk_multi)" 2 1e-3 f1
refused refuse_disk_size "thickness"
refused refuse_beam_slab "beam_radius"

echo "(k) SAMMY tr039, finite cylinder"
REFD="$HERE/sammy_tr039_disk.dat"
"$PY" -I "$HERE/sammy_58ni.py" project "$REFD" "$WORK/ni58d" || bad "(k) 58Ni disk projects not built"
for m in y0 single multi disk_single disk_multi; do     # 0 K: the 300 K runs (README) add 8 minutes and only Doppler
  (cd "$WORK/ni58d/${m}_0K" && run_limited 600 "$AZURE2_BIN" extrapolate "${m}_0K.azr" < /dev/null > run.log 2>&1) ||
    bad "(k) ${m}_0K: the run failed"
done
Xd() { local f=("$WORK/ni58d/$1"/output/AZUREOut_*.extrap); echo "${f[0]}"; }
pycheck "(k) 0 K: Y0, Y1, Y2, Y, Y1c, Y2c" "$HERE/sammy_58ni.py" compare_disk "$REFD" 6 "$(Xd y0_0K)" "$(Xd single_0K)" \
  "$(Xd multi_0K)" "$(Xd disk_single_0K)" "$(Xd disk_multi_0K)" 5e-4
pycheck "(k) disk Y1 where SAMMY and the engine differ most: independent quadrature" "$HERE/sammy_58ni.py" y1check_disk \
  "$REFD" "$(Xd y0_0K)" "$(Xd disk_single_0K)" 2e-5 138200.2 137789.9 146012.2

if [ "$failures" = 0 ]; then echo "sample_scattering: all checks passed"; exit 0; fi
echo "sample_scattering: $failures check(s) FAILED"
exit 1
