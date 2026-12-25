#!/usr/bin/env bash
#
# external_r (<externalR>): the external R-function of ENDF-102 eq. D.77 (LRF=7 KBK with LBK=2; SAMMY's R-external)
# added to the diagonal R of the channels a record names, folded into the channels' rows (physics/ExternalR.h).
# Models (models/): n + 238U formal Reich-Moore, the s-wave levels of tests/no_shift (a bound level and two
# resonances), includeAllJPi=1 maxOrbitalMomentum=1 (the p-wave groups have no level); record s0 on l = 0 (lab eV,
# all seven numbers nonzero), record p1 on l = 1, J = 3/2 only (lab keV); 22 energies from 1 eV to 100 keV lab.
#
#   (a) use_shift=0 and (b) use_shift=1 (L = S - B + iP with a real part: B at the bound level): sigma_el and
#       sigma_cap against verify.py, which adds R_ext to R and writes (1 - R L)^-1 R out directly (not through the
#       fold), 5e-8; the groups with levels (1/2+) and without (3/2-, and 1/2- with no record) are all in the sums;
#   (c) a record with all coefficients 0 gives files identical to no record;
#   (d) e_up inside the energy range: NaN above it (the logarithm), finite below;
#   (e) refused: use_brune=1, e_up <= e_down (E_EXTERNAL_R_RANGE), a photon pair (E_EXTERNAL_R_PAIR_KIND);
#   (f) the truth is sensitive: verify.py without R_ext, and without its logarithmic terms, fails on (a).
# Fails on builds before external_r (2026-12-20): <externalR> is an unknown section and the project is refused.
#
#   ./tests/external_r/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/external_r.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
pass=0
fail=0
ok() { echo "  ok    $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }

# run MODEL: extrapolate models/MODEL.azr in WORK/MODEL; AZURE2's exit code
run() {
  local m=$1
  mkdir -p "$WORK/$m/output" "$WORK/$m/checks"
  # a project refused when it is read is kept as models/<m>.azr.in: physics_pathway_table loads every *.azr in tests/
  local src="$HERE/models/$m.azr"; [ -f "$src" ] || src="$src.in"
  cp "$src" "$WORK/$m/$m.azr"
  (cd "$WORK/$m" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui "$m.azr" > run.log 2>&1)
}
el() { echo "$WORK/$1/output/AZUREOut_aa=1_R=1.extrap"; }
cap() { echo "$WORK/$1/output/AZUREOut_aa=1_R=2.extrap"; }

echo "=== external_r: n + 238U, R_ext on l = 0 and on l = 1, J = 3/2"
for m in rext_shift0 rext_shift1 zero_shift0 none_shift0 outside_shift0; do
  if run "$m" && [ -s "$(el "$m")" ] && [ -s "$(cap "$m")" ]; then ok "$m ran"
  else bad "$m did not run"; tail -3 "$WORK/$m/run.log"; fi
done

for conv in shift0 shift1; do
  m=rext_$conv
  [ -s "$(el "$m")" ] || continue
  for kind in el cap; do
    f=$(el "$m"); [ "$kind" = cap ] && f=$(cap "$m")
    if line=$("$PY" "$HERE/verify.py" "$HERE/models/$m.azr" "$f" "$kind" "$conv" 5e-8); then ok "($([ $conv = shift0 ] && echo a || echo b)) $line"
    else bad "($([ $conv = shift0 ] && echo a || echo b)) $line"; fi
  done
done

if [ -s "$(el zero_shift0)" ] && cmp -s "$(el zero_shift0)" "$(el none_shift0)" && cmp -s "$(cap zero_shift0)" "$(cap none_shift0)"; then
  ok "(c) R_ext = 0: files identical to no record"
else bad "(c) R_ext = 0 changed the result"; fi

nan=$(awk 'NF >= 4 && $4 ~ /nan/ { n++ } END { print n + 0 }' "$(el outside_shift0)" 2>/dev/null)
fin=$(awk 'NF >= 4 && $4 !~ /nan/ && $1 < 0.0499 { n++ } END { print n + 0 }' "$(el outside_shift0)" 2>/dev/null)
above=$(awk 'NF >= 4 && $1 > 0.0499 { n++ } END { print n + 0 }' "$(el outside_shift0)" 2>/dev/null)
if [ "${above:-0}" -gt 0 ] && [ "$nan" = "$above" ] && [ "${fin:-0}" -gt 10 ]; then
  ok "(d) e_up = 50 keV lab: $nan energies above it NaN, $fin below finite"
else bad "(d) outside (e_down, e_up): $nan NaN, $above above e_up, $fin finite below"; fi

run refuse_brune
if [ $? -ne 0 ] && grep -q "external R-function needs the formal basis" "$WORK/refuse_brune/run.log"; then ok "(e) use_brune=1 refused"
else bad "(e) use_brune=1 not refused"; tail -3 "$WORK/refuse_brune/run.log"; fi
for r in range:E_EXTERNAL_R_RANGE photon:E_EXTERNAL_R_PAIR_KIND; do
  run "refuse_${r%:*}"
  if [ $? -ne 0 ] && grep -q "${r#*:}" "$WORK/refuse_${r%:*}/run.log"; then ok "(e) ${r%:*} refused (${r#*:})"
  else bad "(e) ${r%:*} not refused with ${r#*:}"; tail -3 "$WORK/refuse_${r%:*}/run.log"; fi
done

for mut in no-rext no-log; do
  if [ -s "$(el rext_shift0)" ] && ! "$PY" "$HERE/verify.py" "$HERE/models/rext_shift0.azr" "$(el rext_shift0)" el shift0 5e-8 "--$mut" > /dev/null; then
    ok "(f) the truth --$mut does not match: the check can tell"
  else bad "(f) the truth --$mut matches the output of (a): the check cannot tell"; fi
done

echo "external_r: passed $pass, failed $fail"
[ $fail -eq 0 ]
