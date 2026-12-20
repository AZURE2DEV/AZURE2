#!/usr/bin/env bash
#
# Fission channels (pair type 30): a channel with P = 1, S - B = 0 (L = i), no hard-sphere and no Coulomb phase,
# always open, its reduced-width amplitude a formal one (ENDF-102 D.1.3, SAMMY II B1.1-B1.5).  Model (models/): one
# 1/2+ group of n + 238U, formal Reich-Moore (use_rmc=1, capture eliminated), three levels with a neutron channel
# (l = 0), the eliminated photon channel and TWO fission channels (labels 0 and 1) of mixed signs; 26 energies from
# 1 eV to 10 keV lab.
#
#   (a) sigma_el, sigma_f (the exit into the fission pair, 238U(n,f)239U) and sigma_cap (the unitarity remainder minus
#       the neutron AND the fission exits) against verify.py (the 3-channel level matrix written out), 5e-8;
#   (b) use_brune=1 and transform=1 with a fission pair are refused at set-up, with the reason;
#   (c) a differential cross section into a fission pair is refused (E_REACTION_NOT_ALLOWED);
#   (d) the truth sees the interference of the two fission channels: verify.py with the sign of fission channel 1 of
#       level 2 flipped fails on the output of (a) (sigma_f);
#   (e) the truth sees the capture rule: capture as 1 - |U_nn|^2 (fission exits not subtracted) fails on (a).
# Fails on builds before pair type 30 (2026-12-20): the pair type is unknown and the project is refused.
#
#   ./tests/fission/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/fission.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
pass=0
fail=0
ok() { echo "  ok    $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }

# run MODEL: extrapolate models/MODEL.azr in WORK/MODEL; returns AZURE2's exit code
run() {
  local m=$1
  mkdir -p "$WORK/$m/output" "$WORK/$m/checks"
  # a project refused when it is read is kept as models/<m>.azr.in: physics_pathway_table loads every *.azr in tests/
  local src="$HERE/models/$m.azr"; [ -f "$src" ] || src="$src.in"
  cp "$src" "$WORK/$m/$m.azr"
  (cd "$WORK/$m" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui "$m.azr" > run.log 2>&1)
}
out() { echo "$WORK/fission/output/AZUREOut_aa=1_R=$1.extrap"; }

echo "=== fission: n + 238U, one 1/2+ group, neutron + two fission channels + eliminated capture"
if run fission && [ -s "$(out 1)" ] && [ -s "$(out 2)" ] && [ -s "$(out 3)" ]; then ok "fission ran"
else bad "fission did not run"; tail -5 "$WORK/fission/run.log"; fi

for kind in el:1 cap:2 fis:3; do
  f=$(out "${kind#*:}")
  [ -s "$f" ] || continue
  if line=$("$PY" "$HERE/verify.py" "$HERE/models/fission.azr" "$f" "${kind%:*}" 5e-8); then ok "(a) $line"
  else bad "(a) $line"; fi
done

for m in fission_brune:use_brune=1 fission_transform:transform=1; do
  run "${m%:*}"
  if [ $? -ne 0 ] && grep -q "fission pair (pair type 30) needs the formal basis.*has ${m#*:}" "$WORK/${m%:*}/run.log"; then
    ok "(b) ${m#*:} with a fission pair refused"
  else bad "(b) ${m#*:} with a fission pair was not refused"; tail -3 "$WORK/${m%:*}/run.log"; fi
done

run fission_diff
if [ $? -ne 0 ] && grep -q "is a fission pair: its channels carry no angular momentum" "$WORK/fission_diff/run.log"; then
  ok "(c) dsigma/dOmega into a fission pair refused"
else bad "(c) dsigma/dOmega into a fission pair was not refused"; tail -3 "$WORK/fission_diff/run.log"; fi

if [ -s "$(out 3)" ] && ! "$PY" "$HERE/verify.py" "$HERE/models/fission.azr" "$(out 3)" fis 5e-8 --flip-label 1 > /dev/null; then
  ok "(d) the truth with one fission sign flipped does not match sigma_f: the check sees the interference"
else bad "(d) the truth with a fission sign flipped matches sigma_f: the check cannot tell"; fi

if [ -s "$(out 2)" ] && ! "$PY" "$HERE/verify.py" "$HERE/models/fission.azr" "$(out 2)" cap 5e-8 --cap-without-fission > /dev/null; then
  ok "(e) capture with the fission exits not subtracted does not match: the check sees the capture rule"
else bad "(e) capture without the fission subtraction matches: the check cannot tell"; fi

echo "fission: passed $pass, failed $fail"
[ $fail -eq 0 ]
