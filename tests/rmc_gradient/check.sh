#!/usr/bin/env bash
#
# The analytic gradient with the Reich-Moore formalism (--use-rmc).  The photon channels enter the level matrix as
# -i gamma_g^2 on its diagonal (no off-diagonal term), and the capture cross section is the absorption less the
# particle exits: sigma_cap = (pi/k^2) g [sum 2 Im T_cc - sum |T_cc'|^2] with T = -i u on every particle exit.  Before
# this, every gradient entry refused the formalism and a fit took all its columns by finite differences.  Model
# (make_models.py): n + 238U, two s-wave levels (tests/rmc_total), every energy and reduced width free (neutron and
# photon), a third level fixed, five data sets: sigma_total, (n,n), (n,g), transmission and yield on a sample.  Formal
# parameters (use_rmc=1 refuses use_brune=1).  Three levels in two channels take the channel-space route, where the
# photon widths enter as complex level energies e = E - i sum g^2 (FormalBilinearAdjoint); the checks run on it
# (the profile counts channel-space solves) and again with AZURE_LEVEL_SPACE=1 on the level route (rank-two rows,
# the scalar pass's deferred K/N, the dense adjoint).  On each route:
#
#   (a) the fit starts (AZURE_GRAD_CHECK=exit, --use-gradient --no-grid-replacement) and the analytic block is used
#       (no "BAILED");
#   (b) chi^2 at its start = that of a calculation, 1e-9;
#   (c) the four reduced widths (two neutron, two photon: the Reich-Moore diagonal) = central finite differences,
#       1e-6 of the largest width component (step AZURE_GRAD_CHECK_H=1e-9, relative);
#   (d) the two level energies: their finite differences converge to the analytic value as h^2 (the resonances are
#       25 meV wide at E_x = 4.8 MeV, so a relative step of 1e-10 is still 0.5 meV): within 3e-3 at h = 1e-11 and at
#       least 30x closer than at h = 1e-10 (rounding ends the sequence near 1e-12);
#   (e) the Jacobian-path gradient (the residual rows of --use-lm) = the adjoint gradient, 1e-10.
#
#   The data are the model times 1 + 0.04 sin(...), 3 % errors (make_models.py, from a first calculation), so chi^2 is
#   of order N and the differences keep their digits.
#
#   ./tests/rmc_gradient/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
PY="$(command -v python3 || command -v python)"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/rmc_gradient.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
num='^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$'
le() { awk -v a="$1" -v b="$2" -v re="$num" 'BEGIN { exit !(a ~ re && a + 0 <= b + 0) }'; }

d="$WORK/formal"
mkdir -p "$d/seed/output" "$d/seed/checks" "$d/output" "$d/checks" "$d/calc/output" "$d/calc/checks"
"$PY" "$HERE/make_models.py" "$d/seed" || { bad "models not built"; exit 1; }
(cd "$d/seed" && run_limited 600 "$AZURE2_BIN" calculate --no-gui rmc.azr > run.log 2>&1)
"$PY" "$HERE/make_models.py" "$d" "$d/seed" || { bad "data from the model not written"; exit 1; }
cp "$d/rmc.azr" "$d/calc/"; ln -s "$d/data" "$d/calc/data"
(cd "$d/calc" && run_limited 600 "$AZURE2_BIN" calculate --no-gui rmc.azr > run.log 2>&1)
route_checks() {  # route_checks <name> <AZURE_LEVEL_SPACE>: (a)-(e) on one route
  local name="$1" ls="$2" r="$d/$1"
  mkdir -p "$r/output" "$r/checks"; cp "$d/rmc.azr" "$r/"; ln -sfn "$d/data" "$r/data"
  check() {  # check <h>: the gradient check with relative step h, its rows "kind analytic fd jacobian" into rows_<h>
    (cd "$r" && AZURE_LEVEL_SPACE="$ls" AZURE_PROFILE=1 AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 \
       AZURE_GRAD_CHECK_ROWS=100000 AZURE_GRAD_CHECK_H="$1" \
       run_limited 900 "$AZURE2_BIN" fit --use-gradient --no-grid-replacement --no-gui rmc.azr > "run_$1.log" 2>&1)
    awk '/^\[grad-check\] idx / { a = f = j = ""
           for (i = 4; i <= NF; i++) { if ($i == "analytic") a = $(i + 1); if ($i == "fd") f = $(i + 1); if ($i == "jacobian") j = $(i + 1) }
           print $4, a, f, j }' "$r/run_$1.log" > "$r/rows_$1"
  }
  check 1e-9; check 1e-10; check 1e-11
  local nchan
  nchan="$(awk '/\[profile\] +channel-space solves/ { s += $NF } END { print s + 0 }' "$r/run_1e-9.log")"
  if [ "$name" = channel ]; then
    [ "$nchan" -gt 0 ] && ok "[$name] the channel-space route is taken ($nchan solves)" \
      || bad "[$name] no channel-space solve: the route is not tested"
  else
    [ "$nchan" -eq 0 ] && ok "[$name] the level route only (no channel-space solve)" \
      || bad "[$name] $nchan channel-space solves with AZURE_LEVEL_SPACE=1"
  fi
  local head chi want nw ne w e11 ratio jac
  head="$(grep -m1 '^\[grad-check\] chi2' "$r/run_1e-9.log")"
  if [ -n "$head" ] && ! grep -q BAILED <<< "$head"; then ok "[$name] (a) the fit starts and the analytic block is used"
  else bad "[$name] (a) '${head:-no grad-check line}'"; grep -m2 -E "ERROR|error" "$r/run_1e-9.log"; fi
  chi="$(awk '/^\[grad-check\] chi2 / { sub(",", "", $3); print $3 }' "$r/run_1e-9.log")"
  want="$(awk '/^Total-Chi-Squared:/ { print $2 }' "$d/calc/output/chiSquared.out" 2>/dev/null)"
  if [ -n "$chi" ] && [ -n "$want" ] && awk -v a="$chi" -v b="$want" 'BEGIN { d = (a - b) / b; if (d < 0) d = -d; exit !(d <= 1e-9) }'; then
    ok "[$name] (b) chi2 at the start $chi = calculation $want"
  else bad "[$name] (b) chi2 at the start '$chi', calculation '$want'"; fi
  nw="$(awk '$1 == "gamma"' "$r/rows_1e-9" | wc -l | tr -d ' ')"
  ne="$(awk '$1 == "energy"' "$r/rows_1e-9" | wc -l | tr -d ' ')"
  if [ "$nw" -ne 4 ] || [ "$ne" -ne 2 ]; then bad "[$name] (c) the check listed $nw widths and $ne energies, want 4 and 2"
  else
    w="$(awk '$1 == "gamma" { a = $2 < 0 ? -$2 : $2; if (a > m) m = a; d = $2 - $3; if (d < 0) d = -d; if (d > x) x = d }
              END { printf "%.2e", x / m }' "$r/rows_1e-9")"
    le "$w" 1e-6 && ok "[$name] (c) widths (neutron and photon) = finite differences ($w of the largest)" \
      || bad "[$name] (c) widths vs finite differences: $w of the largest"
    read -r e11 ratio <<< "$(paste "$r/rows_1e-10" "$r/rows_1e-11" | awk '$1 == "energy" {
        r10 = ($2 - $3) / $2; if (r10 < 0) r10 = -r10; r11 = ($6 - $7) / $6; if (r11 < 0) r11 = -r11
        if (r11 > w) w = r11; q = r10 / (r11 + 1e-300); if (n == 0 || q < qm) qm = q; n++ }
        END { printf "%.2e %.0f", w, qm }')"
    le "$e11" 3e-3 && awk -v q="$ratio" 'BEGIN { exit !(q + 0 >= 30) }' \
      && ok "[$name] (d) energies: finite differences converge to the analytic value ($e11 at h = 1e-11, ${ratio}x closer than at 1e-10)" \
      || bad "[$name] (d) energies: $e11 at h = 1e-11, only ${ratio}x closer than at 1e-10"
    jac="$(awk '{ a = $2 < 0 ? -$2 : $2; if (a > m) m = a; e = $2 - $4; if (e < 0) e = -e; if (e > v) v = e }
                END { printf "%.2e", v / m }' "$r/rows_1e-9")"
    le "$jac" 1e-10 && ok "[$name] (e) Jacobian-path gradient = adjoint gradient ($jac of the largest)" \
      || bad "[$name] (e) Jacobian-path vs adjoint gradient: $jac of the largest"
  fi
}
route_checks channel 0
route_checks level 1

if [ "$failures" -eq 0 ]; then echo "rmc_gradient: all checks passed"; else echo "rmc_gradient: $failures check(s) FAILED"; fi
[ "$failures" -eq 0 ]
