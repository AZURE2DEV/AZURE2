#!/usr/bin/env bash
#
# The chi-squared a fit reports at its end is the chi-squared of a calculation from its own param.sav (2026-11-28).
#
# Found by the bug hunt before main: a fit reported 37.17260 and `calculate --parameter-file=param.sav` gave 37.17422.
# The cause is the file, not the mesh: the fit's last evaluation runs on the run's own working copy (set up from the
# project and handed the final vector once, as a calculation's), and a calculation from a file that holds that vector
# to every bit gives the fit's number to every printed digit (13N, natural_neon, screening_6li, 17O, a refused-trial-
# point fit and an energy-shift fit, each stopped by --max-calls).  param.sav held 8 significant digits; a fit stopped
# away from its minimum has a gradient, and the rounding moved chi^2 (natural_neon: 3029.88539 -> 3029.87539, 3e-6).
# Now param.sav (and param.par, param.fit) hold 17 significant digits, which read back to the same double.
#
#   (a) tests/13N, `fit --max-calls=400` (stopped by the call limit, EDM 12): its Total Chi-Squared equals the
#       calculation's from output/param.sav to 1e-11 relative (before: 29988.027912 against 29988.0305405, 9e-8);
#   (b) the values of param.sav carry 17 significant digits.
#
#   ./tests/fit_param_sav_roundtrip/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
RUN="$(guard_command 600)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/fit_param_sav_roundtrip.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

d="$WORK/13N"
mkdir -p "$d/output" "$d/checks"
cp "$HERE/../13N/13N.azr" "$d/"
ln -s "$HERE/../13N/data" "$d/data"
(cd "$d" && $RUN "$AZURE2_BIN" fit --max-calls=400 13N.azr < /dev/null > fit.log 2>&1); rc_fit=$?
cp "$d/output/param.sav" "$d/fitted.sav" 2>/dev/null
(cd "$d" && $RUN "$AZURE2_BIN" calculate --parameter-file=fitted.sav 13N.azr < /dev/null > calc.log 2>&1); rc_calc=$?
fit="$(awk '/^Total Chi-Squared:/ { v = $3 } END { print v }' "$d/fit.log")"
calc="$(awk '/^Total Chi-Squared:/ { v = $3 } END { print v }' "$d/calc.log")"
if [ "$rc_fit" = 0 ] && [ "$rc_calc" = 0 ] &&
   awk -v a="$fit" -v b="$calc" 'BEGIN { if (!(a ~ /^ *[-+]?\.?[0-9]/ && b ~ /^ *[-+]?\.?[0-9]/)) exit 1;
                                         r = (a - b) / a; if (r < 0) r = -r; exit !(r <= 1e-11) }'; then
  ok "13N fit stopped at 400 calls: chi2 $fit, a calculation from its param.sav $calc"
else
  bad "13N: fit exit $rc_fit chi2 '$fit', calculation from param.sav exit $rc_calc chi2 '$calc'"
fi

# (b) every value of param.sav with 17 significant digits (d.dddddddddddddddde+XX); the header lines (#parametrization,
# #levels since 2026-12-06) are not values
if [ -s "$d/fitted.sav" ] &&
   awk '$1 !~ /^#/ && NF >= 3 { n++; if ($2 !~ /^-?[0-9]\.[0-9]{16}e[-+][0-9]+$/) { bad = 1 } } END { exit !(n > 0 && !bad) }' "$d/fitted.sav"; then
  ok "param.sav: every value with 17 significant digits"
else
  bad "param.sav values: $(awk '$1 !~ /^#/ { print; exit }' "$d/fitted.sav" 2>/dev/null)"
fi

if [ "$failures" -ne 0 ]; then echo "  FAIL ($failures)"; exit 1; fi
echo "  PASS"
