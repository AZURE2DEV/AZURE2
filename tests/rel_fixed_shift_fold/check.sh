#!/usr/bin/env bash
#
# A folded data set with a FIXED energy shift under relativistic kinematics (relativistic=1) is computed, not NaN.
#
# Found 2026-12-12 (12C+a, the Ames 1982 12C(a,a0) excitation functions with a Gaussian beam spread and a shared energy
# offset held fixed): every point of the data set was NaN, total chi^2 nan (1e+100 in a fit), with "shifted fold: the
# lower edge of the moved support ... is outside the point's planned nodes".  The planner centred a shifted point's
# nodes at the linear lab -> c.m. factor times the lab shift (PointShift), while the shift step moves the point with
# the relativistic map; a varied shift has a reach that absorbed the few-eV difference, a fixed one has none.
#
#   models/fixed.azr   12C+a, one 1- level, Ames 1982 12C(a,a0) at 30 deg lab, 20 points E_lab 11.75-12.05 MeV
#                      (data/ames030.dat), beam spread 4.246 keV lab, energy offset +18.396 keV FIXED, relativistic=1.
# Variants are written here from it: the offset negative, the offset varied (fit, same value), relativistic=0.
#   (a) relativistic, offset +18.4 keV fixed: exit 0, a finite total chi^2, no "shifted fold" message;
#   (b) the same with the offset -18.4 keV;
#   (c) the fixed and the varied offset (same value) give the same model at every point within 1e-5 (they differ only
#       by the placement of the support's nodes);
#   (d) the same for relativistic=0, the path the fix leaves alone.
# Before the fix (a) and (b) fail: total chi^2 nan.
#
#   ./tests/rel_fixed_shift_fold/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
. "$HERE/../lib/edit_guard.sh"
RUN="$(guard_command 120)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/rel_fixed_shift_fold.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
OUT=output/AZUREOut_aa=1_R=1.out
OFFSET='offset 0.018396135317751323 MeV fixed'

# run NAME [sed expressions...]: models/fixed.azr edited by the expressions, run in $WORK/NAME; sets $rc
run() {
  local d="$WORK/$1"; shift
  mkdir -p "$d/output" "$d/checks"
  cp -r "$HERE/models/data" "$d/data"
  if [ "$#" -gt 0 ]; then
    edited "$HERE/models/fixed.azr" "$d/m.azr" sed "$@" || { rc=99; return; }
  else
    cp "$HERE/models/fixed.azr" "$d/m.azr"
  fi
  (cd "$d" && $RUN "$AZURE2_BIN" calculate m.azr < /dev/null > run.log 2>&1)
  rc=$?
  echo "$rc" > "$d/rc"
}
total() { awk '/^Total-Chi-Squared:/ { print $2 }' "$WORK/$1/output/chiSquared.out" 2>/dev/null; }
finite() { [[ "$1" =~ ^[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?$ ]] && awk -v x="$1" 'BEGIN { exit !(x ~ /^ *[-+]?\.?[0-9]/ && x + 0 < 1e99) }'; }

grep -q "^relativistic=1$" "$HERE/models/fixed.azr" && grep -q "$OFFSET" "$HERE/models/fixed.azr" ||
  { echo "  FAIL  models/fixed.azr is not the relativistic fixed-offset model"; exit 1; }

# (a), (b)
run plus
run minus -e "s/$OFFSET/offset -0.018396135317751323 MeV fixed/"
grep -q "offset -0.0183" "$WORK/minus/m.azr" || bad "minus: the offset not made negative"
for m in plus minus; do
  t="$(total "$m")"; rc="$(cat "$WORK/$m/rc")"
  if [ "$rc" = 0 ] && finite "$t" && ! grep -q "shifted fold" "$WORK/$m/run.log"; then
    ok "relativistic, offset $m 18.4 keV fixed: total chi^2 $t"
  else
    bad "relativistic, offset $m 18.4 keV fixed: exit $rc, total chi^2 '${t}'; $(grep -m1 'shifted fold' "$WORK/$m/run.log" | cut -c1-200)"
  fi
done

# (c), (d): fixed against varied, point by point (column 4, the model)
compare() {  # compare A B LABEL
  if [ -s "$WORK/$1/$OUT" ] && [ -s "$WORK/$2/$OUT" ]; then
    worst="$(paste <(awk 'NF >= 4 { print $4 }' "$WORK/$1/$OUT") <(awk 'NF >= 4 { print $4 }' "$WORK/$2/$OUT") |
             awk '{ d = ($1 - $2) / $2; if (d < 0) d = -d; if (!(d == d) || $1 != $1 + 0) bad = 1; if (d > w) w = d; n++ }
                  END { if (bad || n != 20) print "bad"; else printf "%.3g\n", w }')"
    if [ "$worst" != bad ] && awk -v w="$worst" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 <= 1e-5) }'; then
      ok "$3: fixed and varied offset agree within $worst at all 20 points"
    else
      bad "$3: fixed against varied offset, worst relative difference $worst"
    fi
  else
    bad "$3: no output to compare"
  fi
}
run plus_free -e "s/$OFFSET/offset 0.018396135317751323 MeV fit/"
compare plus plus_free "relativistic"
run nonrel -e "s/^relativistic=1$/relativistic=0/"
run nonrel_free -e "s/^relativistic=1$/relativistic=0/" -e "s/$OFFSET/offset 0.018396135317751323 MeV fit/"
compare nonrel nonrel_free "non-relativistic"

if [ "$failures" -ne 0 ]; then echo "  FAIL ($failures)"; exit 1; fi
echo "  PASS"
