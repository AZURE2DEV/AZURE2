#!/usr/bin/env bash
#
# A fitted offset of the detection angle shared by data sets (an angle_scale record named by the data sets' angle_shift
# field; parameter kind angle_shift, docs/upgrade/parameter_kinds.md; docs/source/reference/data_formats.rst).
#
#   models/angle.azr   p+12C, four levels of 13N (1/2+, 3/2-, 5/2+, and a 3/2- at Ex 8 MeV that feeds p1), pseudo-data
#                      made from it once (5 % errors, a 5 % ripple):
#                        el_cm    12C(p,p)12C at c.m. angles, E_lab 1.2, 1.75, 2.5, 5.5 MeV (32 points),
#                        el_lab   12C(p,p)12C at lab angles, E_lab 1.75, 2.5 MeV (10 points),
#                        inel_cm  12C(p,p1)12C(4.439) at c.m. angles, E_lab 5.5, 5.8 MeV with a FIXED energy shift
#                                 of +0.3 MeV (10 points);
#                      all three name angle_scale 'ang', offset 0 deg fixed, frame lab.
# Variants are written here from it, and data files with the angles rewritten by the exact non-relativistic two-body
# map, computed here in awk (g = v_cm / v'_3: m1/m2 elastic, sqrt(a13/a24) of Marion and Young with Q = -4.43891 MeV
# for p1; theta_lab = atan2(sin theta, cos theta + g); back: psi + asin(g sin psi)).
#   (a) offset 0 fixed gives the run without the record and the fields bit for bit (total chi^2 and every AZUREOut
#       line);
#   (b) a fixed lab offset d = 2 deg equals the data with the angles rewritten: el_cm through the elastic map,
#       el_lab as theta_lab + d, inel_cm through the p1 map at the SHIFTED lab energy E + 0.3 MeV, each data set's
#       chi^2 to 1e-8 relative; the p1 rewrite at the UNSHIFTED energy E gives a chi^2 that differs measurably (more
#       than 1e-5 relative), so the test tells the two energies apart;
#   (c) a fixed c.m. offset (frame cm) d = 2 deg on the c.m. data equals theta_cm + d written into the files (el_lab
#       not naming the record);
#   (d) a free offset with a prior 0 +- 0.5 deg: its gradient column (central difference of the whole chi^2) equals
#       the check's finite difference and the Jacobian path (AZURE_GRAD_CHECK); a short fit from 0.5 deg comes back
#       towards 0 (the data were made at 0) and chiSquared.out's Total-Angle-Scale-Chi-Squared is (d/0.5)^2;
#   (e) the refusals, each with its code: a beam record (a folded data set), a sum, relativistic=1 with a lab offset
#       on c.m. angles (E_ANGLE_SHIFT), and a data set without an angle (validation).
#
#   ./tests/angle_shift/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
. "$HERE/../lib/edit_guard.sh"
RUN="$(guard_command 300)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/angle_shift.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
FIXED='    offset         0 deg fixed'
num() { [[ "$1" =~ ^-?[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?$ ]]; }

# setup NAME: a run directory with the model and its data; run NAME [ARGS]: AZURE2 ARGS (default: calculate) on m.azr
setup() {
  local d="$WORK/$1"
  mkdir -p "$d/output" "$d/checks"
  cp -r "$HERE/models/data" "$d/data"
  cp "$HERE/models/angle.azr" "$d/m.azr"
}
run() {
  local d="$WORK/$1"; shift
  [ "$#" -gt 0 ] || set -- calculate
  (cd "$d" && $RUN "$AZURE2_BIN" "$@" m.azr < /dev/null > run.log 2>&1)
  echo "$?" > "$d/rc"
}
edit() {  # edit NAME sed-expressions...: m.azr of NAME edited in place (one-line edits; insertions with edit_awk)
  local f="$WORK/$1/m.azr"; shift
  edited "$f" "$f" sed "$@" || { bad "edit of $f: $*"; return 1; }
}
edit_awk() {  # edit_awk NAME PROGRAM: m.azr of NAME edited in place by an awk program
  local f="$WORK/$1/m.azr"
  edited "$f" "$f" awk "$2" || { bad "edit of $f: $2"; return 1; }
}
total() { awk '/^Total Chi-Squared:/ { print $3 }' "$WORK/$1/run.log" 2>/dev/null; }
# per-data-set chi^2 from the AZUREOut columns (4 model, 6 data, 7 error), one line "el_cm el_lab inel_cm"
segchi() {
  local o="$WORK/$1/output"
  { awk 'BEGIN { b = 0 } NF >= 7 { s = ($4 - $6) / $7; c[b] += s * s; seen = 1; next } seen { b++; seen = 0 }
         END { printf "%.12e %.12e", c[0], c[1] }' "$o/AZUREOut_aa=1_R=1.out"
    awk 'NF >= 7 { s = ($4 - $6) / $7; c += s * s } END { printf " %.12e\n", c }' "$o/AZUREOut_aa=1_R=3.out"; } 2>/dev/null
}
# close A B TOL: every pair of numbers of the lines A and B within TOL relative
close() {
  awk -v a="$1" -v b="$2" -v t="$3" 'BEGIN { n = split(a, x, " "); m = split(b, y, " "); if (n != m || n == 0) exit 1
    for (i = 1; i <= n; i++) { if (x[i] !~ /^ *[-+]?\.?[0-9]/ || y[i] !~ /^ *[-+]?\.?[0-9]/) exit 1
      d = (x[i] - y[i]) / (y[i] == 0 ? 1 : y[i]); if (d < 0) d = -d; if (!(d <= t + 0)) exit 1 } }'
}
# rewrite FILE MODE D SHIFT: the rows of FILE with the angle moved: MODE el (elastic c.m. map), p1 (p1 map at E + SHIFT),
# lab (theta + D), cm (theta + D)
rewrite() {
  awk -v mode="$2" -v d="$3" -v sh="$4" '
    function asin(x) { return atan2(x, sqrt(1 - x * x)) }
    BEGIN { pi = atan2(0, -1); m1 = 1.007825031898; m2 = 12.0; q = -4.43891 }
    NF >= 4 {
      t = $2
      if (mode == "lab" || mode == "cm") t = $2 + d
      else {
        if (mode == "el") g = m1 / m2
        else { e = $1 + sh; a13 = m1 * m1 * e / (e + q) / (m1 + m2) / (m1 + m2)
               a24 = m2 * m2 * (1 + m1 / m2 * q / (e + q)) / (m1 + m2) / (m1 + m2); g = sqrt(a13 / a24) }
        r = $2 * pi / 180; psi = atan2(sin(r), cos(r) + g) + d * pi / 180
        t = (psi + asin(g * sin(psi))) * 180 / pi
      }
      printf "%s %.17g %s %s\n", $1, t, $3, $4
    }' "$1"
}

# (a) offset 0 fixed against no record
setup base; run base
setup norec; edit norec -e '/^angle_scale ang$/,/^$/d' -e '/angle_shift/d' && run norec
grep -q "^$FIXED\$" "$WORK/base/m.azr" || bad "models/angle.azr: no '$FIXED' line"
tb="$(total base)"; tn="$(total norec)"
same=1
for f in "AZUREOut_aa=1_R=1.out" "AZUREOut_aa=1_R=3.out"; do
  [ -s "$WORK/base/output/$f" ] && awk 'NR == FNR { a[FNR] = $0; n = FNR; next } a[FNR] != $0 { bad = 1 } END { exit bad || FNR != n }' \
    "$WORK/base/output/$f" "$WORK/norec/output/$f" || same=0
done
if [ "$(cat "$WORK/base/rc")" = 0 ] && num "$tb" && [ "$tb" = "$tn" ] && [ "$same" = 1 ]; then
  ok "(a) offset 0 fixed = no angle_scale: total chi^2 $tb and every AZUREOut line equal"
else
  bad "(a) offset 0 fixed: total '$tb' against '$tn', AZUREOut equal: $same"
fi

# (b) a fixed lab offset of 2 deg against the rewritten data
setup lab2; edit lab2 -e "s/^$FIXED\$/    offset         2 deg fixed/" && run lab2
setup lab2_rw; edit lab2_rw -e '/^angle_scale ang$/,/^$/d' -e '/angle_shift/d'
rewrite "$HERE/models/data/el_cm.dat" el 2 0 > "$WORK/lab2_rw/data/el_cm.dat"
rewrite "$HERE/models/data/el_lab.dat" lab 2 0 > "$WORK/lab2_rw/data/el_lab.dat"
rewrite "$HERE/models/data/inel_cm.dat" p1 2 0.3 > "$WORK/lab2_rw/data/inel_cm.dat"
run lab2_rw
setup lab2_unshifted; edit lab2_unshifted -e '/^angle_scale ang$/,/^$/d' -e '/angle_shift/d'
cp "$WORK/lab2_rw/data/el_cm.dat" "$WORK/lab2_rw/data/el_lab.dat" "$WORK/lab2_unshifted/data/"
rewrite "$HERE/models/data/inel_cm.dat" p1 2 0 > "$WORK/lab2_unshifted/data/inel_cm.dat"
run lab2_unshifted
co="$(segchi lab2)"; cr="$(segchi lab2_rw)"; cu="$(segchi lab2_unshifted)"; c0="$(segchi base)"
to="$(total lab2)"; tr="$(total lab2_rw)"
if close "$co" "$cr" 1e-8 && close "$to" "$tr" 1e-8 && ! close "$co" "$c0" 1e-3; then
  ok "(b) lab offset 2 deg = the angles rewritten (el_cm, el_lab, inel_cm at E + 0.3 MeV): chi^2 $co (offset 0: $c0)"
else
  bad "(b) lab offset 2 deg: chi^2 '$co' total '$to', rewritten '$cr' total '$tr', offset 0 '$c0'"
fi
po="$(echo "$co" | awk '{ print $3 }')"; pu="$(echo "$cu" | awk '{ print $3 }')"
if num "$pu" && num "$po" && ! close "$po" "$pu" 1e-5; then
  ok "(b) the p1 rewrite at the unshifted energy gives another chi^2: $pu against $po"
else
  bad "(b) the p1 rewrite at the unshifted energy: '$pu', the offset run '$po' (not told apart)"
fi

# (c) a fixed c.m. offset of 2 deg on the c.m. data
setup cm2
edit_awk cm2 '$0 == "    offset         0 deg fixed" { print "    offset         2 deg fixed"; print "    frame          cm"; next } { print }' &&
  edit cm2 -e '/^dataset el_lab$/,/^$/{/angle_shift/d;}' && run cm2
setup cm2_rw; edit cm2_rw -e '/^angle_scale ang$/,/^$/d' -e '/angle_shift/d'
rewrite "$HERE/models/data/el_cm.dat" cm 2 0 > "$WORK/cm2_rw/data/el_cm.dat"
rewrite "$HERE/models/data/inel_cm.dat" cm 2 0 > "$WORK/cm2_rw/data/inel_cm.dat"
run cm2_rw
cc="$(segchi cm2)"; ccr="$(segchi cm2_rw)"
if grep -q "^    frame          cm$" "$WORK/cm2/m.azr" && close "$cc" "$ccr" 1e-8 && ! close "$cc" "$c0" 1e-3; then
  ok "(c) c.m. offset 2 deg = theta_cm + 2 deg in the files: chi^2 $cc"
else
  bad "(c) c.m. offset 2 deg: chi^2 '$cc', rewritten '$ccr'"
fi

# (d) the free offset: gradient check, and a short fit
setup grad; edit grad -e "s/^$FIXED\$/    offset         0.5 deg fit prior 0 0.5/"
(cd "$WORK/grad" && AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_ROWS=100000 \
   $RUN "$AZURE2_BIN" fit --use-gradient m.azr < /dev/null > run.log 2>&1)
awk '{ sub(/\r$/, "") } /^\[grad-check\] idx / { a = f = j = ""
       for (i = 4; i <= NF; i++) { if ($i == "analytic") a = $(i + 1); if ($i == "fd") f = $(i + 1); if ($i == "jacobian") j = $(i + 1) }
       print a, f, j }' "$WORK/grad/run.log" > "$WORK/grad/rows"
read -r ga gf gj <<< "$(head -1 "$WORK/grad/rows")"
if [ "$(wc -l < "$WORK/grad/rows" | tr -d ' ')" = 1 ] && num "$ga" && close "$ga" "$gf" 1e-5 && close "$gj" "$ga" 1e-5 &&
   awk -v a="$ga" 'BEGIN { exit !(a + 0 != 0) }'; then
  ok "(d) d chi^2 / d offset at 0.5 deg: $ga = finite differences $gf = Jacobian path $gj"
else
  bad "(d) gradient of the offset: analytic '$ga', fd '$gf', jacobian '$gj' ($(wc -l < "$WORK/grad/rows") rows)"; tail -3 "$WORK/grad/run.log"
fi
setup fit; edit fit -e "s/^$FIXED\$/    offset         0.5 deg fit prior 0 0.5/" && run fit fit --max-calls=200
d="$(awk '$1 == "ang.offset" { print $2 }' "$WORK/fit/output/param.sav" 2>/dev/null)"
pc="$(awk '{ for (i = 1; i < NF; i++) if ($i == "Total-Angle-Scale-Chi-Squared:") print $(i + 1) }' "$WORK/fit/output/chiSquared.out" 2>/dev/null)"
want="$(awk -v d="$d" 'BEGIN { printf "%.6g", (d / 0.5) ^ 2 }')"
if [ "$(cat "$WORK/fit/rc")" = 0 ] && num "$d" && awk -v d="$d" 'BEGIN { exit !(d ~ /^ *[-+]?\.?[0-9]/ && d < 0.25 && d > -0.25) }' && num "$pc" &&
   close "$pc" "$want" 1e-4; then
  ok "(d) the fit from 0.5 deg ends at $d deg; Total-Angle-Scale-Chi-Squared $pc = (d/0.5)^2"
else
  bad "(d) fit: exit $(cat "$WORK/fit/rc"), offset '$d', Total-Angle-Scale-Chi-Squared '$pc' (want $want)"; tail -3 "$WORK/fit/run.log"
fi

# (e) the refusals
refused() {  # refused NAME CODE WHAT
  if [ "$(cat "$WORK/$1/rc")" != 0 ] && grep -q "$2" "$WORK/$1/run.log"; then
    ok "(e) $3: $2 ($(grep -m1 "$2" "$WORK/$1/run.log" | cut -c1-150))"
  else
    bad "(e) $3: exit $(cat "$WORK/$1/rc"), no $2"; tail -3 "$WORK/$1/run.log"
  fi
}
setup beam
edit_awk beam '{ print } /^dataset / { ds = $2 } ds == "el_cm" && /^    angle_shift / { print "    beam           b1"; print "    quadrature     points 5" }' &&
  printf '<targets>\nbeam b1\n    spread         0.001 MeV lab\n</targets>\n' >> "$WORK/beam/m.azr" && run beam
refused beam E_ANGLE_SHIFT "a folded data set (beam)"
setup sum; edit sum -e '/^dataset el_cm$/,/^$/{s/^    reaction       12C(p,p)12C$/    reaction       12C(p,p)12C + 12C(p,p)12C[4.439]/;}' && run sum
refused sum E_ANGLE_SHIFT "a sum"
setup rel; edit_awk rel '$0 == "format=3" { print "relativistic=1" } { print }' && run rel
refused rel E_ANGLE_SHIFT "relativistic=1, a lab offset on c.m. angles"
setup noangle; edit noangle -e '/^dataset el_cm$/,/^$/{s/^    quantity       dsigma_domega$/    quantity       sigma/;s/^    unit           b\/sr$/    unit           b/;s/theta_cm\[deg\]/_/;}' && run noangle
if [ "$(cat "$WORK/noangle/rc")" != 0 ] && grep -q "angle_shift" "$WORK/noangle/run.log"; then
  ok "(e) a data set without an angle: refused ($(grep -m1 "angle_shift" "$WORK/noangle/run.log" | cut -c1-150))"
else
  bad "(e) a data set without an angle: exit $(cat "$WORK/noangle/rc")"; tail -3 "$WORK/noangle/run.log"
fi

if [ "$failures" -ne 0 ]; then echo "  FAIL ($failures)"; exit 1; fi
echo "  PASS"
