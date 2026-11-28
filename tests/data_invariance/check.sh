#!/usr/bin/env bash
#
# The chi^2 does not depend on how the data are written: the order of the points in a data file, one data set split
# into two, and the units of the columns.  On T1 (tests/upgrade/T1: elastic, A_y, capture) and T2 (tests/upgrade/T2:
# folded data through targets, beams and detectors, a natural target, free norms), with `calculate`:
#
#   (a) the lines of every data file in reverse order (T1, T2): every segment's chi^2 and N as before;
#   (b) T1's el_lab090 and T2's first folded data set split into two data sets (first and second half of the
#       points): the two chi^2 add up to the one, the total is unchanged;
#   (c) T1's el_lab090 in keV and mb/sr (energies, values and errors x 1000, `columns E_lab[keV]`, `unit mb/sr`) and
#       its capture data set cap_g0 in ub: chi^2 unchanged.
#
# "Unchanged" is equal in the 6 digits chiSquared.out prints (relative 2e-6 for the totals).
#
#   ./tests/data_invariance/check.sh path/to/AZURE2
set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/edit_guard.sh"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/data_invariance.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
T="$HERE/../upgrade"

copy() {  # copy NAME T1|T2
  rm -rf "$WORK/$1"; mkdir -p "$WORK/$1/output" "$WORK/$1/checks"
  cp "$T/$2/$2.azr" "$WORK/$1/p.azr"; cp -r "$T/$2/data" "$WORK/$1/"
  for f in "$T/$2"/*.txt; do [ -f "$f" ] && cp "$f" "$WORK/$1/"; done
}
run() { (cd "$WORK/$1" && "$AZURE2_BIN" calculate --no-gui p.azr < /dev/null > run.log 2>&1) || bad "$1: the run failed"; }
total() { awk -F'[:, ]+' '/^Total-Chi-Squared/ { print $2 }' "$WORK/$1/output/chiSquared.out"; }
seg() { awk -F, -v s="$2" '$1 == s { print $2, $3 }' "$WORK/$1/output/chiSquared.out"; }
same() {  # same LABEL A B: two numbers equal to 2e-6 relative
  awk -v a="$2" -v b="$3" 'BEGIN { if (a !~ /^ *[-+]?[0-9.]/ || b !~ /^ *[-+]?[0-9.]/) exit 1; d = a - b; if (d < 0) d = -d;
    s = (a < 0 ? -a : a); exit !(d <= 2e-6 * s + 1e-12) }' && ok "$1: $2 = $3" || bad "$1: $2 != $3"
}
reverse() { awk '/^#/ || !NF { print; next } { l[++n] = $0 } END { for (i = n; i >= 1; i--) print l[i] }' "$1"; }

echo "data_invariance: $AZURE2_BIN"
for P in T1 T2; do
  copy "$P" "$P"; run "$P"
  copy "${P}r" "$P"
  # a data set with a covariance file is left out: its matrix is indexed by the order of the points
  skip=" $(awk '/^dataset / { f = "" } /^    file / { f = $2 } /^    covariance / && f != "" { printf "%s ", f }' "$WORK/${P}r/p.azr")"
  for f in "$WORK/${P}r"/data/*.dat; do
    case "$skip" in *" data/$(basename "$f") "*) continue ;; esac
    lines=$(awk '!/^#/ && NF' "$f" | wc -l)
    [ "$lines" -gt 1 ] || continue
    edited "$f" "$f" reverse || bad "(a) $P: reversing $(basename "$f")"
  done
  run "${P}r"
  same "(a) $P every data file reversed, total chi2" "$(total "$P")" "$(total "${P}r")"
  diff <(awk -F, '/^[0-9]/ { print $1, $2, $3 }' "$WORK/$P/output/chiSquared.out") \
       <(awk -F, '/^[0-9]/ { print $1, $2, $3 }' "$WORK/${P}r/output/chiSquared.out") > /dev/null \
    && ok "(a) $P every segment's chi2 and N unchanged" || bad "(a) $P a segment's chi2 or N moved"
done

# (b) one data set split into two: T1 el_lab090, T2 s01_int_thin (its norm, shift, target and beam shared by both halves)
split_set() {  # split_set NAME P DATASET: the data set's file in two halves, the record duplicated as DATASET_b
  local d="$WORK/$1" file
  copy "$1" "$2"
  file=$(awk -v n="$3" '$1 == "dataset" { on = ($2 == n) } on && $1 == "file" { print $2; exit }' "$d/p.azr")
  awk '/^#/ || !NF { next } { l[++n] = $0 } END { for (i = 1; i <= int(n / 2); i++) print l[i] > A;
       for (i = int(n / 2) + 1; i <= n; i++) print l[i] > B }' A="$d/${file%.dat}_a.dat" B="$d/${file%.dat}_b.dat" "$d/$file"
  edited "$d/p.azr" "$d/p.azr" awk -v n="$3" -v f="$file" '
    $1 == "dataset" { if (on) { flush() }; on = ($2 == n); nb = 0 }
    on && /^ *$/ { flush(); on = 0 }
    on { line = $0; if ($1 == "file") { sub(f, substr(f, 1, length(f) - 4) "_a.dat", line); b[++nb] = $0; sub(f, substr(f, 1, length(f) - 4) "_b.dat", b[nb]) }
         else if ($1 == "dataset") b[++nb] = "dataset " n "_b"; else b[++nb] = $0; print line; next }
    { print }
    function flush(  i) { print ""; for (i = 1; i <= nb; i++) print b[i]; nb = 0 }
    END { if (on) flush() }' || bad "(b) $2: the split of $3"
  run "$1"
}
split_set T1s T1 el_lab090
split_set T2s T2 s01_int_thin
for P in T1 T2; do
  same "(b) $P one data set split into two, total chi2" "$(total "$P")" "$(total "${P}s")"
done
a=$(awk -F, '/^1,/ { print $2 }' "$WORK/T1/output/chiSquared.out")
b=$(awk -F, '$1 == 1 || $1 == 2 { s += $2 } END { print s }' "$WORK/T1s/output/chiSquared.out")
same "(b) T1 el_lab090: the two halves' chi2 add up to the whole's" "$a" "$b"

# (c) units: T1 el_lab090 in keV and mb/sr, cap_g0 in ub
copy T1u T1
d="$WORK/T1u"
edited "$d/data/el_lab090.dat" "$d/data/el_lab090.dat" awk '/^#/ || !NF { print; next } { printf "%.10g %s %.10g %.10g\n", $1 * 1000, $2, $3 * 1000, $4 * 1000 }' \
  || bad "(c) the keV/mb file"
cap=$(awk '$1 == "dataset" { on = ($2 == "cap_g0") } on && $1 == "unit" { print $2; exit }' "$d/p.azr")
if [ "$cap" = "b" ]; then
  edited "$d/data/cap_g0.dat" "$d/data/cap_g0.dat" awk '/^#/ || !NF { print; next } { printf "%s %s %.10g %.10g\n", $1, $2, $3 * 1e6, $4 * 1e6 }' \
    || bad "(c) the ub file"
fi
edited "$d/p.azr" "$d/p.azr" awk -v cap="$cap" '$1 == "dataset" { n = $2 }
  n == "el_lab090" && $1 == "unit" { sub(/b\/sr/, "mb/sr") } n == "el_lab090" && $1 == "columns" { sub(/E_lab\[MeV\]/, "E_lab[keV]") }
  n == "el_lab090" && $1 == "energy_window" { $0 = "    energy_window  299.999 2000.001 keV" }
  n == "cap_g0" && $1 == "unit" && cap == "b" { sub(/ b$/, " ub") } { print }' || bad "(c) the record edit"
run T1u
same "(c) T1 el_lab090 in keV and mb/sr, cap_g0 in ub: total chi2" "$(total T1)" "$(total T1u)"
diff <(awk -F, '/^[0-9]/ { print $1, $2, $3 }' "$WORK/T1/output/chiSquared.out") \
     <(awk -F, '/^[0-9]/ { print $1, $2, $3 }' "$WORK/T1u/output/chiSquared.out") > /dev/null \
  && ok "(c) every segment's chi2 and N unchanged" || bad "(c) a segment's chi2 or N moved"

echo
if [ "$failures" -eq 0 ]; then echo "data_invariance: all checks passed"; else echo "data_invariance: $failures FAILED"; fi
[ "$failures" -eq 0 ]
