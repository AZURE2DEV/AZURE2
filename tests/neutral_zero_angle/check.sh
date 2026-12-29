#!/usr/bin/env bash
#
# Elastic scattering on a neutral entrance pair at exactly 0 and 180 degrees.
#
# The Coulomb amplitude is eta / sin^2(theta/2) times a phase.  A neutral pair has eta = 0, so the amplitude is 0
# at every angle; computed literally it was 0 * inf = NaN at 0 degrees and the point came out as nan with no
# message.  The cross section there must be finite and equal to the limit of nearby angles.
#
#   ./tests/neutral_zero_angle/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
# macOS has no timeout(1); run without a limit there
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }

WORK="$(mktemp -d "${TMPDIR:-/tmp}/neutral_zero_angle.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

# 16O + n, one s-wave and one p-wave level (invented values), built here so no project file is kept in the tree.
LV="0.5    1    0    1            0      1.00866      15.9949    0    8"
LV="$LV      4.14313      4.14313    0    0          0.0     0          4.4            0            0       0"
mkdir -p "$WORK/output" "$WORK/checks"
{
  echo "<config>"
  echo "true                                    #Perform A-Matrix Calculation"
  echo "output/                                 #Full Path to Output Directory"
  echo "checks/                                 #Full Path to Checks Directory"
  for c in "Compond Nucleus" "Boundary Condition" "Data" "Lo-Matrix and Penetrability" "Legendre Polynomial" \
           "Coulomb Amplitudes" "Reaction Pathway" "Angular Distributions"; do
    echo "none                                    #$c Check"
  done
  echo "format=3"
  echo "use_brune=1"
  echo "</config>"
  echo "<levels>"
  echo " 0.5    1       5.0000    0    1    1    1    0    1    1    0              100000  $LV"
  echo ""
  echo " 1.5   -1       5.5000    0    1    1    1    2    2    1    0               50000  $LV"
  echo ""
  echo "</levels>"
  echo "<data>"
  echo "</data>"
  echo "<extrapolations>"
  echo "extrapolation z"
  echo "    reaction       16O(n,n)16O"
  echo "    quantity       dsigma_domega"
  echo "    unit           b/sr"
  echo "    energies       list 1.2 1.45 MeV lab"
  echo "    angles         list 0 0.0001 90 179.9999 180 deg cm"
  echo "</extrapolations>"
} > "$WORK/t.azr"

(cd "$WORK" && run_limited 300 "$AZURE2_BIN" extrapolate --no-gui t.azr > run.log 2>&1)
OUT="$WORK/output/AZUREOut_aa=1_R=1.extrap"
if [ ! -s "$OUT" ]; then
  bad "no extrapolation written"; tail -15 "$WORK/run.log"
  echo "FAIL: $failures check(s)"; exit 1
fi

# rows: c.m. energy, excitation energy, c.m. angle, cross section, ...
isnum='^[-+]?(([0-9]+[.]?[0-9]*)|([.][0-9]+))([eE][-+]?[0-9]+)?$'
rows="$(awk -v re="$isnum" 'NF >= 4 && $3 ~ re { n++ } END { print n + 0 }' "$OUT")"
if [ "$rows" = 10 ]; then ok "ten points written"; else bad "expected 10 points, got $rows"; fi

nonfinite="$(awk -v re="$isnum" 'NF >= 4 && $3 ~ re && !($4 ~ re && $4 + 0 > 0) { n++ } END { print n + 0 }' "$OUT")"
if [ "$nonfinite" = 0 ]; then
  ok "every point is a positive number"
else
  bad "$nonfinite point(s) not a positive number"; grep -v '^ *$' "$OUT"
fi

# the end point against its neighbour 1e-4 degrees away, at each energy
for pair in "0 0.0001" "180 179.9999"; do
  set -- $pair
  r="$(awk -v re="$isnum" -v a="$1" -v b="$2" '
    function close_to(x, y) { d = x - y; if (d < 0) d = -d; return d < 1e-7 }
    NF >= 4 && $3 ~ re && $4 ~ re {
      if (close_to($3, a)) va[$1] = $4; if (close_to($3, b)) vb[$1] = $4 }
    END { worst = -1
          for (e in va) if (e in vb) {
            d = va[e] - vb[e]; if (d < 0) d = -d; q = d / vb[e]; if (q > worst) worst = q; n++ }
          if (n != 2) print "nan"; else printf "%.3e\n", worst }' "$OUT")"
  if awk -v r="$r" 'BEGIN { exit !(r ~ /^ *[-+]?\.?[0-9]/ && r + 0 <= 1e-6) }'; then
    ok "$1 deg equals the limit from $2 deg (max rel diff $r)"
  else
    bad "$1 deg vs $2 deg: max rel diff $r"
  fi
done

if [ "$failures" -eq 0 ]; then echo "PASS: neutral pair at 0 and 180 degrees"; exit 0; fi
echo "FAIL: $failures check(s)"; exit 1
