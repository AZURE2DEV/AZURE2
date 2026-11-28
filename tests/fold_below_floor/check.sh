#!/usr/bin/env bash
#
# A folded point whose kernel reaches no energy above the floor of the sub-point grids (TargetEffect::
# minIntegrationEnergy, 1 keV c.m. above the entrance threshold) is refused at the set-up, never folded to 0.
#
# Found 2026-11-28: n + 16O elastic at 25 meV and 1 eV with a beam spread (any sigma from 1e-9 to 1e-6 MeV) or with
# free-gas Doppler broadening at 300 K ran to the end (exit 0) with a folded cross section of 0 (Doppler at 25 meV:
# 6.5e-14 b) against 0.8635 b unfolded: the kernel's support lay below the floor, the quadrature found no node and
# the fold returned 0 (KernelGaussian.cpp: den = 0), with nothing said.
#
#   bare.azr     n + 16O (tests/scattering_length/n16o.azr's level), sigma at the points of data/points.dat (3 and
#                10 keV; data/thermal.dat: 25 meV and 1 eV; values are placeholders);
#   spread.azr   the same data set with a 1e-9 MeV (lab) Gaussian beam spread;
#   doppler.azr  the same with free-gas Doppler broadening at 300 K.
# The models are written here, in the work directory, from n16o.azr (no .azr of their own in the tree).
#   (a) at 3 and 10 keV (above the floor) both folded runs give the bare cross section within 1e-5 (a kernel far
#       narrower than the structure of sigma: the fold is the identity there);
#   (b) at 25 meV and 1 eV (data/thermal.dat) both are refused (exit 1) with the message naming the point and the
#       floor, and write no AZUREOut file;
#   (c) the bare project at 25 meV and 1 eV runs (exit 0) with a non-zero cross section (the refusal is of the fold,
#       not of the energies).
# Without the refusal (b) fails: exit 0 and a folded cross section of 0.
#
#   ./tests/fold_below_floor/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
. "$HERE/../lib/edit_guard.sh"
RUN="$(guard_command 120)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/fold_below_floor.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
OUT=output/AZUREOut_aa=1_R=1.out

MODELS="$WORK/models"
mkdir -p "$MODELS/data"
python3 -I - "$HERE/../scattering_length/n16o.azr" "$MODELS" <<'PY' || { echo "  FAIL  the models are written"; exit 1; }
import sys
src, out = sys.argv[1], sys.argv[2]
head = open(src).read().split('<data>')[0]
def proj(effect, record):
    return head + ('<data>\ndataset el\n    reaction       16O(n,n)16O\n    quantity       sigma\n    unit           b\n'
                   '    file           data/points.dat\n    columns        E_lab[MeV] _ value error\n    norm           1 fixed\n'
                   + effect + '</data>\n<extrapolations>\n</extrapolations>\n<targets>\n' + record + '</targets>\n')
open(out + '/bare.azr', 'w').write(proj('', ''))
open(out + '/spread.azr', 'w').write(proj('    beam           B\n    quadrature     points 20\n',
                                         'beam B\n    spread         1e-9 MeV lab\n'))
open(out + '/doppler.azr', 'w').write(proj('    target         TD\n    quadrature     points 20\n',
                                          'target TD\n    kind           none\n    isotope        16O 1 fixed\n'
                                          '    doppler        free_gas 300 K fixed\n'))
open(out + '/data/points.dat', 'w').write('3.0e-3 0 3.8 0.1\n1.0e-2 0 3.8 0.1\n')
open(out + '/data/thermal.dat', 'w').write('2.53e-8 0 3.8 0.1\n1.0e-6 0 3.8 0.1\n')
PY

# run NAME MODEL [DATA]: the model in $WORK/NAME (its data file data/points.dat, or DATA in its place); sets $rc
run() {
  local d="$WORK/$1"
  mkdir -p "$d/output" "$d/checks"
  cp -r "$MODELS/data" "$d/data"
  if [ -n "${3:-}" ]; then
    edited "$MODELS/$2" "$d/m.azr" sed "s#data/points.dat#data/$3#" || { rc=99; return; }
  else
    cp "$MODELS/$2" "$d/m.azr"
  fi
  (cd "$d" && $RUN "$AZURE2_BIN" calculate m.azr < /dev/null > run.log 2>&1)
  rc=$?
}

# column 4 (sigma, b) of NAME's output, one value per line
sigma() { awk 'NF >= 4 { print $4 }' "$WORK/$1/$OUT"; }

# (a)
run bare bare.azr
for m in spread doppler; do
  run "$m" "$m.azr"
  if [ "$rc" = 0 ] && [ -s "$WORK/$m/$OUT" ] && [ -s "$WORK/bare/$OUT" ]; then
    worst="$(paste <(sigma bare) <(sigma "$m") |
             awk '{ d = ($1 - $2) / $1; if (d < 0) d = -d; if (d > w) w = d; n++ } END { if (n != 2) print "count"; else print w + 0 }')"
    if [[ "$worst" =~ ^[0-9.eE+-]+$ ]] && awk -v w="$worst" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 <= 1e-5) }'; then
      ok "$m at 3 and 10 keV: the bare cross section within $worst"
    else
      bad "$m at 3 and 10 keV: worst relative difference $worst"
    fi
  else
    bad "$m at 3 and 10 keV: exit $rc"
  fi
done

# (b)
for m in spread doppler; do
  run "${m}_thermal" "$m.azr" thermal.dat
  log="$WORK/${m}_thermal/run.log"
  if [ "$rc" = 1 ] && grep -q "^ERROR: segment #1, the point at E_lab = 2.53e-08 MeV: the energies its target, beam or detector effect reaches (up to E_cm = .* MeV) lie at or below the floor of the folded points' grids, E_cm = 0.001 MeV" "$log" &&
     [ ! -e "$WORK/${m}_thermal/$OUT" ]; then
    ok "$m at 25 meV: refused at the set-up, no output"
  else
    errors="$(grep ERROR "$log")"
    bad "$m at 25 meV: exit $rc, $(grep -c . "$WORK/${m}_thermal/$OUT" 2>/dev/null || echo no) output lines; ${errors:0:200}"
  fi
done

# (c)
run bare_thermal bare.azr thermal.dat
if [ "$rc" = 0 ] && [ "$(sigma bare_thermal | awk '$1 > 0.5 { n++ } END { print n + 0 }')" = 2 ]; then
  ok "bare at 25 meV and 1 eV: computed, sigma $(sigma bare_thermal | tr '\n' ' ')b"
else
  bad "bare at 25 meV and 1 eV: exit $rc, sigma $(sigma bare_thermal 2>/dev/null | tr '\n' ' ')"
fi

if [ "$failures" -ne 0 ]; then echo "  FAIL ($failures)"; exit 1; fi
echo "  PASS"
