#!/usr/bin/env bash
#
# A folded point whose kernel reaches no energy above the floor of the sub-point grids (TargetEffect::
# minIntegrationEnergy, 1 keV c.m. above the entrance threshold) is refused at the set-up, never folded to 0; a
# neutral entrance pair (no Coulomb barrier) has no such floor and is folded at any energy.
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
#   (b) at 25 meV and 1 eV (data/thermal.dat) the spread is computed and equals the bare cross section (a neutral
#       entrance pair has no floor: every kernel's support takes a floor relative to the point; it was refused
#       before, and folded to 0 before 2026-11-28); the Doppler alone (b') equals the exact free gas of a constant
#       cross section;
#   (c) the bare project at 25 meV and 1 eV runs (exit 0) with a non-zero cross section;
#   (d) THM data below the compound nucleus's ground state are refused, the floor named.  The floor of a charged
#       entrance pair (1 keV above its threshold) is checked on the kernels' supports in experiment/tests/kernels_test.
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
scale = 'energy_scale S\n    function "a0*x" MeV\n    param a0 %s fixed\n\n'
for name, a0 in (('doppler_s0', '0'), ('doppler_s2', '0.2')):
    open(out + '/' + name + '.azr', 'w').write(
        proj('    target         TD\n    quadrature     points 20\n    shift          S\n', 'target TD\n    kind           none\n'
             '    isotope        16O 1 fixed\n    doppler        free_gas 300 K fixed\n').replace('<data>\n', '<data>\n' + scale % a0, 1))
open(out + '/data/thermal_up.dat', 'w').write('%.10e 0 3.8 0.1\n%.10e 0 3.8 0.1\n' % (2.53e-8 * 1.2, 1.0e-6 * 1.2))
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

# (b) a neutral entrance pair has no floor: the spread at 25 meV and 1 eV is computed, and for this constant cross
#     section (to 1e-6 over the kernel) it is the bare one.  Before the neutral floor was lifted it was refused.
run bare_thermal bare.azr thermal.dat
run spread_thermal spread.azr thermal.dat
if [ "$rc" = 0 ] && [ -s "$WORK/spread_thermal/$OUT" ] && [ -s "$WORK/bare_thermal/$OUT" ]; then
  worst="$(paste <(sigma bare_thermal) <(sigma spread_thermal) |
           awk '{ d = ($1 - $2) / $1; if (d < 0) d = -d; if (d > w) w = d; n++ } END { if (n != 2) print "count"; else print w + 0 }')"
  if [[ "$worst" =~ ^[0-9.eE+-]+$ ]] && awk -v w="$worst" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 <= 1e-5) }'; then
    ok "spread at 25 meV and 1 eV: computed, the bare cross section within $worst"
  else
    bad "spread at 25 meV and 1 eV: worst relative difference to the bare cross section $worst"
  fi
else
  bad "spread at 25 meV and 1 eV: exit $rc, $(grep -m1 ERROR "$WORK/spread_thermal/run.log" | cut -c1-200)"
fi

# (b') since 2026-12-15 free-gas Doppler alone at a neutron point below the floor is computed (its window takes a
#      floor relative to the point, tests/doppler_low_energy): for a constant cross section the exact free gas is
#      sigma_D/sigma = (1 + 1/(2 y^2)) erf(y) + exp(-y^2)/(y sqrt(pi)), y^2 = E_lab M/(m kT) (n + 16O elastic is
#      constant to 1e-6 over the window): 1.032 at 25 meV, 1.0008 at 1 eV, to 2e-4
run doppler_thermal doppler.azr thermal.dat
if [ "$rc" = 0 ] && [ -s "$WORK/doppler_thermal/$OUT" ] && [ -s "$WORK/bare_thermal/$OUT" ]; then
  line="$(paste <(awk 'NF >= 4 { print $4 }' "$WORK/bare_thermal/$OUT") <(sigma doppler_thermal) \
          <(printf '2.53e-8\n1.0e-6\n') | python3 -I -c '
import math, sys
kT, ratio = 8.617333262e-11 * 300.0, 15.99491462 / 1.00866491595
worst, n = 0.0, 0
for line in sys.stdin:
    bare, dop, e = map(float, line.split())
    y = math.sqrt(e * ratio / kT)
    want = (1 + 1 / (2 * y * y)) * math.erf(y) + math.exp(-y * y) / (y * math.sqrt(math.pi))
    worst = max(worst, abs(dop / bare / want - 1)); n += 1
print(n, "%.2e" % worst)')"
  read -r n w <<< "$line"
  if [ "$n" = 2 ] && awk -v w="$w" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 <= 2e-4) }'; then
    ok "doppler at 25 meV and 1 eV: computed, = the free gas of a constant cross section (max rel $w)"
  else
    bad "doppler at 25 meV and 1 eV: $n points, max rel $w against the free gas of a constant cross section"
  fi
else
  bad "doppler at 25 meV and 1 eV: exit $rc, $(grep -m1 ERROR "$WORK/doppler_thermal/run.log" | cut -c1-200)"
fi

# (b'') the same Doppler points with an energy shift (found 2026-12-20): the shifted fold's planned and moved supports
#       were clipped at the 1 keV integration floor, above the window itself, so the fold was 0 with nothing said (a
#       project with resonances was refused for 1e6 mesh nodes).  A shift fixed at 0 changes nothing, and a shift of
#       0.2 E gives the Doppler-broadened cross section at 1.2 E (the unshifted run on data/thermal_up.dat).
run doppler_s0 doppler_s0.azr thermal.dat; rc0=$rc
run doppler_s2 doppler_s2.azr thermal.dat; rc2=$rc
run doppler_up doppler.azr thermal_up.dat
if [ "$rc0" = 0 ] && [ "$rc2" = 0 ] && [ "$rc" = 0 ]; then
  for pair in "doppler_thermal doppler_s0 1e-12" "doppler_up doppler_s2 1e-9"; do
    read -r want got tol <<< "$pair"
    worst="$(paste <(sigma "$want") <(sigma "$got") |
             awk '{ d = $1 > 0 ? ($1 - $2) / $1 : 1; if (d < 0) d = -d; if (d > w) w = d; n++ } END { if (n != 2) print "count"; else print w + 0 }')"
    if [[ "$worst" =~ ^[0-9.eE+-]+$ ]] && awk -v w="$worst" -v t="$tol" 'BEGIN { exit !(w ~ /^ *[-+]?\.?[0-9]/ && w + 0 <= t + 0) }'; then
      ok "$got at 25 meV and 1 eV: = $want within $worst"
    else
      bad "$got at 25 meV and 1 eV: worst relative difference to $want $worst (sigma $(sigma "$got" | tr '\n' ' '))"
    fi
  done
else
  bad "doppler with an energy shift at 25 meV and 1 eV: exit $rc0, $rc2, $rc; $(grep -m1 ERROR "$WORK/doppler_s0/run.log" | cut -c1-200)"
fi

# (c)
run bare_thermal bare.azr thermal.dat
if [ "$rc" = 0 ] && [ "$(sigma bare_thermal | awk '$1 > 0.5 { n++ } END { print n + 0 }')" = 2 ]; then
  ok "bare at 25 meV and 1 eV: computed, sigma $(sigma bare_thermal | tr '\n' ' ')b"
else
  bad "bare at 25 meV and 1 eV: exit $rc, sigma $(sigma bare_thermal 2>/dev/null | tr '\n' ' ')"
fi

# (d) the refusal names the floor as it is: 1 keV above the compound nucleus's ground state for THM data, whose energy axis goes below the entrance threshold
#     (Segment::IntegrationFloor).  tests/7Li_p_a (p + 7Li, THM resolution 30 keV) with one point at E_cm = -18 MeV,
#     below the 8Be ground state (the p threshold is 17.25 MeV above it), its energy window widened to take it.  Before 2026-11-28 the THM refusal said
#     "1 keV above the entrance threshold".
d="$WORK/thm"; mkdir -p "$d/output" "$d/checks" "$d/data"
awk 'BEGIN { printf "%.10e 0.0 1.0 0.1\n", -18.0 * 1.1428571429 }' > "$d/data/below.dat"
edited "$HERE/../7Li_p_a/7Li_p_a.azr" "$d/m.azr" sed -e "s#data/tumino_thm.dat#data/below.dat#" \
  -e "s#energy_window  0 8.2 MeV#energy_window  -30 8.2 MeV#" || bad "thm: the data file not replaced"
grep -q "energy_window  -30 8.2 MeV" "$d/m.azr" || bad "thm: the energy window not widened"
(cd "$d" && $RUN "$AZURE2_BIN" calculate m.azr < /dev/null > run.log 2>&1); rc=$?
if [ "$rc" = 1 ] && grep -q "^ERROR: .*: the energies its resolution effect reaches .* lie at or below the floor of the folded points' grids, E_cm = .* MeV (1 keV above the compound nucleus's ground state)" "$d/run.log"; then
  ok "THM data below the 8Be ground state: refused, the floor named 1 keV above the compound nucleus's ground state"
else
  bad "THM data below the ground state: exit $rc, $(grep ERROR "$d/run.log" | cut -c1-300)"
fi

if [ "$failures" -ne 0 ]; then echo "  FAIL ($failures)"; exit 1; fi
echo "  PASS"
