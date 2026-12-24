#!/usr/bin/env bash
#
# Cross sections near a particle threshold.  Before 2026-12-19 a channel within 1e-10 MeV of its threshold took the
# exact zero-energy limit (P = 0, the scattering length's own point) whatever the pair, so a neutron's elastic and
# capture cross sections were exactly 0 below E_c = 1e-10 MeV (1e-4 eV), the lowest decade of every ENDF resolved
# range, with no message.  Now a neutral channel takes the limit only within round-off of the threshold
# (ScatteringLength::AtThreshold); a charged one keeps the 1e-10 MeV tolerance, where its P is 0 anyway.
#
# Model: n + 30Si, one bound 1/2+ level (E_x 5.4774 MeV, 1.11 MeV below S_n) with a neutron and a photon
# channel, formal Reich-Moore (use_rmc=1 use_brune=0), a = 4.2 fm.  Far below every level the s-wave cross sections
# follow the threshold laws: sigma_el = 4 pi a_s^2 constant and sigma_cap ~ 1/v (sigma sqrt(E) constant), to ~1e-8
# over 1e-11..1e-8 MeV (corrections of order k^2 a^2 and E/|E_r|).  The engine forms E_c as a difference of total
# energies (S_n + E_c - S_n, about 6.6 MeV), so E_c itself carries a relative round-off of about eps 6.6 MeV / E_c,
# 1.5e-4 at 1e-11 MeV (sigma_cap half of that); the tolerance below, 1e-3, is that bound with room, not the physics.
#
#   (a) no point is 0 and every value is finite (11 energies from 1e-11 to 1e-8 MeV lab);
#   (b) sigma_el is the same at every energy, 1e-3 relative;
#   (c) sigma_cap sqrt(E_cm) is the same at every energy, 1e-3 relative;
#   (d) the values at 1e-11 MeV equal those extrapolated from 1e-8 MeV by the laws above (the 1e-10 step is gone).
# Fails on builds before the fix: (a)-(d) at the five energies below 1e-10 MeV.
#
#   ./tests/threshold_low_energy/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }

WORK="$(mktemp -d "${TMPDIR:-/tmp}/threshold_low_energy.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
pass=0
fail=0
ok() { echo "  ok    $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL  $1"; fail=$((fail + 1)); }

mkdir -p "$WORK/output" "$WORK/checks"
GRID="1e-11 2e-11 5e-11 9e-11 1.2e-10 2e-10 5e-10 1e-9 2e-9 5e-9 1e-8"
cat > "$WORK/n30si.azr" <<EOF
<config>
true
output/
checks/
none
none
none
none
none
none
none
none
format=3
use_rmc=1
use_brune=0
transform=0
</config>
<levels>
0.5 1 5.4773551243652 1 1 1 1 0 1 1 1 0.368381146996 0.5 1 0 1 0 1.00866491574 29.97348663612984 0 14 6.5874 6.5874 0 0 0.0 0 4.2 0 0 0
0.5 1 5.4773551243652 1 1 2 1 2 1 1 1 0.0012059572658 1 1 0.5 1 0 0 30.975079687450208 0 14 6.5874 0 0 0 0.0 10 0 0 0 0
</levels>
<channelRadii>
</channelRadii>
<data>
</data>
<extrapolations>
extrapolation el
    reaction 30Si(n,n)30Si
    quantity sigma
    unit b
    energies list $GRID MeV lab

extrapolation cap
    reaction 30Si(n,g)31Si
    quantity sigma
    unit b
    energies list $GRID MeV lab

</extrapolations>
<targets>
</targets>
EOF

echo "=== threshold_low_energy: n + 30Si below E_c = 1e-10 MeV"
(cd "$WORK" && run_limited 120 "$AZURE2_BIN" extrapolate --no-gui n30si.azr > run.log 2>&1)
rc=$?
el="$WORK/output/AZUREOut_aa=1_R=1.extrap"
cap="$WORK/output/AZUREOut_aa=1_R=2.extrap"
if [ $rc -ne 0 ] || [ ! -s "$el" ] || [ ! -s "$cap" ]; then
  bad "extrapolate ran (exit $rc)"
  tail -5 "$WORK/run.log"
  echo "threshold_low_energy: passed $pass, failed $((fail))"
  exit 1
fi
ok "extrapolate ran"

# columns: E_cm, E_x, angle, sigma (b), S factor
# (a) every value finite and positive
nbad=$(awk 'FNR == 1 { f++ } NF >= 4 && !($4 + 0 > 0 && $4 + 0 < 1e30) { n++ } END { print n + 0 }' "$el" "$cap")
npts=$(awk 'NF >= 4 { n++ } END { print n + 0 }' "$el" "$cap")
if [ "$nbad" = 0 ] && [ "$npts" = 22 ]; then ok "(a) 22 values, all finite and > 0"
else bad "(a) $nbad of $npts values zero or not finite (22 expected)"; fi

# (b) sigma_el constant; (c) sigma_cap sqrt(E_cm) constant: largest relative spread
spread() {  # FILE POWER: max |y E^p / y0 E0^p - 1|
  awk -v p="$2" 'NF >= 4 && $4 + 0 > 0 { v = $4 * ($1 ^ p); if (!n++) r = v; d = v / r - 1; if (d < 0) d = -d; if (d > m) m = d }
                 END { if (!n) print "none"; else printf "%.3e\n", m }' "$1"
}
s_el=$(spread "$el" 0)
s_cap=$(spread "$cap" 0.5)
within() { awk -v v="$1" -v t="$2" 'BEGIN { exit !(v ~ /^ *[-+]?\.?[0-9]/ && v + 0 <= t + 0) }'; }
if within "$s_el" 1e-3; then ok "(b) sigma_el constant over 1e-11..1e-8 MeV (spread $s_el)"
else bad "(b) sigma_el not constant (spread $s_el, 1e-3 allowed)"; fi
if within "$s_cap" 1e-3; then ok "(c) sigma_cap sqrt(E) constant over 1e-11..1e-8 MeV (spread $s_cap)"
else bad "(c) sigma_cap sqrt(E) not constant (spread $s_cap, 1e-3 allowed)"; fi

# (d) lowest energy from the highest by the threshold laws
d=$(awk 'NF >= 4 { e[++n] = $1; y[n] = $4 } END { if (n < 2 || y[1] <= 0) { print "none"; exit } r = y[1] / y[n] - 1; if (r < 0) r = -r; printf "%.3e\n", r }' "$el")
dc=$(awk 'NF >= 4 { e[++n] = $1; y[n] = $4 } END { if (n < 2 || y[1] <= 0) { print "none"; exit } r = y[1] * sqrt(e[1]) / (y[n] * sqrt(e[n])) - 1; if (r < 0) r = -r; printf "%.3e\n", r }' "$cap")
if within "$d" 1e-3 && within "$dc" 1e-3; then ok "(d) 1e-11 MeV from 1e-8 MeV: elastic $d, capture $dc"
else bad "(d) 1e-11 MeV against 1e-8 MeV by the threshold laws: elastic $d, capture $dc (1e-3 allowed)"; fi

echo "threshold_low_energy: passed $pass, failed $fail"
[ $fail -eq 0 ]
