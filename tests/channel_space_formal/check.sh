#!/usr/bin/env bash
#
# The channel-space route in the formal basis for levels a few eV apart at an excitation energy of several MeV
# (neutron resonances, Reich-Moore): every node is solved in channel space, none is sent to the level matrix as
# "near a pole", and the bilinear forms agree with the level matrix's (AZURE_CHANNEL_VERIFY).
#
# In the formal basis e_k is the level energy the level matrix uses and e_k - E is the same subtraction there, so the
# round-off test of solve_formal (made for the formal energies of a Brune or Park transformation) does not apply.
# Before that, a group of eV-spaced levels with widths of 0.1 eV went to the level matrix at every node within a few
# eV of a level: O(N^3) per node (a nucleus with 762 levels in two groups: 65 ms per node instead of 0.07 ms).
#
#   (a) the run succeeds and the profile shows channel-space solves, with at most 1 % as many nodes sent to the
#       level matrix as "near a pole" (72 % of the nodes before; a few remain, right at a level);
#   (b) AZURE_CHANNEL_VERIFY: channel against level route <= 1e-11 of the largest form at every node;
#   (c) the transmission equals the AZURE_LEVEL_SPACE=1 run to 1e-10.
#
# Usage: check.sh <AZURE2 binary>
HERE="$(cd "$(dirname "$0")" && pwd)"
AZ="${1:?usage: check.sh <AZURE2 binary>}"
case "$AZ" in /*) ;; *) AZ="$PWD/$AZ" ;; esac
PY="${PYTHON:-python3}"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/csf.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
fails=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; fails=$((fails + 1)); }

"$PY" -I "$HERE/make_model.py" "$HERE/../doppler_low_energy/models/trans.azr" "$WORK" || { bad "model not built"; exit 1; }
mkdir -p "$WORK/output" "$WORK/checks" "$WORK/level/output" "$WORK/level/checks"
cp "$WORK/formal.azr" "$WORK/level/formal.azr"

(cd "$WORK" && AZURE_PROFILE=1 AZURE_CHANNEL_VERIFY=1 OMP_NUM_THREADS=1 "$AZ" extrapolate --no-gui formal.azr > run.log 2>&1)
rc=$?
if [ $rc -eq 0 ]; then ok "(a) the run succeeds"; else bad "(a) exit $rc"; fi
nch=$(awk '/channel-space solves/ { print $NF }' "$WORK/run.log" | head -1)
if awk -v v="$nch" 'BEGIN { exit !(v ~ /^ *[-+]?\.?[0-9]/ && v + 0 > 0) }'; then ok "(a) $nch channel-space solves"
else bad "(a) no channel-space solves ($nch)"; fi
npole=$(awk '/level route: near pole/ { print $NF }' "$WORK/run.log" | head -1)
npole=${npole:-0}
if awk -v p="$npole" -v c="$nch" 'BEGIN { exit !(p ~ /^ *[-+]?\.?[0-9]/ && c ~ /^ *[-+]?\.?[0-9]/ && p + 0 <= 0.01 * c) }'; then
  ok "(a) $npole nodes sent to the level matrix as near a pole (limit: 1 % of the channel-space solves)"
else bad "(a) $npole nodes sent to the level matrix as near a pole, against $nch channel-space solves"; fi

worst=$(awk '/\[channel-verify\]/ { for (i = 1; i < NF; i++) if ($i == "route") w = $(i + 1) } END { print (w == "" ? 0 : w) }' "$WORK/run.log")
if awk -v v="$worst" 'BEGIN { exit !(v ~ /^ *[-+]?\.?[0-9]/ && v + 0 <= 1e-11) }'; then
  ok "(b) channel against level route, worst $worst of the largest form (limit 1e-11)"
else bad "(b) channel against level route $worst > 1e-11"; fi

(cd "$WORK/level" && AZURE_LEVEL_SPACE=1 OMP_NUM_THREADS=1 "$AZ" extrapolate --no-gui formal.azr > run.log 2>&1) || bad "(c) level-space run failed"
d=$("$PY" -I - "$WORK" <<'PYEOF'
import glob, os, sys
w = sys.argv[1]
worst, n = 0.0, 0
for f in sorted(glob.glob(w + "/output/AZUREOut_*")):
    g = w + "/level/output/" + os.path.basename(f)
    for la, lb in zip(open(f), open(g)):
        if la.startswith("#") or not la.strip():
            continue
        a, b = la.split(), lb.split()
        for x, y in zip(a, b):
            x, y = float(x), float(y)
            n += 1
            if y != 0.0:
                worst = max(worst, abs(x / y - 1.0))
print("%.3e %d" % (worst, n))
PYEOF
)
dv=${d% *}; dn=${d#* }
if awk -v v="$dv" -v n="$dn" 'BEGIN { exit !(v ~ /^ *[-+]?\.?[0-9]/ && v + 0 <= 1e-10 && n + 0 > 100) }'; then
  ok "(c) outputs equal the level-space run to $dv ($dn values; limit 1e-10)"
else bad "(c) outputs against the level-space run: $dv over $dn values"; fi

if [ $fails -eq 0 ]; then echo "PASS: channel space in the formal basis, eV-spaced levels"; exit 0; fi
echo "FAIL: $fails"; exit 1
