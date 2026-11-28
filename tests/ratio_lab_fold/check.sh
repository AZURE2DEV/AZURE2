#!/usr/bin/env bash
#
# A lab-angle RATIO data set through a fold is the ratio of the terms' lab values, converted to the lab once (README.md).
# Each case holds data sets in pairs, the second of a pair the first through a 0.1 keV rectangular resolution, which
# changes nothing at the 1e-5 level; checked: folded = unfolded within 1e-5 for every pair.
#   models/ratio_fold.azr   7Li(p,n)7Be at 30 deg lab, E_lab 2.20-2.40 MeV: plain / plain_fold; ratio (to 60 deg lab) /
#                           ratio_fold (up to dev b675b5f2: x dOmega_cm/dOmega_lab of 30 deg lab, 1.74 ... 1.60);
#                           and 7Li(p,p)7Li as ratio to Rutherford at 30 deg lab, rth / rth_fold;
#   the same, relativistic  ratio_fold.azr with relativistic=1;
#   capture                 the levels of tests/13N: 12C(p,g)13N at 30 deg lab, E_lab 0.40-0.60 MeV: plain / plain_fold;
#                           ratio (to 90 deg lab) / ratio_fold (the photon's Jacobian).
#
#   ./tests/ratio_lab_fold/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
TIMEOUT_CMD="$(command -v timeout || command -v gtimeout || true)"
run_limited() { if [ -n "$TIMEOUT_CMD" ]; then "$TIMEOUT_CMD" "$@"; else shift; "$@"; fi; }
WORK="$(mktemp -d "${TMPDIR:-/tmp}/ratio_lab_fold.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT

echo "ratio_lab_fold: $AZURE2_BIN"
status=0
for c in plain rel capture; do mkdir -p "$WORK/$c/output" "$WORK/$c/checks" "$WORK/$c/data"; done
cp "$HERE/models/ratio_fold.azr" "$WORK/plain/case.azr"
cp "$HERE/models/data/pts.dat" "$WORK/plain/data/"
cp "$HERE/models/data/pts.dat" "$WORK/rel/data/"
awk '{ if ($0 == "format=3") print "relativistic=1"; print }' "$HERE/models/ratio_fold.azr" > "$WORK/rel/case.azr"
grep -c '^relativistic=1$' "$WORK/rel/case.azr" > /dev/null || { echo "  FAIL  the relativistic copy has no relativistic=1"; status=1; }
# the capture case: the configuration and levels of tests/13N, its data, extrapolations and targets replaced
cp "$HERE/models/data/pts_capture.dat" "$WORK/capture/data/"
awk '/^<data>/ { skip = 1 } !skip { print }' "$HERE/../13N/13N.azr" > "$WORK/capture/case.azr"
{
  echo "<data>"
  for set in "plain:12C(p,g)13N:b/sr:" "plain_fold:12C(p,g)13N:b/sr:fold" \
             "ratio:12C(p,g)13N / 12C(p,g)13N @ 90 deg lab:1:" "ratio_fold:12C(p,g)13N / 12C(p,g)13N @ 90 deg lab:1:fold"; do
    name="${set%%:*}"; rest="${set#*:}"; reaction="${rest%%:*}"; rest="${rest#*:}"; unit="${rest%%:*}"; fold="${rest#*:}"
    echo "dataset $name"
    echo "    reaction       $reaction"
    echo "    quantity       dsigma_domega"
    echo "    unit           $unit"
    echo "    file           data/pts_capture.dat"
    echo "    columns        E_lab[MeV] theta_lab[deg] value error"
    echo "    norm           1 fixed"
    if [ -n "$fold" ]; then echo "    detector       det_narrow"; echo "    quadrature     points 20"; fi
    echo
  done
  echo "</data>"
  echo "<extrapolations>"
  echo "</extrapolations>"
  echo "<targets>"
  echo "detector det_narrow"
  echo "    energy_resolution rectangular width 0.1 keV fixed"
  echo "</targets>"
} >> "$WORK/capture/case.azr"

for c in plain rel capture; do
  (cd "$WORK/$c" && run_limited 600 "$AZURE2_BIN" calculate --no-gui case.azr > run.log 2>&1)
  if ! ls "$WORK/$c"/output/AZUREOut_*.out > /dev/null 2>&1; then
    echo "  FAIL  $c: no output"; tail -5 "$WORK/$c/run.log"; status=1
  fi
done
[ $status -eq 0 ] || { echo "ratio_lab_fold: FAIL"; exit 1; }

python3 - "$WORK" <<'PY'
import glob, os, sys
work = sys.argv[1]
fails = 0
def check(name, ok, detail):
    global fails
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}: {detail}")
    fails += 0 if ok else 1
# case -> the data sets of each output file in the order of the project, in pairs (unfolded, folded)
EXPECT = {
    "plain": [["plain", "ratio"], ["rth"]],
    "rel": [["plain", "ratio"], ["rth"]],
    "capture": [["plain", "ratio"]],
}
for case, groups in EXPECT.items():
    files = sorted(glob.glob(os.path.join(work, case, "output", "AZUREOut_*.out")))
    sets = []
    for f in files:
        rows = [[float(v) for v in l.split()] for l in open(f) if l.strip()]
        if len(rows) % 10:
            check(f"{case}: {os.path.basename(f)} holds pairs of 5 rows", False, f"{len(rows)} rows")
            continue
        sets.append([rows[k:k + 5] for k in range(0, len(rows), 5)])
    sets.sort(key=len, reverse=True)   # the file of the reaction (two pairs) before the elastic one (one pair)
    want = sorted(groups, key=len, reverse=True)
    if [len(s) for s in sets] != [2 * len(g) for g in want]:
        check(f"{case}: the output holds the data sets expected", False, f"{[len(s) for s in sets]} sets in {files}")
        continue
    for blocks, names in zip(sets, want):
        for k, name in enumerate(names):
            plain, fold = blocks[2 * k], blocks[2 * k + 1]
            rel = [x[3] / y[3] - 1 for x, y in zip(fold, plain)]
            worst = max(rel, key=abs)
            check(f"{case}: {name}_fold = {name}", all(abs(r) < 1e-5 for r in rel) and all(y[3] != 0 for y in plain),
                  f"largest relative difference {worst:.2e} (limit 1e-5)")
sys.exit(1 if fails else 0)
PY
status=$?
[ $status -eq 0 ] && echo "ratio_lab_fold: PASS" || echo "ratio_lab_fold: FAIL"
exit $status
