#!/usr/bin/env bash
#
# A parameter file never frees a width whose <levels> line sets its fix flag (2026-12-06).
#
# A parameter file frees a parameter that is fixed at 0 when it gives it a nonzero value (AZUREParams, since 2020): a
# width given as 0 is "not fitted", and a file that holds a value for it is taken as a fit that varied it.  The rule
# could not tell a width fixed because it is 0 from one the evaluator fixed with the flag, so `fit --parameter-file`
# fitted a flagged width given as 0 (reported by the 12C+a session: 5 such widths moved in a 493-parameter refit;
# minimal input AZURE2_code_audit/12-6-26_fixed_zero_width_freed).  tests/13N has both kinds:
#   width_1_2  level 1 channel 2, fix flag 1, width 0      -> stays fixed at the file's value (the fix)
#   width_2_2  level 2 channel 2, fix flag 0, width 0      -> freed by the file's nonzero value (the rule, unchanged)
# Each case: `fit --use-gradient --max-calls=40` from a copy of the project's own param.par with that one width set
# to 0.5; the free count of the MIGRAD seed line against the run without a file, and the width in param.sav.
#
#   ./tests/fixed_flag_release/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/edit_guard.sh"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/fixedflag.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

# run NAME COMMAND [FLAGS...]: AZURE2 on a fresh copy of tests/13N in $WORK/NAME, its output in $WORK/NAME/run.log
run() {
  local dir="$WORK/$1"; shift
  mkdir -p "$dir/output" "$dir/checks"
  cp -R "$HERE/../13N/data" "$dir/data"
  cp "$HERE/../13N/13N.azr" "$dir/"
  (cd "$dir" && "$AZURE2_BIN" "$@" --no-gui 13N.azr > run.log 2>&1)
}
# free NAME: the free count of the MIGRAD seed line ("of N free")
free() { awk '{ for (i = 1; i < NF; i++) if ($i == "of" && $(i + 2) == "free") { print $(i + 1); exit } }' "$WORK/$1/run.log"; }
# value NAME PARAM: PARAM's value in NAME's param.sav
value() { awk -v p="$2" '$1 == p { print $2; exit }' "$WORK/$1/output/param.sav" 2>/dev/null; }

run start calculate
[ -s "$WORK/start/output/param.par" ] || { bad "the calculation wrote no param.par"; tail -5 "$WORK/start/run.log"; exit 1; }
for p in width_1_2 width_2_2; do
  edited "$WORK/start/output/param.par" "$WORK/$p.par" awk -v p="$p" '$1 == p { $2 = "0.5" } { print }' || bad "writing $p.par"
done

run none fit --use-gradient --max-calls=40
n0="$(free none)"
[ -n "$n0" ] && ok "without a parameter file: $n0 free" || { bad "no free count in the fit log"; tail -5 "$WORK/none/run.log"; exit 1; }

# ---- fix flag set, width 0 in <levels>, 0.5 in the file: stays fixed -------------
run flagged fit --use-gradient --max-calls=40 --parameter-file="$WORK/width_1_2.par"
n="$(free flagged)"; v="$(value flagged width_1_2)"
if [ "$n" = "$n0" ] && awk -v v="$v" 'BEGIN { exit !(v != "" && v + 0 == 0.5) }'; then
  ok "width_1_2 (fix flag 1, width 0; the file gives 0.5): still $n free, param.sav keeps 0.5"
else bad "width_1_2 (fix flag 1, width 0): ${n:-?} free (without the file $n0), param.sav value ${v:-none}"; fi

# ---- no fix flag, width 0 in <levels>, 0.5 in the file: freed (the rule) ---------
run zero fit --use-gradient --max-calls=40 --parameter-file="$WORK/width_2_2.par"
n="$(free zero)"; v="$(value zero width_2_2)"
if [ -n "$n" ] && [ "$n" -eq $((n0 + 1)) ] && awk -v v="$v" 'BEGIN { exit !(v != "" && v + 0 != 0.5) }'; then
  ok "width_2_2 (fix flag 0, width 0; the file gives 0.5): freed ($n free) and fitted (0.5 -> $v)"
else bad "width_2_2 (fix flag 0, width 0): ${n:-?} free (want $((n0 + 1))), param.sav value ${v:-none}"; fi

echo
if [ $failures -eq 0 ]; then echo "fixed_flag_release: all checks passed"; exit 0; fi
echo "fixed_flag_release: $failures check(s) failed"; exit 1
