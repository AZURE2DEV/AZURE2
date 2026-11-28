#!/usr/bin/env bash
#
# The analytic chi^2 gradient against finite differences (AZURE_GRAD_CHECK=exit) for the parameter kinds and bases no
# other check covered (review of 2026-11-28; the coverage table is in docs/upgrade/HANDOFF.md):
#
#   (a) a width given as a reduced-width amplitude (gammaIsRWA, MeV^1/2) among free observed widths and energies
#       (examples/verify_alpha12c_brune, every level free), in the Brune, Park (--use-park) and formal (--no-brune)
#       bases;
#   (b) a photon width with external capture, the level's energy and proton width and the final state's ANC free
#       (examples/verify_ec_e1_p16o with a 50 keV 1/2- level at E_x = 1.8 MeV), Brune and Park (the formal basis takes
#       finite differences by design when external capture goes to a final state that shares its block);
#   (c) THM (HOES) data: both levels' energies and widths free and a free coherent background (cbackground, kind 11)
#       (examples/verify_thm_hoes, profiled norm).
#
# Each requires "analytic block used", no component with a relative disagreement above 1e-2 (the counts k/N of the
# [grad-check] line are 0/N), and that the line names every kind it frees.  Seen to fail with the gamma cotangents
# scaled by 1.05 in GradAccum::Scatter (commit message).
#
#   ./tests/gradient_kinds/check.sh path/to/AZURE2
set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EX="$(cd "$HERE/../../examples" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/edit_guard.sh"
. "$HERE/../lib/thm_records.sh"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/gradient_kinds.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

fresh() {  # fresh NAME EXAMPLE
  rm -rf "$WORK/$1"; mkdir -p "$WORK/$1/output" "$WORK/$1/checks"
  cp "$EX/$2/$2.azr" "$WORK/$1/base.azr"; cp -r "$EX/$2/data" "$WORK/$1/"
}
# check NAME LABEL PATTERN [FLAGS]: the gradient check of g.azr; PATTERN must match the [grad-check] chi2 line
check() {
  local name="$1" label="$2" pat="$3" line
  shift 3
  (cd "$WORK/$name" && AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=100000 AZURE_GRAD_CHECK_ROWS=100000 \
    "$AZURE2_BIN" fit --use-gradient --no-gui "$@" g.azr < /dev/null > run.log 2>&1)
  line="$(awk '{ sub(/\r$/, "") } /^\[grad-check\] chi2 / { print; exit }' "$WORK/$name/run.log")"
  case "$line" in
    *"analytic block used"*) if [[ "$line" =~ $pat ]] && ! [[ "$line" =~ [^0-9][1-9][0-9]*/[0-9] ]]; then
                               ok "$label: ${line#*disagreement > 1e-2: }"
                             else bad "$label: '$line'"; fi ;;
    *) bad "$label: '$(echo "$line" | cut -c1-200)'"; grep -a "ERROR" "$WORK/$name/run.log" | sed -n 1,3p ;;
  esac
}

echo "gradient_kinds: $AZURE2_BIN"
fresh a verify_alpha12c_brune
if edited "$WORK/a/base.azr" "$WORK/a/g.azr" awk '/^[12] -?1 1[56]\./ { $4 = 0; $11 = 0 }
    /^1 -1 16.0 0 1 2 / { $12 = "0.02"; print $0, "0 1"; next } { print }'; then
  check a "(a) RWA width, Brune" "energy 0/3 gamma 0/5"
  check a "(a) RWA width, Park" "energy 0/3 gamma 0/5" --use-park
  check a "(a) RWA width, formal" "energy 0/3 gamma 0/5" --no-brune
else bad "(a) the edit"; fi

fresh b verify_ec_e1_p16o
if edited "$WORK/b/base.azr" "$WORK/b/g.azr" awk '/^0.5 1 0.4953 1 1 1 1 0 1 1 1 84 / { $4 = 0; $11 = 0 }
    /^0.5 -1 30 1 1 1 1 2 2 1 1 1e-06 / { $3 = 1.8; $4 = 0; $11 = 0; $12 = 50000 }
    /^0.5 -1 30 1 1 3 1 2 2 1 1 0 / { $3 = 1.8; $4 = 0; $11 = 0; $12 = 0.3 } { print }'; then
  check b "(b) photon width with external capture and the ANC, Brune" "energy 0/1 gamma 0/3"
  check b "(b) photon width with external capture and the ANC, Park" "energy 0/1 gamma 0/3" --use-park
else bad "(b) the edit"; fi

fresh c verify_thm_hoes
if edited "$WORK/c/base.azr" "$WORK/c/g.azr" awk '/^0.5 1 8\.[68]/ { $4 = 0; $11 = 0 }
    /^0.5 1 8.6026 0 1 2 / { $12 = 40000 } { print }'; then
  thm_set "$WORK/c/g.azr" "experiment[E] cbackground=1/2+:2=0.01,-0.02" $(thm_datasets "$WORK/c/g.azr") || bad "(c) thm_set"
  check c "(c) THM (HOES) energies, widths and a coherent background" "energy 0/2 gamma 0/4 cbkg 0/2"
else bad "(c) the edit"; fi

echo
if [ "$failures" -eq 0 ]; then echo "gradient_kinds: all checks passed"; else echo "gradient_kinds: $failures FAILED"; fi
[ "$failures" -eq 0 ]
