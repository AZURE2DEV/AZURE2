#!/usr/bin/env bash
#
# A parameter file's level list (#levels): a file read after a level was switched off or on.
#
# Level parameters are named by the level's number over the run's ACTIVE levels (energy_<n>, width_<n>_<c>).  Before
# 2026-12-06 a param.sav written while a level was active, read once it was switched off, gave every later level its
# neighbour's values, with only a warning that a few names did not match (tests/13N with the 1/2+ 2.3682 MeV level,
# ID 3, switched off: the 20 MeV pole got 2.3689 MeV, the 3/2- pair swapped).  Now every parameter file lists which
# level each number is ("#levels <count> <IDs>:<J><parity>:<nucleus> ..."), and a file with the list is renumbered
# for the run that reads it.  Checked on a copy of tests/13N ("full") and the same with level ID 3 switched off
# ("off"):
#
#   1. a fit's param.sav carries "#levels 12" with the key 3:0.5+:1 of the 1/2+ 2.3682 level;
#   2. full's param.sav read by "off": renumbered (a note names the first level moved) and level 3 not applied (a note
#      names it); the chi^2 equals that of the same values renumbered by hand, without a list (the reference);
#   3. the same file without its #levels line is refused (an error naming energy_12, nonzero exit);
#   4. full's own param.sav read by full: no renumbering note, and the fit's chi^2 again;
#   5. off's param.sav (11 levels) read by full: renumbered, the 1/2+ 2.3682 level keeps the project's values; chi^2 =
#      the hand-renumbered reference.
#   6. param.mcmc (a short sampler run on "off") carries off's #levels line, as param.sav does.
#
#   ./tests/param_level_tag/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/edit_guard.sh"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/paramlevels.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

# project NAME: a private copy of tests/13N under $WORK/NAME
project() {
  local dir="$WORK/$1"
  mkdir -p "$dir/output" "$dir/checks"
  cp -R "$HERE/../13N/data" "$dir/data"
  cp "$HERE/../13N/13N.azr" "$dir/"
}
# run NAME LOG COMMAND [FLAGS...]: AZURE2 in $WORK/NAME, its output in $WORK/NAME/LOG; the exit status is AZURE2's
run() {
  local dir="$WORK/$1" log="$2"; shift 2
  (cd "$dir" && "$AZURE2_BIN" "$@" --no-gui 13N.azr > "$log" 2>&1)
}
chi2() { awk '$1 == "Total-Chi-Squared:" { print $2; exit }' "$WORK/$1/output/chiSquared.out" 2>/dev/null; }
# renumber IN OUT DROP SHIFT FROM: the rows of IN without its #levels line and without level DROP's rows (0: none),
# level numbers >= FROM moved by SHIFT (the hand renumbering the list should reproduce)
renumber() {
  awk -v drop="$3" -v shift="$4" -v from="$5" '
    $1 == "#levels" { next }
    {
      name = $1; n = 0; head = ""; tail = ""
      if (name ~ /^energy_[0-9]+$/) { head = "energy_"; n = substr(name, 8) + 0 }
      else if (name ~ /^width_[0-9]+_[0-9]+$/) { head = "width_"; rest = substr(name, 7); i = index(rest, "_");
                                                 n = substr(rest, 1, i - 1) + 0; tail = substr(rest, i) }
      if (n > 0) {
        if (n == drop) next
        if (n >= from) n += shift
        $1 = head n tail
      }
      print
    }' "$1" > "$2"
}

project full
project off
# level ID 3 (the 1/2+ 2.3682 MeV level, two lines) switched off: column 10 = 0
edited "$HERE/../13N/13N.azr" "$WORK/off/13N.azr" \
  awk '/<levels>/ { f = 1 } /<\/levels>/ { f = 0 } f && NF > 20 && $9 == 3 { $10 = 0 } { print }' || bad "switching level 3 off"

# ---- 1. the fit's param.sav lists its levels ----------------------------------
run full fit.log fit --max-calls=30
SAV="$WORK/full/output/param.sav"
line="$(awk '$1 == "#levels"' "$SAV" 2>/dev/null)"
if [ "$(echo "$line" | awk '{ print $2 }')" = 12 ] && grep -q " 3:0.5+:1 " <<< "$line" && \
   [ "$(echo "$line" | awk '{ print NF }')" = 14 ]; then
  ok "param.sav: #levels 12, with 3:0.5+:1 for the 1/2+ 2.3682 MeV level"
else bad "param.sav: no #levels line of 12 levels with 3:0.5+:1 (got: ${line:-none})"; fi
fullchi="$(chi2 full)"

# ---- 2. full's file read with level 3 switched off ------------------------------
renumber "$SAV" "$WORK/off_ref.sav" 3 -1 4
run off ref.log calculate --parameter-file="$WORK/off_ref.sav"
refchi="$(chi2 off)"
run off tagged.log calculate --parameter-file="$SAV"
st=$?
tagchi="$(chi2 off)"
if [ $st -eq 0 ] && grep -q "level(s) renumbered for this run's active levels (first: energy_4 -> energy_3 (4:0.5+:1))" "$WORK/off/tagged.log" && \
   grep -q "1 level(s) of .* are not active in this run (first: energy_3 (3:0.5+:1))" "$WORK/off/tagged.log"; then
  ok "level 3 off: the file is renumbered and level 3 not applied, both said"
else bad "level 3 off: no renumbering / not-active notes (exit $st; see below)"; awk '/Note|WARNING|ERROR/ && ++n <= 5' "$WORK/off/tagged.log"; fi
if [ -n "$refchi" ] && [ "$tagchi" = "$refchi" ]; then
  ok "level 3 off: chi^2 $tagchi = the hand-renumbered file's"
else bad "level 3 off: chi^2 ${tagchi:-none}, hand-renumbered ${refchi:-none}"; fi
if ! grep -q "W_PARAMETER_FILE_NAMES" "$WORK/off/tagged.log"; then
  ok "level 3 off: no unmatched names"
else bad "level 3 off: the file's names did not all match after renumbering"; fi

# ---- 3. the same file without its list: refused ----------------------------------
edited "$SAV" "$WORK/untagged.sav" awk '$1 != "#levels"' || bad "taking the #levels line out"
run off untagged.log calculate --parameter-file="$WORK/untagged.sav"
st=$?
if [ $st -ne 0 ] && grep -q "ERROR: .* names 1 level(s) beyond this run's 11 active levels (first: energy_12) and carries no #levels line" "$WORK/off/untagged.log"; then
  ok "no #levels line, a level number beyond the run's: refused (exit $st)"
else bad "no #levels line: not refused (exit $st)"; awk '/ERROR|WARNING/ && ++n <= 3' "$WORK/off/untagged.log"; fi

# ---- 4. full's own file read by full: nothing to renumber ------------------------
run full self.log calculate --parameter-file="$SAV"
if ! grep -qE "renumbered|not active in this run" "$WORK/full/self.log" && [ "$(chi2 full)" = "$fullchi" ]; then
  ok "the fit's own file: no renumbering, chi^2 $fullchi again"
else bad "the fit's own file: renumbering note or another chi^2 ($(chi2 full) vs $fullchi)"; fi

# ---- 5. off's file read by full ----------------------------------------------------
run off fit.log fit --max-calls=30
OFFSAV="$WORK/off/output/param.sav"
renumber "$OFFSAV" "$WORK/full_ref.sav" 0 1 3
run full ref.log calculate --parameter-file="$WORK/full_ref.sav"
refchi="$(chi2 full)"
run full tagged.log calculate --parameter-file="$OFFSAV"
st=$?
tagchi="$(chi2 full)"
if [ $st -eq 0 ] && grep -q "renumbered for this run's active levels (first: energy_3 -> energy_4 (4:0.5+:1))" "$WORK/full/tagged.log" && \
   ! grep -q "not active in this run" "$WORK/full/tagged.log" && [ -n "$refchi" ] && [ "$tagchi" = "$refchi" ]; then
  ok "level 3 on again: renumbered, level 3 keeps the project's values, chi^2 $tagchi = the hand-renumbered file's"
else bad "level 3 on again: exit $st, chi^2 ${tagchi:-none} vs ${refchi:-none}"; awk '/Note|WARNING|ERROR/ && ++n <= 5' "$WORK/full/tagged.log"; fi

# ---- 6. param.mcmc lists its levels as param.sav --------------------------------
(cd "$WORK/off" && "$AZURE2_BIN" mcmc --walkers=4 --steps=100 --parameter-spread=0.5 --sampler-threads=1 --basis=rwa \
   --overwrite-samples --no-gui 13N.azr > mcmc.log 2>&1)
mline="$(awk '$1 == "#levels"' "$WORK/off/output/param.mcmc" 2>/dev/null)"
sline="$(awk '$1 == "#levels"' "$OFFSAV" 2>/dev/null)"
if [ -n "$mline" ] && [ "$mline" = "$sline" ] && [ "$(echo "$mline" | awk '{ print $2 }')" = 11 ]; then
  ok "param.mcmc: the #levels line of param.sav (11 levels)"
else bad "param.mcmc: #levels ${mline:-none}, param.sav's ${sline:-none}"; tail -3 "$WORK/off/mcmc.log"; fi

echo
if [ $failures -eq 0 ]; then echo "param_level_tag: all checks passed"; exit 0; fi
echo "param_level_tag: $failures check(s) failed"; exit 1
