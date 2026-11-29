#!/usr/bin/env bash
#
# Where a run writes: an output directory it cannot write into is refused before the calculation, and an output
# directory with a long absolute path (blanks, non-ASCII letters) gets every file under its own name.
#
# Found 2026-11-28 (robustness review):
#   - a read-only output directory ran to the end with exit 0 and wrote nothing (a few files said "Could not save",
#     most said nothing);
#   - param.sav, param.par, param.fit, param.errors, parameters.out, relativistic.out and covariance_matrix.out were
#     named in a 256-byte buffer: with an absolute output directory of more than about 240 bytes the name was cut
#     short and the file went to another path (or nowhere), while the AZUREOut files went to the right place.
#
#   (a) output/ made read-only: calculate is refused with "cannot write into the output directory", exit non-zero,
#       and nothing is written there;
#   (b) T1 with its output directory an absolute path of more than 300 bytes with blanks and non-ASCII letters, and
#       the project and its data under a folder named likewise: calculate writes AZUREOut, chiSquared.out, param.par
#       and parameters.out into that directory, and nothing outside it;
#   (c) the same project fitted (MIGRAD, 50 calls): param.sav, fitStatus.out and parameters.out land there too;
#   (d) a write that fails part way (a 1 kB file-size limit with SIGXFSZ ignored: the writes fail with an error, as
#       on a full disk): calculate names the incomplete file in an ERROR line and exits 1 (skipped where the shell's
#       limit is not enforced);
#   (e) the same with 13N (external capture) and a 200 kB limit, which cuts intEC.dat (about 10 MB): intEC.dat is
#       named and gets no intEC.dat.sig, so that no later run reuses it with --capture-amplitudes.
# Before the fixes (a) gave exit 0, (b) found no param.par and no parameters.out in the directory (and no AZUREOut
# for a project directory deeper than about 230 bytes), and (d) gave exit 0 and cut files without a word.
#
#   ./tests/output_dir_access/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
. "$HERE/../lib/edit_guard.sh"
RUN="$(guard_command 600)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/output_dir_access.XXXXXX")"
trap 'chmod -R u+w "$WORK" 2>/dev/null; rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }
T1="$HERE/../upgrade/T1"

# ---- (a) a read-only output directory ----------------------------------------------------------------------
A="$WORK/a"
mkdir -p "$A"
cp -r "$T1/T1.azr" "$T1/data" "$A/"
mkdir -p "$A/output" "$A/checks"
chmod a-w "$A/output"
if [ -w "$A/output" ]; then
  echo "  skip  (a): the directory stays writable after chmod a-w (run as root?)"
else
  (cd "$A" && $RUN "$AZURE2_BIN" calculate T1.azr < /dev/null > run.log 2>&1)
  rc=$?
  log="$(cat "$A/run.log")"
  if [ "$rc" -ne 0 ] && grep -q "cannot write into the output directory" <<< "$log"; then
    ok "(a) read-only output directory: refused (exit $rc) with the reason"
  else
    bad "(a) read-only output directory: exit $rc, $(grep -m2 -iE 'error|could not' <<< "$log" | tr '\n' ' ')"
  fi
  n=$(find "$A/output" -type f | wc -l)
  [ "$n" -eq 0 ] && ok "(a) nothing written there" || bad "(a) $n files in the read-only directory"
  chmod u+w "$A/output"
fi

# ---- (b), (c) a long absolute output directory with blanks and non-ASCII letters ------------------------
B="$WORK/b dir é ü"
mkdir -p "$B"
cp -r "$T1/T1.azr" "$T1/data" "$B/"
mkdir -p "$B/checks"
LONG="$B"
while [ ${#LONG} -lt 300 ]; do LONG="$LONG/sub folder ñ 0123456789"; done
LONG="$LONG/output/"
mkdir -p "$LONG"
edited "$B/T1.azr" "$B/long.azr" awk -v d="$LONG" '!done && /#Full Path to Output Directory|^output\// { sub(/^[^ #]+/, d); done = 1 } { print }'
outside() { find "$WORK" -type f \( -name 'param.*' -o -name 'parameters.out' -o -name 'covariance_matrix.out' \) ! -path "$LONG*"; }
(cd "$B" && $RUN "$AZURE2_BIN" calculate long.azr < /dev/null > calc.log 2>&1)
rc=$?
missing=""
for f in chiSquared.out param.par parameters.out; do [ -s "$LONG$f" ] || missing="$missing $f"; done
grep -q '^AZUREOut_' <<< "$(ls "$LONG")" || missing="$missing AZUREOut"
if [ "$rc" -eq 0 ] && [ -z "$missing" ]; then
  ok "(b) calculate, output directory of ${#LONG} bytes: every file in it"
else
  bad "(b) calculate: exit $rc, missing in the directory:$missing"
fi
stray="$(outside)"
[ -z "$stray" ] && ok "(b) nothing written outside it" || bad "(b) written elsewhere: $stray"
(cd "$B" && $RUN "$AZURE2_BIN" fit --max-calls=50 long.azr < /dev/null > fit.log 2>&1)
rc=$?
missing=""
for f in param.sav fitStatus.out parameters.out; do [ -s "$LONG$f" ] || missing="$missing $f"; done
if [ "$rc" -eq 0 ] && [ -z "$missing" ]; then
  ok "(c) fit: param.sav, fitStatus.out, parameters.out in the long directory"
else
  bad "(c) fit: exit $rc, missing:$missing ($(grep -m2 -iE 'error|could not' "$B/fit.log" | tr '\n' ' '))"
fi
stray="$(outside)"
[ -z "$stray" ] && ok "(c) nothing written outside it" || bad "(c) written elsewhere: $stray"

# ---- (d) a write that fails part way ---------------------------------------------------------------------
D="$WORK/d"
mkdir -p "$D/output" "$D/checks"
cp -r "$T1/T1.azr" "$T1/data" "$D/"
( trap '' XFSZ; ulimit -f 1 && head -c 5000 /dev/zero > "$D/probe" ) 2>/dev/null
if [ "$(wc -c < "$D/probe" | tr -d ' ')" -ge 5000 ]; then
  echo "  skip  (d): this shell's file-size limit is not enforced"
else
  log="$(cd "$D" && ( trap '' XFSZ; ulimit -f 1; exec "$AZURE2_BIN" calculate T1.azr < /dev/null ) 2>&1 | cat)"
  rc="$(cd "$D" && ( trap '' XFSZ; ulimit -f 1; exec "$AZURE2_BIN" calculate T1.azr < /dev/null > /dev/null 2>&1 ); echo $?)"
  if [ "$rc" -eq 1 ] && grep -q "could not be written completely" <<< "$log"; then
    ok "(d) 1 kB write limit: exit 1, $(grep -c 'could not be written completely' <<< "$log") incomplete file(s) named"
  else
    bad "(d) 1 kB write limit: exit $rc, $(grep -m2 -iE 'error' <<< "$log" | tr '\n' ' ')"
  fi
  # ---- (e) intEC.dat cut short
  E="$WORK/e"
  mkdir -p "$E/output" "$E/checks"
  cp -r "$HERE/../13N/13N.azr" "$HERE/../13N/data" "$E/"
  log="$(cd "$E" && ( trap '' XFSZ; ulimit -f 200; exec "$AZURE2_BIN" calculate 13N.azr < /dev/null ) 2>&1 | cat)"
  if grep -q "intEC.dat could not be written completely" <<< "$log" && [ ! -e "$E/output/intEC.dat.sig" ]; then
    ok "(e) intEC.dat cut by a 200 kB limit: named, and no signature written for it"
  else
    bad "(e) intEC.dat cut by a 200 kB limit: $(ls -l "$E/output" | awk '/intEC/ {print $5, $9}' | tr '\n' ' ')$(grep -m1 'intEC' <<< "$log")"
  fi
fi

echo
if [ "$failures" -eq 0 ]; then echo "output_dir_access: all checks passed"; else echo "output_dir_access: $failures check(s) FAILED"; fi
[ "$failures" -eq 0 ]
