#!/usr/bin/env bash
#
# The sampler's chain across runs that did not end normally, and its progress line.
#
# samples.mcmc gets every step as it is made; walkers.mcmc (the ensemble a continued run starts from) was written
# only when a run ended.  A run that was killed (a batch system's eviction or deletion) therefore left walkers.mcmc
# at the end of the run BEFORE it, and the next run continued the step numbering of samples.mcmc from that older
# ensemble without a word: a dead branch inside the chain.  Now:
#   (a) walkers.mcmc is rewritten after every step, so it is the last step of samples.mcmc;
#   (b) a continued run starts from the last whole step of samples.mcmc itself, whatever walkers.mcmc holds, and
#       says so when the two differ;
#   (c) a samples.mcmc that ends inside a step, or inside a row, is cut back to its last whole step;
#   (d) SIGTERM (and SIGINT) end the command after the step in progress: the files complete, exit status 143 (130);
#   (e) the progress line is right-adjusted: "Step      3/40", "ETA: 00:01:05" (it was "Step 3     /40" and
#       "ETA: 00:10:50" after a left-adjusted table).
#
# Model: tests/identical_pp_res, 8 walkers, one thread (the chain is then the same from run to run).  The reference
# is a chain made in three runs (100, 200 and 400 steps); (b) and (c) must give its samples.mcmc.
#
#   ./tests/mcmc_stop_resume/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
. "$HERE/../lib/guard.sh"
. "$HERE/../lib/check_common.sh"
RUN="$(guard_command "${TEST_TIMEOUT:-600}")"
export OMP_NUM_THREADS=1

WORK="$(mktemp -d "${TMPDIR:-/tmp}/mcmc_stop.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
fail=0
SRC="$HERE/../identical_pp_res"
W=8

stage() {  # NAME
  mkdir -p "$WORK/$1/output" "$WORK/$1/checks"
  cp -R "$SRC/data" "$WORK/$1/data"
  tr -d '\r' < "$SRC/identical_pp_res.azr" > "$WORK/$1/run.azr"
}
OPTIONS="--walkers=$W --energy-spread=0.5 --sampler-threads=1 --basis=physical --no-gui"
# mcmc NAME STEPS: the chain of NAME made or continued up to STEPS steps; NAME/status, NAME/log (of this run).
mcmc() {
  local d="$WORK/$1"
  (cd "$d" &&
     $RUN "$AZURE2_BIN" mcmc $OPTIONS --steps="$2" run.azr 2>&1 | head -c 20000000 | tr '\r' '\n' > log
   echo "${PIPESTATUS[0]}" > status)
}
rows() { tr -d '\r' < "$WORK/$1/output/samples.mcmc" | awk 'NR > 1' | wc -l | tr -d ' '; }
# last_is_walkers NAME: walkers.mcmc is the parameters of the last W rows of samples.mcmc.
last_is_walkers() {
  local d="$WORK/$1/output"
  [ "$(tr -d '\r' < "$d/samples.mcmc" | tail -n "$W" | cut -d, -f6-)" = "$(tr -d '\r' < "$d/walkers.mcmc")" ]
}

echo "== the reference: one chain in three runs (100, 200, 400 steps; --steps takes 100 or more)"
stage ref; mcmc ref 100; mcmc ref 200; mcmc ref 400
[ "$(cat "$WORK/ref/status")" = 0 ] && [ "$(rows ref)" = $((400 * W)) ] &&
  ok "the chain: 400 steps, $(rows ref) rows" ||
  bad "the reference chain: status $(cat "$WORK/ref/status"), $(rows ref) rows"
last_is_walkers ref && ok "(a) walkers.mcmc is the last step of samples.mcmc" ||
  bad "(a) walkers.mcmc is not the last step of samples.mcmc"
grep -q "^Resumed walker positions from output/walkers.mcmc" "$WORK/ref/log" &&
  ok "a run after a normal end continues from walkers.mcmc, as before" ||
  bad "the continued run does not say it resumed from walkers.mcmc"

echo "== (e) the progress line"
steps="$(grep -c '^Step ' "$WORK/ref/log")"
good="$(grep -c -E '^Step +[0-9]+/200 .* ETA: [0-9][0-9]:[0-9][0-9]:[0-9][0-9]$' "$WORK/ref/log")"
[ "$steps" -ge 200 ] && [ "$steps" = "$good" ] &&
  ok "$steps lines 'Step <n>/200 ... ETA: hh:mm:ss', numbers right-adjusted" ||
  { bad "$good of $steps progress lines are right-adjusted"; grep '^Step ' "$WORK/ref/log" | sed -n 1,2p; }

echo "== (b) an older walkers.mcmc (what a killed run left)"
stage stale; mcmc stale 100
cp "$WORK/stale/output/walkers.mcmc" "$WORK/stale/walkers_step99"
mcmc stale 200
cp "$WORK/stale/walkers_step99" "$WORK/stale/output/walkers.mcmc"
mcmc stale 400
same "$WORK/stale/output/samples.mcmc" "$WORK/ref/output/samples.mcmc" &&
  ok "continued from the chain's own step 199: samples.mcmc equals the reference" ||
  bad "the chain continued from the older ensemble (samples.mcmc differs from the reference)"
grep -q "Resumed walker positions from the last step of output/samples.mcmc" "$WORK/stale/log" &&
  grep -q "is not that step's ensemble" "$WORK/stale/log" && ok "the run says walkers.mcmc was not used" ||
  bad "no word that walkers.mcmc was not the chain's last step"
rm -f "$WORK/stale/output/walkers.mcmc"
mcmc stale 450
[ "$(cat "$WORK/stale/status")" = 0 ] && [ "$(rows stale)" = $((450 * W)) ] && last_is_walkers stale &&
  grep -q "Resumed walker positions from the last step" "$WORK/stale/log" &&
  ok "without walkers.mcmc: continued from the chain's last step (no fresh spread)" ||
  bad "without walkers.mcmc the chain was not continued from its last step"

echo "== (c) samples.mcmc ending inside a step and inside a row"
stage cut; mcmc cut 100; mcmc cut 200; mcmc cut 300
# 200 steps, 3 rows of step 200 and half a row, no newline at the end; walkers.mcmc is that of step 299.
tr -d '\r' < "$WORK/cut/output/samples.mcmc" |
  awk -v n=$((1 + 200 * W + 3)) 'NR <= n { print } NR == n + 1 { printf "%s", substr($0, 1, int(length($0) / 2)) }' \
  > "$WORK/cut/cut.mcmc"
cp "$WORK/cut/cut.mcmc" "$WORK/cut/output/samples.mcmc"
mcmc cut 400
grep -q "ended inside step 200" "$WORK/cut/log" && ok "the run says the file ended inside step 200 and what it removed" ||
  bad "no word on the incomplete step"
same "$WORK/cut/output/samples.mcmc" "$WORK/ref/output/samples.mcmc" &&
  ok "cut back to step 199 and continued: samples.mcmc equals the reference" ||
  bad "samples.mcmc differs from the reference ($(rows cut) rows)"

echo "== (d) SIGTERM"
case "$(uname -s)" in
  MINGW*|MSYS*|CYGWIN*) ok "not run here: this shell's kill ends a Windows process at once (no signal reaches it)" ;;
  *)
    stage term
    (cd "$WORK/term" && exec "$AZURE2_BIN" mcmc $OPTIONS --steps=5000000 run.azr > log 2>&1) &
    pid=$!
    # Wait for a few steps, then ask it to stop; a watchdog ends a run that does not.
    t=0
    while [ "$t" -lt 120 ] && kill -0 "$pid" 2>/dev/null &&
          [ "$(wc -l < "$WORK/term/output/samples.mcmc" 2>/dev/null || echo 0)" -lt $((1 + 5 * W)) ]; do
      sleep 1; t=$((t + 1))
    done
    kill -TERM "$pid" 2>/dev/null
    (
      s=0
      while kill -0 "$pid" 2>/dev/null; do
        if [ "$s" -ge 120 ]; then kill -KILL "$pid" 2>/dev/null; break; fi
        sleep 1
        s=$((s + 1))
      done
    ) </dev/null >/dev/null 2>&1 &
    wait "$pid"; status=$?
    tr '\r' '\n' < "$WORK/term/log" > "$WORK/term/log_lines"
    n="$(rows term)"
    [ "$status" = 143 ] && ok "exit status 143 (128 + SIGTERM)" || bad "exit status $status, not 143"
    grep -q "MCMC sampling stopped by signal 15 after a whole step" "$WORK/term/log_lines" &&
      ! grep -q "MCMC sampling failed" "$WORK/term/log_lines" && ok "the run says it stopped on the signal" ||
      { bad "no word of the stop"; tail -3 "$WORK/term/log_lines" | sed 's/^/        /'; }
    [ "$n" -ge $((5 * W)) ] && [ $((n % W)) = 0 ] && last_is_walkers term &&
      ok "samples.mcmc has $((n / W)) whole steps and walkers.mcmc is its last" ||
      bad "the files are not complete ($n rows)"
    mcmc term $((n / W + 100))
    [ "$(cat "$WORK/term/status")" = 0 ] && [ "$(rows term)" = $((n + 100 * W)) ] &&
      grep -q "^Resumed walker positions from output/walkers.mcmc" "$WORK/term/log" &&
      ok "the same command continues the chain (100 more steps, from walkers.mcmc)" ||
      bad "the stopped chain did not continue (status $(cat "$WORK/term/status"), $(rows term) rows)"
    ;;
esac

[ "$fail" -eq 0 ] && echo "  PASS" || echo "  FAIL"
[ "$fail" -eq 0 ]
