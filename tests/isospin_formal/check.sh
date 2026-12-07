#!/usr/bin/env bash
#
# Soft isospin ties on formal parameters in a Brune run (isospin_reference ... tie_basis formal; IsospinTies.h,
# IsospinFormal.h).  The toy A = 4 model of tests/isospin_levels (iso_soft.azr: a 2- T=1 level in 4Li, 4H and 4He,
# a 2- T=0 level in 4He, so the 4He J-group holds two levels that mix), with both levels soft and tie_basis formal.
#
# (a) Start-up and report: the log names the formal comparison; isospin.out gives every member's formal E and
#     amplitudes, and its soft-tie penalty equals the penalty recomputed from those formal values (energies: reference
#     + threshold difference + shift; amplitudes: factor ratio x the free one, 0 where forbidden).
# (b) The formal values are the formal basis's: the reference member (4Li) and the T=0 level's free amplitudes and
#     energy (4He) equal those of a --no-brune run of the same project (B_c = -l_c there too) to 1e-9.
# (c) The soft slots start on the file's values (Brune), not on the formal targets: the fit basis starts on its
#     targets (penalty 0), the formal ties with a positive penalty and the 4H amplitude elsewhere.
# (d) Gradient check (AZURE_GRAD_CHECK) off the minimum: the analytic gradient and the Jacobian path agree with
#     finite differences for every free parameter through the formal rows.
# (e) MIGRAD (analytic gradient) and the least-squares fitter end on the same objective; both report the soft penalty.
# (f) Refused: tie_basis formal with a hard isospin level in a Brune run.  A tied J-group whose Brune levels have no
#     formal parameters at B_c = -l_c at the start (a level far wider than the channel radius allows) keeps the Brune
#     comparison for the run, named in the log and isospin.out; the penalty mixes the two accordingly.
# (g) One level per group (level 2 removed) and a very wide soft_energy: the formal soft penalty equals the one
#     recomputed from the Brune amplitudes (the formal amplitudes of a lone level are its Brune ones).
# (h) The per-group choice is made at the run's start, which a parameter file sets (A=13 session, 2026-12-06): the
#     project of (a), whose <levels> rows have formal parameters, run from the parameter file of (f)'s wide run (the
#     same values) chooses as (f) does -- the log and isospin.out name the 4He group, and the penalty is (f)'s, not the
#     1e4 wall of a group compared formally without formal parameters.  The same through pyazr's parameter_file=
#     (skipped without the extension): the two projects give one objective.
#
#   ./tests/isospin_formal/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
M="$HERE/../isospin_levels/models"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/guard.sh"
command -v python3 >/dev/null 2>&1 || { echo "SKIP isospin_formal: python3 not found"; exit 0; }

WORK="$(mktemp -d "${TMPDIR:-/tmp}/isospin_formal.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] && echo "work: $WORK" || trap 'rm -rf "$WORK"' EXIT

nok=0; nbad=0
ok()  { echo "  ok   $1"; nok=$((nok + 1)); }
bad() { echo "  FAIL $1"; nbad=$((nbad + 1)); }
run() {  # NAME MODEL COMMAND FLAGS [ENV=VALUE...]
  local dir="$WORK/$1" model="$2" cmd="$3" flags="$4"; shift 4
  mkdir -p "$dir/output" "$dir/checks"
  cp "$model" "$dir/t.azr"
  for f in nt.dat ptn.dat ddp.dat ddn.dat; do [ -f "$WORK/$f" ] && cp "$WORK/$f" "$dir/"; done
  # shellcheck disable=SC2086
  (cd "$dir" && env "$@" $(guard_command 900) "$AZURE2_BIN" $cmd $flags t.azr < /dev/null > run.log 2>&1)
}
same_file() { [ -f "$2" ] && [ "$(tr -d '\r' < "$1")" = "$(tr -d '\r' < "$2")" ]; }
total() { awk -v k="$2:" '{ for (i = 1; i < NF; i++) if ($i == k) { print $(i + 1); exit } }' "$1" 2>/dev/null; }

# The project: both levels soft, tie_basis formal on the reference record.
soft2() { awk '{ print } /^ *T  *0$/ { print "    soft_energy    0.05 MeV"; print "    soft_amplitude 0.02" }' "$1"; }
formal() { awk '{ print } /^ *threshold  *p\+3He$/ { print "    tie_basis      formal" }' "$1"; }
soft2 "$M/iso_soft.azr" > "$WORK/soft2.azr"
formal "$WORK/soft2.azr" > "$WORK/formal.azr"
nsoft="$(grep -c "soft_amplitude" "$WORK/formal.azr")"
grep -q "tie_basis      formal" "$WORK/formal.azr" && [ "$nsoft" = 2 ] || { echo "FAIL could not build the project"; exit 1; }

# ---- (a) start-up and report ------------------------------------------------------------------------
run F "$WORK/formal.azr" extrapolate "--use-brune"
grep -q "tie_basis formal: the soft ties compare" "$WORK/F/run.log" && ok "start-up log names the formal comparison" || { bad "start-up log"; grep -i -m5 "error\|isospin" "$WORK/F/run.log"; }
iso="$WORK/F/output/isospin.out"
# penalty FILE [WORD]: the soft-tie penalty recomputed from the "<WORD> E" / "<WORD> gamma" values of an isospin.out
penalty() {
  python3 - "$1" "$2" "$3" "$4" <<'PYEOF'
import sys, re, math
path, word, sigE, sigG = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
# isospin.out prints the factors to 6 digits: +-0.707107 is the exact +-1/sqrt2
snap = lambda f: math.copysign(math.sqrt(0.5), f) if abs(abs(f) - math.sqrt(0.5)) < 1e-6 else f
thr, shift, levels, cur, mem = {}, {}, [], None, None
def after(t, key):
    for i in range(len(t) - 2):
        if t[i] == key[0] and (len(key) == 1 or t[i + 1] == key[1]):
            return float(t[i + len(key) + 1])
    raise KeyError(" ".join(key))
for raw in open(path):
    t = raw.split()
    if raw.startswith(("reference ", "shift     ")):
        nuc = t[1] + t[2]
        thr[nuc] = float(t[t.index("Ex") + 2])
        shift[nuc] = float(t[len(t) - 1 - t[::-1].index("shift") + 2]) if t[0] == "shift" else 0.0
    elif raw.startswith("level ID"):
        cur = {"members": []}; levels.append(cur)
    elif cur is not None and raw.startswith("  Z="):
        key = ("formal", "E") if word == "formal" else ("E",)
        mem = {"nuc": t[0] + t[1], "ref": "reference" in t, "E": after(t, key), "w": []}
        cur["members"].append(mem)
    elif cur is not None and raw.strip().startswith("pair"):
        key = ("formal", "gamma") if word == "formal" else ("gamma",)
        mem["w"].append({"factor": snap(float(t[t.index("factor") + 1])), "g": after(t, key),
                         "free": " free" in raw, "key": raw[raw.index("[") + 1:raw.index("]")]})
chi2 = 0.0
for L in levels:
    ref = [m for m in L["members"] if m["ref"]][0]
    for m in L["members"]:
        if m is not ref:
            target = ref["E"] + thr[m["nuc"]] - thr[ref["nuc"]] + shift[m["nuc"]] - shift[ref["nuc"]]
            chi2 += ((m["E"] - target) / sigE) ** 2
    owners = {}
    for m in L["members"]:
        for w in m["w"]:
            if w["free"]: owners[w["key"]] = w
    for m in L["members"]:
        for w in m["w"]:
            if w["free"]: continue
            target = 0.0 if w["factor"] == 0.0 else w["factor"] / owners[w["key"]]["factor"] * owners[w["key"]]["g"]
            chi2 += ((w["g"] - target) / sigG) ** 2
print("%.12e" % chi2)
PYEOF
}
if [ -s "$iso" ] && grep -q "formal E = " "$iso" && grep -q "formal gamma = " "$iso"; then
  ok "isospin.out gives the formal energies and amplitudes"
  p="$(grep -o 'soft-tie penalty = [^ ]*' "$iso" | awk '{ print $4 }')"
  q="$(penalty "$iso" formal 0.05 0.02)"
  if awk -v a="$p" -v b="$q" 'BEGIN { d = a - b; if (d < 0) d = -d; exit !(a > 0 && d <= 1e-8 * a) }'; then
    ok "soft-tie penalty from the formal values ($p, recomputed $q)"
  else
    bad "soft-tie penalty $p, recomputed from the formal values $q"
  fi
else
  bad "isospin.out without formal values"; tail -5 "$WORK/F/run.log"
fi

# ---- (b) the formal values are the formal basis's -------------------------------------------------
run N "$WORK/formal.azr" extrapolate "--no-brune"
grep -q "fits these formal parameters already" "$WORK/N/run.log" && ok "--no-brune: tie_basis formal noted as the run's basis" || bad "--no-brune: no note on tie_basis formal"
python3 - "$iso" "$WORK/N/output/isospin.out" <<'PYEOF'
import sys
def read(path, formal):
    out, lvl, mem = {}, None, None
    for raw in open(path):
        t = raw.split()
        if raw.startswith("level ID"): lvl = t[2]
        elif lvl and raw.startswith("  Z="):
            mem = (lvl, t[0] + t[1])
            i = [k for k in range(len(t) - 1) if t[k] == "E" and (not formal or t[k - 1] == "formal")][0]
            out[mem + ("E",)] = (float(t[i + 2]), "reference" in t or lvl == "2")
        elif lvl and raw.strip().startswith("pair") and " free" in raw:
            i = [k for k in range(len(t) - 1) if t[k] == "gamma" and (not formal or t[k - 1] == "formal")][0]
            out[mem + ("pair" + t[1],)] = (float(t[i + 2]), True)
    return out
F, N = read(sys.argv[1], True), read(sys.argv[2], False)
worst, n = 0.0, 0
for k, (v, use) in N.items():
    if not use or k not in F: continue
    worst = max(worst, abs(F[k][0] - v) / max(abs(v), 1.0)); n += 1
ok = n >= 5 and worst < 1e-9
print(("  ok   " if ok else "  FAIL ") + "formal values == the --no-brune run's (4Li member, T=0 level; %d values, max rel %.1e)" % (n, worst))
sys.exit(0 if ok else 1)
PYEOF
[ $? = 0 ] && nok=$((nok + 1)) || nbad=$((nbad + 1))

# ---- (c) the soft slots start on the file's values -------------------------------------------------
# In the fit basis the soft slots start on their targets (penalty 0); with formal ties the targets are formal values
# and the slots Brune ones, so they keep the file's values: a positive penalty, the follower amplitudes elsewhere.
run B "$WORK/soft2.azr" extrapolate "--use-brune"
pb="$(grep -o 'soft-tie penalty = [^ ]*' "$WORK/B/output/isospin.out" 2>/dev/null | awk '{ print $4 }')"
pf="$(grep -o 'soft-tie penalty = [^ ]*' "$iso" 2>/dev/null | awk '{ print $4 }')"
amp4H() { awk '/^level ID 1/ { on = 1 } on && /Z=1 A=4/ { m = 1 } m && $1 == "pair" { for (i = 1; i <= NF; i++) if ($i == "gamma") { print $(i + 2); exit } }' "$1" 2>/dev/null; }
gb="$(amp4H "$WORK/B/output/isospin.out")"; gf="$(amp4H "$iso")"
if [ -n "$pb" ] && [ -n "$pf" ] && [ -n "$gb" ] && [ -n "$gf" ] &&
   awk -v pb="$pb" -v pf="$pf" -v gb="$gb" -v gf="$gf" 'BEGIN { d = gb - gf; if (d < 0) d = -d; exit !(pb + 0 == 0 && pf > 0 && d > 1e-6) }'; then
  ok "soft slots: on their targets in the fit basis (penalty $pb), on the file's values with formal ties (penalty $pf; 4H amplitude $gf, not $gb)"
else
  bad "soft-slot start: fit basis penalty '$pb' amplitude '$gb', formal '$pf' amplitude '$gf'"
fi

# ---- (d) gradient check ---------------------------------------------------------------------------
# Pseudo-data from the mixed model in the Brune basis (tests/isospin_levels (d), (i)).
mk() { awk -v e0="$2" -v de="$3" 'NF >= 5 { e = e0 + (NR - 1) * de; printf "%.6f 0 %.12e %.12e\n", e, $4, 0.001 * $4 }' "$1" > "$WORK/$4"; }
run truth "$M/iso_mix.azr" extrapolate "--use-brune"
T="$WORK/truth/output"
if [ -s "$T/AZUREOut_aa=2_R=2.extrap" ] && [ -s "$T/AZUREOut_aa=5_R=4.extrap" ]; then
  mk "$T/AZUREOut_aa=2_R=2.extrap" 2.0 0.05 nt.dat; mk "$T/AZUREOut_aa=3_R=4.extrap" 1.2 0.05 ptn.dat
  mk "$T/AZUREOut_aa=5_R=3.extrap" 0.1 0.02 ddp.dat; mk "$T/AZUREOut_aa=5_R=4.extrap" 0.1 0.02 ddn.dat
  sed 's/^\( *shift  *\)-0.86 MeV/\1-0.8 MeV/; s/^\( *shift  *\)-0.64 MeV/\1-0.6 MeV/' "$WORK/formal.azr" > "$WORK/formal_off.azr"
  run gc "$WORK/formal_off.azr" fit "--use-brune --use-gradient" AZURE_GRAD_CHECK=exit AZURE_GRAD_CHECK_N=50
  line="$(grep -m1 "components with relative" "$WORK/gc/run.log")"
  if [ -n "$line" ] && grep -q "Jacobian path" <<< "$line" && ! grep -qE " [1-9][0-9]*/" <<< "$line"; then
    ok "gradient check through the formal rows: every component agrees on both paths (${line#*: })"
  else
    bad "gradient check: '$line'"; tail -5 "$WORK/gc/run.log"
  fi
  # ---- (e) MIGRAD and least squares ------------------------------------------------------------------
  run mig "$WORK/formal_off.azr" fit "--use-brune --use-gradient"
  run lm "$WORK/formal_off.azr" fit "--use-brune --use-lm"
  a="$(total "$WORK/mig/output/chiSquared.out" Total-Chi-Squared)"; b="$(total "$WORK/lm/output/chiSquared.out" Total-Chi-Squared)"
  pa="$(total "$WORK/mig/output/chiSquared.out" Total-Isospin-Chi-Squared)"; pb="$(total "$WORK/lm/output/chiSquared.out" Total-Isospin-Chi-Squared)"
  # The data chi2 ends near 0.01 (pseudo-data of the mixed model): an absolute tolerance there, a relative one on the
  # soft penalty, which carries the objective.
  if [ -n "$a" ] && [ -n "$b" ] && [ -n "$pa" ] && [ -n "$pb" ] &&
     awk -v a="$a" -v b="$b" -v pa="$pa" -v pb="$pb" 'BEGIN { d = a - b; e = pa - pb; if (d < 0) d = -d; if (e < 0) e = -e; exit !(d <= 1e-3 && e <= 1e-4 * pa) }'; then
    ok "MIGRAD and least squares end on the same objective ($a, $b; soft penalty $pa, $pb)"
  else
    bad "MIGRAD '$a' (penalty '$pa') vs least squares '$b' (penalty '$pb')"; tail -3 "$WORK/mig/run.log"; tail -3 "$WORK/lm/run.log"
  fi
  grep -q "soft-tie penalty" "$WORK/mig/output/isospin.out" 2>/dev/null && ok "the fit's isospin.out reports the soft penalty" || bad "the fit's isospin.out has no soft penalty"
else
  bad "truth model produced no extrapolations"; tail -5 "$WORK/truth/run.log"
fi

# ---- (f) refusals ---------------------------------------------------------------------------------
refused() {  # NAME MODEL PATTERN
  run "$1" "$2" extrapolate "--use-brune"
  if grep -q "$3" "$WORK/$1/run.log" && ! ls "$WORK/$1/output/"*.extrap >/dev/null 2>&1; then ok "refused: $1"
  else bad "not refused as expected: $1 (want '$3')"; grep -i -m3 "error" "$WORK/$1/run.log"; fi
}
formal "$M/iso_soft.azr" > "$WORK/hard.azr"
refused hard_level "$WORK/hard.azr" "needs soft ties"
# The T=0 level 2 of 4He given same-sign amplitudes of 20 MeV^1/2 (gammaIsRWA): far wider than its channels allow,
# so the 4He group has no formal parameters.  Per-group choice at the start (DeBoer 2026-12-05): the run goes on, the
# 4He group's soft ties compare Brune parameters, and the start-up log and isospin.out say so.
awk '/<levels>/ { on = 1 } /<\/levels>/ { on = 0 } on && NF > 20 && $9 == 2 { $12 = 20; print $0, 0, 1; next } { print }' "$WORK/formal.azr" > "$WORK/wide.azr"
run wide "$WORK/wide.azr" extrapolate "--use-brune"
if grep -q "tie_basis formal: J^pi = 2- in Z=2 A=4 has no formal parameters at B_c = -l_c at the start" "$WORK/wide/run.log" &&
   grep -q "compared in Brune parameters (no formal parameters at the start): J=2- in Z=2 A=4" "$WORK/wide/output/isospin.out" 2>/dev/null &&
   ls "$WORK/wide/output/"*.extrap > /dev/null 2>&1; then
  ok "a group without formal parameters at the start keeps the Brune comparison (named in the log and isospin.out; the run goes on)"
else
  bad "group without formal parameters: not reported or the run stopped"; grep -i -m3 "error\|formal" "$WORK/wide/run.log"
fi
# Its penalty: the 4Li-4H terms formal, every term that reads the 4He group in Brune parameters.
# (the script goes to a file first: bash 3.2, macOS's, scans a here-document inside "$( )" as shell text, and an
# apostrophe in it is an unclosed quote)
cat > "$WORK/mixed_penalty.py" <<'PYEOF'
import sys, math
thr, shift, lv, cur, mem = {}, {}, [], None, None
for raw in open(sys.argv[1]):
    t = raw.split()
    if raw.startswith(("reference ", "shift     ")):
        n = t[1] + t[2]; thr[n] = float(t[t.index("Ex") + 2])
        shift[n] = float(t[len(t) - 1 - t[::-1].index("shift") + 2]) if t[0] == "shift" else 0.0
    elif raw.startswith("level ID"): cur = []; lv.append(cur)
    elif cur is not None and raw.startswith("  Z="):
        i = t.index("observed"); f = ([k for k in range(len(t) - 1) if t[k] == "formal" and t[k + 1] == "E"] or [None])[0]
        mem = {"nuc": t[0] + t[1], "ref": "reference" in t, "E": float(t[i + 3]), "F": float(t[f + 3]) if f else None, "w": []}
        cur.append(mem)
    elif cur is not None and raw.strip().startswith("pair"):
        g = t.index("gamma"); fg = [k for k in range(1, len(t)) if t[k] == "gamma" and t[k - 1] == "formal"]
        fa = float(t[t.index("factor") + 1]); fa = math.copysign(math.sqrt(0.5), fa) if abs(abs(fa) - math.sqrt(0.5)) < 1e-6 else fa
        mem["w"].append({"factor": fa, "g": float(t[g + 2]),
                         "F": float(t[fg[0] + 2]) if fg else None, "free": " free" in raw, "key": raw[raw.index("[") + 1:raw.index("]")]})
brune = {"Z=2A=4"}
chi2 = 0.0
for L in lv:
    ref = [m for m in L if m["ref"]][0]
    for m in L:
        if m is ref: continue
        f = m["nuc"] not in brune and ref["nuc"] not in brune
        x, r = (m["F"], ref["F"]) if f else (m["E"], ref["E"])
        chi2 += ((x - (r + thr[m["nuc"]] - thr[ref["nuc"]] + shift[m["nuc"]] - shift[ref["nuc"]])) / 0.05) ** 2
    own = {}
    for m in L:
        for w in m["w"]:
            if w["free"]: own[w["key"]] = (m, w)
    for m in L:
        for w in m["w"]:
            if w["free"]: continue
            if w["factor"] == 0:  # forbidden: target 0, the member's own group decides the comparison
                chi2 += ((w["F"] if m["nuc"] not in brune else w["g"]) / 0.02) ** 2
                continue
            om, o = own[w["key"]]
            f = m["nuc"] not in brune and om["nuc"] not in brune
            x, y = (w["F"], o["F"]) if f else (w["g"], o["g"])
            chi2 += ((x - w["factor"] / o["factor"] * y) / 0.02) ** 2
print("%.12e" % chi2)
PYEOF
q="$(python3 "$WORK/mixed_penalty.py" "$WORK/wide/output/isospin.out")"
p="$(grep -o 'soft-tie penalty = [^ ]*' "$WORK/wide/output/isospin.out" 2>/dev/null | awk '{ print $4 }')"
if [ -n "$p" ] && [ -n "$q" ] && awk -v a="$p" -v b="$q" 'BEGIN { d = a - b; if (d < 0) d = -d; exit !(a > 0 && d <= 1e-8 * a) }'; then
  ok "its soft penalty: 4Li-4H terms formal, the 4He group's terms Brune ($p, recomputed $q)"
else
  bad "mixed soft penalty $p, recomputed $q"
fi

# ---- (g) one level per group ----------------------------------------------------------------------
# Level 2 removed (its <levels> lines and its record), soft_energy 1e6 MeV: each tied group holds one level, whose
# formal amplitudes are its Brune ones, so the two bases give the same soft penalty (the energy terms vanish).
one() {
  sed 's/^\( *soft_energy  *\)0.05 MeV/\11e6 MeV/' "$1" |
    awk '/<levels>/ { on = 1 } /<\/levels>/ { on = 0 } on && NF > 20 && $9 == 2 { next }
         /^isospin_level level_2/ { skip = 1 } skip && /^ *$/ { skip = 0; next } skip && /^<\/isospin>/ { skip = 0 } !skip'
}
one "$WORK/formal.azr" > "$WORK/one_formal.azr"
run oneF "$WORK/one_formal.azr" extrapolate "--use-brune"
o="$WORK/oneF/output/isospin.out"
a="$(grep -o 'soft-tie penalty = [^ ]*' "$o" 2>/dev/null | awk '{ print $4 }')"
b="$(penalty "$o" brune 1e6 0.02 2>/dev/null)"
if [ -n "$a" ] && [ -n "$b" ] && awk -v a="$a" -v b="$b" 'BEGIN { d = a - b; if (d < 0) d = -d; exit !(a > 0 && d <= 1e-8 * a) }'; then
  ok "one level per group: the formal soft penalty equals the one from the Brune amplitudes ($a, $b)"
else
  bad "one level per group: formal penalty '$a', from the Brune amplitudes '$b'"; grep -i -m3 error "$WORK/oneF/run.log"
fi

# ---- (h) the choice at the run's start: a parameter file --------------------------------------------
cp "$WORK/wide/output/param.par" "$WORK/wide.par"
run fromPar "$WORK/formal.azr" extrapolate "--use-brune --parameter-file=../wide.par"
o="$WORK/fromPar/output/isospin.out"
p="$(grep -o 'soft-tie penalty = [^ ]*' "$WORK/wide/output/isospin.out" 2>/dev/null | awk '{ print $4 }')"
a="$(grep -o 'soft-tie penalty = [^ ]*' "$o" 2>/dev/null | awk '{ print $4 }')"
if grep -q "tie_basis formal: J^pi = 2- in Z=2 A=4 has no formal parameters at B_c = -l_c at the start" "$WORK/fromPar/run.log" &&
   grep -q "compared in Brune parameters (no formal parameters at the start): J=2- in Z=2 A=4" "$o" 2>/dev/null &&
   [ -n "$a" ] && awk -v a="$a" -v b="$p" 'BEGIN { d = a - b; if (d < 0) d = -d; exit !(a > 0 && d <= 1e-8 * a) }'; then
  ok "a parameter file sets the start: the formal project from (f)'s values chooses as (f) (penalty $a = $p)"
else
  bad "parameter-file start: penalty '$a' against (f)'s '$p', or the 4He group not reported"; grep -i -m3 "error\|formal" "$WORK/fromPar/run.log"
fi
ROOT="$(cd "$HERE/../.." && pwd)"
if (cd /tmp && PYTHONPATH="$ROOT" python3 -c "import pyazr._azure2" > /dev/null 2>&1); then
  mkdir -p "$WORK/py/output" "$WORK/py/checks"
  cp "$WORK/formal.azr" "$WORK/wide.azr" "$WORK/wide.par" "$WORK/py/"
  for f in nt.dat ptn.dat ddp.dat ddn.dat; do [ -f "$WORK/$f" ] && cp "$WORK/$f" "$WORK/py/"; done
  out="$(cd "$WORK/py" && PYTHONPATH="$ROOT" python3 - <<'PYEOF' 2>&1
from pyazr import Session
f = {}
for name in ("formal", "wide"):
    with Session(name + ".azr", cwd=".", use_brune=True, parameter_file="wide.par") as s:
        f[name] = float(s.objective()(s.parameters.x0))
print("OBJ", f["formal"], f["wide"])
PYEOF
)"
  read -r fa fb <<< "$(echo "$out" | awk '/^OBJ/ { print $2, $3 }')"
  if [ -n "${fa:-}" ] && awk -v a="$fa" -v b="$fb" 'BEGIN { d = a - b; if (d < 0) d = -d; exit !(b > 0 && d <= 1e-8 * b) }'; then
    ok "pyazr parameter_file= sets the start too: one objective from both projects ($fa, $fb)"
  else
    bad "pyazr parameter_file= start: objectives '${fa:-}' and '${fb:-}': $(echo "$out" | tail -3)"
  fi
else
  echo "  skip  (h) pyazr extension not importable"
fi

echo
echo "isospin_formal: $nok passed, $nbad failed"
[ "$nbad" = 0 ]
