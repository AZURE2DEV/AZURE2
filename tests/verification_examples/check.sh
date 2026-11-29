#!/usr/bin/env bash
#
# The verification examples (examples/verify_*): each project's data are an independent calculation (mpmath R-matrix,
# m-scheme spin amplitudes, a golden-rule capture, the THM HOES formula, brute-force folds, the narrow-resonance rate),
# made by the example's truth.py or, for external capture, by tests/ec_m1_exact/truth.py.  The engine must reproduce
# them point by point: max |model - data| / error over every point of the run, against a limit per example (the data
# errors are 1e-3 of the value, or 1 % / 0.01 absolute for the spin examples, so a pull of 1e-4 is 1e-7 relative):
#
#   (a) verify_alpha12c_brune   two-level, two-channel Brune R-matrix with Coulomb: sigma(a0->a1), the inverse reaction
#                               (detailed balance), elastic dsigma/dOmega at 60, 90, 150 deg           pull <= 1e-4
#   (b) verify_pp_identical     p + p with resonances (identical fermions, 3P2-3F2 mixing): dsigma/dOmega, A_y
#                                                                                                       pull <= 1e-4
#   (c) verify_p3he_spin        p + 3He, channel spins 0 and 1, l- and s-mixing, hard-sphere waves to l = 3:
#                               dsigma/dOmega, A_y                                                     pull <= 1e-4
#   (d) verify_ec_e1_p16o       E1 external capture into 17F(0.495) against the golden rule             pull <= 0.02
#       and the same with --no-ec-table and --ec-table-nodes=10 (the direct and the coarse-table routes)  pull <= 0.02
#   (e) the final state's ANC halved: every capture cross section divides by 4                     (1e-9 relative)
#   (f) a narrow 1/2- resonance (Gamma_p 100 eV, Gamma_gamma 0.1 eV) on top of the external capture: its integral over
#       +-5 keV, less the external capture alone, equals the Breit-Wigner strength 2 pi^2/k^2 g Gamma_p Gamma_g/Gamma
#       (truncated at +-5 keV) for ANC 84, ANC 42 and Gamma_gamma = -0.1 eV: the input Gamma_gamma is the observed
#       width with external capture included                                                          (2e-3 relative)
#   (g) verify_thm_hoes         THM HOES of two interfering 1/2+ levels (profiled norm: the shape)         pull <= 1e-3
#   (h) verify_fold_beam_target a Gaussian beam, a target layer and both over a 100 eV resonance, against brute-force
#                               quadrature, with --fold-depth-steps 0, 8 (default) and 200            pull <= 0.2
#   (i) verify_rate_narrow      the reaction rate at T9 = 2, 3, 5 against the narrow-resonance formula
#                               N_A (2 pi hbar^2/(mu kT))^{3/2} (omega gamma/hbar) exp(-E_R/kT)        (5e-4 relative)
# R-matrix by example (examples/rmatrix_*), each against its truth.py:
#   (j) rmatrix_single_level    one level = the Breit-Wigner with Gamma(E) and Delta(E)               pull <= 1e-4
#   (k) rmatrix_interference_sign  two levels, the other relative sign                                pull <= 1e-4
#   (l) rmatrix_coulomb_hard_sphere  hard-sphere + Coulomb partial-wave sum, no level                 pull <= 1e-4
#   (m) rmatrix_thick_target_step  thick-target yield across a narrow resonance (one-level integral)  pull <= 0.2
#   (o) rmatrix_formal_vs_brune  formal parameters (use_brune=0, transform=0) against the observed-parameter truth
#                                                                                                       pull <= 0.05
#   (p) rmatrix_gamow_window    S = E sigma exp(2 pi eta) of the golden-rule capture                   pull <= 0.02
#   (q) rmatrix_scattering_length  the 1S0 phase of a level built for a = -18.17 fm, r0 = 2.80 fm (Tumino et al. 2023)
#                               pull <= 1e-3, and scatteringLengths.out gives a0 = -18.17 fm (5e-4 fm)
#   (t) rmatrix_wigner_limit    --validate names W_WIDTHS_OUT_OF_REACH for the 1- level only; theta^2 = gamma^2/gamma_W^2
#                               (amplitudes of parameters.out, gamma_W^2 = 3 hbar^2/(2 mu a^2) here) above 1 only there
# A classic direct case:
#   (r) classic_12c_pg_azuma2010  12C(p,g)13N with the parameters of Table I of Azuma et al., Phys. Rev. C 81, 045805
#                               (2010): S(25 keV) within the paper's 1.61 +- 0.29 keV b, and the formal amplitudes AZURE2
#                               derives from the physical widths (--no-brune, param.par) within Table I's errors
#   (s) the ground state entered by its ANC and by the amplitude 1.8397427155 MeV^1/2 of the closed form gamma^2 =
#       X/(1 - X dS/dE) (truth.py, mpmath Whittaker): the same S factor (1e-7 relative)
# Published THM level schemes:
#   (n) thm_f19pa0_indelicato2017  Gamma_a0 of Table 2 of Indelicato et al., ApJ 845, 19 (2017) from its gamma_a0 at
#                               a = 5.76 fm, within the table's rounding (half a unit of its last digit + 2 %): the
#                               project table2.azr (Table 2 as published; the example's main project holds the fit)
#
# Each limit was seen to fail with an engine change in a scratch build (commit message).
#
#   ./tests/verification_examples/check.sh path/to/AZURE2

set -uo pipefail
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EX="$(cd "$HERE/../../examples" && pwd)"
AZURE2_BIN="${1:?usage: check.sh path/to/AZURE2}"
AZURE2_BIN="$(cd "$(dirname "$AZURE2_BIN")" && pwd)/$(basename "$AZURE2_BIN")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
. "$HERE/../lib/edit_guard.sh"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/verification_examples.XXXXXX")"
[ -n "${KEEP_WORK:-}" ] || trap 'rm -rf "$WORK"' EXIT
failures=0
ok() { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; failures=$((failures + 1)); }

# fresh NAME EXAMPLE: a copy of examples/EXAMPLE in $WORK/NAME without outputs
fresh() {
  rm -rf "$WORK/$1"
  mkdir -p "$WORK/$1/output" "$WORK/$1/checks"
  cp "$EX/$2"/*.azr "$WORK/$1/"
  [ -d "$EX/$2/data" ] && cp -r "$EX/$2/data" "$WORK/$1/"
  [ -f "$EX/$2/temperatures.dat" ] && cp "$EX/$2/temperatures.dat" "$WORK/$1/"
  return 0
}

# run NAME PROJECT COMMAND [FLAGS...]
run() {
  local dir="$WORK/$1" project="$2" cmd="$3"
  shift 3
  (cd "$dir" && "$AZURE2_BIN" "$cmd" --no-gui "$@" "$project" < /dev/null > run.log 2>&1)
}

# pulls NAME LABEL LIMIT NPOINTS: max |model - data| / error of every data point (columns 4, 6, 7 of AZUREOut_*.out)
pulls() {
  local dir="$WORK/$1" label="$2" lim="$3" npts="$4" res
  if [ ! -s "$dir/output/chiSquared.out" ]; then bad "$label: no chiSquared.out ($(tail -n 2 "$dir/run.log" | tr '\n' ' '))"; return; fi
  res=$(cat "$dir"/output/AZUREOut_*.out | awk -v lim="$lim" -v want="$npts" '
    NF >= 7 { if (!($7 > 0)) { bad = 1; next }; n++; p = ($4 - $6) / $7; if (p < 0) p = -p; if (p > m) m = p }
    END { if (bad || n != want) { print "points " n " of " want; exit }; printf "%.2e%s", m, (m <= lim ? "" : " > " lim) }')
  case "$res" in
    *">"*|points*) bad "$label: max pull $res" ;;
    *) ok "$label: max pull $res (limit $lim, $npts points)" ;;
  esac
}

echo "verification_examples: $AZURE2_BIN"

fresh a verify_alpha12c_brune; run a verify_alpha12c_brune.azr calculate
pulls a "(a) alpha+12C Brune R-matrix, detailed balance, Coulomb interference" 1e-4 105
fresh b verify_pp_identical; run b verify_pp_identical.azr calculate
pulls b "(b) p+p identical fermions: dsigma/dOmega and A_y" 1e-4 70
fresh c verify_p3he_spin; run c verify_p3he_spin.azr calculate
pulls c "(c) p+3He channel spins 0, 1: dsigma/dOmega and A_y" 1e-4 30

fresh d verify_ec_e1_p16o; run d verify_ec_e1_p16o.azr calculate
pulls d "(d) E1 external capture, energy tables (default)" 0.02 7
fresh d2 verify_ec_e1_p16o; run d2 verify_ec_e1_p16o.azr calculate --no-ec-table
pulls d2 "(d) E1 external capture, --no-ec-table (direct integrals)" 0.02 7
fresh d3 verify_ec_e1_p16o; run d3 verify_ec_e1_p16o.azr calculate --ec-table-nodes=10
pulls d3 "(d) E1 external capture, --ec-table-nodes=10" 0.02 7

# (e) the ANC of the final state (first <levels> line, 84 fm^-1/2) halved
fresh e verify_ec_e1_p16o
if edited "$WORK/e/verify_ec_e1_p16o.azr" "$WORK/e/half.azr" \
    sed 's/^0.5 1 0.4953 1 1 1 1 0 1 1 1 84 /0.5 1 0.4953 1 1 1 1 0 1 1 1 42 /'; then
  run e half.azr calculate
  res=$(paste "$WORK/d/output/AZUREOut_aa=1_R=3.out" "$WORK/e/output/AZUREOut_aa=1_R=3.out" | awk '
    NF >= 18 { n++; r = $4 / $(4 + NF / 2) / 4 - 1; if (r < 0) r = -r; if (r > m) m = r }
    END { if (n != 7) { print "points " n; exit }; printf "%.2e%s", m, (m <= 1e-9 ? "" : " > 1e-9") }')
  case "$res" in *">"*|points*) bad "(e) sigma(ANC 84) / sigma(ANC 42) = 4: $res" ;; *) ok "(e) sigma(ANC 84) / sigma(ANC 42) = 4 to $res" ;; esac
else
  bad "(e) the ANC edit"
fi

# (f) a narrow resonance on the external capture: VARIANT ANC E_x GAMMA_P GAMMA_G, a fine extrapolation of +-5 keV
narrow() {
  local name="$1" anc="$2" ex="$3" gp="$4" gg="$5"
  fresh "$name" verify_ec_e1_p16o
  edited "$WORK/$name/verify_ec_e1_p16o.azr" "$WORK/$name/n.azr" awk -v anc="$anc" -v ex="$ex" -v gp="$gp" -v gg="$gg" '
    /^0.5 1 0.4953 1 1 1 1 0 1 1 1 84 / { $12 = anc }
    /^0.5 -1 30 1 1 1 1 2 2 1 1 1e-06 / { $3 = ex; $12 = gp }
    /^0.5 -1 30 1 1 3 1 2 2 1 1 0 / { $3 = ex; $12 = gg }
    /^extrapolation curve/ { skip = 1; print "extrapolation fine\n    reaction       16O(p,g)17F[0.4953]\n    quantity       sigma\n    unit           b\n    energies       range 0.995 1.005 MeV cm step 0.0000025"; next }
    skip && /^<\/extrapolations>/ { skip = 0 }
    !skip { print }' || { bad "(f) the edit of $name"; return 1; }
  run "$name" n.azr extrapolate
}
strength() {  # strength RES BG LABEL: the integral of sigma(RES) - sigma(BG) over the grid against Breit-Wigner
  local res
  res=$(paste "$WORK/$1/output/AZUREOut_aa=1_R=3.extrap" "$WORK/$2/output/AZUREOut_aa=1_R=3.extrap" | awk '
    NF >= 8 { e = $1; d = $4 - $(4 + NF / 2); if (n++) I += 0.5 * (d + dp) * (e - ep); ep = e; dp = d }
    END {
      if (n != 4001) { print "points " n; exit }
      pi = 3.14159265358979; hbarc = 197.3269804; mu = 1.007276 * 15.99053 / (1.007276 + 15.99053) * 931.49410242
      G = 100e-6; Gg = 0.1e-6; X = 0.005; k2 = 2 * mu * 1.0 / hbarc^2
      bw = 2 * pi^2 / k2 * Gg * (2 / pi) * atan2(2 * X, G) / 100
      r = I / bw - 1; a = r < 0 ? -r : r; printf "%.2e%s", r, (a <= 2e-3 ? "" : " > 2e-3") }')
  case "$res" in *">"*|points*) bad "(f) $3: integral / Breit-Wigner - 1 = $res" ;; *) ok "(f) $3: integral / Breit-Wigner - 1 = $res" ;; esac
}
narrow f84 84 1.599607 100 0.1 && narrow b84 84 30 1e-06 0 && strength f84 b84 "ANC 84"
narrow f42 42 1.599607 100 0.1 && narrow b42 42 30 1e-06 0 && strength f42 b42 "ANC 42"
narrow fneg 84 1.599607 100 -0.1 && strength fneg b84 "ANC 84, Gamma_gamma < 0"

fresh g verify_thm_hoes; run g verify_thm_hoes.azr calculate
pulls g "(g) THM HOES, two interfering levels" 1e-3 41

for K in 0 8 200; do
  fresh "h$K" verify_fold_beam_target; run "h$K" verify_fold_beam_target.azr calculate --fold-depth-steps=$K
  pulls "h$K" "(h) beam, layer, beam x layer over a 100 eV resonance, --fold-depth-steps=$K" 0.2 93
done

fresh i verify_rate_narrow
run i verify_rate_narrow.azr rate --rate-entrance=1 --rate-exit=3 --temperature-file=temperatures.dat
res=$(awk 'NR > 1 && NF >= 2 {
    n++; NA = 6.02214076e23; hbarc = 197.3269804; c = 2.99792458e23; k = 8.617333262e-11
    mu = 1.007276 * 15.99053 / (1.007276 + 15.99053) * 931.49410242; kT = k * $1 * 1e9
    t = NA * (2 * 3.14159265358979 * hbarc^2 / (mu * kT))^1.5 * 0.1e-6 * exp(-1.0 / kT) / (hbarc / c) * 1e-39
    r = $2 / t - 1; if (r < 0) r = -r; if (r > m) m = r }
  END { if (n != 3) { print "points " n; exit }; printf "%.2e%s", m, (m <= 5e-4 ? "" : " > 5e-4") }' "$WORK/i/output/reactionrates.out" 2>/dev/null)
case "$res" in *">"*|points*|"") bad "(i) narrow-resonance rate: $res" ;; *) ok "(i) narrow-resonance rate at T9 = 2, 3, 5 to $res" ;; esac

fresh j rmatrix_single_level; run j rmatrix_single_level.azr calculate
pulls j "(j) one level against the Breit-Wigner with Gamma(E), Delta(E)" 1e-4 41
fresh k rmatrix_interference_sign; run k rmatrix_interference_sign.azr calculate
pulls k "(k) two interfering levels, the other relative sign" 1e-4 41
fresh l rmatrix_coulomb_hard_sphere; run l rmatrix_coulomb_hard_sphere.azr calculate
pulls l "(l) hard-sphere + Coulomb scattering, no level" 1e-4 93
fresh m rmatrix_thick_target_step; run m rmatrix_thick_target_step.azr calculate
pulls m "(m) thick-target yield across a narrow resonance" 0.2 13

fresh o rmatrix_formal_vs_brune; run o rmatrix_formal_vs_brune.azr calculate
pulls o "(o) formal parameters reproduce the observed-parameter cross section" 0.05 41
fresh p rmatrix_gamow_window; run p rmatrix_gamow_window.azr calculate
pulls p "(p) the S factor of the golden-rule capture" 0.02 7

fresh q rmatrix_scattering_length; run q rmatrix_scattering_length.azr calculate
pulls q "(q) the 1S0 phase shift of a level built for a and r0" 1e-3 40
a0=$(awk '$1 == 1 && $2 == "n+n" { print $5 }' "$WORK/q/output/scatteringLengths.out" 2>/dev/null)
if awk -v a="$a0" 'BEGIN { exit !(a ~ /^ *[-+]?[0-9.]/ && (a + 18.17) ^ 2 <= 2.5e-7) }'; then ok "(q) a0 = $a0 fm (target -18.17 fm)"
else bad "(q) a0 = '$a0' fm, target -18.17 fm"; fi

fresh r classic_12c_pg_azuma2010; run r classic_12c_pg_azuma2010.azr extrapolate
res=$(awk 'NF >= 5 && $1 > 0.0249 && $1 < 0.0251 { s = $5 * 1000; n++ } END { if (n != 1) { print "points " n; exit }
  d = s - 1.61; if (d < 0) d = -d; printf "%.4f%s", s, (d <= 0.29 ? "" : " > paper 1.61 +- 0.29") }' "$WORK/r/output/AZUREOut_aa=1_R=2.extrap" 2>&1)
case "$res" in *">"*|points*|"") bad "(r) S(25 keV) = $res keV b" ;; *) ok "(r) S(25 keV) = $res keV b (Azuma et al. 2010: 1.61 +- 0.29)" ;; esac
run r classic_12c_pg_azuma2010.azr calculate --no-brune
res=$(awk 'BEGIN { split("width_1_1 1.84 0.24 width_2_1 2.83 0.12 width_3_1 0.570 0.008 width_4_1 2.38 0.08", t, " ")
                   for (i = 1; i <= 12; i += 3) { p[t[i]] = t[i + 1]; e[t[i]] = t[i + 2] } }
  ($1 in p) { n++; d = $2 - p[$1]; if (d < 0) d = -d; if (d > e[$1]) { print $1 " " $2 " against " p[$1] " +- " e[$1]; exit } }
  END { if (n != 4) print "amplitudes " n }' "$WORK/r/output/param.par" 2>&1)
if [ -z "$res" ]; then ok "(r) formal amplitudes within Table I's errors (1.84, 2.83, 0.570, 2.38 MeV^1/2)"; else bad "(r) $res"; fi
fresh s classic_12c_pg_azuma2010; run s anc_as_amplitude.azr extrapolate
res=$(paste "$WORK/r/output/AZUREOut_aa=1_R=2.extrap" "$WORK/s/output/AZUREOut_aa=1_R=2.extrap" 2>/dev/null | awk '
  NF >= 10 { n++; r = $5 / $(5 + NF / 2) - 1; if (r < 0) r = -r; if (r > m) m = r }
  END { if (n < 100) { print "points " n; exit }; printf "%.2e%s", m, (m <= 1e-7 ? "" : " > 1e-7") }')
case "$res" in *">"*|points*|"") bad "(s) ANC against its closed-form amplitude: $res" ;; *) ok "(s) ANC against its closed-form amplitude: S equal to $res" ;; esac

fresh t rmatrix_wigner_limit
v=$(cd "$WORK/t" && "$AZURE2_BIN" --validate rmatrix_wigner_limit.azr 2>&1)
nw=$(grep -c "W_WIDTHS_OUT_OF_REACH" <<< "$v")
if [ "$nw" = 1 ] && grep -q "the 1- level at E_x = 16 MeV" <<< "$v"; then ok "(t) --validate: W_WIDTHS_OUT_OF_REACH for the 1- level at 16 MeV only"
else bad "(t) --validate gave $nw W_WIDTHS_OUT_OF_REACH: $(grep W_WIDTHS <<< "$v" | head -c 200)"; fi
run t rmatrix_wigner_limit.azr extrapolate
res=$(awk 'BEGIN { mu = 4.00260325413 * 12 / 16.00260325413 * 931.49410242; gw = 3 * 197.3269804 ^ 2 / (2 * mu * 25) }
  /E_level/ { e = $6 } /R =/ { for (i = 1; i <= NF; i++) if ($i == "g_int") g = $(i + 2); t = g * g / gw; n++
    if ((t > 1) != (e == "16.0000" && $3 == 2)) { print "level " e " channel " $3 " theta^2 " t; exit }
    if (t > 1) big = t }
  END { if (n != 6) print "channels " n; else if (!(big > 1)) print "no theta^2 above 1" }' "$WORK/t/output/parameters.out" 2>&1)
if [ -z "$res" ]; then ok "(t) theta^2 above the Wigner limit only for the out-of-reach channel"; else bad "(t) $res"; fi

fresh n thm_f19pa0_indelicato2017; run n table2.azr calculate
res=$(awk 'BEGIN { split("12.9570 38 0.5  13.0480 10 0.5  13.0950 164 0.5  13.2260 54 0.5  13.5290 70 5  13.5860 14 0.5  13.6420 19 0.5", t, " ");
                   for (i = 1; i <= 21; i += 3) { p[t[i]] = t[i + 1]; h[t[i]] = t[i + 2] } }
  /E_level/ { e = $6 } /R =  2/ { for (i = 1; i <= NF; i++) if ($i == "G") { v = $(i + 2); u = $(i + 3) }
    if (u == "MeV") v *= 1000; if (u == "eV") v /= 1000
    if (!(e in p)) { print "level " e; exit } n++; d = v - p[e]; if (d < 0) d = -d
    if (d > h[e] + 0.02 * p[e]) { print "E_x " e ": " v " keV against " p[e] " keV"; exit } }
  END { if (n != 7) print "levels " n }' "$WORK/n/output/parameters.out" 2>&1)
if [ -z "$res" ] && [ -s "$WORK/n/output/parameters.out" ]; then ok "(n) Indelicato 2017 Table 2: the seven Gamma_a0 from gamma_a0 at a = 5.76 fm"
else bad "(n) Indelicato 2017 Table 2: $res"; fi

echo
if [ "$failures" -eq 0 ]; then echo "verification_examples: all checks passed"; else echo "verification_examples: $failures FAILED"; fi
[ "$failures" -eq 0 ]
