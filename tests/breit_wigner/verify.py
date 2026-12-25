#!/usr/bin/env python3
"""Independent truth for tests/breit_wigner: ENDF's single-level (LRF=1) and multilevel (LRF=2) Breit-Wigner cross
sections written out from ENDF-102 (2023 edition) Appendix D, pp. 345-350, in the file's own variables (lab energy
in eV, widths in eV at |E_r|), for the resonance table RES below; make_models.py turns the same table into formal
amplitudes for AZURE2.  Nothing here reads the model's amplitudes.

    k = sqrt(2 mu E_cm) / hbar c,  E_cm = E AWRI / (AWRI + 1)                             (D.10)
    rho = k a (P, S),  b rho = k AP (phi): NAPS=0 with a of eq. D.14 and AP                (p. 349)
    S_l, P_l, phi_l for l = 0, 1                                                           (D.11)-(D.13)
    Gamma_n(E) = P(E) GN / P(|E_r|)                                                        (D.7)
    Gamma_x(E) = P(E_cm + QX) GX / P(|E_r,cm + QX|), 0 below the threshold (p. 349: "Pl(E < 0) is zero" in an exit
                 channel; the inelastic channel's penetrability at E + QX, QX "added to the incident particle's
                 center-of-mass energy", p. 67)
    Gamma(E) = Gamma_n(E) + GG + GF + Gamma_x(E)                                           (p. 347)
    E'_r = E_r + [S(|E_r|) - S(E)] GN / (2 P(|E_r|))  (use_shift=1; E'_r = E_r with use_shift=0)          (D.9)
    SLBW elastic: (2l+1) (4 pi/k^2) sin^2 phi + (pi/k^2) sum_J g_J sum_r [GN^2 - 2 GN G sin^2 phi
                  + 2 (E - E'_r) GN sin 2phi] / [(E - E'_r)^2 + G^2/4]                                       (D.2)
    MLBW elastic: SLBW + (pi/k^2) sum_J g_J sum_r sum_r'<r 2 Gn_r Gn_r' [(E - E'_r)(E - E'_r') + G_r G_r'/4]
                  / (D_r D_r')                                                                                (D.15)
    capture, fission, competitive: (pi/k^2) sum_J g_J sum_r Gamma_n Gamma_y / D_r  (y = gamma, f, x)  (D.3)-(D.6)
    total = elastic + capture + fission + competitive

The MLBW elastic is the double-sum form (D.15), not the amplitude form (D.20)-(D.21) the engine evaluates.  ENDF gives
the competitive cross section in File 3 (D.1.1.4); here it is the single-level term of the competitive width, which
is what the engine computes for the inelastic pair.  g_J = (2J+1) / (2 (2I+1)); I = 0 here, so every J of an l is one
channel.

usage: verify.py <AZUREOut .extrap> el|cap|fis|inel|tot mlbw|slbw shift1|shift0 <rel tol> [--block N] [--mutate M]
  --block N: the N-th block of the file (0: the first extrapolation of its pairs; the total is the second of R=1)
  --mutate: a wrong truth the engine must fail: noshift (E'_r = E_r with use_shift=1), slbw (the other form),
            gx (no competitive width in Gamma), phase (phi at a instead of AP)"""
import math
import sys

UCONV, HBARC = 931.49410242, 197.3269804
MN, M_TARGET, M_COMPOUND = 1.00866491595, 55.934936, 56.935392   # u (AME2020 atomic masses of 56Fe and 57Fe)
AWRI = M_TARGET / MN
A_PEN = 10.0 * (0.123 * (AWRI * MN) ** (1.0 / 3.0) + 0.08)   # fm, eq. D.14 with the target mass in u
AP = 6.2                                                      # fm, the scattering radius (phase)
EX_INEL = 0.014                                               # MeV: the residual's level, QX = -14 keV (c.m.)
SPI = 0.0
# (l, J, E_r lab eV, GN, GG, GF, GX) at |E_r|, eV: two (l, J) groups with levels in l = 1, a bound level in l = 0,
# a fission width, competitive widths above the inelastic threshold (E_lab 14.25 keV)
RES = [(0, 0.5, -2000.0, 40.0, 1.2, 0.0, 0.0),
       (0, 0.5, 1150.0, 25.0, 0.6, 0.8, 0.0),
       (0, 0.5, 27000.0, 900.0, 1.5, 0.0, 200.0),
       (1, 0.5, 3500.0, 0.9, 0.5, 0.0, 0.0),
       (1, 0.5, 22000.0, 60.0, 0.8, 0.0, 25.0),
       (1, 1.5, 8000.0, 4.0, 0.7, 0.0, 0.0),
       (1, 1.5, 9500.0, 6.0, 0.7, 0.0, 0.0)]
ENERGIES = [1.0, 10.0, 100.0, 500.0, 1000.0, 1120.0, 1140.0, 1150.0, 1160.0, 1180.0, 1300.0, 2000.0, 3000.0, 3490.0,
            3500.0, 3510.0, 5000.0, 7990.0, 8000.0, 8010.0, 8700.0, 9490.0, 9500.0, 9510.0, 12000.0, 14000.0,
            14300.0, 15000.0, 18000.0, 21900.0, 22000.0, 22100.0, 25000.0, 26500.0, 27000.0, 27500.0, 32000.0,
            40000.0]


def f_cm():
    return M_TARGET / (MN + M_TARGET)


def k_fm(e_cm_ev):
    mu = MN * M_TARGET / (MN + M_TARGET) * UCONV
    return math.sqrt(2.0 * mu * abs(e_cm_ev) * 1e-6) / HBARC


def pen(l, rho):
    return rho if l == 0 else rho ** 3 / (1.0 + rho * rho)


def shift(l, rho):
    return 0.0 if l == 0 else -1.0 / (1.0 + rho * rho)


def phi(l, rho):
    return rho if l == 0 else rho - math.atan(rho)


def gamma_x(l, e_cm, er_cm, gx):
    """Gamma_x(E) of the competitive (inelastic) channel at channel energy E_cm + QX."""
    if gx == 0.0:
        return 0.0
    q = -EX_INEL * 1e6
    e_ch = e_cm + q
    if e_ch <= 0.0:
        return 0.0
    return gx * pen(l, k_fm(e_ch) * A_PEN) / pen(l, k_fm(abs(er_cm + q)) * A_PEN)


def cross_sections(e_lab, form, use_shift, mutate=None):
    """{el, cap, fis, inel, tot} in b at the lab energy e_lab (eV)."""
    e_cm = e_lab * f_cm()
    k = k_fm(e_cm)
    pi_k2 = math.pi / k ** 2 / 100.0    # fm^2 -> b
    a_phase = A_PEN if mutate == "phase" else AP
    out = dict(el=0.0, cap=0.0, fis=0.0, inel=0.0)
    for l in sorted({r[0] for r in RES}):
        rho, rho_hat = k * A_PEN, k * a_phase
        sp = math.sin(phi(l, rho_hat))
        sin2 = math.sin(2.0 * phi(l, rho_hat))
        out["el"] += (2 * l + 1) * 4.0 * pi_k2 * sp * sp
        for J in sorted({r[1] for r in RES if r[0] == l}):
            g = (2 * J + 1) / (2.0 * (2 * SPI + 1))
            lev = []
            for (_, _, er, gn, gg, gf, gx) in (r for r in RES if r[0] == l and r[1] == J):
                p_r = pen(l, k_fm(abs(er) * f_cm()) * A_PEN)
                g_n = pen(l, rho) * gn / p_r
                g_x = 0.0 if mutate == "gx" else gamma_x(l, e_cm, er * f_cm(), gx)   # lab scale, as GX
                total = g_n + gg + gf + g_x
                e_p = er
                if use_shift and mutate != "noshift":
                    e_p = er + (shift(l, k_fm(abs(er) * f_cm()) * A_PEN) - shift(l, rho)) * gn / (2.0 * p_r)
                d = (e_lab - e_p) ** 2 + total * total / 4.0
                lev.append((e_p, total, g_n, d))
                out["el"] += pi_k2 * g * (g_n * g_n - 2.0 * g_n * total * sp * sp + 2.0 * (e_lab - e_p) * g_n * sin2) / d
                out["cap"] += pi_k2 * g * g_n * gg / d
                out["fis"] += pi_k2 * g * g_n * gf / d
                out["inel"] += pi_k2 * g * g_n * g_x / d
            if (form == "mlbw") != (mutate == "slbw"):
                for i in range(1, len(lev)):
                    for j in range(i):
                        (e1, t1, n1, d1), (e2, t2, n2, d2) = lev[i], lev[j]
                        out["el"] += pi_k2 * g * 2.0 * n1 * n2 * ((e_lab - e1) * (e_lab - e2) + t1 * t2 / 4.0) / (d1 * d2)
    out["tot"] = out["el"] + out["cap"] + out["fis"] + out["inel"]
    return out


def main(argv):
    path, quantity, form, conv, tol = argv[1], argv[2], argv[3], argv[4], float(argv[5])
    mutate = argv[argv.index("--mutate") + 1] if "--mutate" in argv else None
    # an output file holds one block per extrapolation of its pairs, blank lines between (el and tot share R=1)
    block = int(argv[argv.index("--block") + 1]) if "--block" in argv else 0
    blocks, cur = [], []
    for line in open(path):
        if line.strip() and not line.startswith("#"):
            cur.append(line.split())
        elif cur:
            blocks.append(cur)
            cur = []
    if cur:
        blocks.append(cur)
    rows = blocks[block] if block < len(blocks) else []
    if len(rows) != len(ENERGIES):
        print(f"{len(rows)} rows, {len(ENERGIES)} energies expected")
        return 1
    worst, at = 0.0, None
    for e_lab, f in zip(ENERGIES, rows):
        e_cm = float(f[0]) * 1e6
        if abs(e_cm - e_lab * f_cm()) > 1e-6 * e_lab:      # the row is the energy of the list
            print(f"row at E_cm {e_cm:.9g} eV is not E_lab {e_lab:g} eV")
            return 1
        want = cross_sections(e_lab, form, conv == "shift1", mutate)[quantity]
        got = float(f[3])
        rel = abs(got - want) / abs(want) if want != 0.0 else abs(got)
        if rel > worst:
            worst, at = rel, e_lab
    print(f"{quantity} {form} {conv}: {len(rows)} energies, max rel diff {worst:.3g} (at {at:g} eV lab)"
          + (f" [mutation {mutate}]" if mutate else ""))
    return 0 if worst <= tol else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
