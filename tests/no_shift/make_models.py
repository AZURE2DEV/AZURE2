#!/usr/bin/env python3
"""Models for tests/no_shift (written once; the .azr files are committed): n + 238U in formal Reich-Moore
(use_rmc=1, use_brune=0) with a bound s-wave level, so that the boundary condition matters.

  J = 1/2+ (l = 0): E_n = -413.3 eV (bound; Gamma_n 0.2 eV at |E|, Gamma_g 23 meV), 6.674 and 20.871 eV (ENDF/B-VIII)
  J = 1/2- (l = 1): a level at 15 eV with Gamma_n 5 meV, Gamma_g 23 meV (made up: a p wave whose S_1(E) varies)

  f_shift0  formal amplitudes (transform=0), use_shift=0: S - B = 0 (SAMMY, ENDF Reich-Moore)
  f_shift1  the same amplitudes, use_shift=1 (the default): B = S(lowest level) = -kappa a for 1/2+, S_1(15 eV) for 1/2-
  t_shift0  the observed widths (eV) and energies, transform=1, use_shift=0: Gamma = 2 P gamma^2, E_lambda = E_r
            (without the bound level, whose observed value would be an ANC)
  (brune: f_shift0 without use_rmc and use_brune=0, refused; check.sh writes it, since a project refused when it is
            read cannot be in tests/: physics_pathway_table loads every .azr there)

Amplitudes: gamma_n = sqrt(Gamma_n/2P(|E_r|)), gamma_g = sqrt(Gamma_g/2), c.m., MeV^1/2 (as SAMMY's conversion)."""
import math
import os

MN, MU, MC = 1.00866491595, 238.050786936, 239.054292048
UCONV, HBARC = 931.49410242, 197.3269804
S = (MN + MU - MC) * UCONV
A = 9.42848
F = MU / (MU + MN)
# (J, pi, l, E_lab eV, Gamma_g eV, Gamma_n eV)
RES = [(0.5, 1, 0, -413.3, 23.0e-3, 0.2), (0.5, 1, 0, 6.674, 23.0e-3, 1.493e-3), (0.5, 1, 0, 20.871, 22.9e-3, 10.26e-3),
       (0.5, -1, 1, 15.0, 23.0e-3, 5.0e-3)]
ENERGIES = sorted(set([round(30.0 ** (i / 24.0), 6) for i in range(25)] +
                      [5.0, 6.5, 6.674, 6.8, 8.0, 14.9, 15.0, 15.1, 20.871]))


def penetrability(l, rho):
    return rho if l == 0 else rho ** 3 / (1 + rho * rho)


def k_fm(e_cm_mev):
    return math.sqrt(2.0 * MN * MU / (MN + MU) * UCONV * abs(e_cm_mev)) / HBARC


def levels(observed):
    out = []
    for i, (j, pi, l, er, gg, gn) in enumerate(RES, 1):
        if observed and er < 0:   # a bound level's observed value is an ANC (P below threshold): left out
            continue
        ecm = er * F * 1e-6
        if observed:      # transform=1: widths in eV (c.m.)
            wn, wg = gn * F, gg * F
        else:
            wn = math.sqrt(gn * F * 1e-6 / (2.0 * penetrability(l, k_fm(ecm) * A)))
            wg = math.sqrt(gg * F * 1e-6 / 2.0)
        ex = S + ecm
        out.append(f"{j} {pi} {ex:.14g} 1 1 1 1 {2 * l} {i} 1 1 {wn:.12g} 0.5 1 0 1 0 {MN} {MU} 0 92 {S:.12g} {S:.12g} "
                   f"0 0 0.0 0 {A} 0 0 0")
        out.append(f"{j} {pi} {ex:.14g} 1 1 2 1 2 {i} 1 1 {wg:.12g} 1 1 0.5 -1 0 0 {MC} 0 92 {S:.12g} 0 0 0 0.0 "
                   f"10 0 0 0 0")
    return out


def extrapolations():
    e = " ".join("%.9g" % (x * 1e-6) for x in ENERGIES)
    return "".join(f"extrapolation {n}\n    reaction {r}\n    quantity sigma\n    unit b\n    energies list {e} MeV lab\n\n"
                   for n, r in (("el", "238U(n,n)238U"), ("cap", "238U(n,g)239U")))


def project(name, cfg, observed=False):
    text = ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 + "format=3\n" + cfg + "</config>\n<levels>\n" +
            "\n".join(levels(observed)) + "\n</levels>\n<data>\n</data>\n<extrapolations>\n" + extrapolations() +
            "</extrapolations>\n<targets>\n</targets>\n")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "models", name + ".azr"), "w") as f:
        f.write(text)


if __name__ == "__main__":
    project("f_shift0", "use_rmc=1\nuse_brune=0\ntransform=0\nuse_shift=0\n")
    project("f_shift1", "use_rmc=1\nuse_brune=0\ntransform=0\n")
    project("t_shift0", "use_rmc=1\nuse_brune=0\nuse_shift=0\n", observed=True)
