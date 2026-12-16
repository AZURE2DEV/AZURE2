#!/usr/bin/env python3
"""Models for tests/rmc_total (written once; the .azr files are committed): n + 238U with two s-wave 1/2+ levels in
the formal Reich-Moore formalism (use_rmc=1, use_brune=0, transform=0), the parameters of the ENDF/B-VIII 238U
resonances at E_n = 6.674 and 20.871 eV (Gamma_n 1.493 and 10.26 meV, Gamma_gamma 23.0 and 22.9 meV).  Formal
amplitudes gamma_n = sqrt(Gamma_n/2P(E_r)) and gamma_g = sqrt(Gamma_g/2), c.m. energies and widths, MeV^1/2."""
import math
import os

MN, MU, MC = 1.00866491595, 238.050786936, 239.054292048
UCONV, HBARC = 931.49410242, 197.3269804
S = (MN + MU - MC) * UCONV
A = 9.42848
F = MU / (MU + MN)                     # E_cm / E_lab
RES = [(6.674, 23.0e-3, 1.493e-3), (20.871, 22.9e-3, 10.26e-3)]    # E_lab (eV), Gamma_gamma, Gamma_n (eV, lab)
N_SAMPLE = 2.0e-4                      # atoms/b: n sigma_t ~ 4 at the 6.674 eV peak
ENERGIES = sorted(set([round(1.0 * 30.0 ** (i / 24.0), 6) for i in range(25)] +
                      [6.4, 6.6, 6.674, 6.7, 6.9, 20.6, 20.8, 20.871, 20.95, 21.2]))   # eV lab


def k_fm(e_cm_mev):
    mu = MN * MU / (MN + MU) * UCONV
    return math.sqrt(2.0 * mu * e_cm_mev) / HBARC


def levels():
    out = []
    for i, (er, gg, gn) in enumerate(RES, 1):
        ecm = er * F * 1e-6
        p = k_fm(ecm) * A
        g_n = math.sqrt(gn * F * 1e-6 / (2.0 * p))
        g_g = math.sqrt(gg * F * 1e-6 / 2.0)
        ex = S + ecm
        out.append(f"0.5 1 {ex:.14g} 1 1 1 1 0 {i} 1 1 {g_n:.12g} 0.5 1 0 1 0 {MN} {MU} 0 92 {S:.12g} {S:.12g} "
                   f"0 0 0.0 0 {A} 0 0 0")
        out.append(f"0.5 1 {ex:.14g} 1 1 2 1 2 {i} 1 1 {g_g:.12g} 1 1 0.5 -1 0 0 {MC} 0 92 {S:.12g} 0 0 0 0.0 "
                   f"10 0 0 0 0")
    return out


def extrapolation(reaction, quantity, unit, target=None):
    e = " ".join("%.9g" % (x * 1e-6) for x in ENERGIES)
    s = (f"extrapolation x\n    reaction {reaction}\n    quantity {quantity}\n    unit {unit}\n"
         f"    energies list {e} MeV lab\n")
    return s + (f"    target {target}\n" if target else "") + "\n"


def project(name, extra, targets=""):
    text = ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 + "format=3\nuse_rmc=1\nuse_brune=0\ntransform=0\n"
            "</config>\n<levels>\n" + "\n".join(levels()) + "\n</levels>\n<data>\n</data>\n<extrapolations>\n" +
            extra + "</extrapolations>\n<targets>\n" + targets + "</targets>\n")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "models", name + ".azr"), "w") as f:
        f.write(text)


SAMPLE = f"target S\n    kind sample\n    active 238U\n    areal_density {N_SAMPLE:g} atoms/b fixed\n\n"
if __name__ == "__main__":
    project("tot", extrapolation("238U(n,n)238U", "sigma_total", "b"))
    project("el", extrapolation("238U(n,n)238U", "sigma", "b"))
    project("cap", extrapolation("238U(n,g)239U", "sigma", "b"))
    project("trans", extrapolation("238U(n,n)238U", "transmission", "1", "S"), SAMPLE)
    project("yield", extrapolation("238U(n,g)239U", "neutron_yield", "1", "S"), SAMPLE)
