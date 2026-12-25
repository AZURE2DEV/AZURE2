#!/usr/bin/env python3
"""Models for tests/doppler_low_energy (written once; the .azr files are committed): n + 238U with two s-wave 1/2+
levels in the formal Reich-Moore formalism (use_rmc=1, use_brune=0, transform=0), the parameters of the ENDF/B-VIII
238U resonances at E_n = 6.674 and 20.871 eV (Gamma_n 1.493 and 10.26 meV, Gamma_gamma 23.0 and 22.9 meV), the
capture and elastic cross sections under SAMMY's free-gas Doppler broadening at 300 K (one extrapolation each, on a
target of kind none).  Formal amplitudes gamma_n = sqrt(Gamma_n/2P(E_r)), gamma_g = sqrt(Gamma_g/2), MeV^1/2.

  cap, el        free-gas Doppler, 300 K
  cap_bare       the same without the effect (the unbroadened curve, for the size of the broadening)
  spread         a Gaussian beam spread of 0.01 eV lab with the Doppler: refused (at 25.3 meV the kernel reaches zero energy)
  spread_ev      the same from 0.1 eV up: computed (a neutral pair has no 1 keV floor)
  trans          transmission through a sample (kind sample, 1e-4 atoms/b) with the Doppler, the levels' Gamma_gamma
                 set to 0 so that sigma_tot = sigma_el (the transmission of a model with capture needs the optical
                 theorem with use_rmc: tests/rmc_total)
  step           capture across the 1 keV floor (E_lab 995-1015 eV) with a third level 0.3 eV above it (E_cm 1000.3
                 eV, Gamma_n 50 meV, Gamma_gamma 23 meV): a point just above the floor has a Doppler window reaching
                 under it, which before 2026-12-15 was cut at the floor"""
import math
import os

MN, MU, MC = 1.00866491595, 238.050786936, 239.054292048
UCONV, HBARC = 931.49410242, 197.3269804
S = (MN + MU - MC) * UCONV
A = 9.42848
F = MU / (MU + MN)                     # E_cm / E_lab
RES = [(6.674, 23.0e-3, 1.493e-3), (20.871, 22.9e-3, 10.26e-3)]    # E_lab (eV), Gamma_gamma, Gamma_n (eV, lab)
RES_STEP = RES + [(1000.3 / F, 23.0e-3, 50.0e-3)]                    # E_cm 1000.3 eV, 0.3 eV above the floor
RES_NO_CAPTURE = [(e, 0.0, gn) for e, _, gn in RES]
N_SAMPLE = 1.0e-4                      # atoms/b
ENERGIES = sorted(set([0.0253, 0.1, 0.5] + [round(1.0 * 30.0 ** (i / 24.0), 6) for i in range(25)] +
                      [6.5, 6.6, 6.64, 6.66, 6.674, 6.69, 6.71, 6.75, 6.9, 20.7, 20.8, 20.85, 20.871, 20.9, 20.95, 21.1]))


def k_fm(e_cm_mev):
    mu = MN * MU / (MN + MU) * UCONV
    return math.sqrt(2.0 * mu * e_cm_mev) / HBARC


def levels(res):
    out = []
    for i, (er, gg, gn) in enumerate(res, 1):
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


STEP_ENERGIES = sorted(set([995.0 + 0.5 * i for i in range(41)] + [round(1003.5 + 0.1 * i, 6) for i in range(21)]))


def extrapolation(reaction, quantity, unit, target=None, energies=ENERGIES):
    e = " ".join("%.9g" % (x * 1e-6) for x in energies)
    s = (f"extrapolation x\n    reaction {reaction}\n    quantity {quantity}\n    unit {unit}\n"
         f"    energies list {e} MeV lab\n")
    return s + (f"    target {target}\n    quadrature points 400\n" if target else "") + "\n"


def project(name, extra, targets="", res=RES):
    text = ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 + "format=3\nuse_rmc=1\nuse_brune=0\ntransform=0\n"
            "</config>\n<levels>\n" + "\n".join(levels(res)) + "\n</levels>\n<data>\n</data>\n<extrapolations>\n" +
            extra + "</extrapolations>\n<targets>\n" + targets + "</targets>\n")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "models", name + ".azr"), "w") as f:
        f.write(text)


DOPPLER = "target D\n    kind none\n    doppler free_gas 300 K fixed\n\n"
SPREAD = "beam B\n    spread 1e-8 MeV lab\n\n"
SAMPLE = ("target S\n    kind sample\n    active 238U\n    areal_density %g atoms/b fixed\n"
          "    doppler free_gas 300 K fixed\n\n" % N_SAMPLE)
if __name__ == "__main__":
    project("cap", extrapolation("238U(n,g)239U", "sigma", "b", "D"), DOPPLER)
    project("el", extrapolation("238U(n,n)238U", "sigma", "b", "D"), DOPPLER)
    project("cap_bare", extrapolation("238U(n,g)239U", "sigma", "b"))
    project("spread", extrapolation("238U(n,g)239U", "sigma", "b", "D").replace("    target D\n", "    target D\n    beam B\n"),
            DOPPLER + SPREAD)
    project("spread_ev", extrapolation("238U(n,g)239U", "sigma", "b", "D", ENERGIES[1:])
            .replace("    target D\n", "    target D\n    beam B\n"), DOPPLER + SPREAD)
    project("trans", extrapolation("238U(n,n)238U", "transmission", "1", "S"), SAMPLE, RES_NO_CAPTURE)
    project("step", extrapolation("238U(n,g)239U", "sigma", "b", "D", STEP_ENERGIES), DOPPLER, RES_STEP)
