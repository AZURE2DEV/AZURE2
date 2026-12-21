#!/usr/bin/env python3
"""Models for tests/fixed_boundary (written once; the .azr files are committed): n + 58Ni (0+ target, one neutron
channel per J^pi), formal basis (use_brune=0, transform=0), levels between 30 and 120 keV where rho = k a is 0.2 to
0.5, so that S_l(E) of l = 1 and 2 moves by a few 0.01 to 0.1 over the levels and the boundary value matters.

  J = 1/2+ (l = 0): E_n = 30 and 90 keV          J = 1/2- (l = 1): 50 and 120 keV
  J = 3/2- (l = 1): 80 keV                       J = 3/2+ (l = 2): 100 keV

  rm_fixed    Reich-Moore (use_rmc=1), boundary_condition records: l = 1 -> -1, l = 1 with J = 3/2 -> -0.5 (the more
              specific record), l = 2 -> -2, l = 0 -> 0
  rm_default  the same levels, no record: B = S_l at the lowest level of each group (the default)
  el_fixed    the levels without their photon channels and without use_rmc (nothing eliminated), the same records
  s_fixed     J = 1/2+ only, with a bound level at -20 keV added; record l = 0 -> 0
  s_shift0    the same levels, no record, use_shift=0 (S - B = 0)
  s_default   the same levels, no record: B = S_0(-20 keV) = -kappa a
  (refusals: check.sh writes them from rm_fixed; a project refused when it is read cannot sit in tests/ as .azr)

Amplitudes: gamma_n = sqrt(Gamma_n / 2P(|E_r|)), gamma_g = sqrt(Gamma_g / 2), c.m., MeV^1/2."""
import math
import os

MN, MT, MC = 1.00866491595, 57.935341650, 58.934345442
UCONV, HBARC = 931.49410242, 197.3269804
S = (MN + MT - MC) * UCONV
A = 6.0
F = MT / (MT + MN)
Z = 28
# (J, pi, l, E_lab eV, Gamma_g eV, Gamma_n eV)
RES = [(0.5, 1, 0, 30.0e3, 5.0, 2.0e3), (0.5, 1, 0, 90.0e3, 4.0, 5.0e3),
       (0.5, -1, 1, 50.0e3, 5.0, 0.5e3), (0.5, -1, 1, 120.0e3, 3.0, 1.5e3),
       (1.5, -1, 1, 80.0e3, 6.0, 0.8e3), (1.5, 1, 2, 100.0e3, 5.0, 50.0)]
BOUND = (0.5, 1, 0, -20.0e3, 5.0, 3.0e3)
ENERGIES = sorted(set([round(5.0e3 * 40.0 ** (i / 36.0), 3) for i in range(37)] +
                      [29.0e3, 30.0e3, 49.5e3, 50.0e3, 79.5e3, 80.0e3, 90.0e3, 99.95e3, 100.0e3, 119.0e3, 120.0e3]))
RECORDS = """<boundaryConditions>
boundary_condition b_l1
    pair n+58Ni
    l 1
    value -1
boundary_condition b_l1_j32
    pair n+58Ni
    l 1
    J 3/2
    value -0.5
boundary_condition b_l2
    pair n+58Ni
    l 2
    value -2
boundary_condition b_l0
    pair n+58Ni
    l 0
    value 0
</boundaryConditions>
"""
RECORD_S = """<boundaryConditions>
boundary_condition b_l0
    pair n+58Ni
    l 0
    value 0
</boundaryConditions>
"""


def penetrability(l, rho):
    return [rho, rho ** 3 / (1 + rho * rho), rho ** 5 / (9 + 3 * rho ** 2 + rho ** 4)][l]


def k_fm(e_cm_mev):
    return math.sqrt(2.0 * MN * MT / (MN + MT) * UCONV * abs(e_cm_mev)) / HBARC


def levels(res, photons):
    out = []
    for i, (j, pi, l, er, gg, gn) in enumerate(res, 1):
        ecm = er * F * 1e-6
        wn = math.sqrt(gn * F * 1e-6 / (2.0 * penetrability(l, k_fm(ecm) * A)))
        wg = math.sqrt(gg * F * 1e-6 / 2.0)
        ex = S + ecm
        out.append(f"{j} {pi} {ex:.14g} 1 1 1 1 {2 * l} {i} 1 1 {wn:.12g} 0.5 1 0 1 0 {MN} {MT} 0 {Z} {S:.12g} {S:.12g} "
                   f"0 0 0.0 0 {A} 0 0 0")
        if photons:
            out.append(f"{j} {pi} {ex:.14g} 1 1 2 1 2 {i} 1 1 {wg:.12g} 1 1 0.5 -1 0 0 {MC} 0 {Z} {S:.12g} 0 0 0 0.0 "
                       f"10 0 0 0 0")
    return out


def extrapolations(photons):
    e = " ".join("%.9g" % (x * 1e-6) for x in ENERGIES)
    kinds = (("el", "58Ni(n,n)58Ni"), ("cap", "58Ni(n,g)59Ni")) if photons else (("el", "58Ni(n,n)58Ni"),)
    return "".join(f"extrapolation {n}\n    reaction {r}\n    quantity sigma\n    unit b\n    energies list {e} MeV lab\n\n"
                   for n, r in kinds)


def project(name, cfg, res, records="", photons=True):
    text = ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 + "format=3\n" + cfg + "</config>\n<levels>\n" +
            "\n".join(levels(res, photons)) + "\n</levels>\n" + records + "<data>\n</data>\n<extrapolations>\n" +
            extrapolations(photons) + "</extrapolations>\n<targets>\n</targets>\n")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "models", name + ".azr"), "w") as f:
        f.write(text)


if __name__ == "__main__":
    rm = "use_rmc=1\nuse_brune=0\ntransform=0\n"
    project("rm_fixed", rm, RES, RECORDS)
    project("rm_default", rm, RES)
    project("el_fixed", "use_brune=0\ntransform=0\n", RES, RECORDS, photons=False)
    s_wave = [BOUND] + RES[:2]
    project("s_fixed", rm, s_wave, RECORD_S)
    project("s_shift0", rm + "use_shift=0\n", s_wave)
    project("s_default", rm, s_wave)
