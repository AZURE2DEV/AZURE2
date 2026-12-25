#!/usr/bin/env python3
"""Models for tests/nucleus_mode (written once; the .azr files are committed): two compound nuclei in one project,
59Ni from n + 58Ni (pair keys 1 and 2) and 61Ni from n + 60Ni (pair keys 3 and 4), each with six formal levels
between 30 and 120 keV in four J^pi groups (0+ targets, one neutron channel per J^pi; l = 0, 1, 2) and a photon pair,
formal basis (use_brune=0, transform=0).  The 59Ni levels are tests/fixed_boundary's.

  a_mixed   <config> use_rmc=1; nucleus_mode of 61Ni: use_rmc 0, use_mlbw 1   (Reich-Moore with multilevel
            Breit-Wigner, the mixture of natural Ni in ENDF/B-VIII.1)
  b_mixed   <config> without a mode option (the formal R-matrix, photons in the level matrix); nucleus_mode of 61Ni:
            use_shift 0                                                        (SHF=1 with SHF=0, natural Cu)
  c_mixed   <config> use_rmc=1, use_shift=0; nucleus_mode of 59Ni: use_shift 1 (Reich-Moore, SHF=1 with SHF=0)
  <x>_59Ni, <x>_61Ni   the levels of one nucleus with its mode of <x>_mixed in <config>, no record (c_59Ni is
            a_59Ni: not written twice)
  plain     both nuclei, <config> use_rmc=1, no record
  repeated  plain with a nucleus_mode record of 61Ni that states the four options with <config>'s values

A mixed project has, for each nucleus, the elastic, capture and total cross section (el1, cap1, tot1; el2, cap2,
tot2) and the three sums on the target `natural` (58Ni 0.7, 60Ni 0.3: s_el, s_cap, s_tot); a one-nucleus project
its own three.

Amplitudes: gamma_n = sqrt(Gamma_n / 2P(|E_r|)), gamma_g = sqrt(Gamma_g / 2), c.m., MeV^1/2."""
import math
import os

MN = 1.00866491595
UCONV, HBARC = 931.49410242, 197.3269804
A = 6.0
Z = 28
ABUNDANCE = (0.7, 0.3)
# (target, compound, target mass, compound mass, first pair key, first level ID,
#  [(J, pi, l, E_lab eV, Gamma_g eV, Gamma_n eV)])
NUCLEI = [
    ("58Ni", "59Ni", 57.935341650, 58.934345442, 1, 1,
     [(0.5, 1, 0, 30.0e3, 5.0, 2.0e3), (0.5, 1, 0, 90.0e3, 4.0, 5.0e3), (0.5, -1, 1, 50.0e3, 5.0, 0.5e3),
      (0.5, -1, 1, 120.0e3, 3.0, 1.5e3), (1.5, -1, 1, 80.0e3, 6.0, 0.8e3), (1.5, 1, 2, 100.0e3, 5.0, 50.0)]),
    ("60Ni", "61Ni", 59.930785256, 60.931054819, 3, 7,
     [(0.5, 1, 0, 40.0e3, 3.0, 1.0e3), (0.5, 1, 0, 105.0e3, 6.0, 4.0e3), (0.5, -1, 1, 65.0e3, 4.0, 0.9e3),
      (0.5, -1, 1, 112.0e3, 5.0, 0.7e3), (1.5, -1, 1, 72.0e3, 5.0, 1.2e3), (1.5, 1, 2, 95.0e3, 4.0, 80.0)]),
]
ENERGIES = sorted(set([round(5.0e3 * 40.0 ** (i / 36.0), 3) for i in range(37)] +
                      [29.0e3, 30.0e3, 39.5e3, 40.0e3, 49.5e3, 50.0e3, 64.5e3, 65.0e3, 72.0e3, 79.5e3, 80.0e3, 90.0e3,
                       94.95e3, 95.0e3, 99.95e3, 100.0e3, 105.0e3, 112.0e3, 119.0e3, 120.0e3]))


def penetrability(l, rho):
    return [rho, rho ** 3 / (1 + rho * rho), rho ** 5 / (9 + 3 * rho ** 2 + rho ** 4)][l]


def levels(nucleus):
    target, compound, mt, mc, key, first, res = nucleus
    s = (MN + mt - mc) * UCONV
    f = mt / (mt + MN)
    out = []
    for i, (j, pi, l, er, gg, gn) in enumerate(res, first):
        ecm = er * f * 1e-6
        k = math.sqrt(2.0 * MN * mt / (MN + mt) * UCONV * abs(ecm)) / HBARC
        wn = math.sqrt(gn * f * 1e-6 / (2.0 * penetrability(l, k * A)))
        wg = math.sqrt(gg * f * 1e-6 / 2.0)
        ex = s + ecm
        out.append(f"{j} {pi} {ex:.14g} 1 1 {key} 1 {2 * l} {i} 1 1 {wn:.12g} 0.5 1 0 1 0 {MN} {mt} 0 {Z} {s:.12g} "
                   f"{s:.12g} 0 0 0.0 0 {A} 0 0 0")
        out.append(f"{j} {pi} {ex:.14g} 1 1 {key + 1} 1 2 {i} 1 1 {wg:.12g} 1 1 0.5 -1 0 0 {mc} 0 {Z} {s:.12g} 0 0 0 "
                   f"0.0 10 0 0 0 0")
    return out


def reactions(nucleus):
    target, compound = nucleus[0], nucleus[1]
    return (("el", f"{target}(n,n){target}", "sigma"), ("cap", f"{target}(n,g){compound}", "sigma"),
            ("tot", f"{target}(n,n){target}", "sigma_total"))


def extrapolation(name, reaction, quantity, target=""):
    e = " ".join("%.9g" % (x * 1e-6) for x in ENERGIES)
    return (f"extrapolation {name}\n    reaction {reaction}\n    quantity {quantity}\n    unit b\n"
            f"    energies list {e} MeV lab\n" + (f"    target {target}\n" if target else "") + "\n")


def project(name, cfg, nuclei, record=""):
    rows = [line for n in nuclei for line in levels(n)]
    if len(nuclei) == 1:
        extr = "".join(extrapolation(n, r, q) for n, r, q in reactions(nuclei[0]))
        targets = ""
    else:
        extr = "".join(extrapolation(f"{n}{k}", r, q) for k, nuc in enumerate(nuclei, 1) for n, r, q in reactions(nuc))
        for (n, r1, q), (_, r2, _) in zip(reactions(nuclei[0]), reactions(nuclei[1])):
            extr += extrapolation("s_" + n, f"{r1} + {r2}", q, "natural")
        targets = ("target natural\n    kind none\n" +
                   "".join(f"    isotope {nuc[0]} {w} fixed\n" for nuc, w in zip(nuclei, ABUNDANCE)) +
                   "    isotope_sum none\n")
    text = ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 + "format=3\nuse_brune=0\ntransform=0\n" + cfg +
            "</config>\n<levels>\n" + "\n".join(rows) + "\n</levels>\n" + record +
            "<data>\n</data>\n<extrapolations>\n" +
            extr + "</extrapolations>\n<targets>\n" + targets + "</targets>\n")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "models", name + ".azr"), "w") as f:
        f.write(text)


def mode(nucleus, **options):
    return (f"<nucleusModes>\nnucleus_mode mode_{nucleus}\n    nucleus {nucleus}\n" +
            "".join(f"    {k} {v}\n" for k, v in options.items()) + "</nucleusModes>\n")


if __name__ == "__main__":
    ni58, ni60 = NUCLEI
    project("a_mixed", "use_rmc=1\n", NUCLEI, mode("61Ni", use_rmc=0, use_mlbw=1))
    project("a_59Ni", "use_rmc=1\n", [ni58])
    project("a_61Ni", "use_mlbw=1\n", [ni60])
    project("b_mixed", "", NUCLEI, mode("61Ni", use_shift=0))
    project("b_59Ni", "", [ni58])
    project("b_61Ni", "use_shift=0\n", [ni60])
    project("c_mixed", "use_rmc=1\nuse_shift=0\n", NUCLEI, mode("59Ni", use_shift=1))
    project("c_61Ni", "use_rmc=1\nuse_shift=0\n", [ni60])
    project("plain", "use_rmc=1\n", NUCLEI)
    project("repeated", "use_rmc=1\n", NUCLEI, mode("61Ni", use_rmc=1, use_shift=1, use_mlbw=0, use_slbw=0))
