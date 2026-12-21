#!/usr/bin/env python3
"""Models for tests/sample_scattering, written at run time into a work directory (project format 3).

n + 28Si -> 29Si (spin-0 target), four formal Reich-Moore levels (use_rmc=1 use_brune=0 transform=0 use_shift=0, so
S - B = 0 in every channel and the R-function is the one SAMMY's Reich-Moore uses), a = 5 fm in every channel:

    J^pi   l   E_cm (keV)   Gamma_n (keV)   Gamma_gamma (keV)
    1/2+   0      90            4.0             0.40
    3/2-   1      96            2.5             0.30
    5/2+   2      99            1.0             0.20
    1/2-   1     102            3.0             0.25

(capture widths far larger than a real 29Si level's, so that the scattering terms are large), formal amplitudes
gamma_n = sqrt(Gamma_n / 2P_l(E_r)), gamma_g = sqrt(Gamma_g / 2).  The yields are on a sample N atoms/b thick, 41
energies from 92 to 112 keV lab:

  bare_c, bare_t, bare_e   sigma(n,g), sigma_total and the elastic sigma: the truth's own cross sections are checked
                           against them
  y0, y0_none              neutron_yield, without the field scattering and with "scattering none"
  single                   scattering single (Y0 + Y1)
  multi_inf                scattering multiple, no thickness or radius (F = 1)
  multi                    scattering multiple, thickness 0.5 cm, radius 2 cm (F = 1.25)
  spread0, spread          y0 and multi under a Gaussian beam spread of 0.8 keV lab (sub-points: the terms are
                           added at every sub-point, before the kernel)
  fit                      multi's yields (from a run of multi) as data, 1 % errors, the 1/2+ level's neutron
                           amplitude started 10 % off and free
  disk_single              scattering single, geometry disk: thickness 0.5 cm, radius 2 cm, beam radius 1.5 cm
  disk_single_full         the same with the beam as wide as the sample (no beam_radius)
  disk_beam_wide           beam radius 3 cm on the 2 cm sample (= disk_single_full: the beam's area on the sample)
  disk_multi               scattering multiple on disk_single's disk (F = 1 + 0.5/1.5)
  disk_wide, disk_thin     radius 1e9 cm, thickness 1e-10 cm: the infinite slab's Y1 in the limit
  refuse_*                 projects the engine must refuse (scattering on a transmission, thickness without radius,
                           thickness and radius with single on a slab, an unknown mode, scattering on a target of
                           kind none, a disk without its size, a beam radius on a slab)

    python3 make_models.py <workdir>
    python3 make_models.py fitdata <multi .extrap> <workdir>
"""
import math
import os
import sys

MN, MT, MC = 1.00866491595, 27.97692653, 28.97649466
UCONV, HBARC = 931.49410242, 197.3269804
S = (MN + MT - MC) * UCONV
A_FM = 5.0
N = 0.03
F = MT / (MT + MN)                 # E_cm / E_lab
LEVELS = [(0.5, 1, 0, 90e-3, 4.0e-3, 0.40e-3), (1.5, -1, 1, 96e-3, 2.5e-3, 0.30e-3),
          (2.5, 1, 2, 99e-3, 1.0e-3, 0.20e-3), (0.5, -1, 1, 102e-3, 3.0e-3, 0.25e-3)]
E_LAB = [round(0.092 + 0.0005 * k, 7) for k in range(41)]
SIGMA_LAB = 0.0008


def penetrability(l, rho):
    r2 = rho * rho
    return rho * {0: 1.0, 1: r2 / (1 + r2), 2: r2 * r2 / (9 + 3 * r2 + r2 * r2)}[l]


def k_fm(e_cm):
    return math.sqrt(2.0 * MN * MT / (MN + MT) * UCONV * e_cm) / HBARC


def level_lines(scale_first=1.0):
    out = []
    for i, (j, pi, l, er, gn, gg) in enumerate(LEVELS, 1):
        g_n = math.sqrt(gn / (2.0 * penetrability(l, k_fm(er) * A_FM)))
        if i == 1:
            g_n *= scale_first
        g_g = math.sqrt(gg / 2.0)
        ex = S + er
        lg = max(1, int(round(j - 0.5)))    # a photon multipolarity that couples J to the final 1/2+
        out.append(f"{j} {pi} {ex:.14g} 1 1 1 1 {2 * l} {i} 1 {0 if i == 1 and scale_first != 1.0 else 1} "
                   f"{g_n:.14g} 0.5 1 0 1 0 {MN} {MT} 0 14 {S:.12g} {S:.12g} 0 0 0.0 0 {A_FM} 0 0 0")
        out.append(f"{j} {pi} {ex:.14g} 1 1 2 1 {2 * lg} {i} 1 1 {g_g:.14g} 1 1 0.5 1 0 0 {MC} 0 14 {S:.12g} 0 "
                   f"0 0 0.0 10 0 0 0 0")
    return out


def target(name, extra=()):
    lines = [f"target {name}", "    kind sample", "    active 28Si", f"    areal_density {N} atoms/b fixed"]
    return "\n".join(lines + ["    " + x for x in extra]) + "\n\n"


def extrapolation(reaction, quantity, unit, tgt=None, beam=None):
    e = " ".join("%.9g" % x for x in E_LAB)
    s = f"extrapolation x\n    reaction {reaction}\n    quantity {quantity}\n    unit {unit}\n    energies list {e} MeV lab\n"
    if tgt:
        s += f"    target {tgt}\n"
    if beam:
        s += f"    beam {beam}\n    quadrature points 400\n"
    return s + "\n"


def project(work, name, extrap="", targets="", data="", levels=None):
    text = ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 +
            "format=3\nuse_rmc=1\nuse_brune=0\ntransform=0\nuse_shift=0\n</config>\n<levels>\n" +
            "\n".join(levels or level_lines()) + "\n</levels>\n<data>\n" + data + "</data>\n<extrapolations>\n" +
            extrap + "</extrapolations>\n<targets>\n" + targets + "</targets>\n")
    d = os.path.join(work, name)
    for sub in ("", "output", "checks", "data"):
        os.makedirs(os.path.join(d, sub), exist_ok=True)
    with open(os.path.join(d, name + ".azr"), "w") as f:
        f.write(text)


CAP = "28Si(n,g)29Si"
MULTI = ("scattering multiple", "thickness 0.5 cm", "radius 2 cm")
SPREAD = f"beam B\n    spread {SIGMA_LAB} MeV lab\n\n"


def models(work):
    project(work, "bare_c", extrapolation(CAP, "sigma", "b"))
    project(work, "bare_t", extrapolation("28Si(n,n)28Si", "sigma_total", "b"))
    project(work, "bare_e", extrapolation("28Si(n,n)28Si", "sigma", "b"))
    project(work, "y0", extrapolation(CAP, "neutron_yield", "1", "S"), target("S"))
    project(work, "y0_none", extrapolation(CAP, "neutron_yield", "1", "S"), target("S", ["scattering none"]))
    project(work, "single", extrapolation(CAP, "neutron_yield", "1", "S"), target("S", ["scattering single"]))
    project(work, "multi_inf", extrapolation(CAP, "neutron_yield", "1", "S"), target("S", ["scattering multiple"]))
    project(work, "multi", extrapolation(CAP, "neutron_yield", "1", "S"), target("S", MULTI))
    project(work, "spread0", extrapolation(CAP, "neutron_yield", "1", "S", "B"), target("S") + SPREAD)
    project(work, "spread", extrapolation(CAP, "neutron_yield", "1", "S", "B"), target("S", MULTI) + SPREAD)
    # a disk face-on to the beam (geometry disk): beam 1.5 cm on a 2 cm sample, beam = sample, a beam wider than the
    # sample, two or more scatterings, and the limits of a very wide and a very thin disk (the infinite slab)
    disk = ["geometry disk", "thickness 0.5 cm", "radius 2 cm"]
    project(work, "disk_single", extrapolation(CAP, "neutron_yield", "1", "S"),
            target("S", ["scattering single"] + disk + ["beam_radius 1.5 cm"]))
    project(work, "disk_single_full", extrapolation(CAP, "neutron_yield", "1", "S"), target("S", ["scattering single"] + disk))
    project(work, "disk_beam_wide", extrapolation(CAP, "neutron_yield", "1", "S"),
            target("S", ["scattering single"] + disk + ["beam_radius 3 cm"]))
    project(work, "disk_multi", extrapolation(CAP, "neutron_yield", "1", "S"),
            target("S", ["scattering multiple"] + disk + ["beam_radius 1.5 cm"]))
    project(work, "disk_wide", extrapolation(CAP, "neutron_yield", "1", "S"),
            target("S", ["scattering single", "geometry disk", "thickness 0.5 cm", "radius 1000000000 cm"]))
    project(work, "disk_thin", extrapolation(CAP, "neutron_yield", "1", "S"),
            target("S", ["scattering single", "geometry disk", "thickness 0.0000000001 cm", "radius 2 cm"]))
    project(work, "refuse_disk_size", extrapolation(CAP, "neutron_yield", "1", "S"),
            target("S", ["scattering single", "geometry disk"]))
    project(work, "refuse_beam_slab", extrapolation(CAP, "neutron_yield", "1", "S"),
            target("S", ["scattering multiple", "thickness 0.5 cm", "radius 2 cm", "beam_radius 1 cm"]))
    # refusals
    project(work, "refuse_trans", extrapolation("28Si(n,n)28Si", "transmission", "1", "S"),
            target("S", ["scattering single"]))
    project(work, "refuse_radius", extrapolation(CAP, "neutron_yield", "1", "S"),
            target("S", ["scattering multiple", "thickness 0.5 cm"]))
    project(work, "refuse_single_geometry", extrapolation(CAP, "neutron_yield", "1", "S"),
            target("S", ["scattering single", "thickness 0.5 cm", "radius 2 cm"]))
    project(work, "refuse_mode", extrapolation(CAP, "neutron_yield", "1", "S"), target("S", ["scattering double"]))
    project(work, "refuse_kind", extrapolation(CAP, "sigma", "b", "T").replace("    target T\n", "    target T\n    quadrature points 50\n"),
            "target T\n    kind none\n    doppler free_gas 300 K fixed\n    scattering single\n\n")


def fitdata(extrap, work):
    rows = [l.split() for l in open(extrap) if len(l.split()) >= 4]
    d = os.path.join(work, "fit")
    os.makedirs(os.path.join(d, "data"), exist_ok=True)
    with open(os.path.join(d, "data", "y.dat"), "w") as f:
        for e_lab, r in zip(E_LAB, rows):
            v = float(r[3])
            f.write("%.9g 0 %.12g %.6g\n" % (e_lab, v, 0.01 * v))
    data = ("dataset y\n    reaction " + CAP + "\n    quantity neutron_yield\n    unit 1\n    file data/y.dat\n"
            "    columns E_lab[MeV] _ value error\n    norm 1 fixed\n    target S\n\n")
    project(work, "fit", "", target("S", MULTI), data, level_lines(1.1))


if __name__ == "__main__":
    if sys.argv[1] == "fitdata":
        fitdata(sys.argv[2], sys.argv[3])
    else:
        models(sys.argv[1])
