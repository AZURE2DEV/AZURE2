#!/usr/bin/env python3
"""Models for tests/breit_wigner (written once; the .azr files are committed): the resonance table of verify.py (n +
56Fe, I = 0) as formal levels and amplitudes, the conversion ENDF's readers make (SAMMY, pyazr.endf):

  E_x = S_n + E_r M/(m + M)                                    (c.m., MeV)
  gamma_n = sqrt(GN f / (2 P_l(|E_r,cm|)))                     f = M/(m + M): widths to the c.m. scale, MeV
  gamma_g = sqrt(GG f / 2),  gamma_f = sqrt(GF f / 2)          (P = 1: constant widths)
  gamma_x = sqrt(GX f / (2 P_l(|E_r,cm + QX|)))                the competitive width on an inelastic pair n + 56Fe*
                                                               (14 keV), the neutron's l and radius

Pairs: 1 n + 56Fe, 2 photon (capture to 57Fe), 3 fission (a label pair; one level has GF), 4 n + 56Fe(14 keV).  The
penetrability radius is eq. D.14's (the pair's radius), the phase radius AP (channel_radius records of pair 1).

  mlbw         use_mlbw=1 (use_shift=1: E'_r of eq. D.9)
  slbw         use_slbw=1
  mlbw_shift0  use_mlbw=1, use_shift=0 (E'_r = E_r, SAMMY's MLBW)
  formal       no Breit-Wigner key: the formal R-matrix of the same parameters (the flag --use-mlbw gives mlbw)"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify as v  # noqa: E402

S = (v.MN + v.M_TARGET - v.M_COMPOUND) * v.UCONV
F = v.f_cm()


def amp(width_lab, p=1.0):
    return math.sqrt(width_lab * F * 1e-6 / (2.0 * p))


def levels():
    out = []
    groups = sorted({(r[0], r[1]) for r in v.RES})
    for (l, J) in groups:
        pi = 1 if l % 2 == 0 else -1
        rows = [r for r in v.RES if r[0] == l and r[1] == J]
        fission = any(r[5] for r in rows)
        compet = any(r[6] for r in rows)
        for i, (_, _, er, gn, gg, gf, gx) in enumerate(rows):
            lid = v.RES.index((l, J, er, gn, gg, gf, gx)) + 1
            ecm = er * F
            ex = S + ecm * 1e-6
            wn = amp(gn, v.pen(l, v.k_fm(abs(ecm)) * v.A_PEN))
            head = f"{J} {pi} {ex!r} 1 1"
            out.append(f"{head} 1 1 {2 * l} {lid} 1 1 {wn:.14g} 0.5 1 0 1 0 {v.MN} {v.M_TARGET} 0 26 {S!r} "
                       f"{S!r} 0 0 0.0 0 {v.A_PEN:.12g} 0 0 0")
            out.append(f"{head} 2 1 2 {lid} 1 1 {amp(gg):.14g} 1 1 0.5 -1 0 0 {v.M_COMPOUND} 0 26 {S!r} 0 0 0 0.0 "
                       "10 0 0 0 0")
            if fission:
                out.append(f"{head} 3 0 0 {lid} 1 1 {amp(gf):.14g} 0 1 0 1 0 0 {v.M_COMPOUND} 0 26 {S!r} 0 0 0 0.0 "
                           "30 0 0 0 0")
            if compet:
                q = -v.EX_INEL * 1e6
                wx = amp(gx, v.pen(l, v.k_fm(abs(ecm + q)) * v.A_PEN)) if gx else 0.0
                out.append(f"{head} 4 1 {2 * l} {lid} 1 1 {wx:.14g} 0.5 1 0 1 {v.EX_INEL} {v.MN} {v.M_TARGET} 0 26 "
                           f"{S!r} {S!r} 0 0 0.0 0 {v.A_PEN:.12g} 0 0 0")
    return out


def radii():
    return "".join(f"channel_radius r{l}\n    pair n+56Fe\n    l {l}\n    radius {v.A_PEN!r} fm\n"
                   f"    phase_radius {v.AP!r} fm\n" for l in (0, 1))


def extrapolations():
    e = " ".join("%.9g" % (x * 1e-6) for x in v.ENERGIES)
    rows = (("el", "56Fe(n,n)56Fe", "sigma"), ("cap", "56Fe(n,g)57Fe", "sigma"), ("fis", "56Fe(n,f)57Fe", "sigma"),
            ("inel", "56Fe(n,n)56Fe[0.014]", "sigma"), ("tot", "56Fe(n,n)56Fe", "sigma_total"))
    return "".join(f"extrapolation {n}\n    reaction {r}\n    quantity {q}\n    unit b\n    energies list {e} MeV lab\n\n"
                   for n, r, q in rows)


def project(name, cfg):
    text = ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 + "format=3\nuse_brune=0\ntransform=0\n" + cfg +
            "</config>\n<levels>\n" + "\n".join(levels()) + "\n</levels>\n<channelRadii>\n" + radii() +
            "</channelRadii>\n<data>\n</data>\n<extrapolations>\n" + extrapolations() +
            "</extrapolations>\n<targets>\n</targets>\n")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "models", name + ".azr"), "w") as f:
        f.write(text)


if __name__ == "__main__":
    os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), "models"), exist_ok=True)
    project("mlbw", "use_mlbw=1\n")
    project("slbw", "use_slbw=1\n")
    project("mlbw_shift0", "use_mlbw=1\nuse_shift=0\n")
    project("formal", "")
