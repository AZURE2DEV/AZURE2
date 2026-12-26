#!/usr/bin/env python3
"""The AZURE2 project of SAMMY's test case tr039 (58Ni + n capture yield, 131.8-147 keV, a sample 0.0382 atoms/b and
0.58 cm thick, free gas at 300 K), from the case's Reich-Moore parameters (SAMMY test file t039.par, copied below),
and the comparison of the engine's yield with SAMMY's own Y0, Y1 and Y2 (sammy_tr039.dat).

SAMMY's resonance energies are lab energies and its widths lab-energy widths; AZURE2's formal parameters are in the
c.m.: E_cm = f E_lab, gamma_n = sqrt(f Gamma_n / 2 P_l(|E_cm|)), gamma_g = sqrt(f Gamma_gamma / 2), f = M/(M + m), the
penetrability at the radius of the resonance's spin group (6.30351 fm for groups 1, 4, 5; 4.23381 fm for 2, 3, 6: the
case's RADIUS PARAMETERS) -- the pair radius and a channel_radius record for l = 1 (the case has no level of group
6).  The two group-1 resonances at 1 MeV (same Gamma_gamma) are one level with the sum of their gamma_n^2.  use_rmc=1 use_brune=0
transform=0 use_shift=0: SAMMY's Reich-Moore, S - B = 0.  Masses: m(58Ni) = 57.935 u as the case gives it.

    python3 sammy_58ni.py reference <SAM012.DAT of the case> <refined, 300 K> <refined, 0 K> > sammy_tr039.dat
    python3 sammy_58ni.py project <sammy_tr039.dat> <workdir>      y0_, single_, multi_ at 300 K and 0 K
    python3 sammy_58ni.py compare <sammy_tr039.dat> <column 1|4> <y0 extrap> <single extrap> <multi extrap> <tol> [Y0 max]
    python3 sammy_58ni.py reference_disk <SAM012.DAT of the case> <1cl> <2cl> <1il> <2il at 300 K> <the same at 0 K>
    python3 sammy_58ni.py compare_disk <sammy_tr039_disk.dat> <column 1|6> <y0> <single> <multi> <disk single>
                                       <disk multi> <tol>
    python3 sammy_58ni.py y1check_disk <sammy_tr039_disk.dat> <y0 extrap 0 K> <disk single extrap 0 K> <tol> <E_lab eV> ...
    python3 sammy_58ni.py y1check <sammy_tr039.dat> <y0 extrap 0 K> <single extrap 0 K> <tol> <E_lab eV> ...
"""
import math
import os
import sys

MN, MT = 1.00866491595, 57.935
UCONV, HBARC = 931.49410242, 197.3269804
SN = 8.99930
MC = MN + MT - SN / UCONV
F = MT / (MT + MN)
N = 0.0382                    # atoms/b (the case's THICK)
# Card set 11 of t039f_2il.inp (THSAMP 0.58 cm, XSAMP 210 cm, XBEAM 1.8 cm) does not enter SAMMY's infinite slab:
# its Y2 is the same with XSAMP = XBEAM = THSAMP (F = 1 + Z/R would be 2), so F = 1, i.e. no thickness or radius here.
RADII = {0: 6.30351, 1: 4.23381, 2: 6.30351, 3: 4.23381}
GROUPS = {1: (0.5, 1, 0), 2: (0.5, -1, 1), 3: (1.5, -1, 1), 4: (1.5, 1, 2), 5: (2.5, 1, 2), 6: (2.5, -1, 3)}
# t039.par: E (eV), Gamma_gamma (meV), Gamma_n (meV), spin group
PAR = """
-6.1370E+04 2.0000E+03 4.3900E+07 1
-4.4000E+03 1.4000E+03 8.2000E+05 1
 6.9064E+03 5.0000E+02 2.5000E+01 2
 1.2641E+04 5.0000E+02 3.2000E+01 2
 1.3317E+04 7.9000E+02 7.4300E+03 2
 1.3638E+04 4.9000E+02 1.0700E+03 3
 1.5310E+04 9.7000E+02 1.3321E+06 1
 1.7232E+04 5.0000E+02 3.2000E+01 2
 1.9010E+04 5.0000E+02 9.0000E+01 2
 2.0024E+04 3.7000E+02 1.3900E+03 2
 2.1144E+04 4.6000E+02 2.1200E+03 3
 2.4762E+04 5.0000E+02 1.8000E+01 2
 2.6069E+04 1.0000E+03 2.1000E+02 3
 2.6643E+04 7.2000E+02 1.4600E+03 3
 2.7630E+04 5.0000E+02 3.9000E+01 2
 3.2268E+04 1.0000E+03 3.0000E+02 3
 3.2397E+04 1.6200E+03 1.7610E+04 2
 3.4242E+04 7.4000E+02 8.0000E+02 3
 3.5070E+04 5.0000E+02 2.1000E+01 2
 3.6133E+04 1.7200E+03 1.7780E+04 1
 3.9552E+04 1.3500E+03 5.5000E+02 4
 4.4013E+04 7.0000E+02 1.7000E+02 2
 4.7901E+04 8.1000E+02 4.5200E+03 3
 5.1906E+04 1.5000E+03 4.0000E+02 5
 5.2226E+04 1.2300E+03 1.0000E+03 4
 6.3295E+04 3.5000E+03 3.7110E+06 1
 7.8087E+04 5.0000E+02 4.9000E+02 2
 8.1326E+04 1.8000E+03 1.0000E+03 4
 8.2877E+04 1.3800E+03 4.1500E+04 3
 8.3391E+04 1.1600E+03 4.0000E+03 1
 8.3845E+04 2.5000E+02 3.1000E+04 2
 8.3917E+04 1.0000E+03 2.3000E+03 4
 8.4878E+04 4.0000E+02 4.0000E+02 2
 8.9984E+04 4.1000E+02 4.5400E+03 3
 9.2725E+04 5.0000E+02 4.9000E+02 2
 9.5680E+04 2.0000E+03 6.5000E+02 5
 9.6978E+04 6.9000E+02 6.0000E+02 3
 9.7604E+04 4.4000E+02 2.0000E+04 2
 1.0142E+05 5.0000E+02 2.8900E+03 5
 1.0544E+05 1.4300E+03 9.5000E+03 4
 1.0712E+05 4.5000E+02 1.0000E+03 2
 1.0776E+05 1.2300E+03 2.8500E+03 4
 1.0834E+05 4.8000E+03 1.0746E+06 1
 1.1075E+05 5.5000E+02 4.0000E+03 3
 1.1149E+05 7.4000E+02 1.0000E+03 3
 1.1788E+05 6.2000E+02 8.2000E+03 3
 1.1980E+05 1.5700E+03 2.6000E+03 5
 1.2107E+05 5.0000E+02 7.0000E+02 2
 1.2142E+05 9.6000E+02 7.9000E+03 4
 1.2400E+05 1.5600E+03 4.5830E+05 1
 1.2406E+05 1.1600E+03 1.5000E+03 4
 1.2532E+05 1.8300E+03 1.7000E+03 5
 1.2997E+05 4.0000E+02 1.2700E+04 3
 1.3284E+05 6.6000E+02 1.0000E+03 3
 1.3370E+05 1.0900E+03 9.1000E+03 3
 1.3664E+05 1.1300E+03 2.1000E+03 4
 1.3761E+05 2.0000E+03 2.0340E+06 1
 1.3785E+05 5.0000E+02 4.0000E+02 2
 1.4000E+05 6.4000E+02 2.1000E+03 3
 1.4029E+05 5.0000E+02 3.0540E+06 1
 1.4076E+05 5.0000E+02 2.0000E+02 2
 1.4189E+05 5.6000E+02 3.2600E+04 2
 1.4243E+05 1.5300E+03 1.3300E+03 5
 1.4313E+05 5.0000E+02 2.0000E+02 2
 1.4525E+05 1.8300E+03 8.4300E+04 3
 1.5809E+05 3.3000E+03 5.1910E+06 1
 1.6895E+05 1.3000E+03 4.1360E+05 1
 1.7614E+05 5.6000E+02 4.8000E+03 1
 1.9190E+05 3.3000E+03 2.4650E+06 1
 2.0656E+05 6.9000E+03 7.3540E+06 1
 2.1105E+05 7.6000E+02 5.6900E+04 1
 2.3303E+05 5.3000E+03 5.5840E+06 1
 2.4236E+05 7.7000E+02 3.0000E+03 1
 2.4555E+05 5.5000E+02 2.3760E+05 1
 2.6193E+05 1.0500E+03 1.4200E+04 1
 2.7249E+05 5.4000E+03 5.3900E+06 1
 2.8160E+05 1.7500E+03 1.9470E+06 1
 2.8538E+05 9.6000E+02 4.0000E+03 1
 2.9809E+05 5.6000E+02 4.0000E+03 1
 3.0541E+05 2.8000E+03 6.5590E+05 1
 3.2603E+05 4.0000E+02 1.5820E+06 1
 3.3519E+05 2.5400E+03 1.4150E+05 1
 3.4966E+05 8.0000E+02 1.7790E+06 1
 3.6774E+05 4.0000E+02 1.2590E+05 1
 3.9503E+05 5.0000E+02 6.9400E+05 1
 4.1749E+05 2.6000E+03 9.3590E+06 1
 4.2462E+05 3.3000E+03 7.7140E+06 1
 4.2805E+05 9.0000E+02 1.0840E+06 1
 4.5550E+05 2.0000E+03 1.7870E+06 1
 4.6225E+05 2.0000E+03 4.3700E+05 1
 4.7041E+05 2.0000E+03 4.6900E+05 1
 4.9181E+05 2.0000E+03 1.7800E+05 1
 4.9632E+05 2.0000E+03 1.3840E+06 1
 5.0778E+05 2.0000E+03 1.4960E+06 1
 5.2352E+05 2.0000E+03 1.2760E+06 1
 5.2925E+05 2.0000E+03 1.9570E+05 1
 5.4121E+05 2.0000E+03 5.0600E+05 1
 5.5371E+05 2.0000E+03 2.3090E+06 1
 5.5973E+05 2.0000E+03 8.4700E+05 1
 5.6774E+05 2.0000E+03 9.0920E+06 1
 5.8883E+05 2.0000E+03 2.2840E+06 1
 6.0062E+05 2.0000E+03 7.8450E+06 1
 6.1820E+05 2.0000E+03 3.9900E+05 1
 6.3097E+05 2.0000E+03 1.5500E+05 1
 6.3637E+05 2.0000E+03 9.1890E+06 1
 6.6027E+05 2.0000E+03 1.2000E+06 1
 6.7012E+05 2.0000E+03 5.3100E+06 1
 6.9556E+05 2.0000E+03 8.2500E+05 1
 6.9909E+05 2.0000E+03 1.1990E+06 1
 7.2029E+05 2.0000E+03 5.3030E+06 1
 7.3170E+05 2.0000E+03 2.4800E+04 1
 7.3819E+05 2.0000E+03 3.8850E+06 1
 7.4773E+05 2.0000E+03 2.1499E+07 1
 7.5370E+05 2.0000E+03 1.1850E+06 1
 7.6871E+05 2.0000E+03 4.1210E+06 1
 7.7516E+05 2.0000E+03 4.3200E+05 1
 7.8466E+05 2.0000E+03 7.3610E+06 1
 7.9854E+05 2.0000E+03 5.0180E+06 1
 8.0270E+05 2.0000E+03 3.6600E+04 1
 8.2150E+05 2.0000E+03 1.1200E+07 1
 8.6800E+05 2.0000E+03 8.0000E+06 1
 1.0000E+06 2.0000E+03 2.0000E+08 1
 1.0000E+06 2.0000E+03 2.0015E+08 1
"""


def penetrability(l, rho):
    r2 = rho * rho
    return rho * [1.0, r2 / (1 + r2), r2 * r2 / (9 + 3 * r2 + r2 * r2),
                  r2 ** 3 / (225 + 45 * r2 + 6 * r2 * r2 + r2 ** 3)][l]


def k_fm(e_cm):
    return math.sqrt(2.0 * MN * MT / (MN + MT) * UCONV * e_cm) / HBARC


def resonances():
    """(E_lab MeV, Gamma_gamma MeV, gamma_n^2 lab MeV with its sign, group); two resonances of one group at one energy
    and one Gamma_gamma (the pair at 1 MeV) are one level with the sum of their gamma_n^2 (the same R-function: AZURE2
    reads two lines of one J^pi and energy as one level)."""
    out = {}
    for row in filter(None, PAR.strip().split("\n")):
        e, gg, gn, grp = row.split()
        e, gg, gn, grp = float(e) * 1e-6, float(gg) * 1e-9, float(gn) * 1e-9, int(grp)
        l = GROUPS[grp][2]
        g2 = math.copysign(abs(gn) / (2 * penetrability(l, k_fm(abs(F * e)) * RADII[l])), gn)
        key = (e, grp)
        if key in out:
            assert out[key][0] == gg and out[key][1] > 0 and g2 > 0
            out[key][1] += g2
        else:
            out[key] = [gg, g2]
    return [(e, gg, g2, grp) for (e, grp), (gg, g2) in out.items()]


def levels():
    out = []
    for i, (e, gg, g2, grp) in enumerate(resonances(), 1):
        j, pi, l = GROUPS[grp]
        ecm = F * e
        a_n = math.copysign(math.sqrt(F * abs(g2)), g2)
        a_g = math.sqrt(F * gg / 2)
        ex = SN + ecm
        out.append(f"{j} {pi} {ex:.15g} 1 1 1 1 {2 * l} {i} 1 1 {a_n:.15g} 0.5 1 0 1 0 {MN} {MT} 0 28 {SN} {SN} "
                   f"0 0 0.0 0 {RADII[0]} 0 0 0")
        out.append(f"{j} {pi} {ex:.15g} 1 1 2 3 2 {i} 1 1 {a_g:.15g} 1 1 1.5 -1 0 0 {MC:.12f} 0 28 {SN} 0 "
                   f"0 0 0.0 10 0 0 0 0")
    return out


def read_sammy(path):
    """Rows of sammy_tr039.dat: E_lab (eV), then Y0, Y1, Y2 per atom/b at 300 K, then at 0 K."""
    rows = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        rows.append([float(x) for x in line.split()])
    return rows


def reference(original, sam300, sam0):
    """sammy_tr039.dat: SAMMY's Y0, Y1, Y2 of the runs on the refined grid (sam300, sam0), at the energies of the
    case's own run (original) and at the refined run's lowest energy (which sets the table's bottom)."""
    def load(path):
        out = {}
        for line in open(path).readlines()[2:]:
            f = line.split()
            out[round(float(f[0]), 2)] = (f[0], f[1:4])
        return out
    a, b, o = load(sam300), load(sam0), load(original)
    keep = sorted(set(o) | {min(a)})
    assert all(k in a and k in b for k in keep)
    print("# SAMMY 2 test case tr039 (t039.par; input t039f_2il.inp: double scattering, infinite slab, 'normalize as")
    print("# cross section rather than yield': Y / n), run with 'do not solve bayes equations' and 'print multiple")
    print("# scattering corrections' (SAM012.DAT), n = 0.0382 atoms/b, on a refined grid: the data file t039_2i.dat with")
    print("# three points added between neighbours and points every 2 eV from alpha^2 E_min = 114836.5 eV up to E_min")
    print("# (EMIN 114000 eV), so that SAMMY's auxiliary grid resolves the cross sections at E' below the data (27,299")
    print("# points instead of 2,415).  Columns: (1) 'use free gas model of doppler broadening' at the case's 300 K,")
    print("# (2) TEMP = 0 (no broadening; 'broadening is not wanted' gives a constant, wrong Y0 in SAMMY 2's SAM012).")
    print("# Rows: the energies of the case's data and the refined run's lowest energy (first row).")
    print("# E_lab(eV)  Y0/n Y1/n Y2/n (300 K)  Y0/n Y1/n Y2/n (0 K)")
    for k in keep:
        print(a[k][0], " ".join(a[k][1]), " ".join(b[k][1]))


def project(work, sammy):
    energies = [r[0] * 1e-6 for r in read_sammy(sammy)]
    e = " ".join("%.12g" % x for x in energies)
    ls = sorted({GROUPS[grp][2] for _, _, _, grp in resonances()})
    radii = "".join(f"channel_radius r{l}\n    pair n+58Ni\n    l {l}\n    radius {RADII[l]} fm\n\n" for l in ls
                    if RADII[l] != RADII[0])

    def write(name, scattering, temperature):
        d = os.path.join(work, name)
        for sub in ("", "output", "checks"):
            os.makedirs(os.path.join(d, sub), exist_ok=True)
        doppler = f"    doppler free_gas {temperature} K fixed\n" if temperature else ""
        quadrature = "    quadrature points 200\n" if temperature else ""
        text = ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 +
                "format=3\nuse_rmc=1\nuse_brune=0\ntransform=0\nuse_shift=0\n</config>\n<levels>\n" +
                "\n".join(levels()) + "\n</levels>\n<channelRadii>\n" + radii + "</channelRadii>\n<data>\n</data>\n"
                "<extrapolations>\nextrapolation x\n    reaction 58Ni(n,g)59Ni\n    quantity neutron_yield\n    unit 1\n"
                f"    energies list {e} MeV lab\n    target S\n" + quadrature + "\n</extrapolations>\n<targets>\n"
                f"target S\n    kind sample\n    active 58Ni\n    areal_density {N} atoms/b fixed\n" + doppler +
                scattering + "\n</targets>\n")
        with open(os.path.join(d, name + ".azr"), "w") as f:
            f.write(text)
    disk = "    geometry disk\n    thickness 0.58 cm\n    radius 2.1 cm\n    beam_radius 1.8 cm\n"
    for t in (300, 0):
        write(f"y0_{t}K", "", t)
        write(f"single_{t}K", "    scattering single\n", t)
        write(f"multi_{t}K", "    scattering multiple\n", t)
        if "disk" in os.path.basename(sammy):      # the finite-disk reference: the case's Card 11 (t039h_1cl.inp)
            write(f"disk_single_{t}K", "    scattering single\n" + disk, t)
            write(f"disk_multi_{t}K", "    scattering multiple\n" + disk, t)


def read_extrap(path):
    return [float(l.split()[3]) for l in open(path) if len(l.split()) >= 4 and not l.startswith("#")]


def stats(name, eng, ref, scale, tol):
    d = sorted(abs(a - b) / s for a, b, s in zip(eng, ref, scale))
    med, p90, mx = d[len(d) // 2], d[int(0.9 * len(d))], d[-1]
    ok = p90 <= tol
    print("  %-3s %d energies: |AZURE2 - SAMMY| / Y  median %.2e, 90th percentile %.2e, max %.2e (90th percentile "
          "tol %.0e): %s" % (name, len(d), med, p90, mx, tol, "ok" if ok else "FAIL"))
    return ok


def compare(sammy, col, y0x, y1x, y2x, tol, y0max=None):
    """Y0, Y1, Y2 and Y of the engine (from the y0, single and multi runs) against SAMMY's columns col..col+2."""
    s = read_sammy(sammy)
    y0, y01, y012 = read_extrap(y0x), read_extrap(y1x), read_extrap(y2x)
    if not (len(s) == len(y0) == len(y01) == len(y012)):
        print("row counts differ: SAMMY %d, engine %d %d %d" % (len(s), len(y0), len(y01), len(y012)))
        return 1
    # SAMMY normalizes "as cross section": Y / n
    sy0 = [N * r[col] for r in s]
    sy1 = [N * r[col + 1] for r in s]
    sy2 = [N * r[col + 2] for r in s]
    tot = [a + b + c for a, b, c in zip(sy0, sy1, sy2)]
    e1 = [b - a for a, b in zip(y0, y01)]
    e2 = [c - b for b, c in zip(y01, y012)]
    ok = stats("Y0", y0, sy0, tot, tol)
    ok &= stats("Y1", e1, sy1, tot, tol)
    ok &= stats("Y2", e2, sy2, tot, tol)
    ok &= stats("Y", y012, tot, tot, tol)
    if y0max is not None:
        worst = max(abs(a - b) / t for a, b, t in zip(y0, sy0, tot))
        good = worst <= y0max
        ok &= good
        print("  Y0 at every energy: max |AZURE2 - SAMMY| / Y %.2e (tol %.0e): %s" % (worst, y0max, "ok" if good else "FAIL"))
    return 0 if ok else 1


def reference_disk(original, *runs):
    """sammy_tr039_disk.dat: SAMMY's terms on the refined grid of the finite-disk cases, at the case's energies and the
    refined grid's lowest energy.  runs: the SAM012.DAT of 1cl, 2cl, 1il, 2il at 300 K, then the same at 0 K."""
    def load(path):
        out = {}
        for line in open(path).readlines()[2:]:
            f = line.split()
            out[round(float(f[0]), 2)] = (f[0], f[1:4])
        return out
    o = load(original)
    r = [load(x) for x in runs]
    keep = sorted(set(o) | {min(r[0])})
    assert all(k in x for x in r for k in keep)
    print("# SAMMY 2 test case tr039, the finite disk (input t039h_1cl.inp of tr039b: THSAMP 0.58 cm, XSAMP 2.1 cm,")
    print("# XBEAM 1.8 cm), with SAMMY's Q table refined from the case's NTHETA 128, NXTPT = MXTPT = 32 to 256, 256, 256")
    print("# (the case's table puts the disk's part of Y1 1.1 % (median) above the converged value) and its ln(N sigma)")
    print("# limits widened from [-4.85, 4.00] to [-5.00, 4.50] (the 2cl run on the refined grid needs 4.26), 'normalize as")
    print("# cross section rather than yield' (Y / n), 'do not solve bayes equations', 'print multiple scattering")
    print("# corrections' (SAM012.DAT), n = 0.0382 atoms/b, on a refined grid (the data file t039_1c.dat with three points")
    print("# added between neighbours, points every 2 eV from alpha^2 E_min = 114836.5 eV, EMIN 114000 eV).  The same")
    print("# input with 'double' + 'file with edge effects already exists' (2cl, the 1cl run's SAMMY.SSM), with")
    print("# 'infinite slab' (1il) and with both (2il).  Per temperature: Y0 Y1 Y2 of the disk (Y1 of 1cl, Y2 of 2cl),")
    print("# then Y1 Y2 of the infinite slab (1il, 2il); 300 K ('use free gas model of doppler broadening') then TEMP = 0.")
    print("# E_lab(eV)  [Y0 Y1disk Y2disk Y1slab Y2slab]/n at 300 K, the same at 0 K")
    for k in keep:
        cols = []
        for t in (0, 4):
            h, l, c, f = r[t][k][1], r[t + 1][k][1], r[t + 2][k][1], r[t + 3][k][1]
            cols += [h[0], h[1], l[2], c[1], f[2]]
        print(r[0][k][0], " ".join(cols))


def compare_disk(sammy, col, y0x, sx, mx, dsx, dmx, tol):
    """The disk against SAMMY's finite-disk runs: Y0, Y1 (disk single - y0), Y2 (disk multi - disk single), Y, and the
    disk's parts Y1c (disk single - slab single) and Y2c (the same for Y2), relative to Y.  col: 1 (300 K) or 6 (0 K)."""
    s = read_sammy(sammy)
    v = [read_extrap(x) for x in (y0x, sx, mx, dsx, dmx)]
    if any(len(x) != len(s) for x in v):
        print("row counts differ")
        return 1
    y0, s1, m2, d1, d2 = v
    sy = [[N * r[col + i] for r in s] for i in range(5)]      # Y0, Y1disk, Y2disk, Y1slab, Y2slab
    tot = [a + b + c for a, b, c in zip(sy[0], sy[1], sy[2])]
    ok = stats("Y0", y0, sy[0], tot, tol)
    ok &= stats("Y1", [b - a for a, b in zip(y0, d1)], sy[1], tot, tol)
    ok &= stats("Y2", [b - a for a, b in zip(d1, d2)], sy[2], tot, tol)
    ok &= stats("Y", d2, tot, tot, tol)
    ok &= stats("Y1c", [b - a for a, b in zip(s1, d1)], [b - a for a, b in zip(sy[3], sy[1])], tot, tol)
    ok &= stats("Y2c", [(d - c) - (b - a) for a, b, c, d in zip(s1, m2, d1, d2)],
                [b - a for a, b in zip(sy[4], sy[2])], tot, tol)
    return 0 if ok else 1


def y1check(sammy, y0x, y1x, energies, tol, disk=None):
    """Y1 at 0 K at the given energies by an independent quadrature (this file's own Reich-Moore in SAMMY's lab
    convention, the elastic distribution from U directly, scipy quad on the exact cross sections at E'), against the
    engine (single - y0) and against SAMMY: where the two differ, which one is right.  disk: (thickness, sample
    radius, R0) -- the truth's three-dimensional edge term added, against SAMMY's 1cl column of sammy_tr039_disk.dat."""
    import cmath
    from scipy import integrate, special
    import truth
    res = []
    for row in PAR.strip().split("\n"):
        e, gg, gn, grp = row.split()
        res.append((float(e), float(gg) * 1e-3, float(gn) * 1e-3, int(grp)))   # eV
    A = MT / MN

    def k(e):
        return math.sqrt(2 * MN * MT / (MN + MT) * UCONV * 1e6 * e * F) / (HBARC * 1e6)

    def ps(l, rho):
        r2 = rho * rho
        phi = rho - [0, math.atan(rho), math.atan(3 * rho / (3 - r2)), math.atan(rho * (15 - r2) / (15 - 6 * r2))][l]
        return penetrability(l, rho), phi

    def u(e):
        out = {}
        for g, (J, pi, l) in GROUPS.items():
            p, phi = ps(l, k(e) * RADII[l])
            r = sum(gn / (2 * ps(l, k(abs(e0)) * RADII[l])[0]) / (e0 - e - 0.5j * gg) for e0, gg, gn, grp in res if grp == g)
            out[(l, J)] = cmath.exp(-2j * phi) * (1 + 1j * p * r) / (1 - 1j * p * r)
        for l in range(4):
            for J in (l - 0.5, l + 0.5):
                if J > 0 and (l, J) not in out:
                    out[(l, J)] = cmath.exp(-2j * ps(l, k(e) * RADII[l])[1])
        return out
    cache = {}

    def xs(e):
        if e not in cache:
            c = math.pi / k(e) ** 2 * 0.01
            sc = st = 0.0
            for (l, J), x in u(e).items():
                g = (2 * J + 1) / 2
                sc += c * g * (1 - abs(x) ** 2)
                st += 2 * c * g * (1 - x.real)
            cache[e] = (sc, st)
        return cache[e]

    def lab(e, mu):
        sin2 = 1 - mu * mu
        r = math.sqrt(A * A - sin2)
        x = (mu * r - sin2) / A
        uu = u(e)
        a = b = 0j
        for l in range(4):
            up, um = uu[(l, l + 0.5)], uu[(l, l - 0.5)] if l > 0 else 1.0
            pl = special.eval_legendre(l, x)
            a += ((l + 1) * (up - 1) + l * (um - 1)) * pl
            if l > 0:
                b += (up - um) * math.sqrt(max(0.0, 1 - x * x)) * l * (x * pl - special.eval_legendre(l - 1, x)) / (x * x - 1)
        f = 1 / (2j * k(e))
        return 0.01 * (abs(f * a) ** 2 + abs(f * b) ** 2) * (2 * mu + (mu * mu + A * A - sin2) / r) / A

    def eps(mu):
        return ((mu + math.sqrt(A * A - 1 + mu * mu)) / (1 + A)) ** 2

    def y1(e):
        st = xs(e)[1]
        alpha = ((A - 1) / (A + 1)) ** 2
        pts = [0.0]
        for e0, _, _, _ in res:
            if alpha * e < e0 < e:
                q = math.sqrt(e0 / e) * (1 + A)
                pts.append((q * q - A * A + 1) / (2 * q))
        tot = 0.0
        for lo, hi in ((-1.0, 0.0), (0.0, 1.0)):
            inner = sorted(p for p in pts if lo < p < hi)
            f = lambda mu: lab(e, mu) * xs(e * eps(mu))[0] / xs(e * eps(mu))[1] * truth.G(N, st, xs(e * eps(mu))[1], mu)
            tot += integrate.quad(f, lo, hi, points=inner or None, limit=5000, epsabs=0, epsrel=1e-10)[0]
            if disk:
                g = lambda mu: lab(e, mu) * xs(e * eps(mu))[0] / xs(e * eps(mu))[1] * truth.edge_q(
                    N, st, xs(e * eps(mu))[1], mu, disk)
                free = disk[0] / math.hypot(disk[0], disk[1] - disk[2])
                cut = sorted(set(inner) | {x for x in (-free, free) if lo < x < hi})
                tot += integrate.quad(g, lo, hi, points=cut or None, limit=5000, epsabs=0, epsrel=1e-7)[0]
        return 2 * math.pi * tot
    ref = read_sammy(sammy)
    y0, y01 = read_extrap(y0x), read_extrap(y1x)
    ok = True
    for want in energies:
        i = min(range(len(ref)), key=lambda j: abs(ref[j][0] - want))
        e = ref[i][0]
        t = y1(e)
        eng, sam = y01[i] - y0[i], N * ref[i][7 if disk else 5]
        good = abs(eng / t - 1) <= tol
        ok &= good
        print("  Y1 at %.1f eV: independent %.6e, AZURE2 %.6e (%+.1e), SAMMY %.6e (%+.1e): %s" %
              (e, t, eng, eng / t - 1, sam, sam / t - 1, "ok" if good else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    if sys.argv[1] == "reference":
        reference(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1] == "project":
        project(sys.argv[3], sys.argv[2])
    elif sys.argv[1] == "reference_disk":
        reference_disk(*sys.argv[2:11])
    elif sys.argv[1] == "compare_disk":
        sys.exit(compare_disk(sys.argv[2], int(sys.argv[3]), *sys.argv[4:9], float(sys.argv[9])))
    elif sys.argv[1] == "y1check_disk":
        sys.exit(y1check(sys.argv[2], sys.argv[3], sys.argv[4], [float(x) for x in sys.argv[6:]], float(sys.argv[5]),
                         (0.58, 2.1, 1.8)))
    elif sys.argv[1] == "y1check":
        sys.exit(y1check(sys.argv[2], sys.argv[3], sys.argv[4], [float(x) for x in sys.argv[6:]], float(sys.argv[5])))
    else:
        sys.exit(compare(sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5], sys.argv[6], float(sys.argv[7]),
                         float(sys.argv[8]) if len(sys.argv) > 8 else None))
