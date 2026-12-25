#!/usr/bin/env python3
"""Models for tests/sample_mixture_doppler, built at run time (check.sh) into a work directory (project format 3).

Two compound nuclei in one project, a heavy and a light target: n + 238U (the levels of tests/doppler_low_energy:
the ENDF/B-VIII resonances at E_n = 6.674 and 20.871 eV, and one invented at 2000 eV) and n + 12C with two invented
narrow s-wave levels at 11.5 and 2030 eV (12C has none there; the engine does not care, and a light nucleus next to a
heavy one makes the Doppler widths differ by sqrt(238/12) = 4.5).  Formal Reich-Moore (use_rmc=1, use_brune=0,
transform=0): gamma_n = sqrt(Gamma_n/2P(E_r)), gamma_g = sqrt(Gamma_g/2), MeV^1/2, so a transmission's cross section
is the total with capture.

A sample target S of thickness N atoms/b holds both nuclei (isotope 238U W_U, isotope 12C W_C, isotope_sum none), and
a transmission of it is the reaction "238U(n,n)238U + 12C(n,n)12C".  LOW: energies around the three eV resonances
(free-gas Doppler alone; a beam spread is refused below 1 keV).  HIGH: around the two keV resonances (Doppler, then a
Gaussian beam spread or a time-of-flight resolution).

  mix_low            the mixture, Doppler 300 K
  u_low, c_low       one nucleus each on a sample N W_k thick, Doppler 300 K (the tested one-nucleus path)
  c_bare             sigma_total of n + 12C on a fine grid around 11.5 eV, no effect (for the free-gas integral)
  swap_low           the two terms in the other order, 12C the active nucleus
  zero_low           the mixture with the 12C abundance 0 and 238U 1;  u_full_low: 238U alone, N thick
  mix_gauss          HIGH, Doppler + a Gaussian beam spread SIGMA_LAB;  mix_udr: Doppler + a rectangular channel in time
                     (nine of the HIGH energies: a time-of-flight fold takes a second per point)
  u_fine, c_fine     one nucleus each, Doppler alone, on a fine grid around the keV resonances (T of the mixture =
                     their product, which the test folds itself)
  swap_gauss, zero_gauss, u_full_gauss    as the LOW ones, under the Gaussian
  mix_plain_gauss    the mixture under the Gaussian without Doppler;  u_plain_fine, c_plain_fine  its fine curves
  grad               data sets (LOW Doppler; HIGH Doppler + Gaussian) with every width, the thicknesses, the 12C
                     abundances and the temperatures free, for the gradient check.  The level energies stay fixed: the
                     check's difference step is wider than an eV level (for one nucleus as well; the analytic
                     derivative was compared with a 0.5 meV central difference by hand, README.md)

    python3 make_models.py <workdir>
"""
import math
import os
import sys

MN = 1.00866491595
UCONV, HBARC = 931.49410242, 197.3269804
NUCLEI = {
    # name: (target mass, compound mass, Z, channel radius fm, elastic pair key, capture pair key)
    "238U": (238.050786936, 239.054292048, 92, 9.42848, 1, 2),
    "12C": (12.0, 13.00335483507, 6, 3.6, 3, 4),
}
# E_lab (eV), Gamma_gamma, Gamma_n (eV, lab)
RES = {
    "238U": [(6.674, 23.0e-3, 1.493e-3), (20.871, 22.9e-3, 10.26e-3), (2000.0, 23.0e-3, 0.6)],
    "12C": [(11.5, 5.0e-3, 4.0e-3), (2030.0, 0.1, 1.5)],
}
N_LOW, N_HIGH = 4.0e-4, 4.0e-3          # atoms/b
W = {"238U": 0.6, "12C": 0.4}
T_K = 300.0
SIGMA_LAB = 3.0e-6                      # MeV: Gaussian beam spread
FLIGHT_PATH, CHANNEL_NS = 20.0, 100.0   # m, ns: a rectangular channel in time (0.62 % of E at 2 keV)


def frange(lo, hi, step):
    return [round(lo + step * i, 9) for i in range(int(round((hi - lo) / step)) + 1)]


E_LOW = sorted(set(frange(6.0, 6.4, 0.1) + frange(6.44, 6.90, 0.02) + frange(7.0, 10.0, 0.5) + frange(10.3, 12.7, 0.08) +
                   frange(13.0, 20.0, 1.0) + frange(20.4, 21.3, 0.04) + [21.6, 22.0]))
E_HIGH = frange(1975.0, 2055.0, 2.5)
E_UDR = [1985.0, 1995.0, 2000.0, 2005.0, 2015.0, 2025.0, 2030.0, 2035.0, 2045.0]
E_FINE = frange(1940.0, 2090.0, 0.1)
E_CBARE = sorted(set(frange(8.5, 14.5, 0.01) + frange(11.2, 11.8, 0.0005)))
E_GRAD_LOW = [6.6, 6.674, 6.75, 11.3, 11.5, 11.7, 20.8, 20.871]
E_GRAD_HIGH = [1998.0, 2002.0, 2026.0, 2030.0, 2036.0]


def levels(free=False):
    out, lid = [], 0
    for name, (mt, mc, z, a, kel, kcap) in NUCLEI.items():
        s = (MN + mt - mc) * UCONV
        f = mt / (mt + MN)
        for er, gg, gn in RES[name]:
            lid += 1
            ecm = er * f * 1e-6
            mu = MN * mt / (MN + mt) * UCONV
            p = math.sqrt(2.0 * mu * ecm) / HBARC * a
            g_n = math.sqrt(gn * f * 1e-6 / (2.0 * p))
            g_g = math.sqrt(gg * f * 1e-6 / 2.0)
            fix = 0 if free else 1   # the widths' fix flag; the energies are fixed in every model
            out.append(f"0.5 1 {s + ecm:.14g} 1 1 {kel} 1 0 {lid} 1 {fix} {g_n:.12g} 0.5 1 0 1 0 {MN} {mt} 0 {z} "
                       f"{s:.12g} {s:.12g} 0 0 0.0 0 {a} 0 0 0")
            out.append(f"0.5 1 {s + ecm:.14g} 1 1 {kcap} 1 2 {lid} 1 {fix} {g_g:.12g} 1 1 0.5 -1 0 0 {mc} 0 {z} "
                       f"{s:.12g} 0 0 0 0.0 10 0 0 0 0")
    return out


def elist(energies_ev):
    return "list " + " ".join("%.10g" % (e * 1e-6) for e in energies_ev) + " MeV lab"


def reaction(nuclei):
    return " + ".join("%s(n,n)%s" % (n, n) for n in nuclei)


def extrapolation(name, nuclei, energies, quantity="transmission", target="S", beam=None, detector=None, points=400):
    lines = ["extrapolation " + name, "    reaction " + reaction(nuclei), "    quantity " + quantity,
             "    unit " + ("1" if quantity == "transmission" else "b"), "    energies " + elist(energies)]
    if target:
        lines.append("    target " + target)
    if beam:
        lines.append("    beam " + beam)
    if detector:
        lines.append("    detector " + detector)
    if target and points:
        lines.append("    quadrature points %d" % points)
    return "\n".join(lines) + "\n\n"


def dataset(name, nuclei, dat, target, beam=None, points=100):
    lines = ["dataset " + name, "    reaction " + reaction(nuclei), "    quantity transmission", "    unit 1",
             "    file data/" + dat, "    columns E_lab[MeV] _ value error", "    norm 1 fixed", "    target " + target]
    if beam:
        lines.append("    beam " + beam)
    lines.append("    quadrature points %d" % points)
    return "\n".join(lines) + "\n\n"


def sample(name, n, weights, doppler="fixed", n_form="fixed", w_form="fixed", active=None, rows=None):
    """A sample n atoms/b thick; weights {nucleus: abundance} (one nucleus: no isotope lines)."""
    nuclei = list(weights)
    lines = ["target " + name, "    kind sample", "    active " + (active or nuclei[0]),
             "    areal_density %.10g atoms/b %s" % (n, n_form)]
    if doppler:
        lines.append("    doppler free_gas %g K %s" % (T_K, doppler))
    if rows:
        lines.append("    doppler_rows %g" % rows)
    if len(nuclei) > 1:
        for k, nuc in enumerate(nuclei):
            lines.append("    isotope %s %.10g %s" % (nuc, weights[nuc], w_form if k else "fixed"))
        lines.append("    isotope_sum none")
    return "\n".join(lines) + "\n\n"


BEAM = "beam B\n    spread %.9g MeV lab\n\n" % SIGMA_LAB
DETECTOR = ("detector R\n    udr file udr_delta.dat flight_path %g m burst 0 ns channel %g ns centred yes\n\n"
            % (FLIGHT_PATH, CHANNEL_NS))


def project(work, name, data="", extrapolations="", targets="", free=False):
    text = ("<config>\ntrue\noutput/\nchecks/\n" + "none\n" * 8 + "format=3\nuse_rmc=1\nuse_brune=0\ntransform=0\n"
            "</config>\n<levels>\n" + "\n".join(levels(free)) + "\n</levels>\n<data>\n" + data +
            "</data>\n<extrapolations>\n" + extrapolations + "</extrapolations>\n<targets>\n" + targets + "</targets>\n")
    with open(os.path.join(work, name + ".azr"), "w") as f:
        f.write(text)


def main(work):
    os.makedirs(os.path.join(work, "data"), exist_ok=True)
    both, swapped = ["238U", "12C"], ["12C", "238U"]
    one = {k: {k: 1.0} for k in W}
    zero = {"238U": 1.0, "12C": 0.0}

    def x(nuclei, energies, **kw):
        return extrapolation("x", nuclei, energies, **kw)

    # LOW: Doppler alone
    project(work, "mix_low", extrapolations=x(both, E_LOW), targets=sample("S", N_LOW, W))
    project(work, "u_low", extrapolations=x(["238U"], E_LOW), targets=sample("S", N_LOW * W["238U"], one["238U"]))
    project(work, "c_low", extrapolations=x(["12C"], E_LOW), targets=sample("S", N_LOW * W["12C"], one["12C"]))
    project(work, "c_bare", extrapolations=x(["12C"], E_CBARE, quantity="sigma_total", target=None))
    project(work, "swap_low", extrapolations=x(swapped, E_LOW),
            targets=sample("S", N_LOW, {k: W[k] for k in swapped}))
    project(work, "zero_low", extrapolations=x(both, E_LOW), targets=sample("S", N_LOW, zero))
    project(work, "u_full_low", extrapolations=x(["238U"], E_LOW), targets=sample("S", N_LOW, one["238U"]))
    # HIGH: Doppler, then a resolution
    project(work, "mix_gauss", extrapolations=x(both, E_HIGH, beam="B"), targets=sample("S", N_HIGH, W) + BEAM)
    project(work, "mix_udr", extrapolations=x(both, E_UDR, detector="R"), targets=sample("S", N_HIGH, W) + DETECTOR)
    project(work, "u_fine", extrapolations=x(["238U"], E_FINE), targets=sample("S", N_HIGH * W["238U"], one["238U"]))
    project(work, "c_fine", extrapolations=x(["12C"], E_FINE), targets=sample("S", N_HIGH * W["12C"], one["12C"]))
    project(work, "swap_gauss", extrapolations=x(swapped, E_HIGH, beam="B"),
            targets=sample("S", N_HIGH, {k: W[k] for k in swapped}) + BEAM)
    project(work, "zero_gauss", extrapolations=x(both, E_HIGH, beam="B"), targets=sample("S", N_HIGH, zero) + BEAM)
    project(work, "u_full_gauss", extrapolations=x(["238U"], E_HIGH, beam="B"),
            targets=sample("S", N_HIGH, one["238U"]) + BEAM)
    # HIGH with doppler_rows: the broadened values at N energies per Doppler width instead of at every node
    for n in (4, 8, 64):
        project(work, "mix_gauss_r%d" % n, extrapolations=x(both, E_HIGH, beam="B"),
                targets=sample("S", N_HIGH, W, rows=n) + BEAM)
    project(work, "mix_udr_r64", extrapolations=x(both, E_UDR, detector="R"),
            targets=sample("S", N_HIGH, W, rows=64) + DETECTOR)
    for n in (8, 64):
        project(work, "u_full_gauss_r%d" % n, extrapolations=x(["238U"], E_HIGH, beam="B"),
                targets=sample("S", N_HIGH, one["238U"], rows=n) + BEAM)
    project(work, "rows_no_doppler", extrapolations=x(both, E_HIGH, beam="B"),
            targets=sample("S", N_HIGH, W, doppler=None).replace("    isotope_sum", "    doppler_rows 16\n    isotope_sum") + BEAM)
    # HIGH without Doppler: the Gaussian alone on the mixture (the terms' values interpolated onto common rows)
    project(work, "mix_plain_gauss", extrapolations=x(both, E_HIGH, beam="B"),
            targets=sample("S", N_HIGH, W, doppler=None) + BEAM)
    project(work, "u_plain_fine", extrapolations=x(["238U"], E_FINE, points=0),
            targets=sample("S", N_HIGH * W["238U"], one["238U"], doppler=None))
    project(work, "c_plain_fine", extrapolations=x(["12C"], E_FINE, points=0),
            targets=sample("S", N_HIGH * W["12C"], one["12C"], doppler=None))
    # gradient check
    for dat, energies in (("low.dat", E_GRAD_LOW), ("high.dat", E_GRAD_HIGH)):
        with open(os.path.join(work, "data", dat), "w") as f:
            for e in energies:
                f.write("%.10e 0 0.8 0.02\n" % (e * 1e-6))
    project(work, "grad",
            data=dataset("lo", both, "low.dat", "SL") + dataset("hi", both, "high.dat", "SH", "B"),
            targets=(sample("SL", N_LOW, W, doppler="fit", n_form="fit", w_form="fit") +
                     sample("SH", N_HIGH, W, doppler="fit", n_form="fit", w_form="fit") + BEAM), free=True)
    project(work, "grad_rows",
            data=dataset("lo", both, "low.dat", "SL") + dataset("hi", both, "high.dat", "SH", "B"),
            targets=(sample("SL", N_LOW, W, doppler="fit", n_form="fit", w_form="fit") +
                     sample("SH", N_HIGH, W, doppler="fit", n_form="fit", w_form="fit", rows=16) + BEAM), free=True)


if __name__ == "__main__":
    main(sys.argv[1])
