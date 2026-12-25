#!/usr/bin/env python3
"""pyazr.resolution_orela: SAMMY's ORELA resolution function as a UDR table (docs/upgrade/orela_resolution.md).

Without the engine: each component against its closed form (unit integral, mean, variance), the limits (no burst, no
channel, one component alone, a vanishing component), the convolution against the sum of the components' means and
variances and against an independent FFT convolution, the cell-averaged table, the interpolation between blocks, the
file and the ORRES lines, the refusals, and pinned values of the water-moderator case of SAMMY's test tr021 (computed
by this module; they agree with SAMMY's own listing to 6e-8, section 4 of the note).

Through the engine, on the 17O(n,alpha) model of tests/udr_low_energy with points
on its two resonances near 0.19 and 0.25 MeV and a 7 m flight path:
 (a) a channel width alone, written by this module, against the engine's own rectangular channel of the same width
     and against the mean of the unfolded cross section over the channel; burst + channel in one table against the
     burst's table under the engine's channel;
 (b) burst + water moderator + lithium glass + channel against a fold done here, in numpy, of the engine's unfolded
     cross section (computed on a fine grid) with the function at each point's energy.

Needs the compiled module (pyazr does not import without it) and skips without it.

Run from anywhere:  python3 tests/pyazr/resolution_orela_test.py
"""
import math
import os
import re
import shutil
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)

try:
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    from pyazr import Project, Session  # noqa: E402
    from pyazr import _azure2  # noqa: F401
    from pyazr import resolution_orela as ro  # noqa: E402
    from pyazr.errors import DomainError  # noqa: E402
except Exception as err:
    print(f"skip: pyazr not importable ({type(err).__name__}: {err})")
    sys.exit(77)

failures = []


def check(name, ok, detail=""):
    print(("  ok    " if ok else "  FAIL  ") + name + (f"  [{detail}]" if detail != "" else ""))
    if not ok:
        failures.append(name)


def moments(delay, r):
    """Integral, mean and variance of a tabulated function (uniform grid; its values are cell averages)."""
    step = delay[1] - delay[0]
    norm = float(np.sum(r) * step)
    mean = float(np.sum(delay * r) * step / norm)
    return norm, mean, float(np.sum((delay - mean) ** 2 * r) * step / norm) - step * step / 12.0


def refused(call):
    try:
        call()
    except DomainError as err:
        return all(part and part in str(err) for part in (err.what, err.allowed))
    return False


E = 180000.0                                  # eV
b = float(ro.neutron_velocity(E))             # mm / microsecond
LITHIUM = ro.LithiumGlassDetector(d=5.0, f=0.392235, g=1.009)
WATER = ro.WaterModerator(0.2, 0.0, 0.0, m=4)
TANTALUM = ro.TantalumTarget(a=0.2, w=0.079, x1=0.010, x2=0.050, x3=0.090, x0=0.040, alpha=1.0)
SIGMA = [(1.0e3, 27.0), (1.0e5, 18.5), (2.0e5, 14.8), (1.0e6, 7.3)]
NE110 = ro.Ne110Detector(thickness=10.0, cross_section=SIGMA)

# --- 1. components against closed forms ------------------------------------------------------------------------------
print("components")
check("neutron velocity: t = 72.298 L / sqrt(E) microseconds (L in m, E in eV)",
      abs(1.0e3 / float(ro.neutron_velocity(1.0)) - 72.298) < 2e-3, 1.0e3 / float(ro.neutron_velocity(1.0)))
expect = {}   # name -> (mean, variance) in microseconds
p, c = 1.775e-3, 7.179e-3
expect["burst"] = (ro.OrelaResolution(burst=1.775), p / 2, p * p / 12)
expect["channel"] = (ro.OrelaResolution(channel=7.179), c / 2, c * c / 12)
a = b / 0.2
expect["water moderator"] = (ro.OrelaResolution(source=WATER), 5 / a, 5 / a ** 2)
d, f, g = 5.0e-3, 392.235, 1.009
amp = f / (1 + g * f * d)
m1 = amp * (g * d * d / 2 + d / f + 1 / f ** 2)
m2 = amp * (g * d ** 3 / 3 + d * d / f + 2 * d / f ** 2 + 2 / f ** 3)
expect["lithium glass"] = (ro.OrelaResolution(detector=LITHIUM), m1, m2 - m1 * m1)
dn, fn = 10.0 / b, 0.0047 * (18.5 + (14.8 - 18.5) * 0.8) * b
en = math.exp(-fn * dn)
m1 = 1 / fn - dn * en / (1 - en)
m2 = 2 / fn ** 2 - en * (dn * dn + 2 * dn / fn) / (1 - en)
expect["NE110"] = (ro.OrelaResolution(detector=NE110), m1, m2 - m1 * m1)
for name, (res, mean, var) in expect.items():
    norm, tmean, tvar = moments(*res.table(E, 2001))
    check(f"{name} alone: mean() = the closed form (1e-12); the table's integral 1 (1e-9), its mean (1e-5) and "
          "variance (1e-4)", abs(norm - 1) < 1e-9 and abs(tmean / mean - 1) < 1e-5 and abs(tvar / var - 1) < 1e-4 and
          abs(res.mean(E) / mean - 1) < 1e-12, (res.mean(E) / mean - 1, norm - 1, tmean / mean - 1, tvar / var - 1))
x = np.linspace(0.0, 30.0, 61)
cdf = 1 - np.exp(-x) * sum(x ** k / math.factorial(k) for k in range(5))
got = ro.OrelaResolution(source=WATER).cumulative(E, x / a)
check("water moderator: cumulative = the incomplete gamma function P(5, a t) (1e-12)",
      float(np.max(np.abs(got - cdf))) < 1e-12, float(np.max(np.abs(got - cdf))))
flat = ro.OrelaResolution(source=ro.TantalumTarget(a=0.0, w=0.0, x1=1.0, x2=2.0, x3=5.0, x0=0.0, alpha=0.0))
norm, tmean, tvar = moments(*flat.table(E, 2001))
check("tantalum, a = 0 and alpha = 0: the square on (x1, x3)/b",
      abs(norm - 1) < 1e-9 and abs(tmean * b / 3.0 - 1) < 1e-6 and abs(tvar * b * b / (16 / 12) - 1) < 1e-5,
      (norm - 1, tmean * b / 3.0 - 1, tvar * b * b * 12 / 16 - 1))
expo = ro.OrelaResolution(source=ro.TantalumTarget(a=0.3, w=0.05, x1=2.0, x2=2.0, x3=2.0, x0=2.0, alpha=1.0))
norm, tmean, tvar = moments(*expo.table(E, 4001))
check("tantalum, x1 = x2 = x3: the exponential from x3, mean x3 + 1/w (SAMMY's T2b for that case)",
      abs(norm - 1) < 1e-9 and abs(tmean * b / 22.0 - 1) < 1e-6 and abs(tvar * b * b / 400.0 - 1) < 1e-4,
      (norm - 1, tmean * b / 22.0 - 1, tvar * b * b / 400.0 - 1))
tk = ro.OrelaResolution(source=TANTALUM)._kernel(E).source
grid = np.linspace(tk.lo, tk.hi, 2000001)
vals = tk.pdf(grid)
brute = float(np.sum(0.5 * (vals[1:] + vals[:-1])) * (grid[1] - grid[0]))
gauss = 0.5 * math.sqrt(math.pi) / tk.a * (math.erf(tk.a * (tk.x3 - tk.x0)) - math.erf(tk.a * (tk.x1 - tk.x0)))
check("tantalum: its closed-form normalisation against a trapezoid sum (1e-6)", abs(brute - 1) < 1e-6, brute - 1)
ts = ro.OrelaResolution(source=ro.TantalumTarget(0.2, 0.079, 0.010, 0.050, 0.090, 0.040, 1.0, u_height="sammy"))
ks = ts._kernel(E).source
check("tantalum, u_height='sammy': the weight of u is 1/(a (x3 - x1)) of the manual's, the rest unchanged",
      abs((ks.norm - (tk.norm - gauss)) / gauss * tk.a * (tk.x3 - tk.x1) - 1) < 1e-12 and
      abs(ks.mean / 1.5527e-3 - 1) < 1e-4, (ks.norm, ks.mean))

# --- 2. the convolution ----------------------------------------------------------------------------------------------
print("convolution")
t = np.linspace(-1e-3, 10e-3, 221)
trap = ro.OrelaResolution(burst=1.775, channel=7.179)
want = (np.clip(t, 0, None) - np.clip(t - p, 0, None) - np.clip(t - c, 0, None) + np.clip(t - p - c, 0, None)) / (p * c)
diff = float(np.max(np.abs(trap.density(E, t) - want))) * c
check("burst * channel = the trapezoid (1e-12 of its height)", diff < 1e-12, diff)
for label, source, detector in (("water + lithium glass", WATER, LITHIUM),
                                ("tantalum + lithium glass", TANTALUM, LITHIUM),
                                ("water + NE110", WATER, NE110), ("tantalum + NE110", TANTALUM, NE110)):
    res = ro.OrelaResolution(burst=1.775, channel=7.179, source=source, detector=detector)
    parts = [ro.OrelaResolution(burst=1.775), ro.OrelaResolution(channel=7.179), ro.OrelaResolution(source=source),
             ro.OrelaResolution(detector=detector)]
    pm = [moments(*q.table(E, 2001)) for q in parts]
    norm, tmean, tvar = moments(*res.table(E, 2001))
    mean, var = sum(q[1] for q in pm), sum(q[2] for q in pm)
    check(f"{label}: integral 1 (1e-9); mean and variance = the sums over the four components (1e-5, 5e-5)",
          abs(norm - 1) < 1e-9 and abs(tmean / mean - 1) < 1e-5 and abs(tvar / var - 1) < 5e-5 and
          abs(res.mean(E) / mean - 1) < 1e-5, (norm - 1, tmean / mean - 1, tvar / var - 1))
    # an independent convolution: the four densities sampled at 2^18 midpoints and multiplied in Fourier space
    kernel = res._kernel(E)
    n = 2 ** 18
    h = kernel.hi / n
    mid = (np.arange(n) + 0.5) * h
    comps = [np.where(mid < w, 1.0 / w, 0.0) for w in kernel.widths]
    comps += [kernel.detector.anti(0, mid), kernel.source.pdf(mid)]
    prod = np.fft.rfft(comps[0], 2 * n)
    for comp in comps[1:]:
        prod = prod * np.fft.rfft(comp, 2 * n) * h
    conv = np.fft.irfft(prod, 2 * n)[:n]
    tt = np.linspace(0.0, kernel.hi, 400)
    diff = float(np.max(np.abs(res.density(E, tt) - np.interp(tt, mid + 1.5 * h, conv))) / np.max(conv))
    check(f"{label}: density = an FFT convolution of the sampled components (5e-4 of the peak)", diff < 5e-4, diff)
    edges = np.linspace(0.0, kernel.hi, 2001)
    cum = res.cumulative(E, edges)
    centre = 0.5 * (edges[1:] + edges[:-1])
    dens = res.density(E, centre)
    diff = float(np.max(np.abs(np.diff(cum) / (edges[1] - edges[0]) - dens)) / np.max(dens))
    check(f"{label}: differences of the cumulative distribution = the density (1e-4 of the peak)", diff < 1e-4, diff)
full = ro.OrelaResolution(burst=1.775, channel=7.179, source=WATER, detector=LITHIUM)
tt = np.linspace(0.0, full.support(E), 300)
ref = full.density(E, tt)
tiny = [("burst", ro.OrelaResolution(burst=1e-7, channel=7.179, source=WATER, detector=LITHIUM),
         ro.OrelaResolution(channel=7.179, source=WATER, detector=LITHIUM)),
        ("channel", ro.OrelaResolution(burst=1.775, channel=1e-7, source=WATER, detector=LITHIUM),
         ro.OrelaResolution(burst=1.775, source=WATER, detector=LITHIUM)),
        ("detector thickness", ro.OrelaResolution(burst=1.775, channel=7.179, source=WATER,
                                                  detector=ro.Ne110Detector(1e-6, SIGMA)),
         ro.OrelaResolution(burst=1.775, channel=7.179, source=WATER))]
for label, small, zero in tiny:
    diff = float(np.max(np.abs(small.density(E, tt) - zero.density(E, tt))) / np.max(ref))
    check(f"a vanishing {label} = none (1e-5 of the peak)", diff < 1e-5, diff)
stepped = ro.OrelaResolution(burst=1.775, channel=[(1.0e5, 3.0), (2.0e5, 7.179), (1.0e6, 20.0)], source=WATER,
                             detector=LITHIUM)
check("channel width by energy region: the first row with E <= its energy, the last row above them all",
      [stepped.channel_width(e) for e in (5e4, 1e5, 1.5e5, 2e5, 5e5, 2e6)] == [3.0, 3.0, 7.179, 7.179, 20.0, 20.0] and
      float(np.max(np.abs(stepped.density(E, tt) - ref))) == 0.0)

# --- 3. the table, the file, the ORRES lines -------------------------------------------------------------------------
print("table and file")
# the water-moderator case of SAMMY's test tr021 at 180 keV: delays (microseconds) and this module's densities
PINNED = [(0.002, 1.744213273e+01), (0.005, 7.295501825e+01), (0.008, 1.147741609e+02), (0.011, 8.128947309e+01),
          (0.014, 3.326607367e+01), (0.020, 3.161958928e+00), (0.030, 6.258946846e-02), (0.045, 1.743086022e-04)]
got = full.density(E, np.array([q[0] for q in PINNED]))
diff = float(np.max(np.abs(got / np.array([q[1] for q in PINNED]) - 1)))
check("water + lithium glass at 180 keV: the pinned densities (1e-7; they agree with SAMMY's listing to 6e-8)",
      diff < 1e-7, diff)
cards = """ORRESolution function parameters follow
BURST 1        1.775    .5
WATER 1004     0.200   0.000       0.000
WATER          0.100   0.0003     0.0003
LITHI 111      5.000  0.392235     1.009
LITHI          2.000  0.200000     0.500
CHANN 1   200000.000     7.179     4.000

"""
parsed = ro.from_sammy_cards(cards)
check("from_sammy_cards: the ORRES lines give the same function",
      parsed == ro.OrelaResolution(burst=1.775, channel=[(200000.0, 7.179)], source=WATER, detector=LITHIUM), parsed)
tanta = cards.replace(cards[cards.index("WATER"):cards.index("LITHI")],
                      "TANTA 1        0.200       0.1\nTANTA 1111     0.010     0.050     0.090     0.040\n"
                      "TANTA          0.005      .005     0.005     0.005\nTANTA 11       0.079     1.000\n"
                      "TANTA          0.04      0.5\n")
check("from_sammy_cards: the five TANTA lines", ro.from_sammy_cards(tanta).source == TANTALUM)
more = ro.from_sammy_cards("BURST 1        5.000\nNE110 1003    10.000     0.5      0.0047\n"
                           "NE110       1000.000    27.000\nNE110     100000.000    18.500\n"
                           "NE110     700000.000     7.300\nCHANN 1     1000.000     2.000\n"
                           "CHANN 1   100000.000     4.000\n")
check("from_sammy_cards: an NE110 line with its cross-section points, two CHANN lines",
      more == ro.OrelaResolution(burst=5.0, channel=[(1000.0, 2.0), (100000.0, 4.0)], detector=ro.Ne110Detector(
          10.0, [(1000.0, 27.0), (100000.0, 18.5), (700000.0, 7.3)], 0.0047)), more)
built = ro.from_sammy_cards("BURST 1        1.775    .5\nWATER 1  4     0.200     0.000     0.000\n"
                            "WATER          0.100     0.001     0.001\nNE110 1        1.000     0.5       0.0100\n"
                            "CHANN 1   200000.000     7.179     4.000\n")
check("from_sammy_cards: an NE110 line without points takes SAMMY's built-in table and its density",
      built.detector == ro.Ne110Detector(1.0) and built.detector.density == ro.SAMMY_NE110_DENSITY and
      tuple(built.detector.cross_section) == ro.SAMMY_NE110_CROSS_SECTION and len(ro.SAMMY_NE110_CROSS_SECTION) == 17)
# the times SAMMY prints for this case (its test tr021 with the NE110 detector): total and detector, microseconds
for energy, total, det in ((1.8e5, 4.7316e-3, 8.4167e-5), (1.83e5, 4.7295e-3, 8.3482e-5)):
    kb = built._kernel(energy)
    check(f"built-in NE110 table at {energy:g} eV: SAMMY's printed mean times to its five digits",
          abs(kb.mean / total - 1) < 2e-5 and abs(kb.detector.mean / det - 1) < 2e-5, (kb.mean, kb.detector.mean))
logd = ro.from_sammy_cards("LITHI 111     -1.000    -1.000     1.000\nLITHI          0.100     0.100     0.100\n"
                           "LITHI        166.878   -28.709     1.261\nLITHI          0.257    -0.069     0.005\n")
y = math.log(E)
kd = logd._kernel(E).detector
check("from_sammy_cards: d = -1 and f = -1 on the LITHI line take c0 + c1 ln E + c2 ln^2 E from the next two",
      abs(kd.d * 1e3 / (166.878 + y * (-28.709 + 1.261 * y)) - 1) < 1e-12 and
      abs(kd.f * 1e-3 / (0.257 + y * (-0.069 + 0.005 * y)) - 1) < 1e-12, (kd.d, kd.f))
ratio = float(ro.neutron_velocity(E, relativistic=True) / ro.neutron_velocity(E))
check("relativistic=True: the velocity is lower by 0.75 E/m_n (1e-7)",
      abs(ratio - 1 + 0.75 * E / ro.NEUTRON_REST_ENERGY_EV) < 1e-7, ratio - 1)
energies = full.energies(1.0e5, 3.2e5, per_decade=40)
worst = float(np.max(full.interpolation_error(energies, 1001)))
check("40 energies per decade: the engine's interpolation between blocks changes the function by < 1e-3 (L1)",
      worst < 1e-3, worst)
check("energies(): a boundary between channel widths is a pair of energies on its two sides",
      int(np.sum(np.abs(stepped.energies(1.0e5, 3.2e5) / 2.0e5 - 1) < 1e-8)) == 2)
tmp = tempfile.mkdtemp(prefix="pyazr_orela_")
try:
    path = os.path.join(tmp, "orela.udr")
    written = full.write_udr(path, energies[:3], points=301)
    text = open(path).read()
    blocks = text.split("----------\n", 1)[1].strip().split("\n\n")
    first = np.array([[float(v) for v in ln.split()] for ln in blocks[0].splitlines()[1:]])
    delay, r = full.table(float(written[0]), 301)
    check("write_udr: free text, a line of hyphens, one block per energy (energy line, 'delay density' lines)",
          len(blocks) == 3 and abs(float(blocks[0].splitlines()[0]) - written[0]) < 1e-6 and first.shape == (301, 2)
          and float(np.max(np.abs(first[:, 0] - delay))) < 1e-12 and
          float(np.max(np.abs(first[:, 1] - r))) < 1e-7 * float(np.max(r)))
    check("udr_field: burst and channel 0, centred",
          ro.OrelaResolution.udr_field("orela.udr", 7.0) ==
          "file orela.udr flight_path 7 m burst 0 ns channel 0 ns centred yes")
    e_true, dens = full.in_energy(E, 201.578, 2001)
    area = float(np.sum(0.5 * (dens[1:] + dens[:-1]) * np.diff(e_true)))
    centroid = float(np.sum(0.5 * (dens[1:] * e_true[1:] + dens[:-1] * e_true[:-1]) * np.diff(e_true)) / area)
    check("in_energy: unit integral over the true energy, centred within 1e-5 of the nominal energy",
          abs(area - 1) < 1e-6 and abs(centroid / E - 1) < 1e-5, (area - 1, centroid / E - 1))

    print("refusals")
    check("no component", refused(lambda: ro.OrelaResolution()))
    check("NE110 with one point of its cross section", refused(lambda: ro.Ne110Detector(10.0, [(1000.0, 27.0)])))
    check("the old form of the ORRES lines",
          refused(lambda: ro.from_sammy_cards("WATER 1        0.280\nLITHI 111     19.000     0.010     0.005\n")))
    check("water moderator: m outside 1..10, a moderation distance that is not positive",
          refused(lambda: ro.WaterModerator(m=0)) and
          refused(lambda: ro.OrelaResolution(source=ro.WaterModerator(-1.0, 0.0, 0.0)).table(E)))
    check("tantalum: x1 > x2, alpha > 0 with w = 0",
          refused(lambda: ro.TantalumTarget(0.2, 0.1, 0.5, 0.1, 0.9, 0.2, 1.0)) and
          refused(lambda: ro.TantalumTarget(0.2, 0.0, 0.1, 0.5, 0.9, 0.2, 1.0)))
    check("lithium glass with f = 0, a negative burst",
          refused(lambda: ro.OrelaResolution(detector=ro.LithiumGlassDetector(5.0, 0.0, 1.0)).table(E)) and
          refused(lambda: ro.OrelaResolution(burst=-1.0, channel=5.0)))

    # --- 4. through the engine ---------------------------------------------------------------------------------------
    print("engine")
    MODEL = os.path.join(ROOT, "tests", "udr_low_energy", "model.azr")
    PATH_M = 7.0
    constants = open(os.path.join(ROOT, "physics", "include", "azure2", "physics", "Constants.h")).read()
    MASS = float(re.search(r"kAtomicMassUnit_MeV\s*=\s*([0-9.]+)", constants).group(1))  # the pair's m = 1 u
    LIGHT = 299.792458                                                                    # m / microsecond
    points = np.linspace(0.150, 0.320, 69)                                               # MeV, lab
    fine = np.linspace(0.100, 0.450, 35001)

    def flight_time(e_mev):
        x = e_mev / MASS
        return PATH_M / (np.sqrt(x * (2.0 + x)) / (1.0 + x) * LIGHT)

    def energy_at(time):
        beta = PATH_M / (time * LIGHT)
        s = np.sqrt(1.0 - beta * beta)
        return MASS * beta * beta / (s * (1.0 + s))

    def run(name, energies, udr=None):
        work = os.path.join(tmp, name)
        os.makedirs(os.path.join(work, "output"))
        os.makedirs(os.path.join(work, "checks"))
        os.makedirs(os.path.join(work, "data"))
        np.savetxt(os.path.join(work, "data", "koehler1991.dat"),
                   np.column_stack([energies, 0 * energies, 1 + 0 * energies, 0.1 + 0 * energies]), fmt="%.10e")
        shutil.copy(MODEL, os.path.join(work, "m.azr"))
        for table in os.listdir(tmp):
            if table.endswith(".udr"):
                shutil.copy(os.path.join(tmp, table), work)
        if udr is not None:
            project = Project.open(os.path.join(work, "m.azr"))
            project.add_detector("tof", udr=udr)
            project.set("koehler1991", detector="tof", quadrature="points 400 width_multiplier 20 per_width 50")
            project.save()
        with Session(os.path.join(work, "m.azr"), cwd=work) as s:
            return np.asarray(s.evaluate().data[0].model, float)

    grid_eV = ro.OrelaResolution(channel=20.0).energies(1.0e5, 4.0e5, per_decade=40)
    # A 2 ps spike, the engine's channel does the rest.  The engine samples its rectangle on the table's step and
    # counts both end nodes, so its channel is one step wider than asked: with the 0.2 ns spike of
    # tests/udr_low_energy the 20 ns channel is 20.1 ns and the two differ by 9.1e-3 here.
    with open(os.path.join(tmp, "delta.udr"), "w") as out:
        out.write("delta\n----------\n" +
                  "".join(f"{e:.6e}\n0.000000 0.0\n0.000001 1.0\n0.000002 0.0\n\n" for e in grid_eV))
    ro.OrelaResolution(channel=20.0).write_udr(os.path.join(tmp, "channel.udr"), grid_eV)
    ro.OrelaResolution(burst=12.0).write_udr(os.path.join(tmp, "burst.udr"), grid_eV)
    ro.OrelaResolution(burst=12.0, channel=20.0).write_udr(os.path.join(tmp, "trapezoid.udr"), grid_eV)
    general = ro.OrelaResolution(burst=10.0, channel=6.0, source=ro.WaterModerator(), detector=LITHIUM)
    general.write_udr(os.path.join(tmp, "general.udr"), grid_eV)

    bare = run("bare", points)
    native = run("native", points, f"file delta.udr flight_path {PATH_M} m burst 0 ns channel 20 ns centred yes")
    ours = run("channel", points, ro.OrelaResolution.udr_field("channel.udr", PATH_M))
    effect = float(np.max(np.abs(native / bare - 1)))
    diff = float(np.max(np.abs(ours / native - 1)))
    check("(a) a 20 ns channel changes the cross section by more than 30 % somewhere", effect > 0.3, effect)
    check("(a) the channel-only table = the engine's own 20 ns channel (1e-3)", diff < 1e-3, diff)
    sigma = run("fine", fine)
    window = np.linspace(-0.010, 0.010, 40001)
    exact = np.array([np.mean(np.interp(energy_at(flight_time(e0) - window), fine, sigma)) for e0 in points])
    diff = float(np.max(np.abs(ours / exact - 1)))
    check("(a) the channel-only table = the mean of the unfolded cross section over +-10 ns, in numpy (5e-4)",
          diff < 5e-4, diff)
    mixed = run("mixed", points, f"file burst.udr flight_path {PATH_M} m burst 0 ns channel 20 ns centred yes")
    both = run("trapezoid", points, ro.OrelaResolution.udr_field("trapezoid.udr", PATH_M))
    diff = float(np.max(np.abs(both / mixed - 1)))
    check("(a) burst + channel in one table = the burst's table under the engine's channel (1e-3)",
          diff < 1e-3, diff)

    folded = run("general", points, ro.OrelaResolution.udr_field("general.udr", PATH_M))
    own = []
    for e0 in points:
        delay, r = general.table(e0 * 1.0e6, 1001)
        delay = delay - np.sum(delay * r) / np.sum(r)                  # centred, as the engine centres it
        dense = np.linspace(delay[0], delay[-1], 20001)
        weight = np.interp(dense, delay, r)
        value = np.interp(energy_at(flight_time(e0) - dense), fine, sigma)
        own.append(np.sum(weight * value) / np.sum(weight))
    own = np.array(own)
    effect = float(np.max(np.abs(folded / bare - 1)))
    diff = float(np.max(np.abs(folded / own - 1)))
    check("(b) burst + water + lithium glass + channel changes the cross section by more than 30 % somewhere",
          effect > 0.3, effect)
    check("(b) the engine's fold of the table = a numpy fold of its unfolded cross section (1e-3)",
          diff < 1e-3, diff)
finally:
    shutil.rmtree(tmp, ignore_errors=True)

if failures:
    print(f"FAIL: {len(failures)} check(s)")
    sys.exit(1)
print("PASS: pyazr resolution_orela")
