#!/usr/bin/env python3
"""Comparisons for tests/sample_mixture_doppler/check.sh.  Each prints one line "<number> [<number>] <detail>"; the
shell decides.  A run directory holds output/AZUREOut_aa=<k>_R=<k>.extrap (columns: E_cm, E_x, angle, value); the
energies compared are lab energies, E_cm (m + M)/M of the run's own pair.

  product  <mix> <one> <one> ...       max |T_mix - prod_k T_k| / T, and the same relative to the exponent -ln T
                                       where it is > 1e-3
  same     <a> <b>                     max |T_a - T_b| / T_b
  mass     <mix> <u> <c_bare> N W T_K  the 12C part of the mixture, T_mix / T_U, against exp(-N W sigma_D) with
                                       sigma_D the free-gas integral (SAMMY's FGM, written out here) of the bare
                                       12C cross section for the 12C mass, and for the 238U mass (what a broadening
                                       of every term with the base nucleus's mass would give): the two max |dT|
  gauss    <mix> <fine> <fine> ... SIGMA_LAB    max |T - Gaussian average of prod_k T_k(fine)| / T (+-5 sigma lab,
                                       normalised over the window)
  udr      <mix> <fine> <fine> ... L_M CHANNEL_NS   the same for a rectangular channel in flight time
"""
import glob
import math
import sys

MN = 1.00866491595
M = {1: 238.050786936, 3: 12.0}          # target mass by the entrance pair key of the run's output file
KB = 8.617333262e-11                     # MeV / K
MN_MEV = MN * 931.49410242
C_M_PER_US = 299.792458


def curve(run):
    """[(E_lab MeV, value)] of a run's one output curve."""
    files = sorted(glob.glob(run + "/output/AZUREOut_aa=*_R=*.extrap"))
    if len(files) != 1:
        raise SystemExit("nan %d output curves in %s" % (len(files), run))
    key = int(files[0].split("AZUREOut_aa=")[1].split("_")[0])
    f = (MN + M[key]) / M[key]
    rows = []
    for line in open(files[0]):
        c = line.split()
        if len(c) >= 4 and not line.startswith("#"):
            rows.append((float(c[0]) * f, float(c[3])))
    if not rows:
        raise SystemExit("nan no rows in %s" % files[0])
    return rows


def aligned(curves):
    """The curves' values at common lab energies (the same list in every run, to 1e-9 relative)."""
    n = len(curves[0])
    for c in curves:
        if len(c) != n or any(abs(a[0] - b[0]) > 1e-9 * b[0] for a, b in zip(c, curves[0])):
            raise SystemExit("nan the runs are not at the same lab energies")
    return [[c[i][1] for c in curves] for i in range(n)]


def product(mix, ones):
    worst = worst_exp = 0.0
    at = None
    rows = aligned([curve(mix)] + [curve(o) for o in ones])
    for (e, _), v in zip(curve(mix), rows):
        want = 1.0
        for t in v[1:]:
            want *= t
        d = abs(v[0] - want) / want
        if d > worst:
            worst, at = d, e
        x = -math.log(want)
        if x > 1e-3:
            worst_exp = max(worst_exp, abs(-math.log(v[0]) - x) / x)
    print("%.3e %.3e n=%d worst at E_lab %.6g eV, deepest T %.4f" %
          (worst, worst_exp, len(rows), at * 1e6 if at else 0.0, min(v[0] for v in rows)))


def same(a, b):
    rows = aligned([curve(a), curve(b)])
    worst = max(abs(x - y) / y for x, y in rows)
    print("%.3e n=%d deepest T %.4f" % (worst, len(rows), min(y for _, y in rows)))


def free_gas(grid, sigma, e, mass, t_k):
    """SAMMY's free-gas Doppler-broadened cross section at lab energy e (MeV) for a target of mass `mass` (u):
    sigma_D = 1/(u sqrt(pi) v^2) int [exp(-(v-w)^2/u^2) - exp(-(v+w)^2/u^2)] w^2 sigma(w^2) dw, v = sqrt(e),
    u^2 = kT m/M; trapezoid on the grid's own points (sigma tabulated at lab energies `grid`)."""
    u = math.sqrt(KB * t_k * MN / mass)
    v = math.sqrt(e)
    total, prev = 0.0, None
    for eg, s in zip(grid, sigma):
        w = math.sqrt(eg)
        if abs(w - v) > 8.0 * u:
            prev = None
            continue
        k = (math.exp(-((v - w) / u) ** 2) - math.exp(-((v + w) / u) ** 2)) * w * w * s
        if prev is not None:
            total += 0.5 * (w - prev[0]) * (k + prev[1])
        prev = (w, k)
    return total / (u * math.sqrt(math.pi) * v * v)


def mass(mix, u_run, c_bare, n, w, t_k):
    bare = curve(c_bare)
    grid, sigma = [r[0] for r in bare], [r[1] for r in bare]
    rows = aligned([curve(mix), curve(u_run)])
    right = wrong = 0.0
    used = 0
    for (e, _), (tm, tu) in zip(curve(mix), rows):
        if not 10.3e-6 <= e <= 12.7e-6:      # the bare grid spans the 12C level's Doppler windows here
            continue
        used += 1
        got = tm / tu
        right = max(right, abs(got - math.exp(-n * w * free_gas(grid, sigma, e, M[3], t_k))))
        wrong = max(wrong, abs(got - math.exp(-n * w * free_gas(grid, sigma, e, M[1], t_k))))
    print("%.3e %.3e n=%d" % (right, wrong, used))


def fine_product(fines):
    curves = [curve(f) for f in fines]
    rows = aligned(curves)
    out = []
    for (e, _), v in zip(curves[0], rows):
        t = 1.0
        for x in v:
            t *= x
        out.append((e, t))
    return out


def average(fine, weight, lo, hi):
    """int weight(E) T(E) dE / int weight(E) dE over [lo, hi]: trapezoid on the fine grid's points inside, T
    interpolated linearly at the two edges."""
    pts = []
    for (e0, t0), (e1, t1) in zip(fine, fine[1:]):
        if e1 <= lo or e0 >= hi:
            continue
        if e0 < lo:
            e0, t0 = lo, t0 + (t1 - t0) * (lo - e0) / (e1 - e0)
        if e1 > hi:
            e1, t1 = hi, t0 + (t1 - t0) * (hi - e0) / (e1 - e0)
        if not pts:
            pts.append((e0, t0))
        pts.append((e1, t1))
    num = den = 0.0
    for (e0, t0), (e1, t1) in zip(pts, pts[1:]):
        g0, g1 = weight(e0), weight(e1)
        num += 0.5 * (e1 - e0) * (g0 * t0 + g1 * t1)
        den += 0.5 * (e1 - e0) * (g0 + g1)
    return num / den


def folded(mix, fines, weight_at):
    fine = fine_product(fines)
    worst, at = 0.0, None
    data = curve(mix)
    for e, t in data:
        weight, lo, hi = weight_at(e)
        if lo < fine[0][0] or hi > fine[-1][0]:
            raise SystemExit("nan the fine curve does not span the window at %.6g" % e)
        d = abs(t - average(fine, weight, lo, hi)) / t
        if d > worst:
            worst, at = d, e
    print("%.3e n=%d worst at E_lab %.6g eV, deepest T %.4f" % (worst, len(data), at * 1e6, min(t for _, t in data)))


def flight_time(e, path):
    x = e / MN_MEV
    return path / (math.sqrt(x * (2.0 + x)) / (1.0 + x) * C_M_PER_US)   # microseconds


def energy_from_time(t, path):
    beta = path / (t * C_M_PER_US)
    s = math.sqrt(1.0 - beta * beta)
    return MN_MEV * beta * beta / (s * (1.0 + s))


if __name__ == "__main__":
    what, a = sys.argv[1], sys.argv[2:]
    if what == "product":
        product(a[0], a[1:])
    elif what == "same":
        same(a[0], a[1])
    elif what == "mass":
        mass(a[0], a[1], a[2], float(a[3]), float(a[4]), float(a[5]))
    elif what == "gauss":
        sigma = float(a[-1])
        folded(a[0], a[1:-1], lambda e: (lambda x: math.exp(-0.5 * ((x - e) / sigma) ** 2), e - 5 * sigma, e + 5 * sigma))
    elif what == "udr":
        path, half = float(a[-2]), 0.5e-3 * float(a[-1])   # half the channel, microseconds

        def channel(e):
            t0 = flight_time(e, path)
            # uniform in flight time: the weight per unit energy is |dt/dE|, ~ E^-3/2 (non-relativistic to 1e-6 here)
            return (lambda x: x ** -1.5), energy_from_time(t0 + half, path), energy_from_time(t0 - half, path)
        folded(a[0], a[1:-2], channel)
    else:
        raise SystemExit("nan unknown comparison " + what)
