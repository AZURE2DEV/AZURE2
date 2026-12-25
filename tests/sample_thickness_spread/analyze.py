#!/usr/bin/env python3
"""Comparisons for tests/sample_thickness_spread/check.sh.  Each prints one line of numbers and a detail; the shell
decides.  A run directory holds output/AZUREOut_aa=<k>_R=<k>.extrap (columns: E_cm, E_x, angle, value); energies
compared are lab energies.  Nothing here uses the engine's average: sigma comes from runs WITHOUT the spread
(sigma = -ln(T0)/n0, or the sum of -ln(T_k) of one-nucleus runs), and the average over the areal density is written
out below, as the closed forms of the task and as a quadrature over n'.

A spread is given as SHAPE VALUE: gaussian|uniform and the rms or half-width in atoms/b.

  same    <a> <b>                              max |T_a - T_b| / T_b
  closed  <spread run> N SHAPE VALUE N0 <run without spread>...
          max |T - closed form| / T, the closed forms being exp(-n s + (d s)^2/2) and exp(-n s) sinh(h s)/(h s) with
          n s = -(N/N0) sum_k ln T0_k;  then the largest effect max |T/exp(-n s) - 1|;  then max |T - prod_k closed
          form of run k alone| / T (a spread of each nuclide's own areal density; 0 for one run)
  brute   <spread run> N SHAPE VALUE N0 <run without spread>...
          max |T - quadrature| / T, the quadrature of exp(-n' s) over the distribution of n' (the Gaussian cut at
          n' = 0 and renormalised);  then max |closed form - quadrature| / quadrature (what the cut is worth), the
          largest n s and the smallest z = n/d - d s
  fold    <spread run> N SHAPE VALUE SIGMA_LAB <fine run without spread>...
          the run has a Gaussian resolution of SIGMA_LAB on top.  max |T - G[<T>]| / T, G the Gaussian average
          (+-5 sigma) over the fine grid of the average over n' at each energy;  then max |T - <G[T0]>| / T, the
          other order (the average over n' applied to the folded spread-free transmission);  then
          max |G[<T>] - G[T0]| / G[T0], the size of the effect
"""
import glob
import math
import sys

MN = 1.00866491595
M = {1: 238.050786936, 3: 12.0}          # target mass by the entrance pair key of the run's output file
GL_X = (0.0, 0.5384693101056831, -0.5384693101056831, 0.9061798459386640, -0.9061798459386640)
GL_W = (0.5688888888888889, 0.4786286704993665, 0.4786286704993665, 0.2369268850561891, 0.2369268850561891)


def curve(run):
    """[(E_lab MeV, value)] of a run's one output curve."""
    files = sorted(glob.glob(run + "/output/AZUREOut_aa=*_R=*.extrap"))
    if len(files) != 1:
        raise SystemExit("nan nan nan %d output curves in %s" % (len(files), run))
    key = int(files[0].split("AZUREOut_aa=")[1].split("_")[0])
    f = (MN + M[key]) / M[key]
    rows = []
    for line in open(files[0]):
        c = line.split()
        if len(c) >= 4 and not line.startswith("#"):
            rows.append((float(c[0]) * f, float(c[3])))
    if not rows:
        raise SystemExit("nan nan nan no rows in %s" % files[0])
    return rows


def exponent(runs, scale):
    """[(E_lab, n s)]: scale x the sum over the runs of -ln T0 at common lab energies."""
    curves = [curve(r) for r in runs]
    n = len(curves[0])
    for c in curves:
        if len(c) != n or any(abs(a[0] - b[0]) > 1e-9 * b[0] for a, b in zip(c, curves[0])):
            raise SystemExit("nan nan nan the runs are not at the same lab energies")
    return [(curves[0][i][0], -scale * sum(math.log(c[i][1]) for c in curves)) for i in range(n)]


def gauss_legendre(f, lo, hi, panels):
    h = (hi - lo) / panels
    total = 0.0
    for p in range(panels):
        for x, w in zip(GL_X, GL_W):
            total += w * f(lo + h * (p + 0.5 + 0.5 * x))
    return 0.5 * h * total


def closed(shape, n, width, ns):
    """The closed forms as the task states them (the Gaussian NOT cut at zero thickness)."""
    x = width / n * ns
    if shape == "gaussian":
        return math.exp(-ns + 0.5 * x * x)
    return math.exp(-ns) * (math.sinh(x) / x if x > 1e-6 else 1.0 + x * x / 6.0)


def quadrature(shape, n, width, ns):
    """<exp(-n' s)> over the distribution of n' by Gauss-Legendre: uniform on n -+ width, or the Gaussian of rms
    width cut at n' = 0 and renormalised.  In units of n: t = n'/n, exp(-t ns)."""
    r = width / n
    if shape == "uniform":
        return gauss_legendre(lambda t: math.exp(-t * ns), 1.0 - r, 1.0 + r, 40 + int(4 * r * ns)) / (2.0 * r)

    def p(t):
        return math.exp(-0.5 * ((t - 1.0) / r) ** 2)

    centre = 1.0 - r * r * ns                     # where exp(-t ns) p(t) peaks
    lo, hi = max(0.0, min(centre, 1.0) - 12.0 * r), max(centre, 1.0) + 12.0 * r
    panels = int(8.0 * (hi - lo) / r) + 16
    if lo == 0.0 and ns * r > 1.0:                # the cut at zero is inside: exp(-t ns) is sharper than the Gaussian
        edge = min(hi, 40.0 / ns)
        num = (gauss_legendre(lambda t: math.exp(-t * ns) * p(t), 0.0, edge, 2000) +
               gauss_legendre(lambda t: math.exp(-t * ns) * p(t), edge, hi, panels))
    else:
        num = gauss_legendre(lambda t: math.exp(-t * ns) * p(t), lo, hi, panels)
    nlo = max(0.0, 1.0 - 12.0 * r)
    return num / gauss_legendre(p, nlo, 1.0 + 12.0 * r, int(8.0 * (1.0 + 12.0 * r - nlo) / r) + 16)


def compare_closed(run, n, shape, width, n0, plain):
    worst = effect = separate = 0.0
    at = None
    data = curve(run)
    each = [exponent([p], n / n0) for p in plain]
    for i, ((e, t), (e0, ns)) in enumerate(zip(data, exponent(plain, n / n0))):
        if abs(e - e0) > 1e-9 * e0:
            raise SystemExit("nan nan nan the runs are not at the same lab energies")
        d = abs(t - closed(shape, n, width, ns)) / t
        if d > worst:
            worst, at = d, e
        effect = max(effect, abs(t / math.exp(-ns) - 1.0))
        product = 1.0
        for one in each:
            product *= closed(shape, n, width, one[i][1])
        separate = max(separate, abs(t - product) / t)
    print("%.3e %.3e %.3e n=%d worst at E_lab %.6g eV" % (worst, effect, separate, len(data), at * 1e6 if at else 0.0))


def compare_brute(run, n, shape, width, n0, plain):
    worst = cut = top = 0.0
    zmin = 1e300
    at = None
    data = curve(run)
    for (e, t), (e0, ns) in zip(data, exponent(plain, n / n0)):
        if abs(e - e0) > 1e-9 * e0:
            raise SystemExit("nan nan nan the runs are not at the same lab energies")
        q = quadrature(shape, n, width, ns)
        d = abs(t - q) / q
        if d > worst:
            worst, at = d, e
        # the closed form may overflow where the Gaussian's tail at negative thickness dominates
        x = -ns + 0.5 * (width / n * ns) ** 2 if shape == "gaussian" else 0.0
        c = float("inf") if x > 700.0 else closed(shape, n, width, ns)
        cut = max(cut, abs(c - q) / q)
        top = max(top, ns)
        zmin = min(zmin, n / width - width / n * ns)
    print("%.3e %.3e %.4g %.4g n=%d worst at E_lab %.6g eV" % (worst, min(cut, 1e300), top, zmin, len(data), at * 1e6 if at else 0.0))


def gaussian_average(fine, e, sigma):
    """int g(E' - e) T(E') dE' / int g over e -+ 5 sigma: trapezoid on the fine grid's points inside, T interpolated
    linearly at the two edges."""
    lo, hi = e - 5.0 * sigma, e + 5.0 * sigma
    if lo < fine[0][0] or hi > fine[-1][0]:
        raise SystemExit("nan nan nan the fine curve does not span the window at %.6g" % e)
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
        g0, g1 = math.exp(-0.5 * ((e0 - e) / sigma) ** 2), math.exp(-0.5 * ((e1 - e) / sigma) ** 2)
        num += 0.5 * (e1 - e0) * (g0 * t0 + g1 * t1)
        den += 0.5 * (e1 - e0) * (g0 + g1)
    return num / den


def compare_fold(run, n, shape, width, sigma, fines):
    ns_fine = exponent(fines, 1.0)
    averaged = [(e, quadrature(shape, n, width, ns)) for e, ns in ns_fine]     # <T>(E), then the fold
    plain = [(e, math.exp(-ns)) for e, ns in ns_fine]
    right = wrong = effect = 0.0
    at = None
    data = curve(run)
    for e, t in data:
        first = gaussian_average(averaged, e, sigma)
        t0 = gaussian_average(plain, e, sigma)
        second = quadrature(shape, n, width, -math.log(t0))                    # the fold, then the average
        if abs(t - first) / t > right:
            right, at = abs(t - first) / t, e
        wrong = max(wrong, abs(t - second) / t)
        effect = max(effect, abs(first - t0) / t0)
    print("%.3e %.3e %.3e n=%d worst at E_lab %.6g eV, deepest T %.4f" %
          (right, wrong, effect, len(data), at * 1e6 if at else 0.0, min(t for _, t in data)))


def same(a, b):
    ca, cb = curve(a), curve(b)
    if len(ca) != len(cb):
        raise SystemExit("nan nan nan different numbers of points")
    print("%.3e n=%d" % (max(abs(x[1] - y[1]) / y[1] for x, y in zip(ca, cb)), len(ca)))


if __name__ == "__main__":
    what, a = sys.argv[1], sys.argv[2:]
    if what == "same":
        same(a[0], a[1])
    elif what == "closed":
        compare_closed(a[0], float(a[1]), a[2], float(a[3]), float(a[4]), a[5:])
    elif what == "brute":
        compare_brute(a[0], float(a[1]), a[2], float(a[3]), float(a[4]), a[5:])
    elif what == "fold":
        compare_fold(a[0], float(a[1]), a[2], float(a[3]), float(a[4]), a[5:])
    else:
        raise SystemExit("nan nan nan unknown comparison " + what)
