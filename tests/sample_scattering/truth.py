#!/usr/bin/env python3
"""Independent truth for tests/sample_scattering: SAMMY's self-shielded and multiply scattered capture yield of an
infinite slab (SAMMY manual, section III.D), written out from the manual's equations on cross sections computed here.

Cross sections.  The formal Reich-Moore R-function of each J^pi group (one neutron channel: spin-0 target), the
capture eliminated (use_rmc), S - B = 0 (use_shift=0):

    R = sum gamma_n^2 / (E_l - E - i gamma_g^2),   U = e^{-2i phi_l} (1 + i P_l R) / (1 - i P_l R),

sigma_tot = (2 pi/k^2) sum g_J (1 - Re U), sigma_el = (pi/k^2) sum g_J |1 - U|^2, sigma_c = (pi/k^2) sum g_J (1 - |U|^2),
g_J = (2J + 1)/2; the elastic c.m. angular distribution of a spin-1/2 projectile on a spin-0 target,
dsigma/dOmega = |A|^2 + |B|^2, A = (1/2ik) sum_l [(l+1)(U_l+ - 1) + l (U_l- - 1)] P_l(cos), B = (1/2ik) sum_l (U_l+ -
U_l-) P_l^1(cos) -- the distribution itself, not Legendre coefficients.

Scattering (E' = E eps(mu), III D.5; lab distribution by d(cos alpha)/d mu, SAMMY's Xsect):

    Y0 = (s_c / s_t)(1 - e^{-n s_t})                                                         (III D.3)
    Y1 = 2 pi int dmu dsigma/dOmega_lab(E, mu) s_c(E')/s_t(E') G(mu)                          (III D.7, D.8)
         G_f = (1 - e^{-n s})/s + (e^{-n s} - e^{-n s'/mu})/(s - s'/mu)
         G_b = (1 - e^{-n s})/s - (1 - e^{-n (s - s'/mu)})/(s - s'/mu)
    y(E) = 2 pi int dmu dsigma/dOmega_lab(E, mu) (1 - p_esc(E')) [s_c(E') + y(E')] / s_t(E')   (III D.15, D.16)
         p_esc = [1/2 - E_3(n s_t)]/(n s_t) (1/2 + n s_t)/(1/2 + n s_t/F)                    (III D.13, D.14)
    Y2 = Y1 with s_c(E') -> y(E')

Methods differ from the engine's on purpose: G in its printed form (no series), the mu integrals by scipy's adaptive
quad on the exact cross sections at E', E_3 from scipy, and y by a trapezoid Nystrom scheme in E' (with Richardson
extrapolation from steps h and 2h) on a uniform grid, interpolated by a cubic spline.  y = 0 below the bottom of the
engine's table (alpha^3 E_low (1 - 2e-3), E_low the lowest c.m. energy of the yield's rows: SampleScatter.h), as SAMMY
truncates at the bottom of its grid (alpha^3 E_min).

usage:
  truth.py xs <model.azr> <extrap> c|t|e <tol>        the cross sections of the model against the engine's
  truth.py terms <multi model.azr> <y0 extrap> <single extrap> <multi extrap> <tol> [slab single extrap]
        Y0, Y1 (single - y0) and Y2 (multi - single) term by term; fails where a term is off by more than tol of Y;
        on a disk model with the slab's single run, also Y1c (the disk's part of Y1)
  truth.py yield <model.azr> <extrap> <terms> <tol> [mutation]
        terms: 0 (Y0), 1 (Y0 + Y1), 2 (Y0 + Y1 + Y2); prints max |engine - truth| / Y and fails above tol.  A mutation
        replaces the truth by a wrong one, and the check then reports how far the engine is from it (the caller
        expects a FAIL): iso (isotropic elastic in the lab), eprime (E' = E), sign (the manual's printed + in G_b),
        noy2 (terms 2 without Y2); on a disk also noedge (the infinite slab's Y1), r0 (the sample's radius for R0
        whatever the beam), swap (forward and backward depth weights exchanged in Q), f1 (F = 1 + D/R_sample).
        TRUTH_STRIDE=k takes every k-th energy.
  truth.py fold <spread model.azr> <extrap scattered> <extrap y0> <sigma_lab MeV> <tol> [nofold]
        the Gaussian beam spread: (engine with scattering) - (engine without) = the kernel average of Y1 + Y2 over
        E +- 5 sigma (32-point Gauss-Legendre, normalized by the kernel's own sum), at every fifth energy; the
        mutation nofold takes Y1 + Y2 at the point's energy instead (the terms added after the kernel)
"""
import cmath
import math
import os
import re
import sys

import numpy as np
from scipy import integrate, interpolate, special

UCONV, HBARC = 931.49410242, 197.3269804


class Model:
    def __init__(self, path):
        text = open(path).read()
        rows = re.search(r"<levels>\n(.*?)</levels>", text, re.S).group(1).split("\n")
        self.groups = {}
        for line in filter(None, rows):
            f = line.split()
            j, pi, ex, ident = float(f[0]), int(f[1]), float(f[2]), int(f[8])
            amp = float(f[11])
            key = (j, pi)
            g = self.groups.setdefault(key, {"l": None, "levels": {}})
            lev = g["levels"].setdefault(ident, [ex, 0.0, 0.0])
            if f[26] == "10":
                lev[2] = amp
            else:
                self.mn, self.mt, self.sep, self.a = float(f[17]), float(f[18]), float(f[21]), float(f[27])
                g["l"] = int(f[7]) // 2
                lev[1] = amp
        self.A = self.mt / self.mn
        self.mu = self.mn * self.mt / (self.mn + self.mt) * UCONV
        m = re.search(r"areal_density (\S+) atoms/b", text)
        self.n = float(m.group(1)) if m else None
        z = re.search(r"^\s+thickness (\S+) cm", text, re.M)
        r = re.search(r"^\s+radius (\S+) cm", text, re.M)
        rb = re.search(r"^\s+beam_radius (\S+) cm", text, re.M)
        self.disk = None
        if re.search(r"^\s+geometry disk", text, re.M):
            rs = float(r.group(1))
            self.disk = (float(z.group(1)), rs, min(rs, float(rb.group(1))) if rb else rs)   # D, R_s, R0
        rf = self.disk[2] if self.disk else (float(r.group(1)) if r else None)
        self.F = 1.0 + float(z.group(1)) / rf if (z and r) else 1.0
        self.lmax = max(g["l"] for g in self.groups.values())
        self.alpha = ((self.A - 1) / (self.A + 1)) ** 2

    def k(self, e):
        return math.sqrt(2.0 * self.mu * e) / HBARC

    def u_matrix(self, e):
        """U of every (l, J) of the model's groups."""
        k = self.k(e)
        out = {}
        for (j, pi), g in self.groups.items():
            l = g["l"]
            rho = k * self.a
            r2 = rho * rho
            p = rho * [1.0, r2 / (1 + r2), r2 * r2 / (9 + 3 * r2 + r2 * r2),
                       r2 ** 3 / (225 + 45 * r2 + 6 * r2 * r2 + r2 ** 3)][l]
            phi = rho - [0.0, math.atan(rho), math.atan(3 * rho / (3 - r2)),
                         math.atan(rho * (15 - r2) / (15 - 6 * r2))][l]
            rr = sum(gn * gn / (ex - self.sep - e - 1j * gg * gg) for ex, gn, gg in g["levels"].values())
            out[(l, j)] = cmath.exp(-2j * phi) * (1 + 1j * p * rr) / (1 - 1j * p * rr)
        return out

    def sigmas(self, e):
        """(sigma_c, sigma_t, sigma_el), b."""
        c = math.pi / self.k(e) ** 2 * 0.01
        st = se = sc = 0.0
        for (l, j), u in self.u_matrix(e).items():
            g = (2 * j + 1) / 2
            st += 2 * c * g * (1 - u.real)
            se += c * g * abs(1 - u) ** 2
            sc += c * g * (1 - abs(u) ** 2)
        return sc, st, se

    def dsigma_cm(self, e, x):
        """Elastic dsigma/dOmega (c.m.), b/sr, at cos theta_cm = x (scalar or array)."""
        k = self.k(e)
        U = self.u_matrix(e)
        x = np.asarray(x, dtype=float)
        a = np.zeros_like(x, dtype=complex)
        b = np.zeros_like(x, dtype=complex)
        s = np.sqrt(np.maximum(0.0, 1 - x * x))
        for l in range(self.lmax + 1):
            up = U.get((l, l + 0.5), 1.0)
            um = U.get((l, l - 0.5), 1.0) if l > 0 else 1.0
            pl = special.eval_legendre(l, x)
            a += ((l + 1) * (up - 1) + l * (um - 1)) * pl
            if l > 0:
                dp = l * (x * pl - special.eval_legendre(l - 1, x)) / np.where(s > 0, x * x - 1, 1.0)
                b += (up - um) * s * dp          # P_l^1 up to sign: s dP_l/dx
        f = 1.0 / (2j * k)
        return 0.01 * (np.abs(f * a) ** 2 + np.abs(f * b) ** 2)

    def lab(self, e, mu):
        """Elastic dsigma/dOmega in the lab at lab cosine mu (SAMMY Xsect)."""
        A = self.A
        sin2 = 1 - mu * mu
        r = np.sqrt(A * A - sin2)
        cosa = (mu * r - sin2) / A
        dadmu = (2 * mu + (mu * mu + A * A - sin2) / r) / A
        return self.dsigma_cm(e, cosa) * dadmu

    def eprime(self, e, mu):
        A = self.A
        return e * ((mu + np.sqrt(A * A - 1 + mu * mu)) / (1 + A)) ** 2

    def mu_of(self, e, ep):
        A = self.A
        s = np.sqrt(ep / e) * (1 + A)
        return (s * s - A * A + 1) / (2 * s)


def G(n, s, sp, mu, sign=False):
    if mu > 0:
        return -math.expm1(-n * s) / s + (math.exp(-n * s) - math.exp(-n * sp / mu)) / (s - sp / mu)
    d = s - sp / mu
    return -math.expm1(-n * s) / s + (1 if sign else -1) * (-math.expm1(-n * d)) / d


def edge_q(n, s, sp, mu, disk, mutation=None):
    """The disk's change of G by the curved side, from III D.4 directly: the beam uniform over the disk of radius R0,
    depth t D, azimuth phi of the scattered direction around the beam point's radius vector, the path to the surface
    L = min(h D/|mu|, l/sin theta), h the axial distance to the exit face in units of D (1 - t forward, t backward),
    l = -rho cos phi + sqrt(R_s^2 - rho^2 sin^2 phi) the horizontal chord to the rim:

        Q = n (1/(pi R0^2)) int dS int_0^1 dt e^{-n s t} (1/pi) int_0^pi dphi [e^{-N s' h D/|mu|} - e^{-N s' L}]

    The side is reached first when h > u = l |mu|/(D sin theta); the t (h) integral over [u, 1] is done in closed form,
    rho and phi by Gauss-Legendre (40 points per piece, pieces cut where u reaches 1 and, when the beam reaches the rim,
    geometrically toward rho = R0, phi = 0; 16 points per piece there).  Mutations: r0 (R0 = R_s whatever the beam), swap (the depth weights of
    forward and backward exchanged)."""
    D, Rs, R0 = disk
    if mutation == "r0":
        R0 = Rs
    m = abs(mu)
    sin = math.sqrt(max(0.0, 1 - mu * mu))
    if sin == 0.0:
        return 0.0
    a, g, c = n * s, n * sp / m, m / (D * sin)
    inv = 1.0 / c
    if Rs - R0 >= inv:
        return 0.0
    fwd = (mu > 0) != (mutation == "swap")

    def phi_(x):        # (e^x - 1)/x for x <= 0
        return np.where(x == 0, 1.0, np.expm1(x) / np.where(x == 0, 1.0, x))

    def h_integral(u):
        L = 1.0 - u
        if fwd:     # int_u^1 e^{-a(1-h)} (e^{-g h} - e^{-g u}) dh, each exponential's argument <= 0
            first = (np.exp(-g * u - a * L) * L * phi_((a - g) * L) if g >= a else math.exp(-g) * L * phi_((g - a) * L))
            return first - np.exp(-g * u) * L * phi_(-a * L)
        return np.exp(-(a + g) * u) * L * (phi_(-(a + g) * L) - phi_(-a * L))
    rim = Rs - R0 < 1e-12 * Rs
    X, W = np.polynomial.legendre.leggauss(16 if rim else 40)

    def pieces(cuts):
        xs, ws = [], []
        for lo, hi in zip(cuts, cuts[1:]):
            if hi > lo:
                xs.append(0.5 * (lo + hi) + 0.5 * (hi - lo) * X)
                ws.append(0.5 * (hi - lo) * W)
        return np.concatenate(xs), np.concatenate(ws)
    rc = {0.0, R0} | {x for x in (Rs - inv, inv - Rs) if 0 < x < R0}
    if rim:        # the beam reaches the rim: pieces halving toward rho = R0, and toward phi = 0 near it
        rc |= {R0 * (1 - 2.0 ** -k) for k in range(1, 24)}
    rho, wr = pieces(sorted(rc))
    keep = Rs - rho < inv
    rho, wr = rho[keep], wr[keep]
    # phi in [0, phi_c(rho)] (beyond it the side is not reached first): nodes as fractions of phi_c, halving toward 0
    # near the rim
    arg = (Rs * Rs - rho * rho - inv * inv) / (2 * np.maximum(rho, 1e-300) * inv)
    phic = np.where(Rs + rho <= inv, math.pi, np.arccos(np.clip(arg, -1.0, 1.0)))
    plain = pieces([0.0, 1.0])
    fine = pieces([0.0] + [2.0 ** -k for k in range(24, 0, -1)] + [1.0])
    near = Rs - rho < 1e-2 * Rs
    tot = 0.0
    for sel, (x, wx) in ((~near, plain), (near, fine)):
        if not sel.any():
            continue
        p, pc = rho[sel][:, None], phic[sel][:, None]
        phi = pc * x[None, :]
        l = -p * np.cos(phi) + np.sqrt(np.maximum(0.0, Rs * Rs - (p * np.sin(phi)) ** 2))
        tot += np.sum(wr[sel] * rho[sel] * np.sum(pc * wx[None, :] * h_integral(np.minimum(1.0, c * l)), axis=1))
    return 2.0 * n * tot / (math.pi * R0 * R0)


def p_interact(x, F):
    if x <= 0:
        return 0.0
    h = (0.5 - special.expn(3, x)) / x
    return 1 - h * (0.5 + x) / (0.5 + x / F)


class Truth:
    def __init__(self, m, e_rows, bottom_ratio):
        self.m = m
        self.bottom = bottom_ratio * min(e_rows) * (1 - 2e-3)
        self.top = max(e_rows) * (1 + 2e-3)
        self.cache = {}

    def xs(self, e):
        if e not in self.cache:
            self.cache[e] = self.m.sigmas(e)
        return self.cache[e]

    def breaks(self, e):
        """lab cosines where E' is a level energy (quad's points)."""
        pts = [0.0]
        for g in self.m.groups.values():
            for ex, _, _ in g["levels"].values():
                er = ex - self.m.sep
                if self.m.alpha * e < er < e:
                    pts.append(float(self.m.mu_of(e, er)))
        return sorted(pts)

    def y1(self, e, mutation=None):
        m, n = self.m, self.m.n
        st = self.xs(e)[1]
        se = self.xs(e)[2]

        def f(mu):
            ep = e if mutation == "eprime" else float(m.eprime(e, mu))
            sc, stp, _ = self.xs(ep)
            lab = se / (4 * math.pi) if mutation == "iso" else float(m.lab(e, mu))
            return lab * sc / stp * G(n, st, stp, mu, mutation == "sign")
        return 2 * math.pi * self.quad(f, e) + self.edge(e, lambda ep: self.xs(ep)[0], mutation)

    def edge(self, e, numerator, mutation=None):
        """The disk's part of Y1 (numerator sigma_c) or of Y2 (numerator y): 2 pi int dmu lab num'/s_t' Q(mu)."""
        m, n = self.m, self.m.n
        if not m.disk or mutation == "noedge":
            return 0.0
        st = self.xs(e)[1]

        def f(mu):
            ep = float(m.eprime(e, mu))
            stp = self.xs(ep)[1]
            return float(m.lab(e, mu)) * numerator(ep) / stp * edge_q(n, st, stp, mu, m.disk, mutation)
        D, Rs, R0 = m.disk
        free = D / math.sqrt(D * D + (Rs - R0) ** 2) if Rs > R0 else 0.0
        return 2 * math.pi * self.quad(f, e, [-free, free], 1e-7)

    def quad(self, f, e, extra=(), epsrel=1e-11):
        pts = sorted(self.breaks(e) + list(extra))
        total = 0.0
        for lo, hi in ((-1.0, 0.0), (0.0, 1.0)):
            inner = [p for p in pts if lo < p < hi]
            total += integrate.quad(f, lo, hi, points=inner or None, limit=2000, epsabs=0.0, epsrel=epsrel)[0]
        return total

    def solve_y(self, h):
        m, n, F = self.m, self.m.n, self.m.F
        grid = np.arange(self.bottom, self.top + h, h)
        xs = np.array([m.sigmas(x) for x in grid])
        sc, st = xs[:, 0], xs[:, 1]
        b = np.array([p_interact(n * s, F) for s in st])
        y = np.zeros_like(grid)
        A = m.A
        for j in range(1, len(grid)):
            e = grid[j]
            lo = max(m.alpha * e, grid[0])
            i0 = int(np.searchsorted(grid, lo, side="right"))  # first node above lo
            nodes = grid[i0:j + 1]
            # the lower end lo, by linear interpolation of the known values
            t = (lo - grid[i0 - 1]) / h if i0 > 0 else 0.0
            def lin(v):
                return v[i0 - 1] + t * (v[i0] - v[i0 - 1]) if i0 > 0 else v[0]
            xe = np.concatenate(([lo], nodes))
            sce = np.concatenate(([lin(sc)], sc[i0:j + 1]))
            ste = np.concatenate(([lin(st)], st[i0:j + 1]))
            be = np.concatenate(([lin(b)], b[i0:j + 1]))
            ye = np.concatenate(([lin(y)], y[i0:j + 1]))
            mu = np.clip(m.mu_of(e, xe), -1, 1)
            s = np.sqrt(xe / e) * (1 + A)
            dmu = 0.5 * (1 + (A * A - 1) / (s * s)) * (1 + A) / (2 * np.sqrt(xe * e))
            kern = 2 * math.pi * m.lab(e, mu) * dmu * be / ste
            w = np.diff(xe)
            wt = np.zeros_like(xe)
            wt[:-1] += 0.5 * w
            wt[1:] += 0.5 * w
            known = np.sum(wt[:-1] * kern[:-1] * (sce[:-1] + ye[:-1])) + wt[-1] * kern[-1] * sce[-1]
            y[j] = known / (1 - wt[-1] * kern[-1])
        return grid, y

    def prepare_y(self, h=4e-6):
        g1, y1 = self.solve_y(h)
        g2, y2 = self.solve_y(2 * h)
        y2i = np.interp(g1, g2, y2)
        self.ygrid, self.yval = g1, (4 * y1 - y2i) / 3      # Richardson
        self.yspline = interpolate.CubicSpline(self.ygrid, self.yval)

    def y2(self, e):
        m, n = self.m, self.m.n
        st = self.xs(e)[1]

        def f(mu):
            ep = float(m.eprime(e, mu))
            stp = self.xs(ep)[1]
            return float(m.lab(e, mu)) * float(self.yspline(ep)) / stp * G(n, st, stp, mu)
        return 2 * math.pi * self.quad(f, e) + self.edge(e, lambda ep: float(self.yspline(ep)))


def read_extrap(path):
    out = []
    for line in open(path):
        f = line.split()
        if len(f) >= 4:
            try:
                out.append((float(f[0]), float(f[3])))
            except ValueError:
                pass
    return out


def y0(m, e):
    sc, st, _ = m.sigmas(e)
    return sc / st * -math.expm1(-m.n * st)


def terms_check(m, paths, tol):
    """Y0, Y1, Y2 term by term: the engine's (from the y0, single and multi runs) against the truth's, each relative
    to the term itself and to Y; with a fourth run (the slab's single scattering) and a disk model, also the disk's
    part of Y1 (Y1c: disk single - slab single)."""
    runs = [read_extrap(p) for p in paths]
    es = [e for e, _ in runs[0]]
    t = Truth(m, es, m.alpha ** 3)
    t.prepare_y()
    ok = len(es) > 20 and all(len(r) == len(es) for r in runs)
    worst = {"Y0": [0.0, 0.0], "Y1": [0.0, 0.0], "Y2": [0.0, 0.0]}
    if len(runs) > 3 and m.disk:
        worst["Y1c"] = [0.0, 0.0]
    for k, e in enumerate(es):
        t0, t1, t2 = y0(m, e), t.y1(e), t.y2(e)
        e0 = runs[0][k][1]
        e1 = runs[1][k][1] - e0
        e2 = runs[2][k][1] - runs[1][k][1]
        y = t0 + t1 + t2
        cmp = [("Y0", e0, t0), ("Y1", e1, t1), ("Y2", e2, t2)]
        if "Y1c" in worst:
            cmp.append(("Y1c", runs[1][k][1] - runs[3][k][1], t.edge(e, lambda ep: t.xs(ep)[0])))
        for name, a, b in cmp:
            worst[name][0] = max(worst[name][0], abs(a - b) / abs(b))
            worst[name][1] = max(worst[name][1], abs(a - b) / y)
    for name, (rel, of_y) in worst.items():
        good = of_y <= tol
        ok &= good
        print("%s: %d energies, max |engine - truth| / %s %.2e, / Y %.2e (tol %.0e of Y): %s" %
              (name, len(es), name, rel, of_y, tol, "ok" if good else "FAIL"))
    return 0 if ok else 1


def main():
    mode = sys.argv[1]
    m = Model(sys.argv[2])
    rows = read_extrap(sys.argv[3])
    if mode == "xs":
        kind, tol = sys.argv[4], float(sys.argv[5])
        worst = max(abs(v - m.sigmas(e)["cte".index(kind)]) / abs(m.sigmas(e)["cte".index(kind)]) for e, v in rows)
        ok = len(rows) > 8 and worst <= tol
        print("sigma_%s: %d energies, max |rel diff| %.2e (tol %.0e): %s" % (kind, len(rows), worst, tol, "ok" if ok else "FAIL"))
        return 0 if ok else 1
    if mode == "fold":
        rows0 = read_extrap(sys.argv[4])
        sigma_lab, tol = float(sys.argv[5]), float(sys.argv[6])
        mutation = sys.argv[7] if len(sys.argv) > 7 else None
        cm = m.mt / (m.mt + m.mn)
        sig = sigma_lab * cm
        es = [e for e, _ in rows]
        t = Truth(m, [e - 6 * sig for e in es] + [e + 6 * sig for e in es], m.alpha ** 3)
        t.prepare_y()
        x, w = np.polynomial.legendre.leggauss(32)
        worst = 0.0
        pairs = list(zip(rows, rows0))[::5]          # every fifth energy (the truth costs ~0.3 s per energy)
        for (e, v), (_, v0) in pairs:
            # the kernel average of Y1 + Y2 over +-5 sigma (the engine's Gaussian window), renormalized
            if mutation == "nofold":     # the terms at the point's energy, not under the kernel
                fold = t.y1(e) + t.y2(e)
            else:
                pts = e + 5 * sig * x
                ker = np.exp(-0.5 * ((pts - e) / sig) ** 2) * w
                vals = np.array([t.y1(p) + t.y2(p) for p in pts])
                fold = np.sum(ker * vals) / np.sum(ker)
            worst = max(worst, abs((v - v0) - fold) / abs(v))
        ok = worst <= tol
        if mutation:
            print("mutation %-6s spread: max |engine - wrong truth| / Y %.2e (tol %.0e): %s" % (mutation, worst, tol,
                  "not told apart" if ok else "told apart"))
        else:
            print("spread: %d energies, max |(Y - Y0) - <Y1 + Y2>| / Y %.2e (tol %.0e): %s" % (len(pairs), worst, tol,
                  "ok" if ok else "FAIL"))
        return 0 if ok else 1
    if mode == "terms":
        return terms_check(m, sys.argv[3:6] + sys.argv[7:8], float(sys.argv[6]))
    terms, tol = int(sys.argv[4]), float(sys.argv[5])
    mutation = sys.argv[6] if len(sys.argv) > 6 else None
    if mutation == "f1" and m.disk:             # F = 1 + D / R_sample whatever the beam
        m.F = 1.0 + m.disk[0] / m.disk[1]
    rows = rows[::int(os.environ.get("TRUTH_STRIDE", "1"))]
    es = [e for e, _ in rows]
    t = Truth(m, es, m.alpha ** 3 if terms == 2 else m.alpha)
    if terms == 2 and mutation != "noy2":
        t.prepare_y()
    worst, size, parts = 0.0, 0.0, []
    for e, v in rows:
        tv = y0(m, e)
        a1 = t.y1(e, mutation) if terms >= 1 else 0.0
        a2 = t.y2(e) if terms == 2 and mutation != "noy2" else 0.0
        tv += a1 + a2
        worst = max(worst, abs(v - tv) / abs(tv))
        parts.append((e, tv - a1 - a2, a1, a2, v))
    label = "Y0" + (" + Y1" if terms >= 1 else "") + (" + Y2" if terms == 2 else "")
    ok = len(rows) > 8 and worst <= tol
    if mutation:
        print("mutation %-6s %s: max |engine - wrong truth| / Y %.2e (tol %.0e): %s" % (mutation, label, worst, tol,
              "not told apart" if ok else "told apart"))
    else:
        r1 = max(p[2] / p[1] for p in parts) if terms >= 1 else 0.0
        r2 = max(p[3] / p[1] for p in parts) if terms == 2 else 0.0
        print("%s: %d energies, max |engine - truth| / Y %.2e (tol %.0e), max Y1/Y0 %.3f, max Y2/Y0 %.3f: %s" %
              (label, len(rows), worst, tol, r1, r2, "ok" if ok else "FAIL"))
    if len(sys.argv) > 7:
        with open(sys.argv[7], "w") as f:
            f.write("# E_cm(MeV) Y0 Y1 Y2 engine\n")
            for p in parts:
                f.write("%.9e %.12e %.12e %.12e %.12e\n" % p)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
