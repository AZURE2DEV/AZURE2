"""Independent truth for examples/verify_alpha12c_brune: a Brune-parametrised R-matrix written from the formulas.

alpha + 12C with two 1- levels that decay to 12C(0+, g.s.) and 12C(0+, 7.65407 MeV) and one 2+ level, all alpha
channels, Coulomb.  mpmath Coulomb functions F, G and their derivatives give P, S and phi; the Brune amplitudes come
from the observed widths (Brune, Phys. Rev. C 66, 044611 (2002), DOI 10.1103/PhysRevC.66.044611); the level matrix
and collision matrix are those of Lane and Thomas, Rev. Mod. Phys. 30, 257 (1958), DOI 10.1103/RevModPhys.30.257,
with the Brune level matrix.  No AZURE2 code is used.  Writes the data files of the example (python3 truth.py):

  data/a0a1.dat   sigma(a0 -> a1), 12C(a,a1)12C(7.654), b, against E_cm of the entrance (alpha + 12C g.s.)
  data/a1a0.dat   sigma(a1 -> a0), the inverse reaction, b, against E_cm of alpha + 12C(7.654)
  data/el_<t>.dat elastic dsigma/dOmega (Rutherford + nuclear + interference), b/sr, theta_cm = t

The inverse reaction is computed from its own |U_10|^2 and wave number, so its agreement with the engine is also a
check of detailed balance.  Each file has columns E_cm(MeV), theta_cm(deg) (0 for sigma), value, error (error 1e-3 of the value).
"""
import os
import mpmath as mp

mp.mp.dps = 20
HBARC, U, ALPHA = mp.mpf('197.3269804'), mp.mpf('931.49410242'), 1 / mp.mpf('137.035999084')
m1, m2 = mp.mpf('4.00260325413'), mp.mpf('12.0')
mu = m1 * m2 / (m1 + m2) * U
Z1Z2, R, S, E2 = 12, mp.mpf(5), mp.mpf('7.16192'), mp.mpf('7.65407')
thr = [mp.mpf(0), E2]                       # thresholds of the two alpha channels (MeV, c.m.)
levels = {1: [(mp.mpf(16.0), [200e3, 2e3]), (mp.mpf(16.4), [-100e3, 20e3])], 2: [(mp.mpf(15.5), [80e3])]}
lofJ = {1: 1, 2: 2}                         # E_x (MeV) and observed widths (eV, signed) per channel


def chan(E, l):
    """k (fm^-1), eta, P, S, phi, omega of an alpha + 12C channel at c.m. kinetic energy E (MeV)."""
    k = mp.sqrt(2 * mu * E) / HBARC
    eta = Z1Z2 * ALPHA * mu / (HBARC * k)
    rho = k * R
    F, G = mp.coulombf(l, eta, rho), mp.coulombg(l, eta, rho)
    Fp = mp.diff(lambda r: mp.coulombf(l, eta, r), rho)
    Gp = mp.diff(lambda r: mp.coulombg(l, eta, r), rho)
    A2 = F * F + G * G
    return dict(k=k, eta=eta, P=rho / A2, S=rho * (F * Fp + G * Gp) / A2, phi=mp.atan2(F, G),
                om=mp.fsum(mp.atan(eta / n) for n in range(1, l + 1)))


def brune_amplitudes(J):
    l, out = lofJ[J], []
    for Ex, G in levels[J]:
        E = Ex - S
        g = [abs(Gc) * mp.mpf('1e-6') / (2 * chan(E - thr[c], l)['P']) for c, Gc in enumerate(G)]
        Sp = [mp.diff(lambda e: chan(e, l)['S'], E - thr[c]) for c in range(len(G))]
        den = 1 - mp.fsum(gi * s for gi, s in zip(g, Sp))
        out.append((E, [mp.sign(Gc) * mp.sqrt(gi / den) for Gc, gi in zip(G, g)]))
    return out


GAM = {J: brune_amplitudes(J) for J in levels}


def Umatrix(J, E):
    """Collision matrix U_cc' = Omega_c Omega_c' [delta + 2i sqrt(P_c P_c') gamma^T A gamma] at E (MeV, entrance c.m.)."""
    l, lev = lofJ[J], GAM[J]
    n, nc = len(lev), len(lev[0][1])
    chs = [chan(E - thr[c], l) for c in range(nc)]
    Ainv = mp.matrix(n, n)
    for a in range(n):
        for b in range(n):
            (Ea, ga), (Eb, gb) = lev[a], lev[b]
            v = (Ea - E) if a == b else 0
            for c in range(nc):
                v -= ga[c] * gb[c] * (chs[c]['S'] + 1j * chs[c]['P'])
                Sa = chan(Ea - thr[c], l)['S']
                if a == b:
                    v += ga[c] * gb[c] * Sa
                else:
                    Sb = chan(Eb - thr[c], l)['S']
                    v += ga[c] * gb[c] * (Sa * (E - Eb) - Sb * (E - Ea)) / (Ea - Eb)
            Ainv[a, b] = v
    A = Ainv ** -1
    Um = mp.matrix(nc, nc)
    for c in range(nc):
        for d in range(nc):
            s = mp.fsum(lev[a][1][c] * A[a, b] * lev[b][1][d] for a in range(n) for b in range(n))
            Om = mp.exp(1j * (chs[c]['om'] - chs[c]['phi'] + chs[d]['om'] - chs[d]['phi']))
            Um[c, d] = Om * ((1 if c == d else 0) + 2j * mp.sqrt(chs[c]['P'] * chs[d]['P']) * s)
    return Um, chs


def sigma(E, c_in, c_out):
    """Angle-integrated sigma (b) from channel c_in to c_out; E = c.m. energy of the entrance alpha + 12C(g.s.)."""
    Um, chs = Umatrix(1, E)
    return mp.pi / chs[c_in]['k'] ** 2 * 3 * abs(Um[c_out, c_in]) ** 2 / 100


def dsdo_el(E, th_deg):
    """Elastic alpha + 12C(g.s.) dsigma/dOmega (b/sr), c.m.; AZURE2's U = e^{2i omega} S_nuc."""
    th = mp.radians(th_deg)
    c0 = chan(E, 0)
    k, eta = c0['k'], c0['eta']
    s2 = mp.sin(th / 2) ** 2
    f = -eta / (2 * k * s2) * mp.exp(-1j * eta * mp.log(s2))
    for J in levels:
        Um, chs = Umatrix(J, E)
        l = lofJ[J]
        f += (2 * l + 1) * (Um[0, 0] - mp.exp(2j * chs[0]['om'])) * mp.legendre(l, mp.cos(th)) / (2j * k)
    return abs(f) ** 2 / 100


def write(name, rows, head):
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, 'data', name), 'w') as f:
        f.write('# ' + head + '\n# truth.py (mpmath, independent of AZURE2); error = 1e-3 of the value\n')
        for r in rows:
            f.write(' '.join(mp.nstr(x, 12) for x in r[:-1]) + ' ' + mp.nstr(r[-1] * mp.mpf('1e-3'), 6) + '\n')


if __name__ == '__main__':
    Es = [mp.mpf('7.9') + mp.mpf('0.1') * i for i in range(21)]        # 7.9 .. 9.9 MeV (c.m., entrance)
    write('a0a1.dat', [(E, 0, v, v) for E in Es for v in [sigma(E, 0, 1)]],
          'E_cm(MeV, alpha+12C g.s.) 0 sigma(b) of 12C(a,a1)12C(7.654) error')
    write('a1a0.dat', [(E - E2, 0, v, v) for E in Es for v in [sigma(E, 1, 0)]],
          'E_cm(MeV, alpha+12C(7.654)) 0 sigma(b) of the inverse reaction error')
    for t in (60, 90, 150):
        write('el_%d.dat' % t, [(E, t, v, v) for E in Es for v in [dsdo_el(E, t)]],
              'E_cm(MeV) theta_cm(deg) dsigma/dOmega(b/sr) error')
