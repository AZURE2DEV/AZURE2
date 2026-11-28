"""Independent truth for examples/verify_thm_hoes: the THM half-off-energy-shell (HOES) cross section of the
documented formula, evaluated without AZURE2 code (mpmath Coulomb and spherical Bessel functions).

    sigma_HOES(E) ~ sum_J (2J+1) K(E) 2 P_f(E) sum_{s,l} | sum_{lambda,mu} gamma_{lambda f} A_{lambda mu}
                    gamma_{mu c} M_l(p) |^2,
    M_l(p) = (B_c - 1) j_l(p a) - p a j_l'(p a),   p = sqrt(2 mu_xA (E + B_xs)) / hbar,

(Tumino et al., Annu. Rev. Nucl. Part. Sci. 71, 345 (2021), DOI 10.1146/annurev-nucl-102419-033642, eqs. 50-51;
docs/source/theory/thm_implementation.rst) with the default options of the <thm> block: incoherent entrance l,
vertex = constant (B_c = S_c at the lowest level of the J group), kinematics = lacognata (K = k_f / mu_f).  The level
matrix A is the Brune level matrix (Brune, Phys. Rev. C 66, 044611 (2002), DOI 10.1103/PhysRevC.66.044611) of two
1/2+ levels of 19F with a p + 18O channel (l = 0, the THM entrance, d = p + n, B_xs = 2.224566 MeV) and an
alpha + 15N channel (l = 1).  The scale of HOES data is arbitrary (the norm is profiled), so the data file holds the
truth times 1e3, error 1e-3 of the value: the engine's chi^2 is then ~0 only if the energy dependence agrees.
Writes data/hoes.dat (E_cm of p + 18O in MeV).
"""
import os
import mpmath as mp

mp.mp.dps = 20
HBARC, U, ALPHA = mp.mpf('197.3269804'), mp.mpf('931.49410242'), 1 / mp.mpf('137.035999084')
# channels: (m1, m2, Z1 Z2, separation energy, radius, l)
CH = [dict(m1=mp.mpf('1.00727647'), m2=mp.mpf('17.99477097'), zz=8, sep=mp.mpf('7.9936'), a=mp.mpf('5.1'), l=0),
      dict(m1=mp.mpf('4.00150618'), m2=mp.mpf('14.99626884'), zz=14, sep=mp.mpf('4.013799'), a=mp.mpf('5.7'), l=1)]
BXS = mp.mpf('2.224566')
LEVELS = [(mp.mpf('8.6026'), [2000.0, 30000.0]), (mp.mpf('8.8058'), [-10000.0, 20000.0])]   # E_x (MeV), Gamma (eV)


def chan(c, E):
    """P, S, k, mu of channel c at the energy E (MeV) above the p + 18O threshold."""
    ch = CH[c]
    Ec = E + CH[0]['sep'] - ch['sep']
    mu = ch['m1'] * ch['m2'] / (ch['m1'] + ch['m2']) * U
    k = mp.sqrt(2 * mu * Ec) / HBARC
    eta = ch['zz'] * ALPHA * mu / (HBARC * k)
    rho, l = k * ch['a'], ch['l']
    F, G = mp.coulombf(l, eta, rho), mp.coulombg(l, eta, rho)
    Fp = mp.diff(lambda r: mp.coulombf(l, eta, r), rho)
    Gp = mp.diff(lambda r: mp.coulombg(l, eta, r), rho)
    A2 = F * F + G * G
    return dict(P=rho / A2, S=rho * (F * Fp + G * Gp) / A2, k=k, mu=mu)


def brune():
    out = []
    for Ex, G in LEVELS:
        E = Ex - CH[0]['sep']
        g = [abs(Gc) * mp.mpf('1e-6') / (2 * chan(c, E)['P']) for c, Gc in enumerate(G)]
        Sp = [mp.diff(lambda e: chan(c, e)['S'], E) for c in range(2)]
        den = 1 - mp.fsum(x * y for x, y in zip(g, Sp))
        out.append((E, [mp.sign(Gc) * mp.sqrt(x / den) for Gc, x in zip(G, g)]))
    return out


LEV = brune()


def hoes(E):
    n = len(LEV)
    chs = [chan(c, E) for c in range(2)]
    Ainv = mp.matrix(n, n)
    for a in range(n):
        for b in range(n):
            (Ea, ga), (Eb, gb) = LEV[a], LEV[b]
            v = (Ea - E) if a == b else 0
            for c in range(2):
                v -= ga[c] * gb[c] * (chs[c]['S'] + 1j * chs[c]['P'])
                Sa = chan(c, Ea)['S']
                if a == b:
                    v += ga[c] * gb[c] * Sa
                else:
                    Sb = chan(c, Eb)['S']
                    v += ga[c] * gb[c] * (Sa * (E - Eb) - Sb * (E - Ea)) / (Ea - Eb)
            Ainv[a, b] = v
    A = Ainv ** -1
    e = CH[0]
    mu = e['m1'] * e['m2'] / (e['m1'] + e['m2']) * U
    p = mp.sqrt(2 * mu * (E + BXS)) / HBARC
    x = p * e['a']
    Bc = chan(0, min(L[0] for L in LEV))['S']       # vertex = constant: S_c at the lowest level of the group
    j0, j0p = mp.sin(x) / x, mp.cos(x) / x - mp.sin(x) / x ** 2
    M = (Bc - 1) * j0 - x * j0p
    amp = mp.fsum(LEV[a][1][1] * A[a, b] * LEV[b][1][0] * M for a in range(n) for b in range(n))
    K = chs[1]['k'] / chs[1]['mu']
    return 2 * K * 2 * chs[1]['P'] * abs(amp) ** 2     # (2J+1) = 2


if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, 'data', 'hoes.dat'), 'w') as f:
        f.write('# THM HOES 18O(p,a)15N, arbitrary units: truth.py x 1e3 (mpmath, independent of AZURE2)\n')
        f.write('# E_cm(MeV, p + 18O) 0 value error(1e-3 of the value)\n')
        for i in range(41):
            E = mp.mpf('0.45') + mp.mpf('0.0125') * i
            v = 1000 * hoes(E)
            f.write('%s 0 %s %s\n' % (mp.nstr(E, 8), mp.nstr(v, 12), mp.nstr(v * mp.mpf('1e-3'), 6)))
