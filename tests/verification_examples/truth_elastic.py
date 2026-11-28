"""Independent m-scheme elastic scattering of spin 1/2 on spin j (identical particles or not), with Coulomb.

The truth of examples/verify_pp_identical and examples/verify_p3he_spin (tests/verification_examples/check.sh).
Reads the <levels> block (one particle pair, open channels, observed widths in eV) and the includeAllJPi /
maxOrbitalMomentum keys of an .azr, builds its own Brune R-matrix (C. R. Brune, Phys. Rev. C 66, 044611 (2002)) with
mpmath Coulomb functions, the collision matrix U = Omega Omega' [1 + 2i sqrt(PP') gamma A gamma] (A. M. Lane and
R. G. Thomas, Rev. Mod. Phys. 30, 257 (1958)), the spin amplitude in the m1 m2 basis

    f_{s'nu', s nu} = f_C delta + (sqrt(pi)/(i k)) sum_{J l l'} sqrt(2l+1) <s nu l 0|J nu> <s' nu' l' m|J nu>
                      (U_{l's', ls} - delta e^{2 i omega_l}) Y_l'^m(theta, 0),

antisymmetrised (symmetrised) for identical fermions (bosons): F = f(theta) + (-1)^s' f(pi - theta), and gives
dsigma/dOmega = Tr M M^dag / ((2j1+1)(2j2+1)) (b/sr, c.m.) and A_y = Tr M sigma_y M^dag / Tr M M^dag (beam, Madison).
No AZURE2 code.  AZURE2's observables are those of this amplitude without a factor i^(l-l'), i.e. channel functions
that carry i^l (--with-il puts the factor in, to see the difference).

usage: python3 truth_elastic.py [--with-il] project.azr E_lab theta_cm [E_lab theta_cm ...]
       prints E_lab (MeV), theta_cm (deg), dsigma/dOmega (b/sr), A_y.  Needs mpmath.
"""
import sys
import mpmath as mp
from fractions import Fraction as Rational

mp.mp.dps = 25
PH = 0  # 1: the factor i^(l - l') in the partial-wave amplitude (--with-il)
HBARC, U, ALPHA = mp.mpf('197.3269804'), mp.mpf('931.49410242'), 1 / mp.mpf('137.035999084')


def half(x):
    return Rational(int(round(2 * float(x))), 2)


def cg(j1, m1, j2, m2, j, m):
    """Clebsch-Gordan <j1 m1 j2 m2|j m> (Condon-Shortley), Racah's closed form."""
    if abs(m1) > j1 or abs(m2) > j2 or abs(m) > j or m1 + m2 != m or j > j1 + j2 or j < abs(j1 - j2):
        return mp.mpf(0)
    f = lambda x: mp.factorial(int(x))
    pre = mp.sqrt((2 * j + 1) * f(j1 + j2 - j) * f(j1 - j2 + j) * f(-j1 + j2 + j) / f(j1 + j2 + j + 1))
    pre *= mp.sqrt(f(j1 + m1) * f(j1 - m1) * f(j2 + m2) * f(j2 - m2) * f(j + m) * f(j - m))
    tot = 0
    for k in range(0, int(j1 + j2 - j) + 1):
        args = [j1 + j2 - j - k, j1 - m1 - k, j2 + m2 - k, j - j2 + m1 + k, j - j1 - m2 + k]
        if min(args) < 0:
            continue
        tot += (-1) ** k / (f(k) * f(args[0]) * f(args[1]) * f(args[2]) * f(args[3]) * f(args[4]))
    return pre * tot


def read_levels(path):
    txt = open(path).read()
    block = txt.split('<levels>')[1].split('</levels>')[0]
    rows = [l.split() for l in block.splitlines() if l.strip() and not l.lstrip().startswith('#')]
    lev = {}
    pair = None
    for r in rows:
        J, pi, Ex = half(r[0]), int(r[1]), mp.mpf(r[2])
        s, l, lid, G = half(float(r[6]) / 2), int(r[7]) // 2, int(r[8]), mp.mpf(r[11])
        pair = dict(j1=half(r[12]), j2=half(r[14]), m1=mp.mpf(r[17]), m2=mp.mpf(r[18]), Z1=int(r[19]),
                    Z2=int(r[20]), sep=mp.mpf(r[21]), a=mp.mpf(r[27]))
        key = (J, pi)
        lev.setdefault(key, {}).setdefault(lid, {'E': Ex - pair['sep'], 'ch': []})['ch'].append((l, s, G))
    cfg = txt.split('<config>')[1].split('</config>')[0]
    allj = 'includeAllJPi=1' in cfg.replace(' ', '')
    lmax = 0
    for line in cfg.splitlines():
        if line.replace(' ', '').startswith('maxOrbitalMomentum='):
            lmax = int(line.split('=')[1].split()[0])
    pair['allJ'], pair['lmax'] = allj, lmax
    return lev, pair


class Model:
    def __init__(self, path):
        self.lev, self.p = read_levels(path)
        p = self.p
        self.mu = p['m1'] * p['m2'] / (p['m1'] + p['m2']) * U
        self.ident = abs(p['m1'] - p['m2']) < 1e-9 and p['Z1'] == p['Z2'] and p['j1'] == p['j2']
        self.groups = {}
        for key, levels in self.lev.items():
            chans = sorted({(l, s) for L in levels.values() for (l, s, G) in L['ch']})
            Ls = []
            for L in levels.values():
                E = L['E']
                g, Sp = {}, {}
                for (l, s, G) in L['ch']:
                    c = self.chan(E, l)
                    g[(l, s)] = abs(G) * mp.mpf('1e-6') / (2 * c['P'])
                    Sp[(l, s)] = mp.diff(lambda e: self.chan(e, l)['S'], E)
                den = 1 - mp.fsum(g[c] * Sp[c] for c in g)
                amp = [mp.sign(G) * mp.sqrt(g[(l, s)] / den) if (l, s) in g else 0 for (l, s) in chans
                       for G in [dict(((ll, ss), GG) for ll, ss, GG in L['ch']).get((l, s), 0)]]
                Ls.append((E, amp))
            self.groups[key] = (chans, Ls)

    def chan(self, E, l):
        p = self.p
        k = mp.sqrt(2 * self.mu * E) / HBARC
        eta = p['Z1'] * p['Z2'] * ALPHA * self.mu / (HBARC * k)
        rho = k * p['a']
        F, G = mp.coulombf(l, eta, rho), mp.coulombg(l, eta, rho)
        Fp = mp.diff(lambda r: mp.coulombf(l, eta, r), rho)
        Gp = mp.diff(lambda r: mp.coulombg(l, eta, r), rho)
        A2 = F * F + G * G
        om = mp.fsum(mp.atan(eta / n) for n in range(1, l + 1))
        return dict(k=k, eta=eta, P=rho / A2, S=rho * (F * Fp + G * Gp) / A2, phi=mp.atan2(F, G), om=om)

    def Umatrix(self, key, E):
        chans, Ls = self.groups[key]
        n, nc = len(Ls), len(chans)
        chs = [self.chan(E, l) for (l, s) in chans]
        Ainv = mp.matrix(n, n)
        for a in range(n):
            for b in range(n):
                Ea, ga = Ls[a]
                Eb, gb = Ls[b]
                v = (Ea - E) if a == b else 0
                for c, (l, s) in enumerate(chans):
                    v -= ga[c] * gb[c] * (chs[c]['S'] + 1j * chs[c]['P'])
                    Sa = self.chan(Ea, l)['S']
                    if a == b:
                        v += ga[c] * gb[c] * Sa
                    else:
                        Sb = self.chan(Eb, l)['S']
                        v += ga[c] * gb[c] * (Sa * (E - Eb) - Sb * (E - Ea)) / (Ea - Eb)
                Ainv[a, b] = v
        A = Ainv ** -1
        Um = {}
        for c in range(nc):
            for d in range(nc):
                s_ = mp.fsum(Ls[a][1][c] * A[a, b] * Ls[b][1][d] for a in range(n) for b in range(n))
                Om = mp.exp(1j * (chs[c]['om'] - chs[c]['phi'] + chs[d]['om'] - chs[d]['phi']))
                Um[(chans[c], chans[d])] = Om * ((1 if c == d else 0) + 2j * mp.sqrt(chs[c]['P'] * chs[d]['P']) * s_)
        return Um, dict(zip(chans, chs))

    def amplitudes(self, E, th):
        """M[(m1', m2'), (m1, m2)] in fm, beam along z, scattering in the x-z plane at c.m. angle th (rad)."""
        p = self.p
        j1, j2 = p['j1'], p['j2']
        c0 = self.chan(E, 0)
        k, eta = c0['k'], c0['eta']

        def fC(t):
            s2 = mp.sin(t / 2) ** 2
            return -eta / (2 * k * s2) * mp.exp(-1j * eta * mp.log(s2))
        svals = [j1 + j2 - i for i in range(int(2 * min(j1, j2)) + 1)]
        # channel-spin amplitude f[(s', nu'), (s, nu)]
        f = {}
        for s in svals:
            for nu in [s - i for i in range(int(2 * s) + 1)]:
                for sp in svals:
                    for nup in [sp - i for i in range(int(2 * sp) + 1)]:
                        v = 0
                        if s == sp and nu == nup:
                            v = fC(th) + ((-1) ** int(s) * fC(mp.pi - th) if self.ident else 0)
                        f[(sp, nup), (s, nu)] = v
        for key in self.groups:
            J = key[0]
            Um, chs = self.Umatrix(key, E)
            for (cp, c), u in Um.items():
                (lp, sp), (l, s) = cp, c
                t = u - (mp.exp(2j * chs[c]['om']) if cp == c else 0)
                sym = (1 + (-1) ** (lp + int(sp))) if self.ident else 1
                for nu in [s - i for i in range(int(2 * s) + 1)]:
                    if abs(nu) > J:
                        continue
                    for nup in [sp - i for i in range(int(2 * sp) + 1)]:
                        m = nu - nup
                        if abs(m) > lp:
                            continue
                        Y = mp.spherharm(lp, int(m), th, 0)
                        coef = (mp.sqrt(mp.pi) / (1j * k)) * (1j ** ((l - lp) * PH)) * mp.sqrt(2 * l + 1) * \
                            cg(s, nu, l, 0, J, nu) * cg(sp, nup, lp, m, J, nu)
                        f[(sp, nup), (s, nu)] += sym * coef * t * Y
        if p['allJ']:  # hard-sphere partial waves of every (l, s, J) not in a level's group (includeAllJPi)
            have = {(key[0], l, s) for key, (chans, Ls) in self.groups.items() for (l, s) in chans}
            for l in range(p['lmax'] + 1):
                ch = self.chan(E, l)
                t = mp.exp(2j * (ch['om'] - ch['phi'])) - mp.exp(2j * ch['om'])
                for s in svals:
                    if self.ident and (l + int(s)) % 2:
                        continue
                    sym = 2 if self.ident else 1
                    J = abs(l - s)
                    while J <= l + s:
                        if (J, l, s) not in have:
                            for nu in [s - i for i in range(int(2 * s) + 1)]:
                                if abs(nu) > J:
                                    continue
                                for nup in [s - i for i in range(int(2 * s) + 1)]:
                                    m = nu - nup
                                    if abs(m) > l:
                                        continue
                                    coef = (mp.sqrt(mp.pi) / (1j * k)) * mp.sqrt(2 * l + 1) * \
                                        cg(s, nu, l, 0, J, nu) * cg(s, nup, l, m, J, nu)
                                    f[(s, nup), (s, nu)] += sym * coef * t * mp.spherharm(l, int(m), th, 0)
                        J += 1
        ms1 = [j1 - i for i in range(int(2 * j1) + 1)]
        ms2 = [j2 - i for i in range(int(2 * j2) + 1)]
        M = {}
        for a1 in ms1:
            for a2 in ms2:
                for b1 in ms1:
                    for b2 in ms2:
                        v = 0
                        for (sp, nup), (s, nu) in f:
                            v += cg(j1, a1, j2, a2, sp, nup) * cg(j1, b1, j2, b2, s, nu) * f[(sp, nup), (s, nu)]
                        M[(a1, a2), (b1, b2)] = v
        return M, ms1, ms2

    def observables(self, Elab, thdeg):
        p = self.p
        E = Elab * p['m2'] / (p['m1'] + p['m2'])
        M, ms1, ms2 = self.amplitudes(E, mp.radians(thdeg))
        n = len(ms1) * len(ms2)
        tot = mp.fsum(abs(v) ** 2 for v in M.values())
        # beam sigma_y: <m|sy|m'>, m = +1/2, -1/2: [[0, -i], [i, 0]]
        h = Rational(1, 2)
        sy = {(h, -h): -1j, (-h, h): 1j}
        num = 0
        for (o, i1), v in M.items():
            for (b1, b1p), y in sy.items():
                if i1[0] != b1p:
                    continue
                w = M.get((o, (b1, i1[1])))
                # Tr(M sy M^dag) = sum M[o,(b1,m2)] sy[b1,b1'] conj(M[o,(b1',m2)])
                num += w * y * mp.conj(v)
        return tot / n / 100, mp.re(num) / tot


if __name__ == '__main__':
    args = sys.argv[1:]
    if args and args[0] == '--with-il':
        PH = 1
        args = args[1:]
    m = Model(args[0])
    a = [mp.mpf(x) for x in args[1:]]
    for Elab, th in zip(a[0::2], a[1::2]):
        x, ay = m.observables(Elab, th)
        print(mp.nstr(Elab, 8), mp.nstr(th, 8), mp.nstr(x, 15), mp.nstr(ay, 15))
