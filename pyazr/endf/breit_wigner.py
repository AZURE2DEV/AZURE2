"""Breit-Wigner resolved-resonance files (ENDF-102, 2023 edition, cited by printed page) as AZURE2 projects in the
Breit-Wigner calculation mode: LRF=1 (single-level, SLBW) and LRF=2 (multilevel, MLBW), pp. 66-67, Appendix D.1.1-
D.1.2 pp. 345-350.

:func:`read_lrf12` reads such a subsection into the :class:`~pyazr.endf.resonances.LRF7` record the Reich-Moore reader
makes (``krm=3``, ``ifg=0``, ``lrf`` 1 or 2), so that :func:`pyazr.endf.reich_moore.to_project_reich_moore` writes
it, with ``use_mlbw=1`` (LRF=2) or ``use_slbw=1`` (LRF=1), ``use_brune=0``, ``transform=0`` and the shift of eq. D.9
(``use_shift`` left at its default, 1) in place of Reich-Moore's options:

- pairs: the photon pair first (GG, a constant width: Gamma_gamma = 2 gamma^2, P = 1, eq. D.4), the neutron pair,
  a fission pair (GF, constant: eq. D.6; MT=18, P = 1) where a level has GF != 0, and with LRX=1 a competitive pair
  (MT=51, Q = QX: "an inelastic process to the first excited state", p. 67; the residual's spin and parity taken as
  the target's) with GX = GT - (GN + GG + GF) (eq. D.8) on a channel of the neutron's l and radii, whose penetrability
  is taken at E + QX ("the channel energy for use in the penetrability factor", p. 67; 0 below that threshold,
  p. 349);
- one neutron channel per (l, J): ENDF's MLBW sums the levels of one l and J in one amplitude, whatever their channel
  spin (eqs. D.15, D.20; FUDGE keeps no channel spin for LRF=1 and 2).  The channel spin is the lowest of I -/+ 1/2
  that couples l to J; for each l = 0 ... the largest l a spin group without levels for every other (J, s) (their
  hard-sphere scattering; FUDGE's "missing g-factor");
- radii (p. 349): the phase at AP, P and S at eq. D.14's radius (NAPS=0) or at AP (NAPS=1), as the Reich-Moore reader;
- widths to amplitudes: gamma = sqrt(GN / (2 P_l(|E_r|))) (eq. D.7: Gamma_n(E) = P(E) GN / P(|E_r|)), as the
  Reich-Moore reader with Q = 0.

NRO=1 with NAPS=0: the caller hands the table AP(E), the neutron channels' phase radius against energy.
Refused: NRO=1 with another NAPS or interpolation law than linear-linear (by the caller), NAPS other than 0 and 1, a negative AJ (no channel spin in LRF=1 and 2; FUDGE refuses
it too), a J no channel spin of l reaches, LRX=1 with GT < GN + GG + GF.  With LRX=0, GT is not read: Gamma = GN + GG
+ GF (p. 67).
"""

import collections

from ..errors import FormatRefused
from .reich_moore import FORMULA_MASSES, _allowed_j, formula_radius
from .resonances import LRF7, Channel, Level, ParticlePair, SpinGroup

#: GT - (GN + GG + GF) of an LRX=1 level below this fraction of GT is a rounding of the file, taken as no competitive
#: width
GX_ROUNDING = 1e-6


def _refuse(source, what, allowed, fix):
    return FormatRefused(what=f"{source}: {what}", allowed=allowed, fix=fix)


def read_lrf12(c, source, head, iso, rng, formula_mass="u", radius_table=()):
    """The LRF=1 or LRF=2 subsection at cursor ``c`` (after the range CONT ``rng``, pp. 66-67) as an LRF7 record
    (KRM=3, IFG=0, ``lrf`` the file's).  ``head``, ``iso``: the HEAD and isotope CONTs; ``formula_mass`` as
    :func:`pyazr.endf.reich_moore.read_lrf3`.  Where the l-lists give different AWRI the last is the target's mass,
    and the competitive pair takes the first nonzero QX (as FUDGE, which reads one AWRI).  ``radius_table``: the
    pairs (E in eV lab, AP in 1e-12 cm) of an NRO=1 range (NAPS=0), the neutron channels' phase radius against
    energy; the record's ``radius_table``."""
    from .material import M_NEUTRON_U
    if formula_mass not in FORMULA_MASSES:
        raise ValueError(f"formula_mass is one of {FORMULA_MASSES}, not {formula_mass!r}")
    lrf, naps = rng.l2, rng.n2
    if naps not in (0, 1):
        raise _refuse(source, f"LRF={lrf} with NAPS={naps}", "NAPS=0 (P and S at the radius of eq. D.14, "
                      "the phase at AP) or NAPS=1 (AP everywhere), p. 349", "NAPS=2 belongs to NRO=1; correct the file")
    spi_rec = c.cont()
    spi, ap, nls = spi_rec.c1, spi_rec.c2, spi_rec.n1
    notes = []
    by_l = collections.OrderedDict()   # l -> {(J, s): [(ER, GN, GG, GF, GX)]}
    awris, qx, fission, compet, gt_unread = [], None, False, False, 0
    for _ in range(nls):
        lst = c.list()
        awri, qx_l, l, lrx, nrs = lst.c1, lst.c2, lst.l1, lst.l2, lst.n2
        awris.append(awri)
        if lrx and qx is None:
            qx = qx_l
        groups = by_l.setdefault(l, collections.OrderedDict())
        for k in range(nrs):
            er, aj, gt, gn, gg, gf = lst.values[6 * k:6 * k + 6]
            if aj < 0.0:
                raise _refuse(source, f"l={l}, ER={er:.10g} eV: AJ={aj:g} < 0", "AJ >= 0 in LRF=1 and 2 (the sign "
                              "gives a channel spin in LRF=3 only, p. 66; FUDGE refuses it too)", "correct AJ")
            J = aj
            s = next((s for s in sorted({abs(spi - 0.5), spi + 0.5})
                      if any(abs(J - j) < 1e-9 for j in _allowed_j(l, s))), None)
            if s is None:
                raise _refuse(source, f"l={l}, ER={er:.10g} eV: J={J:g} is reached by no channel spin of I={spi:g} + n",
                              "|l - s| <= J <= l + s", "correct AJ in the file")
            gx = 0.0
            if lrx:
                gx = gt - (gn + gg + gf)
                if gx < 0.0 and -gx > GX_ROUNDING * abs(gt):
                    raise _refuse(source, f"l={l}, ER={er:.10g} eV: LRX=1 with GT={gt:g} < GN + GG + GF = "
                                  f"{gn + gg + gf:g}", "GT >= GN + GG + GF: GX = GT - (GN + GG + GF), eq. D.8 (p. 347)",
                                  "correct GT in the file")
                if gx < 0.0 or gx <= GX_ROUNDING * abs(gt):
                    gx = 0.0
                if gx and qx_l != qx:
                    raise _refuse(source, f"l={l}: QX={qx_l:g} eV, another l-list QX={qx:g} eV", "one competitive "
                                  "reaction (p. 67: the first excited state)", "correct QX in the file")
            elif abs(gt - (gn + gg + gf)) > 1e-6 * max(abs(gt), 1e-30):
                gt_unread += 1
            fission = fission or gf != 0.0
            compet = compet or gx != 0.0
            groups.setdefault((J, s), []).append((er, gn, gg, gf, gx))
    awri = awris[-1] if awris else head.c2
    if len(set(awris)) > 1:
        notes.append(f"the l-lists give AWRI {', '.join(f'{a:.7g}' for a in awris)}: the last, {awri:.7g}, taken "
                     "(as FUDGE)")
    if gt_unread:
        notes.append(f"{gt_unread} level(s) with LRX=0 and GT != GN + GG + GF: GT not read, Gamma = GN + GG + GF "
                     "(p. 67)")
    # for l = 0 ... the largest l, a spin group without levels for every (J, s) missing: the hard-sphere scattering of
    # the channel spins and J the file has no level in (FUDGE's missing g-factor, summed over l = 0 ... L_max)
    added = 0
    for l in range(max(by_l) + 1 if by_l else 0):
        groups = by_l.setdefault(l, collections.OrderedDict())
        for s in sorted({abs(spi - 0.5), spi + 0.5}):
            for J in _allowed_j(l, s):
                if (J, s) not in groups:
                    groups[(J, s)] = []
                    added += 1
    by_l = collections.OrderedDict(sorted(by_l.items()))
    if added:
        notes.append(f"{added} spin group(s) without levels added: the (J, s) of each l = 0 ... {max(by_l)} without "
                     "levels (their hard-sphere scattering, eq. D.2's (2l+1) 4 sin^2 phi)")
    z = int(round(head.c1)) // 1000
    gamma = ParticlePair(0.0, awri + 1.0, 0.0, float(z), 1.0, 0.0, 0.0, -1, 0, 102, 1.0, 1.0)
    neutron = ParticlePair(1.0, awri, 0.0, float(z), 0.5, spi, 0.0, 1, 1, 2, 1.0, 1.0)
    pairs = [gamma, neutron]
    k_fission = k_compet = None
    if fission:
        pairs.append(ParticlePair(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1, 0, 18, 1.0, 1.0))
        k_fission = len(pairs)
        notes.append("fission widths GF on one fission pair (MT=18, P = 1, constant: eq. D.6), gamma = sign(GF) "
                     "sqrt(|GF| / 2)")
    if compet:
        pairs.append(ParticlePair(1.0, awri, 0.0, float(z), 0.5, spi, qx, 1, 1, 51, 1.0, 1.0))
        k_compet = len(pairs)
        notes.append(f"LRX=1: the competitive width GX = GT - (GN + GG + GF) (eq. D.8) on an inelastic pair (MT=51, "
                     f"Q = QX = {qx:.10g} eV; the residual's spin and parity are the target's, as MF=2 holds no other),"
                     " the neutron's l and radii, P at E + QX")
    mass = awri * M_NEUTRON_U if formula_mass == "u" else awri
    radius_pen = formula_radius(mass) if naps == 0 else ap
    if naps == 0:
        notes.append(f"NAPS=0: penetrability radius {radius_pen * 10.0:.6g} fm (eq. D.14, the target mass "
                     + ("in u, AWRI x m_n, as FUDGE and SAMMY" if formula_mass == "u" else "AWRI as ENDF-102 writes it")
                     + (f"); phase radius AP = {ap * 10.0:.6g} fm" if not radius_table else
                        f"); NRO=1: the neutron channels' phase radius is the file's AP(E), {len(radius_table)} points "
                        f"from {radius_table[0][0]:.6g} to {radius_table[-1][0]:.6g} eV, linear between them "
                        f"({min(a for _, a in radius_table) * 10.0:.6g} to "
                        f"{max(a for _, a in radius_table) * 10.0:.6g} fm); the AP of the SPI record "
                        f"({ap * 10.0:.6g} fm) is not used for them"))
    spin_groups = []
    for l, groups in by_l.items():
        parity = 1 if l % 2 == 0 else -1
        for (J, s) in sorted(groups, key=lambda js: (js[0], js[1])):
            rows = sorted(groups[(J, s)])
            channels = [Channel(1, l, 1.0, 0.0, 0.0, 0.0), Channel(2, l, s, 0.0, ap, radius_pen)]
            has_f = k_fission is not None and any(r[3] for r in rows)
            has_x = k_compet is not None and any(r[4] for r in rows)
            if has_f:
                channels.append(Channel(k_fission, 0, 0.0, 0.0, 0.0, 0.0))
            if has_x:
                channels.append(Channel(k_compet, l, s, 0.0, ap, radius_pen))
            levels = tuple(Level(er, (gg, gn) + ((gf,) if has_f else ()) + ((gx,) if has_x else ()))
                           for er, gn, gg, gf, gx in rows)
            spin_groups.append(SpinGroup(J, parity, tuple(channels), levels))
    notes.append(f"LRF={lrf} holds no channel spin and no parity of the target: the lowest channel spin that reaches "
                 "J, and + (the cross sections depend on neither)")
    return LRF7(head.c1, head.c2, iso.c1, iso.c2, rng.c1, rng.c2, naps, 0, 3, 0, tuple(pairs), tuple(spin_groups),
                source, lrf=lrf, notes=tuple(notes), radius_table=tuple(radius_table))
