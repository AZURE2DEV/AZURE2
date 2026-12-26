"""Reich-Moore-form resolved-resonance files (ENDF-102, 2023 edition, cited by printed page) as AZURE2 projects:
LRF=3 (Reich-Moore, pp. 67-68) and LRF=7 with KRM=3 (R-Matrix Limited, the first pair gamma + compound nucleus
whose width is eliminated, pp. 71-74, Appendix D.1.7 pp. 354-356).

- :func:`read_lrf3`: an LRF=3 subsection as an :class:`~pyazr.endf.resonances.LRF7` record with KRM=3 and IFG=0,
  the way FUDGE's ENDF -> GNDS translation turns it into an R-matrix (the reference the conversion is tested
  against; where SAMMY reads a file differently, ``convention`` chooses, :data:`CONVENTIONS`): one neutron channel per (l, J, s), the channel spin from the sign of AJ (p. 66: AJ < 0 the lower,
  AJ > 0 the higher of I -/+ 1/2; AJ = 0 gives s = l), a J the sign cannot reach taken with s = I - 1/2 (older files
  write every AJ positive, p. 61), and for each l a spin group without levels for every (J, s) the file does not
  list ("the hard-sphere contribution from the second channel spin must be added separately", p. 100).  The
  radiation width GG is the eliminated width of a photon pair, the first pair as in KRM=3.
- :func:`to_project_reich_moore`: such a record (or an LRF=7, KRM=3 file's, or an LRF=1/2 record of
  :mod:`pyazr.endf.breit_wigner`, written in AZURE2's Breit-Wigner mode instead) as a new format-3 project in the formal
  basis with AZURE2's Reich-Moore option (``use_rmc=1``, ``use_brune=0``, ``use_shift=0``, ``transform=0``): the
  file's S - B = 0 (SHF=0, p. 72; with SHF=1 on the particle pairs ``use_shift=1`` and the channels' boundary
  conditions BND as ``boundary_condition`` records), level energies E_x = S + ER m_B/(m_A + m_B), reduced-width amplitudes on the c.m.
  scale, the eliminated width on one photon pair (Gamma_gamma = 2 gamma^2, P = 1), each channel's penetrability
  radius (APT) and phase radius (APE) as ``channel_radius`` records where they differ from the pair's radius.

Widths of IFG=0 files are turned into amplitudes with the penetrability at |ER m_B/(m_A + m_B) + Q| of the channel's
pair, the signed level energy (SAMMY's rule, src/new/mnew3.f90; FUDGE's |E_lambda - threshold|), which these files
were made with; ENDF-102 p. 73 says P at |ER| for a negative ER, which differs where Q != 0.
"""

import collections
import dataclasses
import math
import os
import warnings

from ..errors import FormatRefused
from .material import M_NEUTRON_U
from .resonances import LRF7, Channel, Level, ParticlePair, SpinGroup, amplitude_scale, lab_factor

EV_PER_MEV = 1e6
FM_PER_ENDF_LENGTH = 10.0  # radii in 1e-12 cm (p. 73) = 10 fm
#: The level written for a spin group without levels lies at this multiple of EH (lab): a zero-width level gives
#: the group's channels their hard-sphere scattering and nothing else.
EMPTY_GROUP_LEVEL = 10.0


#: The mass in the radius formula of NAPS=0 files: "u" (AWRI times the neutron mass, as FUDGE's reconstruction and
#: SAMMY compute it; the default) or "awri" (AWRI itself, as ENDF-102 eq. D.14 writes it).  On ENDF/B-VIII.1 86Kr the
#: two differ by 1.7e-3 in the cross sections; FUDGE's reconstruction is reproduced with "u" (4e-8).
FORMULA_MASSES = ("u", "awri")
#: Whose reading of an LRF=3 file where the two codes differ: "sammy" (the default) or "fudge".
#:   the target mass: the HEAD record's AWR (SAMMY) or the AWRI of the last l-list (FUDGE);
#:   NAPS=1 with APL != AP: APL in penetrability and phase (SAMMY) or AP in the penetrability (FUDGE);
#:   l the file does not list: hard-sphere spin groups at AP for l up to NLSC inclusive (SAMMY) or none (FUDGE).
CONVENTIONS = ("sammy", "fudge")


def formula_radius(mass):
    """The channel radius of ENDF-102 eq. (D.14), p. 349, in 1e-12 cm: a = 0.123 A^(1/3) + 0.08, ``mass`` the
    target's (the manual writes AWRI, in neutron masses; FUDGE and SAMMY's RadiusInformation::getCalcRadius take
    the mass in u, AWRI times the neutron mass: 0.29 % more inside the cube root)."""
    return 0.123 * mass ** (1.0 / 3.0) + 0.08


def _refuse(source, what, allowed, fix):
    return FormatRefused(what=f"{source}: {what}", allowed=allowed, fix=fix)


def _spin(x):
    """A spin as a record writes it: 0, 1, 3/2 (a half-integer as n/2)."""
    twice = int(round(2 * x))
    return str(twice // 2) if twice % 2 == 0 else f"{twice}/2"


def _allowed_j(l, s):
    return [abs(l - s) + k for k in range(int(round(l + s - abs(l - s))) + 1)]


# ------------------------------------------------------------------------------------------------- reading LRF=3
def read_lrf3(c, source, head, iso, rng, formula_mass="u", convention="sammy"):
    """The LRF=3 subsection at cursor ``c`` (after the range CONT ``rng``, pp. 67-68) as an LRF7 record (KRM=3,
    IFG=0).  ``head``, ``iso``: the HEAD and isotope CONTs.  Radii (pp. 63, 67): the phase radius APE is APL of
    the channel's l (AP where APL = 0); the penetrability radius APT is that same radius for NAPS=1 (a nonzero APL is
    the channel radius of its l in penetrability, shift and phase: SAMMY's and OpenMC's reading; FUDGE keeps AP in
    the penetrability) and eq. D.14's radius for NAPS=0, with the mass ``formula_mass`` (:data:`FORMULA_MASSES`).
    The fission widths GFA and GFB (p. 67) are two
    signed fission channels of a fission pair (MT=18, PNT=-1: P = 1), the third pair, in every spin group with levels
    where the file has such a width (channel labels l = 0 for GFA, 1 for GFB; ENDF-102 eq. D.26, SAMMY's
    ReichMooreCalc).  Refused: NRO=1 (by the caller), NAPS other than 0 and 1, a J that no channel spin of l reaches.
    ``convention`` (:data:`CONVENTIONS`) sets the four readings in which SAMMY and FUDGE differ:
    the target mass (SAMMY: the HEAD record's AWR; FUDGE: the AWRI of the last l-list); the penetrability radius of
    a NAPS=1 file with APL != AP (SAMMY: APL; FUDGE: AP); the l the file does not list (SAMMY: spin groups without
    levels, hard-sphere scattering at AP, for every l up to NLSC inclusive, none where the file's AP is 0; FUDGE:
    none); the channel spin of a file without a negative AJ (SAMMY: the lower for every level; FUDGE: the higher
    for AJ > 0).  The last changes no angle-integrated cross section."""
    if formula_mass not in FORMULA_MASSES:
        raise ValueError(f"formula_mass is one of {FORMULA_MASSES}, not {formula_mass!r}")
    if convention not in CONVENTIONS:
        raise ValueError(f"convention is one of {CONVENTIONS}, not {convention!r}")
    sammy = convention == "sammy"
    naps = rng.n2
    if naps not in (0, 1):
        raise _refuse(source, f"LRF=3 with NRO=0 and NAPS={naps}", "NAPS=0 (P and S at the radius of eq. D.14, the "
                      "phase at AP) or NAPS=1 (AP everywhere), p. 63", "NAPS=2 belongs to NRO=1; correct the file")
    spi_rec = c.cont()
    spi, ap, nls, nlsc = spi_rec.c1, spi_rec.c2, spi_rec.n1, spi_rec.n2
    ap_file = ap
    notes = []
    by_l = collections.OrderedDict()   # l -> {(J, s): [(ER, GN, GG, GFA, GFB)]}
    fission = [False, False]           # the file has a GFA, a GFB
    apl, awris = {}, []
    lists = []
    for _ in range(nls):
        lst = c.list()
        awri, apl_l, l, nrs = lst.c1, lst.c2, lst.l1, lst.n2
        awris.append(awri)
        if apl_l:
            apl[l] = apl_l
        lists.append((l, [lst.values[6 * k:6 * k + 6] for k in range(nrs)]))
    # SAMMY (ReichMooreCalc.cpp): a file without a negative AJ has every level on the lower channel spin
    all_low = sammy and not any(row[1] < 0 for _, rows in lists for row in rows)
    if all_low and spi != 0.0 and any(rows for _, rows in lists):
        notes.append("no AJ < 0 in the file: every level on the lower channel spin I - 1/2 where it reaches J (as "
                     "SAMMY; FUDGE reads AJ > 0 as the higher)")
    for l, rows in lists:
        groups = by_l.setdefault(l, collections.OrderedDict())
        for er, aj, gn, gg, gfa, gfb in rows:
            fission[0], fission[1] = fission[0] or gfa != 0.0, fission[1] or gfb != 0.0
            J = abs(aj)
            if aj == 0.0:  # p. 66: only one channel spin, s = l
                s = float(l)
                if abs(spi - s) != 0.5:
                    raise _refuse(source, f"l={l}: a level with AJ=0 needs s = l = I +/- 1/2 (I = {spi:g})",
                                  "AJ = 0 only where s = l is a channel spin", "correct AJ in the file")
            elif all_low:
                s = abs(spi - 0.5)
                if not any(abs(J - j) < 1e-9 for j in _allowed_j(l, s)):
                    s = spi + 0.5
            else:
                s = abs(spi + math.copysign(0.5, aj))
            if not any(abs(J - j) < 1e-9 for j in _allowed_j(l, s)):
                s_low = abs(spi - 0.5)
                if not any(abs(J - j) < 1e-9 for j in _allowed_j(l, s_low)):
                    raise _refuse(source, f"l={l}, ER={er:.10g} eV: J={J:g} is reached by no channel spin of "
                                  f"I={spi:g} + n", "|l - s| <= J <= l + s", "correct AJ in the file")
                note = f"l={l}: J={J:g} cannot couple to the channel spin AJ's sign gives; s = {s_low:g} taken"
                if note not in notes:
                    notes.append(note)
                s = s_low
            groups.setdefault((J, s), []).append((er, gn, gg, gfa, gfb))
    awri = head.c2 if sammy or not awris else awris[-1]
    if sammy and any(abs(a / awri - 1.0) > 1e-9 for a in awris):
        notes.append(f"target mass: the HEAD record's AWR {awri:.7g} (as SAMMY); the l-lists give AWRI "
                     f"{', '.join(f'{a:.7g}' for a in sorted(set(awris)))} (FUDGE takes the last)")
    elif not sammy and len(set(awris)) > 1:
        notes.append(f"the l-lists give AWRI {', '.join(f'{a:.7g}' for a in awris)}: the last, {awri:.7g}, taken "
                     "(as FUDGE)")
    if ap == 0.0 and 0 in apl:
        ap = apl[0]
        notes.append("AP = 0: the l = 0 radius APL taken as AP (as FUDGE)")
    if sammy and by_l:  # SAMMY: spin groups for l = 0 ... max(NLSC, largest l), inclusive
        extra = [l for l in range(max(nlsc, max(by_l)) + 1) if l not in by_l]
        if extra and ap_file == 0.0:  # SAMMY: an unlisted l has the phase radius AP as written; 0 scatters nothing
            notes.append(f"NLSC = {nlsc} with AP = 0: no spin groups for the unlisted l = {', '.join(map(str, extra))} "
                         "(SAMMY gives them the phase radius AP = 0: no hard-sphere scattering)")
            extra = []
        for l in extra:
            by_l[l] = collections.OrderedDict()
        if extra:
            notes.append(f"NLSC = {nlsc}: hard-sphere spin groups at AP added for l = {', '.join(map(str, extra))}, "
                         "which the file does not list (as SAMMY; FUDGE adds none: convention=\"fudge\")")
    # FUDGE: for each l a spin group without levels for every (J, s) missing, unless the g-factors are complete
    added = 0
    for l, groups in by_l.items():
        target = (2 * l + 1) * 2 * (2 * spi + 1)
        if sum(2 * J + 1 for J, _ in groups) < target:
            for s in (spi - 0.5, spi + 0.5):
                if s < 0:
                    continue
                for J in _allowed_j(l, s):
                    if (J, s) not in groups:
                        groups[(J, s)] = []
                        added += 1
    if added:
        notes.append(f"{added} spin group(s) without levels added: the (J, s) of each l the file does not list "
                     "(their hard-sphere scattering, p. 100)")
    z = int(round(head.c1)) // 1000
    gamma = ParticlePair(0.0, awri + 1.0, 0.0, float(z), 1.0, 0.0, 0.0, -1, 0, 102, 1.0, 1.0)
    neutron = ParticlePair(1.0, awri, 0.0, float(z), 0.5, spi, 0.0, 1, 0, 2, 1.0, 1.0)
    pairs = (gamma, neutron)
    if any(fission):  # the fission pair: no masses, P = 1 (PNT=-1), S - B = 0 (SHF=0), MT=18
        pairs += (ParticlePair(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1, 0, 18, 1.0, 1.0),)
        notes.append("fission widths: " + " and ".join(n for n, f in zip(("GFA", "GFB"), fission) if f) + " as signed "
                     "fission channels of one fission pair (MT=18, P = 1, S - B = 0, no phase), gamma = sign(GF) "
                     "sqrt(|GF| / 2) (ENDF-102 eq. D.26; SAMMY)")
    mass = awri * M_NEUTRON_U if formula_mass == "u" else awri
    radius_pen = formula_radius(mass) if naps == 0 else None
    if naps == 0:
        notes.append(f"NAPS=0: penetrability radius {radius_pen * FM_PER_ENDF_LENGTH:.6g} fm, eq. D.14 with "
                     + ("the target mass in u, AWRI x m_n (as FUDGE and SAMMY; ENDF-102 writes AWRI: "
                        f"{formula_radius(awri) * FM_PER_ENDF_LENGTH:.6g} fm)" if formula_mass == "u" else
                        "AWRI as ENDF-102 writes it (FUDGE and SAMMY take the mass in u: "
                        f"{formula_radius(awri * M_NEUTRON_U) * FM_PER_ENDF_LENGTH:.6g} fm)")
                     + "; phase radius AP or APL")
    spin_groups = []
    for l in sorted(by_l):
        a_phase = apl.get(l, ap)
        # NAPS=1: SAMMY has one radius per l, APL where the file gives one; FUDGE keeps AP in the penetrability
        a_pen = radius_pen if naps == 0 else a_phase if sammy else ap
        for (J, s) in sorted(by_l[l], key=lambda js: (js[0], js[1])):
            channels = (Channel(1, l, 1.0, 0.0, 0.0, 0.0), Channel(2, l, s, 0.0, a_phase, a_pen))
            rows = sorted(by_l[l][(J, s)])
            fis = [k for k in (0, 1) if fission[k] and rows]  # an empty group scatters only: no fission channel
            channels += tuple(Channel(3, k, 0.0, 0.0, 0.0, 0.0) for k in fis)
            levels = tuple(Level(er, (gg, gn) + tuple((gfa, gfb)[k] for k in fis)) for er, gn, gg, gfa, gfb in rows)
            spin_groups.append(SpinGroup(J, 1 if l % 2 == 0 else -1, channels, levels))
    if any(apl.get(l, ap) != ap for l in by_l) and naps == 1:
        notes.append("NAPS=1 with APL != AP: APL is the channel radius of its l in penetrability, shift and phase "
                     "(as SAMMY and OpenMC; FUDGE keeps AP in the penetrability)" if sammy else
                     "NAPS=1 with APL != AP: AP in the penetrability, APL in the phase (as FUDGE; SAMMY and OpenMC "
                     "take APL in both)")
    notes.append("LRF=3 holds no parity of the target: + taken (the cross sections do not depend on it)")
    return LRF7(head.c1, head.c2, iso.c1, iso.c2, rng.c1, rng.c2, naps, 0, 3, 0, pairs,
                tuple(spin_groups), source, lrf=3, notes=tuple(notes))


def skip_lrf3(c):
    """Reads past one LRF=3 subsection (p. 68) without keeping it."""
    spi = c.cont()
    for _ in range(spi.n1):
        c.list()


# -------------------------------------------------------------------------------------------- widths to amplitudes
def channel_energy_eV(er_eV, entrance, pair, rule="sammy"):
    """The c.m. energy (eV) of ``pair`` at which an IFG=0 width of a level at ER (lab, eV) was formed: SAMMY's rule
    |ER m_B/(m_A + m_B) + Q| with the signed ER (``rule="sammy"``), or ENDF-102's literal one |ER| m_B/(m_A + m_B) + Q
    (p. 73, ``rule="endf102"``); Q of the pair (eV), the mass ratio of the incident pair ``entrance``."""
    e_cm = er_eV / lab_factor(entrance)
    if rule == "sammy":
        return abs(e_cm + pair.q)
    if rule == "endf102":
        return abs(e_cm) + pair.q
    raise ValueError(f"rule is 'sammy' or 'endf102', not {rule!r}")


def amplitude_of_width(width_eV, er_eV, entrance, pair, l, radius, rule="sammy"):
    """The reduced-width amplitude (eV^1/2, lab scale) of an IFG=0 width (eV) of a level at ER (lab, eV), channel l
    of ``pair`` at penetrability radius ``radius`` (1e-12 cm): sign(GAM) sqrt(|GAM| / 2P) (p. 73, eq. D.45) with P the
    engine's penetrability at :func:`channel_energy_eV`.  Refused where that energy is not positive."""
    from .. import physics
    e_ch = channel_energy_eV(er_eV, entrance, pair, rule)
    if e_ch <= 0.0:
        raise FormatRefused(what=f"a width of a level at ER = {er_eV:.10g} eV on a channel of pair MT={pair.mt}, l={l} "
                            f"closed there (c.m. energy {e_ch:.6g} eV, rule {rule})",
                            allowed="widths of channels with a positive energy at the level (IFG=0)",
                            fix="read the evaluation with IFG=1 (reduced-width amplitudes)")
    pen = float(physics.penetrability(int(l), int(round(pair.za)), int(round(pair.zb)), pair.ma * M_NEUTRON_U,
                                      pair.mb * M_NEUTRON_U, radius * FM_PER_ENDF_LENGTH, e_ch / EV_PER_MEV))
    return math.copysign(math.sqrt(abs(width_eV) / (2.0 * pen)), width_eV)


# ------------------------------------------------------------------------------------------------- the project
@dataclasses.dataclass
class _Radii:
    """The radii of one particle pair's channels: {(l, s, J): (APT, APE)} in 1e-12 cm."""
    by_channel: dict = dataclasses.field(default_factory=dict)

    def default(self):
        return collections.Counter(a for a, _ in self.by_channel.values()).most_common(1)[0][0]

    def records(self):
        """[(l, s or None, J or None, radius, phase radius or None)] for the channels whose radii are not the pair's
        default, the least specific record that holds them (l; then l and s; then l, s and J)."""
        a0 = self.default()
        out = []
        for l in sorted({k[0] for k in self.by_channel}):
            chans = {k: v for k, v in self.by_channel.items() if k[0] == l}
            if set(chans.values()) == {(a0, a0)}:
                continue
            if len(set(chans.values())) == 1:
                out.append((l, None, None) + next(iter(chans.values())))
                continue
            for s in sorted({k[1] for k in chans}):
                cs = {k: v for k, v in chans.items() if k[1] == s}
                if len(set(cs.values())) == 1:
                    out.append((l, s, None) + next(iter(cs.values())))
                else:
                    out.extend((l, s, k[2]) + v for k, v in sorted(cs.items()))
        return out


def _group_parity(lrf7, group, notes):
    """The parity of a spin group, from its incident channel's l and the incident pair's parities where the file's
    label contradicts them (ENDF/B-VIII.1 103Rh, MAT 4525: AJ = 0, PJ = +1 for an l = 0 group on a 1/2- target)."""
    ent_k = lrf7.entrance
    ent = lrf7.pairs[ent_k - 1]
    inc = [c for c in group.channels if c.pair == ent_k]
    if not inc:
        return group.parity
    parity = ent.parity_a * ent.parity_b * (-1) ** inc[0].l
    if parity != group.parity:
        notes.append(f"spin group {group.jpi}: the file's parity contradicts l = {inc[0].l} of the incident channel "
                     f"on a {ent.spin_b:g}{'+' if ent.parity_b > 0 else '-'} target; the parity of l taken "
                     f"({'+' if parity > 0 else '-'})")
    return parity


def _external_r(project, lrf7, key_of, src, notes):
    """The background R-matrices of the spin groups (LBK=2, eq. D.77) as ``external_r`` records on the incident
    pair's channels, E the incident particle's lab energy in eV as in the file (frame lab, unit eV)."""
    entrance = lrf7.entrance
    label = next(p.label for p in project.pairs() if p.key == key_of[entrance])
    n = first = sum(1 for r in project.records().values() if r.record_kind == "external_r")
    for g in lrf7.groups:
        for b in g.backgrounds:
            c = g.channels[b.lch - 1]
            if c.pair != entrance:
                raise _refuse(src, f"spin group {g.jpi}: a background R-matrix on channel {b.lch} of pair {c.pair} "
                              f"(MT={lrf7.pairs[c.pair - 1].mt})", "a background on a channel of the incident pair "
                              "(its E is the incident particle's lab energy)", "move the background into distant levels")
            fields = dict(pair=label, l=c.l, s=_spin(abs(c.s)), J=_spin(g.J), frame="lab", unit="eV",
                          e_down=repr(b.ed), e_up=repr(b.eu), r_con=repr(b.r0), r_lin=repr(b.r1), r_q=repr(b.r2),
                          s_con=repr(b.s0), s_lin=repr(b.s1))
            if sum(1 for p in project.pairs() if p.label == label) > 1:
                fields["pair_key"] = key_of[entrance]
            n += 1
            project.add("external_r", f"rext_{n}", **fields)
    if n > first:
        notes.append(f"{n - first} background R-matrix record(s) (LBK=2, ENDF-102 eq. D.77) as external_r records on the "
                     "incident pair's channels, E the lab energy in eV (frame lab, unit eV)")


def _shift_computed(lrf7):
    """Whether the particle pairs of the KRM=3 record compute the shift function (SHF=1; the reader refuses a record
    that mixes SHF=0 and SHF=1 pairs)."""
    return any(lrf7.pairs[c.pair - 1].shf == 1 for g in lrf7.groups for c in g.channels
               if c.pair != 1 and not lrf7.pairs[c.pair - 1].is_fission)


def _boundary_conditions(project, lrf7, key_of, src, notes):
    """The boundary values BND of the particle channels of an SHF=1 record (p. 72: L = S - B + iP) as
    ``boundary_condition`` records: one per (pair, l) where every channel of that l has the same BND, else one per
    channel (l, s, J).  AZURE2's default B = S_l at the lowest level of the spin group is not the file's."""
    n, other = 0, []
    for k, key in key_of.items():
        if lrf7.pairs[k - 1].is_fission:
            continue
        by_channel = {}
        for g in lrf7.groups:
            for c in g.channels:
                if c.pair != k:
                    continue
                if by_channel.setdefault((c.l, abs(c.s), g.J), c.boundary) != c.boundary:
                    raise _refuse(src, f"pair {k}, l={c.l}, s={abs(c.s):g}, J={g.J:g}: two spin groups give the channel "
                                  "different boundary conditions BND", "one BND per channel",
                                  "correct the boundary conditions in the file")
        label = next(p.label for p in project.pairs() if p.key == key)
        twice = sum(1 for p in project.pairs() if p.label == label) > 1
        for l in sorted({c[0] for c in by_channel}):
            chans = {c: b for c, b in by_channel.items() if c[0] == l}
            rows = [(None, None, next(iter(chans.values())))] if len(set(chans.values())) == 1 else \
                [(s, J, b) for (_, s, J), b in sorted(chans.items())]
            for s, J, b in rows:
                fields = dict(pair=label, l=l, value=repr(float(b)))
                if s is not None:
                    fields["s"], fields["J"] = _spin(s), _spin(J)
                if twice:
                    fields["pair_key"] = key
                project.add("boundary_condition", f"bnd_p{key}_l{l}_{n}", **fields)
                n += 1
                if b != -l:
                    other.append(f"pair {k} l={l}: BND={b:g}")
    notes.append(f"SHF=1: the shift function is computed, L = S - B + iP with the file's boundary conditions BND as "
                 f"{n} boundary_condition record(s) (p. 72)")
    if other:
        notes.append("BND is not -l (SAMMY's default boundary; the file's value is used): " + "; ".join(sorted(set(other))))


#: The step (MeV) by which a level is moved off the identical energy of a level of the same J^pi in another spin group:
#: AZURE2 joins the lines of two such levels into one level (io::LevelGrouper).  On ENDF/B-VIII.1 207Pb (two 1+
#: levels at ER = 4.98 MeV, l = 0 and l = 2) joining them changed the cross sections by 2e-4; moved, FUDGE is
#: reproduced to 1e-6.
COINCIDENT_STEP_MEV = 1e-12


def project_mode(lrf7):
    """The project-wide ``<config>`` options the record's conversion needs ({} for the Brune basis of an LRF=7 record
    that is not KRM=3): one project holds one such set (:func:`pyazr.endf.to_project_element` compares them)."""
    if lrf7.krm != 3:
        return {}
    if lrf7.lrf in (1, 2):  # an LRF=1/2 record (pyazr.endf.breit_wigner): AZURE2's Breit-Wigner mode
        return {"use_mlbw" if lrf7.lrf == 2 else "use_slbw": 1, "use_brune": 0, "transform": 0}
    return dict(use_rmc=1, use_brune=0, use_shift=1 if _shift_computed(lrf7) else 0, transform=0)


def to_project_reich_moore(lrf7, path, *, separation_energy="ame2020", material=None, overwrite=False, into=None):
    """A new format-3 project at ``path`` of the Reich-Moore record ``lrf7`` (KRM=3; LRF=3 or LRF=7), every level and
    amplitude fixed; returns ``(Project, Conversion)``.  The arguments are :func:`pyazr.endf.to_project`'s."""
    from ..project import Project
    from ..sources import masses
    from .model import EMPTY_PROJECT, Conversion, ConvertedLevel, _excitation_of, _nuclide, _pair_name
    path = os.path.abspath(path)
    if into is None and os.path.exists(path) and not overwrite:
        raise FormatRefused(what=f"{path} exists", allowed="a new file (to_project never writes over a project)",
                            fix="write to a file name that does not exist yet, or ask for the existing file to be "
                            "replaced (overwrite)")
    src = lrf7.source or "the record"
    entrance = lrf7.entrance
    ent = lrf7.pairs[entrance - 1]
    f_cm = 1.0 / lab_factor(ent)
    m_a, m_b = ent.ma * M_NEUTRON_U, ent.mb * M_NEUTRON_U
    notes = list(lrf7.notes)
    # the charges: Z of the compound nucleus from the material's ZA; SAMMY-made files write ZB = 0 for neutral pairs
    z_cn = int(round(lrf7.za)) // 1000 + int(round(ent.za))
    z_heavy = {}
    for k, p in enumerate(lrf7.pairs[1:], start=2):
        z_heavy[k] = z_cn - int(round(p.za))
        if int(round(p.zb)) != z_heavy[k] and not p.is_fission:
            notes.append(f"pair {k} (MT={p.mt}): ZB = {p.zb:g} in the file; Z = {z_heavy[k]} taken (Z of the compound "
                         f"nucleus {z_cn}, from ZA = {lrf7.za:g}, minus the light particle's)")
    # the target's mass number: the material's ZA, where the file's mass (AWRI) rounds to another one
    a_target = int(round(lrf7.za)) % 1000 or int(round(m_b))
    if a_target != int(round(m_b)):
        told = (f"{src}: ZA = {lrf7.za:g} names mass number {a_target}, the target's mass in the file ({m_b:.6g} u, "
                f"from AWRI) is mass number {int(round(m_b))}: the kinematics follow the file's mass, the separation "
                f"energy is that of mass number {a_target}, and the project labels the target by its mass "
                f"({_pair_name(z_heavy[entrance], m_b)})")
        notes.append(told)
        warnings.warn(told, stacklevel=3)
    if separation_energy == "ame2020":
        try:
            s_ent = masses.separation_energy((int(round(ent.za)), int(round(m_a))), (z_heavy[entrance], a_target))
        except KeyError as e:
            raise FormatRefused(what=f"{src}: the incident pair is not in AME2020 ({e})",
                                allowed="a pair of nuclides AME2020 lists, or separation_energy= in MeV",
                                fix="give the separation energy of the incident pair in MeV") from None
        sep_source = "AME2020"
    else:
        s_ent = float(separation_energy)
        sep_source = "given"
    skipped, mass_checks, pair_rows = [], [], []
    seen = set()
    for k, p in enumerate(lrf7.pairs[1:], start=2):
        for z, m in ((p.za, p.ma * M_NEUTRON_U), (z_heavy[k], p.mb * M_NEUTRON_U)) if not p.is_fission else ():
            name = _pair_name(z, m)
            if name not in seen:
                seen.add(name)
                e = _nuclide(z, m)
                mass_checks.append((name, m, None if e is None else e.atomic_mass))
    # the radii of every particle channel, by pair
    radii = collections.defaultdict(_Radii)
    for g in lrf7.groups:
        for c in g.channels:
            if c.pair != 1 and not lrf7.pairs[c.pair - 1].is_fission:
                radii[c.pair].by_channel.setdefault((c.l, abs(c.s), g.J), (c.radius, c.radius_phase))
                if radii[c.pair].by_channel[(c.l, abs(c.s), g.J)] != (c.radius, c.radius_phase):
                    raise _refuse(src, f"pair {c.pair}, l={c.l}, s={abs(c.s):g}, J={g.J:g}: two spin groups give the "
                                  "channel different radii", "one radius pair (APT, APE) per channel",
                                  "correct the radii in the file")
    project = Project(EMPTY_PROJECT, path) if into is None else into
    breit_wigner = lrf7.lrf in (1, 2)  # an LRF=1/2 record (pyazr.endf.breit_wigner): AZURE2's Breit-Wigner mode
    if into is None:  # to_project_element sets the options its isotopes share
        project.set_config(**project_mode(lrf7))
    # the compound nucleus: the heavy partner of the photon pair (its ground state) and of a fission pair
    two_i = round(2 * ent.spin_b) + round(2 * ent.spin_a)
    j_final = 0.5 if two_i % 2 else 1.0
    compound = dict(J=j_final, parity=1, Z=z_cn, mass=m_a + m_b - s_ent / masses.U_MEV)
    key_of = {}
    order = [entrance] + [k for k in range(2, len(lrf7.pairs) + 1) if k != entrance]
    used = {c.pair for g in lrf7.groups for c in g.channels}
    for k in order:
        p = lrf7.pairs[k - 1]
        if k not in used:
            skipped.append(f"pair {k} (MT={p.mt}): no spin group has a channel of it")
            continue
        if p.is_fission:  # the compound nucleus with no partner: P = 1, S - B = 0, no phase, always open
            key_of[k] = project.add_pair(kind="fission", heavy=dict(compound, J=0.0), separation_energy=0.0)
            pair_rows.append(dict(key=key_of[k], mt=p.mt, q_eV=p.q, separation_MeV=0.0, excitation_MeV=0.0))
            continue
        excitation = 0.0
        if k != entrance:
            e = _excitation_of(material, p.mt)
            if e is None and p.mt in range(51, 91):  # n' to the residual's level: -Q is its excitation
                e = -p.q / EV_PER_MEV
                notes.append(f"pair {k} (MT={p.mt}): the residual's excitation taken as -Q = {e:.9g} MeV")
            if e is None and p.mt not in (2, 600, 650, 700, 750, 800):
                notes.append(f"pair {k} (MT={p.mt}): the residual's excitation is not in MF=2 and MF=3/MT={p.mt} "
                             "is not given: written as a ground-state pair at the file's threshold")
            excitation = e or 0.0
        sep = s_ent - p.q / EV_PER_MEV - excitation
        light = dict(J=p.spin_a, parity=p.parity_a, Z=int(round(p.za)), mass=p.ma * M_NEUTRON_U)
        heavy = dict(J=p.spin_b, parity=p.parity_b, Z=z_heavy[k], mass=p.mb * M_NEUTRON_U)
        a0 = radii[k].default() * FM_PER_ENDF_LENGTH
        key_of[k] = project.add_pair(light=light, heavy=heavy, separation_energy=sep, radius=a0,
                                     heavy_excitation=excitation)
        pair_rows.append(dict(key=key_of[k], mt=p.mt, q_eV=p.q, separation_MeV=sep, excitation_MeV=excitation))
    # the eliminated capture: one photon pair to the compound nucleus' ground state (only Gamma_gamma matters)
    gam = lrf7.pairs[0]
    photon = project.add_pair(kind="photon", heavy=compound, separation_energy=0.0)
    pair_rows.append(dict(key=photon, mt=gam.mt, q_eV=gam.q, separation_MeV=0.0, excitation_MeV=0.0))
    kind = "capture" if breit_wigner else "eliminated capture"
    notes.append(f"the {kind} width is the photon pair {photon} (capture "
                 f"to a {j_final:g}+ level at the separation energy; only Gamma_gamma = 2 gamma^2 enters, P = 1)")
    # channel_radius records where APT or APE is not the pair's radius
    for k, key in key_of.items():
        if lrf7.pairs[k - 1].is_fission:
            continue
        label = next(p.label for p in project.pairs() if p.key == key)
        if lrf7.radius_table and k == entrance:
            # NRO=1: the incident channels' phase radius against the channel energy (c.m., MeV), one record per l
            p = lrf7.pairs[k - 1]
            to_cm = 1e-6 * p.mb / (p.ma + p.mb)
            table = " ".join(f"{e * to_cm!r} {a * FM_PER_ENDF_LENGTH!r}" for e, a in lrf7.radius_table)
            for l in sorted({c[0] for c in radii[k].by_channel}):
                a = {v[0] for c, v in radii[k].by_channel.items() if c[0] == l}
                if len(a) != 1:
                    raise _refuse(src, f"NRO=1: the l = {l} channels of the incident pair have {len(a)} radii",
                                  "one radius per l beside AP(E)", "not written by any reader here")
                project.add("channel_radius", f"radius_p{key}_l{l}_0", pair=label, l=l,
                            radius=f"{a.pop() * FM_PER_ENDF_LENGTH!r} fm", phase_radius_table=table)
            continue
        for n, (l, s, J, a, ae) in enumerate(radii[k].records()):
            fields = dict(pair=label, l=l, radius=f"{a * FM_PER_ENDF_LENGTH!r} fm")
            if ae != a:
                fields["phase_radius"] = f"{ae * FM_PER_ENDF_LENGTH!r} fm"
            if s is not None:
                fields["s"] = _spin(s)
            if J is not None:
                fields["J"] = _spin(J)
            if sum(1 for p in project.pairs() if p.label == label) > 1:
                fields["pair_key"] = key
            project.add("channel_radius", f"radius_p{key}_l{l}_{n}", **fields)
    # the spin groups: one J^pi of AZURE2 holds the channels of every group of that J^pi
    scale = amplitude_scale(ent)
    rule_changed, levels, groups = 0, [], []
    fission_label = collections.Counter()  # per J^pi: the label (l) of the next fission channel
    for g in lrf7.groups:
        parity = _group_parity(lrf7, g, notes)
        particle = [c for c in g.channels if c.pair != 1]
        chans = []
        for c in particle:  # a fission channel's l is a label, distinct in its J^pi (AZURE2 sums exits by (J, l, l'))
            if lrf7.pairs[c.pair - 1].is_fission:
                chans.append((key_of[c.pair], fission_label[(g.J, parity)], 0.0))
                fission_label[(g.J, parity)] += 1
            else:
                chans.append((key_of[c.pair], c.l, abs(c.s)))
        if len(set(chans)) != len(chans):
            raise _refuse(src, f"spin group {g.jpi} lists a channel twice", "each (pair, l, s) once per spin group",
                          "correct the channels of the group")
        if any(c.s < 0 for c in particle):
            note = "channel spins written with a sign (SCH < 0): |SCH| taken"
            if note not in notes:
                notes.append(note)
        L = max(1, int(round(abs(g.J - j_final))))
        groups.append((g, parity, particle, chans, (photon, L, j_final)))
    union = collections.OrderedDict()
    for g, parity, _, chans, ph in groups:
        have = union.setdefault((g.J, parity), [ph])
        for ch in chans:
            if ch in have:
                raise _refuse(src, f"two spin groups of {g.jpi} share the channel (pair {ch[0]}, l={ch[1]}, "
                              f"s={ch[2]:g})", "spin groups of one J^pi with disjoint channels (AZURE2 puts the "
                              "levels of a J^pi in one R-matrix)", "merge the groups in the file")
            have.append(ch)
    seen_jpi, taken, moved = set(), collections.defaultdict(set), []
    for g, parity, particle, chans, ph in groups:
        all_ch = union[(g.J, parity)]
        lv_list = list(g.levels)
        empty = not lv_list
        if empty:
            lv_list = [Level(EMPTY_GROUP_LEVEL * lrf7.eh, tuple(0.0 for _ in g.channels))]
            skipped.append(f"spin group {g.jpi} (channels {', '.join(f'l={c[1]} s={c[2]:g}' for c in chans)}): no "
                           f"level; a zero-width level at {EMPTY_GROUP_LEVEL:g} x EH written, for its hard-sphere "
                           "scattering")
        for lv in lv_list:
            values = {}
            gamma_sq = 0.0
            azure_channel = iter(chans)
            for c, v in zip(g.channels, lv.gam):
                if c.pair == 1:
                    gamma_sq += abs(v) / 2.0 if lrf7.ifg == 0 else v * v
                    continue
                if lrf7.ifg == 1 or v == 0.0:
                    amp = v
                elif lrf7.pairs[c.pair - 1].is_fission:  # P = 1: Gamma = 2 gamma^2 (lab scale, as GAM)
                    amp = math.copysign(math.sqrt(abs(v) / 2.0), v)
                else:
                    p = lrf7.pairs[c.pair - 1]
                    amp = amplitude_of_width(v, lv.energy, ent, p, c.l, c.radius, "sammy")
                    if channel_energy_eV(lv.energy, ent, p, "sammy") != channel_energy_eV(lv.energy, ent, p,
                                                                                          "endf102"):
                        rule_changed += 1
                values[next(azure_channel)] = amp / scale
            values[ph] = math.sqrt(gamma_sq * f_cm) / 1e3   # Gamma_gamma (c.m.) = 2 gamma^2, MeV^1/2
            ex = s_ent + lv.energy * f_cm / EV_PER_MEV
            # AZURE2 reads the lines of two levels of one J^pi at the identical energy as one level (LevelGrouper);
            # two spin groups of one J^pi (other l or s) can hold a level each at the same ER (207Pb, 1+ at 4.98 MeV)
            while ex in taken[(g.J, parity)]:
                ex += COINCIDENT_STEP_MEV
                moved.append(f"{g.jpi} ER={lv.energy:.9g} eV")
            taken[(g.J, parity)].add(ex)
            first = (g.J, parity) not in seen_jpi
            seen_jpi.add((g.J, parity))
            rows = [dict(pair=k, l=l, s=s, width=values.get((k, l, s), 0.0), fixed=True) for k, l, s in
                    (all_ch if first else list(values))]
            project.add_level(g.J, parity, ex, rows, fixed=True)
            levels.append(ConvertedLevel(g.jpi, lv.energy, ex, ex, tuple(values.values()),
                                         tuple("amplitude" for _ in values), "formal" if not empty else "empty group",
                                         lv.energy > lrf7.eh))
    _external_r(project, lrf7, key_of, src, notes)
    if not breit_wigner and _shift_computed(lrf7):
        _boundary_conditions(project, lrf7, key_of, src, notes)
    if moved:
        notes.append(f"{len(moved)} level(s) at the energy of a level of the same J^pi in another spin group moved by "
                     f"{COINCIDENT_STEP_MEV * EV_PER_MEV:g} eV so that AZURE2 keeps them as two levels: "
                     + "; ".join(moved))
    if lrf7.ifg == 0 and not breit_wigner:
        notes.append(f"IFG=0 widths to amplitudes with SAMMY's rule (P at |ER m_B/(m_A + m_B) + Q|, the signed level "
                     f"energy); ENDF-102's literal rule (P at |ER| m_B/(m_A + m_B) + Q, p. 73) would differ for "
                     f"{rule_changed} width(s)")
    if lrf7.ifg == 1:
        notes.append("IFG=1: the eliminated width of the photon channel read as an amplitude (Gamma_gamma = 2 GAM^2)")
    if breit_wigner:
        notes.append(f"widths to amplitudes gamma = sqrt(Gamma / 2P) with P at |ER| m_B/(m_A + m_B) (+ Q of the "
                     f"competitive pair; eq. D.7); {'use_mlbw' if lrf7.lrf == 2 else 'use_slbw'}=1, use_brune=0, "
                     "transform=0, use_shift=1 (E' of eq. D.9)")
    elif _shift_computed(lrf7):
        notes.append("formal parameters, the shift computed (SHF=1): use_rmc=1, use_brune=0, use_shift=1, transform=0")
    else:
        notes.append("formal parameters, S - B = 0 (SHF=0): use_rmc=1, use_brune=0, use_shift=0, transform=0")
    notes.append("the particles' g-factors are not in an ENDF file: 0 written")
    if into is None:
        project.save()
    return project, Conversion(path, s_ent, sep_source, tuple(mass_checks), tuple(pair_rows), tuple(levels),
                               tuple(skipped), tuple(notes))
