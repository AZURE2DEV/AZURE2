"""MF=2/MT=151 in the R-Matrix Limited format (LRF=7), the Reich-Moore format (LRF=3) and the Breit-Wigner formats
(LRF=1, 2): read into a plain record,
written back (ENDF-102, 2023 edition, cited by printed page).

The section (pp. 64-65): HEAD ``ZA, AWR, 0, 0, NIS, 0``; per isotope a CONT ``ZAI, ABN, 0, LFW, NER, 0``; per energy
range a CONT ``EL, EH, LRU, LRF, NRO, NAPS`` and its subsection.  The LRF=7 subsection (pp. 71-74): a CONT ``0, 0,
IFG, KRM, NJS, KRL``; a LIST of the NPP particle pairs, 12 numbers each (MA, MB, ZA, ZB, IA, IB, Q, PNT, SHF, MT,
PA, PB); then per spin group a LIST ``AJ, PJ, KBK, KPS, 6*NCH, NCH`` of six numbers per channel (PPI, L, SCH, BND,
APE, APT) and a LIST ``0, 0, 0, NRS, 6*NX, NX`` of the levels, each ER and its NCH values GAM starting a new line
(NX = (NCH/6 + 1) NRS, NX = 1 with no level, p. 74).

Units and frame, as the file holds them: masses in neutron masses (p. 72), Q and ER in eV (pp. 72-73), ER the
laboratory energy of the incident particle (p. 66), GAM the reduced-width amplitude in eV^1/2 for IFG=1 (p. 73) on
the same scale (eqs. D.39, D.44, pp. 355-356), radii in 1e-12 cm (p. 73).  The conversions to AZURE2's frame and
units are :mod:`pyazr.endf.model`'s; nothing here converts.

An LRF=3 subsection is read into the same record as an LRF=7 one with KRM=3 (:mod:`pyazr.endf.reich_moore`), an
LRF=1 or 2 one too, for AZURE2's Breit-Wigner mode (:mod:`pyazr.endf.breit_wigner`).
What AZURE2 cannot read (docs/upgrade/endf.md section 3.2) is refused here, each with its three parts (what,
allowed, fix) as :class:`pyazr.FormatRefused`.
"""

import dataclasses
import math
import os

from ..errors import FormatRefused
from . import names
from .records import RecordWriter

#: A particle whose mass is below this (neutron masses) is a photon: MA = 0 for a gamma pair (p. 73).
PHOTON_MASS = 1e-6
#: The MT numbers of a fission pair (p. 72: "MT = 18 for fission"; the partial fission reactions too).
FISSION_MTS = (18, 19, 20, 21, 38)


@dataclasses.dataclass(frozen=True)
class ParticlePair:
    """One particle pair of an LRF=7 subsection (pp. 72-73), as the file holds it: masses ``ma``, ``mb`` (neutron
    masses), charges ``za``, ``zb``, spins ``ia``, ``ib`` (the sign of a non-zero spin is the parity), ``q`` (eV),
    ``pnt``, ``shf``, ``mt``, parities ``pa``, ``pb`` (used when the spin is 0)."""
    ma: float
    mb: float
    za: float
    zb: float
    ia: float
    ib: float
    q: float
    pnt: int
    shf: int
    mt: int
    pa: float
    pb: float

    @property
    def is_fission(self):
        return self.mt in FISSION_MTS

    @property
    def is_photon(self):
        return not self.is_fission and (self.ma < PHOTON_MASS or self.mt == 102)

    @staticmethod
    def _parity(spin, parity):
        """p. 72: IA "spin (and parity, if non-zero)"; PA "used only in the case where IA is zero and the parity is
        negative"."""
        if spin != 0.0:
            return 1 if spin > 0 else -1
        return -1 if parity < 0 else 1

    @property
    def spin_a(self):
        return abs(self.ia)

    @property
    def spin_b(self):
        return abs(self.ib)

    @property
    def parity_a(self):
        return self._parity(self.ia, self.pa)

    @property
    def parity_b(self):
        return self._parity(self.ib, self.pb)

    def values(self):
        return [self.ma, self.mb, self.za, self.zb, self.ia, self.ib, self.q, self.pnt, self.shf, self.mt, self.pa,
                self.pb]


@dataclasses.dataclass(frozen=True)
class Channel:
    """One channel of a spin group (p. 73): ``pair`` the particle-pair number PPI (1-based), ``l``, channel spin
    ``s``, boundary condition ``boundary`` (BND), radii ``radius_phase`` (APE) and ``radius`` (APT), 1e-12 cm."""
    pair: int
    l: int
    s: float
    boundary: float
    radius_phase: float
    radius: float


@dataclasses.dataclass(frozen=True)
class Level:
    """One level of a spin group (p. 73): ``energy`` ER (eV, lab energy of the incident particle) and its values
    ``gam`` per channel (eV^1/2 for IFG=1, eV for IFG=0)."""
    energy: float
    gam: tuple


@dataclasses.dataclass(frozen=True)
class Background:
    """One background R-matrix record of a spin group (pp. 74-76, eq. D.77), LBK=2 (SAMMY's form, the only one read):
    the channel ``lch`` (1-based, of the group's channels), ``ed``, ``eu`` (eV, lab energy of the incident particle)
    and R0, R1, R2, S0, S1 of R_ext(E) = R0 + R1 E + R2 E^2 - S1 (EU - ED) - (S0 + S1 E) ln[(EU - E)/(E - ED)]."""
    lch: int
    ed: float
    eu: float
    r0: float
    r1: float
    r2: float
    s0: float
    s1: float


@dataclasses.dataclass(frozen=True)
class SpinGroup:
    """One J^pi spin group (p. 74): ``J``, ``parity``, its channels and levels, ``kbk`` the number of its
    ``backgrounds`` (:class:`Background`, LBK=2), ``kps`` 0 (tabulated phase shifts are refused when read)."""
    J: float
    parity: int
    channels: tuple
    levels: tuple
    kbk: int = 0
    kps: int = 0
    backgrounds: tuple = ()

    @property
    def jpi(self):
        twice = round(2 * self.J)
        j = f"{twice // 2}" if twice % 2 == 0 else f"{twice}/2"
        return j + ("+" if self.parity > 0 else "-")


@dataclasses.dataclass(frozen=True)
class LRF7:
    """An R-Matrix Limited subsection with what surrounds it in MF=2/MT=151 (pp. 64-65, 71-74), in the file's units
    and frame: ``za``, ``awr`` (HEAD), ``zai``, ``abn`` (isotope), ``el``, ``eh`` (eV), ``naps`` (range), ``ifg``,
    ``krm``, ``krl``, the particle ``pairs`` and the spin ``groups``.  ``source`` names where it was read from (empty
    for one built from a session).  ``lrf`` is the file's format: 3 for a Reich-Moore subsection read as KRM=3,
    IFG=0 (:func:`pyazr.endf.reich_moore.read_lrf3`), whose ``notes`` say what the reading decided.
    ``print(record)`` lists it."""
    za: float
    awr: float
    zai: float
    abn: float
    el: float
    eh: float
    naps: int
    ifg: int
    krm: int
    krl: int
    pairs: tuple
    groups: tuple
    source: str = ""
    lrf: int = 7
    notes: tuple = ()
    radius_table: tuple = ()

    @property
    def entrance(self):
        """The 1-based number of the incident pair: MT=2 (p. 71: "MA = 1.0 with Q = 0 or MT = 2")."""
        for k, p in enumerate(self.pairs, start=1):
            if p.mt == 2:
                return k
        for k, p in enumerate(self.pairs, start=1):
            if abs(p.ma - 1.0) < 1e-3 and p.q == 0.0:
                return k
        raise FormatRefused(what=f"{self.source or 'the LRF=7 subsection'} has no incident pair",
                            allowed="a particle pair with MT=2, or MA = 1 with Q = 0 (ENDF-102 p. 71)",
                            fix="pyazr.endf.read(path).summary() shows the pairs")

    def __str__(self):
        if self.lrf == 3:
            fmt = "LRF=3 (Reich-Moore, read as KRM=3"
        elif self.lrf in (1, 2):
            fmt = f"LRF={self.lrf} ({names.RESOLVED_FORMATS[self.lrf]}, for AZURE2's Breit-Wigner mode"
        else:
            fmt = f"LRF=7 (R-Matrix Limited, {names.RML_FORMULAS.get(self.krm, f'KRM={self.krm}')}"
        out = [f"{fmt}), IFG={self.ifg}, "
               f"KRL={self.krl}, ZA={self.za:g}, EL={self.el:g} eV, EH={self.eh:g} eV"
               + (f"  [{self.source}]" if self.source else "")]
        for k, p in enumerate(self.pairs, start=1):
            out.append(f"  pair {k}: MT={p.mt} {names.reaction_name(p.mt)}, MA={p.ma:.7g} MB={p.mb:.7g} m_n, "
                       f"Z={p.za:g}+{p.zb:g}, spins {p.spin_a:g}{'+' if p.parity_a > 0 else '-'} "
                       f"{p.spin_b:g}{'+' if p.parity_b > 0 else '-'}, Q={p.q:.10g} eV, PNT={p.pnt} SHF={p.shf}")
        for g in self.groups:
            chans = ", ".join(f"(pair {c.pair}, l={c.l}, s={c.s:g}, B={c.boundary:g}, a={c.radius * 10:.6g} fm)"
                              for c in g.channels)
            out.append(f"  {g.jpi}: {len(g.levels)} level(s); channels {chans}")
            for lv in g.levels:
                out.append(f"    ER={lv.energy:.10g} eV  GAM=" + " ".join(f"{v:.8g}" for v in lv.gam))
        out += [f"  note: {n}" for n in self.notes]
        return "\n".join(out)

    # -- writing --------------------------------------------------------------------------------------------------

    def rows(self, number_form="widest"):
        """MF=2/MT=151 as rows of 66 columns (HEAD, isotope, range, the LRF=7 subsection; pp. 64-65, 71-74), one
        isotope and one energy range (NIS = NER = 1, LFW = 0, NRO = 0).  A Breit-Wigner record (``lrf`` 1 or 2) is
        refused: its cross sections are not those of the R-matrix LRF=7 would make of it."""
        if self.lrf in (1, 2):
            raise FormatRefused(what=f"{self.source or 'the record'}: an LRF={self.lrf} (Breit-Wigner) record written "
                                "as LRF=7", allowed="Reich-Moore and R-Matrix Limited records (LRF=3, 7)",
                                fix="write the Breit-Wigner file's MF=2 as it is (Material.section(2, 151))")
        w = RecordWriter(number_form)
        w.cont(self.za, self.awr, 0, 0, 1, 0)
        w.cont(self.zai, self.abn, 0, 0, 1, 0)
        w.cont(self.el, self.eh, 1, 7, 0, self.naps)
        w.cont(0.0, 0.0, self.ifg, self.krm, len(self.groups), self.krl)
        values = [v for p in self.pairs for v in p.values()]
        w.list(0.0, 0.0, len(self.pairs), 0, 2 * len(self.pairs), values)
        for g in self.groups:
            cv = [v for c in g.channels for v in (float(c.pair), float(c.l), c.s, c.boundary, c.radius_phase, c.radius)]
            w.list(g.J * (1 if g.parity > 0 else -1) if g.J != 0 else 0.0, float(g.parity) if g.J == 0 else 0.0,
                   g.kbk, g.kps, len(g.channels), cv)
            per_level = 6 * (len(g.channels) // 6 + 1)  # each level starts a new line (p. 74)
            rv = []
            for lv in g.levels:
                row = [lv.energy] + list(lv.gam)
                rv.extend(row + [0.0] * (per_level - len(row)))
            nx = len(rv) // 6 if g.levels else 1
            w.list(0.0, 0.0, 0, len(g.levels), nx, rv if g.levels else [0.0] * 6)
            for b in g.backgrounds:  # LBK=2 (p. 75)
                w.cont(0.0, 0.0, b.lch, 2, 0, 0)
                w.list(b.ed, b.eu, 0, 0, 0, [b.r0, b.r1, b.r2, b.s0, b.s1])
        return w.rows


def _refuse(source, what, allowed, fix):
    return FormatRefused(what=f"{source}: {what}", allowed=allowed, fix=fix)


def read_resonances(material, isotope=0, energy_range=0, *, formula_mass="u", convention="sammy"):
    """MF=2/MT=151 of ``material``: the LRF=7, 3, 2 or 1 subsection of isotope ``isotope`` and energy range
    ``energy_range`` (0-based) as an :class:`LRF7` (LRF=3 as KRM=3, IFG=0: :func:`pyazr.endf.reich_moore.read_lrf3`;
    LRF=1, 2 likewise, for the Breit-Wigner mode: :func:`pyazr.endf.breit_wigner.read_lrf12`).
    Refused (:class:`pyazr.FormatRefused`), each with what, allowed and fix: no MF=2, a range that is not LRF=7, 3, 2, 1
    or has NRO=1 (but for LRF=1, 2 with NAPS=0: ``radius_table``), KRM other than 3 and 4, KRL=1, IFG other than 0 and 1, a fission pair outside KRM=3 or with PNT=1,
    KPS > 0, KBK > 0 outside KRM=3 or with LBK other than 2;
    with KRM=4 a photon pair, APE != APT, two radii in one pair, SHF=0 or PNT=-1 on a particle channel; with KRM=3 a
    first pair that is not gamma + compound nucleus, a second photon pair, PNT=-1 on a particle channel, SHF=0 on
    one particle pair and SHF=1 on another.
    An IFG=0 record keeps its widths (eV); :func:`pyazr.endf.to_project` converts them (p. 73).  ``formula_mass``:
    the mass of the NAPS=0 radius formula of an LRF=3 file, "u" (FUDGE, SAMMY) or "awri" (ENDF-102 eq. D.14 as
    written); :data:`pyazr.endf.reich_moore.FORMULA_MASSES`.  ``convention``: for LRF=3, whose reading where the codes
    differ, "sammy" or "fudge" (:data:`pyazr.endf.reich_moore.CONVENTIONS`: target mass, penetrability radius, unlisted
    l, channel spin)."""
    source = f"{os.path.basename(material.path)} MAT={material.mat} MF=2/MT=151"
    section = material.section(2, 151)
    c = section.cursor(material.path)
    head = c.cont()
    nis = head.n1
    if not 0 <= isotope < max(nis, 1):
        raise _refuse(source, f"has {nis} isotope(s); isotope={isotope} asked", f"isotope = 0 ... {nis - 1}",
                      "Material.summary() lists the isotopes")
    chosen = None
    for i in range(nis):
        iso = c.cont()
        for r in range(iso.n1):
            rng = c.cont()
            if (i, r) == (isotope, energy_range):
                chosen = (iso, rng)
                break
            if rng.l1 == 1 and rng.l2 == 7 and rng.n1 == 0:
                _skip_lrf7(c)
            elif rng.l1 == 1 and rng.l2 in (1, 2, 3) and rng.n1 == 0:  # LRF=1, 2 and 3 have one layout (pp. 66-67)
                from .reich_moore import skip_lrf3
                skip_lrf3(c)
            else:
                raise _refuse(source, f"isotope {i}, range {r} is LRU={rng.l1} LRF={rng.l2}; the ranges before the "
                              "one asked must be LRF=7, 3, 2 or 1 with NRO=0 to be passed over",
                              "isotope and range of an LRF=7, 3, 2 or 1 file",
                              "ask for the first range (energy_range=0)")
        if chosen:
            break
        if i == isotope:
            raise _refuse(source, f"isotope {isotope} has {iso.n1} range(s); energy_range={energy_range} asked",
                          f"energy_range = 0 ... {iso.n1 - 1}", "Material.summary() lists the ranges")
    iso, rng = chosen
    if rng.l1 != 1 or rng.l2 not in (1, 2, 3, 7):
        raise _refuse(source, f"the range is LRU={rng.l1}, LRF={rng.l2} "
                      f"({names.RESOLVED_FORMATS.get(rng.l2, '?') if rng.l1 == 1 else 'not resolved'})",
                      "LRU=1 with LRF=7 (R-Matrix Limited, pp. 71-74), LRF=3 (Reich-Moore, pp. 67-68) or LRF=1, 2 "
                      "(Breit-Wigner, pp. 66-67)",
                      "AZURE2 reads R-matrix parameters only; Material.curves() gives the file's cross sections")
    radius_table = ()
    if rng.n1 != 0:
        # NRO=1 (p. 63): a TAB1 of the scattering radius AP(E) before the subsection.  Read for Breit-Wigner with
        # NAPS=0 (P and S at eq. D.14's radius, the phase at AP(E)): a phase radius against energy in AZURE2.
        if rng.l2 not in (1, 2) or rng.n2 != 0:
            raise _refuse(source, f"NRO=1 (an energy-dependent scattering radius, p. 63) with LRF={rng.l2}, "
                          f"NAPS={rng.n2}", "NRO=0; or NRO=1 with LRF=1 or 2 and NAPS=0 (the phase alone at AP(E))",
                          "AZURE2 takes P and S at one radius per channel; give AP as a constant in the evaluation")
        tab = c.tab1()
        if any(law != 2 for law in tab.interpolation) or len(tab.x) < 2 or any(b <= a for a, b in zip(tab.x, tab.x[1:])):
            raise _refuse(source, f"NRO=1: AP(E) with interpolation law(s) {sorted(set(tab.interpolation))}, {len(tab.x)} "
                          "point(s)", "linear-linear interpolation (INT=2) over two or more ascending energies",
                          "AZURE2's phase_radius_table is linear between its points")
        radius_table = tuple(zip(tab.x, tab.y))
    if rng.l2 == 3:
        from .reich_moore import read_lrf3
        return read_lrf3(c, source, head, iso, rng, formula_mass, convention)
    if rng.l2 in (1, 2):
        from .breit_wigner import read_lrf12
        return read_lrf12(c, source, head, iso, rng, formula_mass, radius_table)
    sub = c.cont()
    ifg, krm, njs, krl = sub.l1, sub.l2, sub.n1, sub.n2
    if krm not in (3, 4):
        raise _refuse(source, f"KRM={krm} ({names.RML_FORMULAS.get(krm, 'unknown')})",
                      "KRM=4, the full R-matrix (p. 74), or KRM=3, Reich-Moore (pp. 73-74)", "a Breit-Wigner file "
                      "is not read into a start model; compare the file's cross sections with the data instead")
    if krl != 0:
        raise _refuse(source, "KRL=1, relativistic kinematics (p. 71: a flag without equations)", "KRL=0",
                      "the convention of KRL=1 is not decided for AZURE2; read a non-relativistic evaluation")
    if ifg not in (0, 1):
        raise _refuse(source, f"IFG={ifg}", "IFG=0 (widths in eV) or IFG=1 (reduced-width amplitudes in eV^1/2), "
                      "p. 73", "correct IFG in the file")
    plist = c.list()
    pairs = []
    for k in range(plist.l1):
        v = plist.values[12 * k:12 * k + 12]
        pairs.append(ParticlePair(v[0], v[1], v[2], v[3], v[4], v[5], v[6], int(round(v[7])), int(round(v[8])),
                                  int(round(v[9])), v[10], v[11]))
    if krm == 3 and not (pairs and pairs[0].is_photon):
        raise _refuse(source, "KRM=3, but the first pair is not gamma + compound nucleus (pp. 73-74: its width is "
                      "the eliminated one)", "KRM=3 with the photon pair first", "correct the order of the pairs")
    for k, p in enumerate(pairs, start=1):
        if krm == 3 and k == 1:
            continue
        if p.is_photon and krm == 3:
            raise _refuse(source, f"pair {k} is a second photon pair (MT={p.mt}): with KRM=3 only the first pair's "
                          "width is eliminated, another photon pair would enter the level matrix with P = 1 (p. 74)",
                          "one photon pair, the first", "join the photon channels into the first pair")
        if p.is_photon:
            raise _refuse(source, f"pair {k} is a photon pair (MT={p.mt}): with KRM=4 its channels enter the level "
                          "matrix with P = 1 (p. 74, p. 356)", "particle pairs only (AZURE2's photon channels stay "
                          "out of the level matrix: radiative widths are not part of the total width)",
                          "remove the photon pair from MF=2; capture belongs in MF=3/MT=102")
        if p.is_fission and (krm != 3 or p.pnt not in (-1, 0)):
            raise _refuse(source, f"pair {k} is a fission pair (MT={p.mt}) with KRM={krm}, PNT={p.pnt}",
                          "a fission pair of a KRM=3 file with PNT=-1 or 0: P = 1, S - B = 0, no phase (pp. 72-73)",
                          "a fission channel with a computed penetrability has no meaning (the pair has no masses)")
    groups = []
    shift_flags = {}  # KRM=3: the SHF of the particle pairs that have a channel, with where each was first seen
    for _ in range(njs):
        clist = c.list()
        aj, pj, kbk, kps, nch = clist.c1, clist.c2, clist.l1, clist.l2, clist.n2
        J = abs(aj)
        parity = (1 if aj > 0 else -1) if aj != 0 else (1 if pj >= 0 else -1)
        jpi = SpinGroup(J, parity, (), ()).jpi
        if kps or (kbk and krm != 3):
            raise _refuse(source, f"spin group {jpi} has KBK={kbk}, KPS={kps}, KRM={krm}: tabulated phase shifts, or "
                          "a background R-matrix outside KRM=3 (pp. 74-77)", "KPS=0; KBK > 0 with KRM=3 only (p. 74)",
                          "represent the background by distant levels in the evaluation")
        channels = []
        for k in range(nch):
            v = clist.values[6 * k:6 * k + 6]
            ch = Channel(int(round(v[0])), int(round(v[1])), v[2], v[3], v[4], v[5])
            if not 1 <= ch.pair <= len(pairs):
                raise _refuse(source, f"spin group {jpi}, channel {k + 1} names pair {ch.pair}",
                              f"a pair 1 ... {len(pairs)}", "correct PPI in the file")
            p = pairs[ch.pair - 1]
            if krm == 3:
                if ch.pair != 1 and not p.is_fission and (p.shf not in (0, 1) or p.pnt == -1):
                    raise _refuse(source, f"spin group {jpi}, channel {k + 1}: pair {ch.pair} has SHF={p.shf}, "
                                  f"PNT={p.pnt} with KRM=3", "SHF=0 or 1 and PNT=1 (or 0) on particle channels: the "
                                  "penetrability computed, and S - B = 0 (SHF=0, AZURE2's use_shift=0) or the shift "
                                  "computed with the channel's BND (SHF=1, boundary_condition records) (p. 72)",
                                  "a particle channel without a computed penetrability is not read")
                if ch.pair != 1 and not p.is_fission:
                    shift_flags.setdefault(p.shf, f"pair {ch.pair} (spin group {jpi})")
                channels.append(ch)
                continue
            if ch.radius_phase != ch.radius:
                raise _refuse(source, f"spin group {jpi}, channel {k + 1}: APE={ch.radius_phase:g} differs from "
                              f"APT={ch.radius:g}", "APE = APT (AZURE2 uses one radius for P, S and the phase)",
                              "write one radius per channel")
            if p.shf != 1 or p.pnt == -1:
                raise _refuse(source, f"spin group {jpi}, channel {k + 1}: pair {ch.pair} has SHF={p.shf}, "
                              f"PNT={p.pnt}", "SHF=1 and PNT=1 (or 0) on particle channels: the shift function and "
                              "the penetrability computed (p. 72)", "AZURE2 computes both; set the flags so")
            channels.append(ch)
        llist = c.list()
        nrs = llist.l2
        per = 6 * (nch // 6 + 1) if nrs else 0
        levels = tuple(Level(llist.values[per * i], tuple(llist.values[per * i + 1:per * i + 1 + nch]))
                       for i in range(nrs))
        backgrounds = tuple(_read_background(c, source, jpi, nch) for _ in range(kbk))
        groups.append(SpinGroup(J, parity, tuple(channels), levels, kbk, kps, backgrounds))
    if len(shift_flags) > 1:
        raise _refuse(source, f"KRM=3 with SHF=0 on {shift_flags[0]} and SHF=1 on {shift_flags[1]}",
                      "one SHF for every particle pair with a channel (AZURE2's use_shift is one switch of the "
                      "calculation)", "a file that computes the shift in some particle channels only is not read")
    radii = {}
    for g in groups if krm == 4 else ():
        for ch in g.channels:
            if radii.setdefault(ch.pair, ch.radius) != ch.radius:
                raise _refuse(source, f"pair {ch.pair} has channels of radii {radii[ch.pair]:g} and {ch.radius:g} "
                              "(1e-12 cm)", "one radius per pair", "AZURE2 has one channel radius per pair")
    return LRF7(head.c1, head.c2, iso.c1, iso.c2, rng.c1, rng.c2, rng.n2, ifg, krm, krl, tuple(pairs), tuple(groups),
                source)


def _read_background(c, source, jpi, nch, keep=True):
    """One background R-matrix record of spin group ``jpi`` (pp. 74-76): CONT [0, 0, LCH, LBK, 0, 0] and its body.
    LBK=2 is read into a :class:`Background`; LBK=1 (a tabulated complex R, two TAB1) and LBK=3 (Froehner's form, with
    an imaginary part SAMMY drops) are refused, unless ``keep`` is false (the range is passed over)."""
    head = c.cont()
    lch, lbk = head.l1, head.l2
    if lbk == 1:
        c.tab1(), c.tab1()
    elif lbk in (2, 3):
        body = c.list()
    if not keep:
        return None
    if lbk != 2:
        raise _refuse(source, f"spin group {jpi}: a background R-matrix with LBK={lbk} (p. 75)",
                      "LBK=2, the external R-function of eq. D.77 (AZURE2's external_r record)",
                      "LBK=1 (tabulated) and LBK=3 (Froehner, with an imaginary term) are not read")
    if not 1 <= lch <= nch:
        raise _refuse(source, f"spin group {jpi}: a background on channel LCH={lch}", f"LCH = 1 ... {nch}",
                      "correct LCH in the file")
    v = list(body.values) + [0.0] * 5
    return Background(lch, body.c1, body.c2, *v[:5])


def _skip_lrf7(c):
    """Reads past one LRF=7 subsection (pp. 73-74) without keeping it."""
    sub = c.cont()
    c.list()
    for _ in range(sub.n1):
        group = c.list()
        c.list()
        if group.l2:
            raise _refuse(c.path, "a range passed over has tabulated phase shifts (KPS > 0)", "KPS=0",
                          "ask for that range")
        for _ in range(group.l1):
            _read_background(c, "", "", 0, keep=False)


def lab_factor(pair):
    """E_lab / E_cm = (m_A + m_B) / m_B of an incident pair (eq. D.39, p. 355; the masses of the file)."""
    return (pair.ma + pair.mb) / pair.mb


def amplitude_scale(pair):
    """GAM (eV^1/2, lab scale) / gamma (MeV^1/2, c.m. scale): gamma^2 / (E_lambda - E) unchanged when both energies
    are lab energies (eq. D.44, p. 356), so gamma_lab = gamma_cm sqrt(E_lab / E_cm), times 1e3 for MeV^1/2 -> eV^1/2."""
    return math.sqrt(lab_factor(pair)) * 1e3
