#!/usr/bin/env python3
"""pyazr.endf, Reich-Moore-form resolved-resonance files (docs/upgrade/endf.md section 13.16): LRF=3 and LRF=7 with
KRM=3 read by Material.resonances() and written by to_project as formal projects with use_rmc=1.

(a) Four ENDF/B-VIII.1 neutron evaluations, their MF=2/MT=151 sections as published (tests/pyazr/data/endf/README.md):
    30Si (LRF=7, KRM=3, IFG=0), 29Si (LRF=7, KRM=3, two spin groups without levels), 73As (LRF=3, NAPS=1) and 86Kr
    (LRF=3, NAPS=0: penetrability radius from eq. D.14, phase radius AP).  Each is converted and its total, elastic
    and capture cross sections computed by the engine at 40 energies >= 1 eV (lab) are compared with FUDGE 6.13.0's
    reconstruction at 0 K of the same ENDF/B-VIII.1 file (the thinned reference *_fudge.csv): within 1e-4.
(b) 86Kr with formula_mass="awri" (ENDF-102's eq. D.14 as printed) is NOT FUDGE: its largest difference is > 1e-4
    (it is 1.7e-3), so (a) tells the two masses apart.
(c) The IFG=0 rule on a level below the neutron threshold with Q != 0: the first (n,alpha) level of ENDF/B-VIII.1
    40Ca (MAT 2025; ER = -458668.7 eV, l = 2, alpha + 37Ar, Q = 1.74766 MeV, radius 0.4885639e-12 cm): SAMMY's rule
    (P at |ER m_B/(m_A+m_B) + Q| = 1.3003 MeV) gives an amplitude 781.70 times ENDF-102's literal one (P at
    |ER| m_B/(m_A+m_B) + Q = 2.1950 MeV).  The expected ratio was computed independently with mpmath's Coulomb
    functions (u = 931.49410242 MeV, hbar c = 197.3269804 MeV fm, alpha = 1/137.035999084); with mpmath installed it
    is recomputed here.
(d) Two levels of one J^pi at the same ER in two spin groups (other l) are written as two levels (the second moved by
    COINCIDENT_STEP_MEV; AZURE2 would read lines at the identical energy as one level), with a note.
(e) Refusals: NAPS=2, NRO=1, SHF=1 on a KRM=3 particle channel, a background R-matrix with LBK=3 (88Sr edited).
(f) Fission (pair type 30): ENDF/B-VIII.1 241Pu (LRF=3, GFA and GFB) converted with one fission pair and two signed
    fission channels per J^pi; total, elastic, capture and fission at 40 energies >= 1 eV against FUDGE, 1e-4.  The
    same record with the GFB sign of every second level flipped is NOT FUDGE (> 1e-4): the levels interfere in each fission
    channel (flipping one channel in every level is a phase convention and changes nothing).
(g) External R-function: ENDF/B-VIII.1 88Sr (LRF=7, KRM=3, LBK=2 in each of its seven spin groups) converted with
    one external_r record per background; the record writes the section back with its backgrounds; total, elastic and capture against FUDGE, 1e-4.  Without the backgrounds it is NOT FUDGE.
(h) NAPS=1 with an l-dependent radius APL != AP (SAMMY's reading: APL is the channel radius of its l in
    penetrability, shift and phase): a hand-written LRF=3 file, n + 56Fe, AP = 5 fm, APL(l=1) = 7 fm, one l = 0 and
    one l = 1 level.  Total, elastic and capture at 14 energies against the closed-form one-channel Reich-Moore
    collision functions computed here (P_1 and phi_1 at 7 fm), 1e-5; the same formula with P_1 at AP (FUDGE's reading,
    the reader's until 2026-12-21) is more than 1e-4 away in each.  NAPS=0 with the same radii keeps eq. D.14's radius in P.
(z) A record whose ZA names another mass number than its mass (ENDF/B-VIII.1 154Sm: AWRI of mass number 155): one
    warning and note, the AME2020 separation energy of the ZA nuclide, the cross sections unchanged.
Exits 77 (skipped) without the compiled engine module.  Run from anywhere:  python3 tests/pyazr/endf_reich_moore_test.py
"""
import dataclasses
import os
import shutil
import sys
import tempfile
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
try:
    import numpy as np
    import pyazr
    from pyazr import _azure2 as A  # noqa: F401  (the compiled engine)
    import pyazr.endf as E
    from pyazr.endf import reich_moore as RM
    from pyazr.endf.resonances import Channel, Level, ParticlePair, SpinGroup
except ImportError as e:
    print(f"skip: {e}")
    sys.exit(77)
from endf_testfiles import Writer, material

warnings.simplefilter("ignore")
DATA = os.path.join(HERE, "data", "endf")
TMP = tempfile.mkdtemp(prefix="endf_rm_")
failures = []
TOL = 1e-4
# name: (file stem, target, compound nucleus)
FILES = {"30Si": ("n-014_Si_030", "30Si", "31Si"), "29Si": ("n-014_Si_029", "29Si", "30Si"),
         "73As": ("n-033_As_073", "73As", "74As"), "86Kr": ("n-036_Kr_086", "86Kr", "87Kr"),
         "241Pu": ("n-094_Pu_241", "241Pu", "242Pu"), "88Sr": ("n-038_Sr_088", "88Sr", "89Sr")}
SYNTHETIC = {"apl": ("apl_synthetic", "56Fe", "57Fe")}  # (h): written here, no file in the tree


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + ("" if ok else f"  -- {str(detail)[:600]}"))
    if not ok:
        failures.append(name)


def raises(call, cls, *parts):
    try:
        call()
    except cls as e:
        text = str(e)
        return all(p in text for p in parts) and all(getattr(e, k) for k in ("what", "allowed", "fix")), text
    except Exception as e:  # noqa: BLE001
        return False, f"{type(e).__name__}: {e}"
    return False, "nothing raised"


def mf2_rows(stem):
    """The MF=2/MT=151 lines of the committed section (columns 1-66), its SEND left out."""
    rows = [l.rstrip("\n") for l in open(os.path.join(DATA, stem + "_mf2.endf"))]
    return [l[:66].ljust(66) for l in rows if l[72:75].strip() != "0"]


def wrap(stem, rows=None, tag=""):
    """A material file around the MF=2 section (MF=1 made by endf_testfiles.material)."""
    rows = rows if rows is not None else mf2_rows(stem)
    w = Writer("classic")
    w.rows = list(rows)
    head = open(os.path.join(DATA, stem + "_mf2.endf")).readline()
    za, awr, mat = E.read_float(head[0:11]), E.read_float(head[11:22]), int(head[66:70])
    return material(os.path.join(TMP, f"{stem}{tag}.endf"), {(2, 151): w}, mat=mat, za=za, awr=awr, awi=1.0,
                    nsub=10, lrp=1)


def reference(stem):
    return np.loadtxt(os.path.join(DATA, stem + "_fudge.csv"), delimiter=",", skiprows=1)


def cross_sections(name, rec, tag, energies_eV, quantities=("total", "elastic", "capture")):
    """(Conversion, {quantity: array in b}) of the record converted and computed at lab energies."""
    stem, tgt, cn = FILES.get(name) or SYNTHETIC[name]
    path = os.path.join(TMP, f"{stem}{tag}.azr")
    proj, conv = E.to_project(rec, path)
    grid = "list " + " ".join(f"{x * 1e-6:.12g}" for x in energies_eV) + " MeV lab"
    reactions = {"total": (f"{tgt}(n,n){tgt}", "sigma_total"), "elastic": (f"{tgt}(n,n){tgt}", "sigma"),
                 "capture": (f"{tgt}(n,g){cn}", "sigma"), "fission": (f"{tgt}(n,f){cn}", "sigma")}
    for q in quantities:
        proj.add("extrapolation", q, reaction=reactions[q][0], quantity=reactions[q][1], unit="b", energies=grid)
    proj.save()
    for d in ("output", "checks"):
        os.makedirs(os.path.join(TMP, d), exist_ok=True)
    s = pyazr.Session(path, extrapolations=True)
    ev = s.evaluate()
    return conv, s, {q: np.asarray(ev.data[k].model) for k, q in enumerate(quantities)}


def compare(name, rec, tag=""):
    stem = FILES[name][0]
    ref = reference(stem)
    columns = open(os.path.join(DATA, stem + "_fudge.csv")).readline().strip().split(",")
    quantities = tuple(c[:-2] for c in columns[1:])
    conv, s, xs = cross_sections(name, rec, tag, ref[:, 0], quantities)
    worst = {}
    for k, q in enumerate(quantities, start=1):
        worst[q] = float(np.max(np.abs(xs[q] / ref[:, k] - 1.0)))
    return conv, s, worst


# ---------------------------------------------------------------------------------------- (a) against FUDGE
print("(a) ENDF/B-VIII.1 Reich-Moore-form files against FUDGE 6.13.0 (0 K), E >= 1 eV")
records = {}
for name, (stem, _, _) in FILES.items():
    rec = E.read(wrap(stem)).resonances()
    records[name] = rec
    conv, s, worst = compare(name, rec)
    opts = {k: s.options[k] for k in ("use_rmc", "use_brune", "use_shift", "transform")}
    check(f"{name}: LRF={rec.lrf}, KRM={rec.krm}, IFG={rec.ifg}; session use_rmc=1 use_brune=0 use_shift=0 "
          "transform=0", rec.krm == 3 and opts == dict(use_rmc=True, use_brune=False, use_shift=False,
                                                         transform=False), (rec.lrf, rec.krm, opts))
    check(f"{name}: max rel. diff total {worst['total']:.1e}, elastic {worst['elastic']:.1e}, capture "
          f"{worst['capture']:.1e} (<= {TOL:g})", max(worst.values()) <= TOL, worst)
    if name == "29Si":
        empty = [x for x in conv.skipped if "no level" in x]
        check("29Si: its two spin groups without levels written as zero-width levels at 10 x EH",
              len(empty) == 2 and sum(1 for lv in conv.levels if lv.status == "empty group") == 2, conv.skipped)
    if name == "86Kr":
        text = open(os.path.join(TMP, "n-036_Kr_086.azr")).read()
        check("86Kr: NAPS=0 note, and the phase radius (AP) written apart from the penetrability radius",
              any("NAPS=0" in n for n in conv.notes) and "phase_radius" in text, conv.notes)

# --------------------------------------------------------------------------------- (b) the formula radius mass
print("(b) 86Kr with ENDF-102's printed mass in eq. D.14 (AWRI) is not FUDGE's reconstruction")
rec_awri = E.read(wrap("n-036_Kr_086")).resonances(formula_mass="awri")
_, _, worst = compare("86Kr", rec_awri, tag="_awri")
check(f"86Kr formula_mass='awri': max rel. diff {max(worst.values()):.1e} > {TOL:g}", max(worst.values()) > TOL, worst)

# ------------------------------------------------------------------------------------------ (c) the IFG=0 rule
print("(c) IFG=0 widths: SAMMY's rule against ENDF-102's on 40Ca's first (n,alpha) level")
M_N = 1.00866491595
entrance = ParticlePair(1.0, 39.61929, 0.0, 20.0, 0.5, 0.0, 0.0, 1, 0, 2, 1.0, 1.0)
alpha = ParticlePair(3.967131, 36.64921, 2.0, 18.0, 0.0, 1.5, 1.74766e6, 1, 0, 800, 1.0, 1.0)
er, width, radius = -458668.7, 2.199782e-3, 0.4885639
e_s = RM.channel_energy_eV(er, entrance, alpha, "sammy")
e_e = RM.channel_energy_eV(er, entrance, alpha, "endf102")
check(f"channel energies {e_s / 1e6:.6f} and {e_e / 1e6:.6f} MeV (1.300283, 2.195037)",
      abs(e_s / 1.300283193580e6 - 1) < 1e-9 and abs(e_e / 2.195036806419e6 - 1) < 1e-9, (e_s, e_e))
a_s = RM.amplitude_of_width(width, er, entrance, alpha, 2, radius, "sammy")
a_e = RM.amplitude_of_width(width, er, entrance, alpha, 2, radius, "endf102")
expected = 781.699856975
try:
    import mpmath as mp
    mp.mp.dps = 30

    def pen(e_mev):
        m1, m2 = mp.mpf("3.967131") * mp.mpf(M_N), mp.mpf("36.64921") * mp.mpf(M_N)
        mu = m1 * m2 / (m1 + m2) * mp.mpf("931.49410242")
        k = mp.sqrt(2 * mu * e_mev) / mp.mpf("197.3269804")
        eta = 36 * mp.sqrt(mu / (2 * e_mev)) / mp.mpf("137.035999084")
        rho = k * mp.mpf("4.885639")
        return rho / (mp.coulombf(2, eta, rho) ** 2 + mp.coulombg(2, eta, rho) ** 2)

    f_cm = mp.mpf("39.61929") / mp.mpf("40.61929")      # the channel energies again, from the file's numbers
    q_mev, er_mev = mp.mpf("1.74766"), mp.mpf("-0.4586687")
    expected = float(mp.sqrt(pen(abs(er_mev) * f_cm + q_mev) / pen(abs(er_mev * f_cm + q_mev))))
    print(f"  mpmath ratio {expected:.9g}")
except ImportError:
    print(f"  mpmath not installed: the ratio computed with it before, {expected}")
check(f"amplitude ratio SAMMY/ENDF-102 {a_s / a_e:.6g} = {expected:.6g} within 1e-4",
      abs(a_s / a_e / expected - 1) < 1e-4, (a_s, a_e))

# ------------------------------------------------------------------------- (d) two levels at the same energy
print("(d) two levels of one J^pi at the same ER in two spin groups stay two levels")
rec = records["73As"]
g0 = next(g for g in rec.groups if g.levels)
c_n = next(c for c in g0.channels if c.pair == 2)
s2 = next(s for s in (1.0, 2.0) if abs(2 - s) <= g0.J <= 2 + s)
twin = SpinGroup(g0.J, g0.parity, (Channel(1, 2, 1.0, 0.0, 0.0, 0.0), dataclasses.replace(c_n, l=2, s=s2)),
                 (Level(g0.levels[0].energy, (0.3, 1e-3)),))
rec2 = dataclasses.replace(rec, groups=rec.groups + (twin,))
proj, conv = E.to_project(rec2, os.path.join(TMP, "twin.azr"))
ex = sorted({lv.formal_MeV for lv in conv.levels if lv.jpi == g0.jpi and lv.er_eV == g0.levels[0].energy})
check(f"{g0.jpi} at ER = {g0.levels[0].energy:g} eV twice: two energies {ex}, a note",
      len(ex) == 2 and abs(ex[1] - ex[0] - RM.COINCIDENT_STEP_MEV) < 1e-14
      and any("moved by" in n for n in conv.notes), conv.notes)
written = set()
inside = False
for line in open(os.path.join(TMP, "twin.azr")):
    inside = (inside or line.startswith("<levels>")) and not line.startswith("</levels>")
    f = line.split()
    if inside and len(f) > 20 and float(f[0]) == g0.J and abs(float(f[2]) - ex[0]) < 1e-9:
        written.add(float(f[2]))
check(f"the project file holds the two energies as written ({sorted(written)})", written == set(ex), written)

# ------------------------------------------------------------------------------------------------ (e) refusals
print("(e) refusals")
rows = mf2_rows("n-033_As_073")


def edited(k, col, value, tag):
    r = list(rows)
    r[k] = r[k][:11 * col] + value.rjust(11) + r[k][11 * (col + 1):]
    return wrap("n-033_As_073", r, tag)


for what, path, parts in (
        ("NAPS=2", edited(2, 5, "2", "_naps"), ("NAPS=2",)),
        ("NRO=1", edited(2, 4, "1", "_nro"), ("NRO",))):
    ok, text = raises(lambda: E.read(path).resonances(), pyazr.FormatRefused, *parts)
    check(f"refused: {what}", ok, text)
si = mf2_rows("n-014_Si_030")
# the KRM=3 particle-pair list: pair 2 (the neutron) is the second 12-value record after the pair-count line
pairs_line = 4
vals = "".join(si[pairs_line + 1:pairs_line + 5])
fields = [vals[11 * i:11 * i + 11] for i in range(len(vals) // 11)]
fields[12 + 8] = "1".rjust(11)          # pair 2: SHF, the 9th of MA MB ZA ZB IA IB Q PNT SHF MT PA PB (p. 71)
flat = "".join(fields)
si2 = si[:pairs_line + 1] + [flat[66 * i:66 * i + 66] for i in range(4)] + si[pairs_line + 5:]
ok, text = raises(lambda: E.read(wrap("n-014_Si_030", si2, "_shf")).resonances(), pyazr.FormatRefused, "SHF=1")
check("refused: SHF=1 on a KRM=3 particle channel", ok, text)
sr = mf2_rows("n-038_Sr_088")
at = next(k for k, r in enumerate(sr) if r[22:44] == "          2          2")  # CONT [0, 0, LCH=2, LBK=2, 0, 0]
sr3 = sr[:at] + [sr[at][:33] + "3".rjust(11) + sr[at][44:]] + sr[at + 1:]
ok, text = raises(lambda: E.read(wrap("n-038_Sr_088", sr3, "_lbk3")).resonances(), pyazr.FormatRefused, "LBK=3")
check("refused: a background R-matrix with LBK=3", ok, text)

# ------------------------------------------------------------------------------------------------- (f) fission
print("(f) fission: ENDF/B-VIII.1 241Pu (LRF=3, GFA and GFB) against FUDGE")
rec = E.read(wrap("n-094_Pu_241")).resonances()
conv, s, worst = compare("241Pu", rec, tag="_f")
kinds = [p.pair_kind for p in s.pairs]
fis = [c for g in rec.groups for c in g.channels if rec.pairs[c.pair - 1].is_fission]
check(f"241Pu: a fission pair (pairs {kinds}), {len(fis)} fission channels in the record",
      kinds.count("fission") == 1 and len(fis) >= 2, kinds)
check(f"241Pu: max rel. diff " + ", ".join(f"{q} {v:.1e}" for q, v in worst.items()) + f" (<= {TOL:g})",
      max(worst.values()) <= TOL and "fission" in worst, worst)
flipped = dataclasses.replace(rec, groups=tuple(dataclasses.replace(g, levels=tuple(
    Level(lv.energy, tuple(-v if (c.pair == 3 and c.l == 1 and n % 2) else v for c, v in zip(g.channels, lv.gam)))
    for n, lv in enumerate(g.levels))) for g in rec.groups))
_, _, worst = compare("241Pu", flipped, tag="_flip")
check(f"241Pu with the GFB sign of every second level flipped: max rel. diff {max(worst.values()):.1e} > {TOL:g}",
      max(worst.values()) > TOL, worst)

# -------------------------------------------------------------------------------------- (g) external R-function
print("(g) external R-function: ENDF/B-VIII.1 88Sr (LRF=7, KBK=1, LBK=2) against FUDGE")
rec = E.read(wrap("n-038_Sr_088")).resonances()
conv, s, worst = compare("88Sr", rec, tag="_g")
text = open(os.path.join(TMP, "n-038_Sr_088_g.azr")).read()
check(f"88Sr: {sum(len(g.backgrounds) for g in rec.groups)} backgrounds read, "
      f"{text.count('external_r rext_')} external_r records written",
      0 < sum(len(g.backgrounds) for g in rec.groups) == text.count("external_r rext_"), text[:0])
check(f"88Sr: max rel. diff " + ", ".join(f"{q} {v:.1e}" for q, v in worst.items()) + f" (<= {TOL:g})",
      max(worst.values()) <= TOL, worst)
numbers = lambda row: [E.read_float(row[k:k + 11]) if row[k:k + 11].strip() else 0.0 for k in range(0, 66, 11)]
written, source_rows = rec.rows(), mf2_rows("n-038_Sr_088")
check(f"88Sr: the record writes its MF=2 back, backgrounds included ({len(written)} rows, numbers equal)",
      len(written) == len(source_rows) and all(numbers(a) == numbers(b) for a, b in zip(written, source_rows)),
      len(written))
bare = dataclasses.replace(rec, groups=tuple(dataclasses.replace(g, kbk=0, backgrounds=()) for g in rec.groups))
_, _, worst = compare("88Sr", bare, tag="_bare")
check(f"88Sr without its backgrounds: max rel. diff {max(worst.values()):.1e} > {TOL:g}", max(worst.values()) > TOL,
      worst)

# ------------------------------------------------------------- (h) NAPS=1, APL != AP: one radius per l (SAMMY)
print("(h) NAPS=1 with APL != AP: APL in penetrability and phase, against closed-form Reich-Moore")
AWRI, AP_FM, APL_FM = 55.454, 5.0, 7.0
L0, L1 = (3.0e4, 0.5, 400.0, 1.0), (8.0e4, 1.5, 2000.0, 0.5)   # ER (eV, lab), J, GN, GG (eV); l = 0 and l = 1


def apl_file(naps, tag):
    w = Writer("classic")
    w.cont(26056.0, AWRI, 0, 0, 1, 0).cont(26056.0, 1.0, 0, 0, 1, 0).cont(1e-5, 3.0e5, 1, 3, 0, naps)
    w.cont(0.0, AP_FM / 10, 0, 0, 2, 0)
    w.list(AWRI, 0.0, 0, 0, 1, [L0[0], L0[1], L0[2], L0[3], 0.0, 0.0])
    w.list(AWRI, APL_FM / 10, 1, 0, 1, [L1[0], L1[1], L1[2], L1[3], 0.0, 0.0])
    return material(os.path.join(TMP, f"apl{tag}.endf"), {(2, 151): w}, mat=2631, za=26056.0, awr=AWRI, awi=1.0,
                    nsub=10, lrp=1)


def closed_form(e_lab, a_pen_l1):
    """(total, elastic, capture) in b at lab energy e_lab (eV): U = exp(-2i phi) (1 + i P R)/(1 - i P R) per J^pi,
    R = (GN / 2 P(ER)) / (ER - E - i GG/2) (S - B = 0; lab widths and energies, the ratio P(E)/P(ER) is frame-free);
    l = 0 at AP, l = 1 with P at ``a_pen_l1`` and phi at APL; 1/2+, 1/2- (no level) and 3/2-, g = J + 1/2."""
    f = AWRI / (AWRI + 1.0)
    k = lambda e: np.sqrt(2.0 * M_N * f * 931.49410242 * e * 1e-6 * f) / 197.3269804   # fm^-1
    p1 = lambda rho: rho ** 3 / (1.0 + rho ** 2)
    rho0, rho1, rho1p = k(e_lab) * AP_FM, k(e_lab) * APL_FM, k(e_lab) * a_pen_l1
    x0 = rho0 / (k(L0[0]) * AP_FM) * (L0[2] / 2) / (L0[0] - e_lab - 0.5j * L0[3])
    x1 = p1(rho1p) / p1(k(L1[0]) * a_pen_l1) * (L1[2] / 2) / (L1[0] - e_lab - 0.5j * L1[3])
    phi1 = rho1 - np.arctan(rho1)
    u = [(1.0, np.exp(-2j * rho0) * (1 + 1j * x0) / (1 - 1j * x0)), (1.0, np.exp(-2j * phi1)),
         (2.0, np.exp(-2j * phi1) * (1 + 1j * x1) / (1 - 1j * x1))]
    area = np.pi / k(e_lab) ** 2 / 100.0   # fm^2 -> b
    tot = sum(2.0 * area * g * (1.0 - uu.real) for g, uu in u)
    el = sum(area * g * abs(1.0 - uu) ** 2 for g, uu in u)
    return tot, el, tot - el


grid_h = np.array([1e3, 5e3, 2e4, 2.9e4, 3.0e4, 3.2e4, 5e4, 7e4, 7.99e4, 8.0e4, 8.003e4, 9e4, 1.5e5, 2.5e5])
rec = E.read(apl_file(1, "_naps1")).resonances()
conv, s, xs = cross_sections("apl", rec, "_naps1", grid_h)
exact = closed_form(grid_h, APL_FM)
fudge = closed_form(grid_h, AP_FM)
worst = {q: float(np.max(np.abs(xs[q] / exact[k] - 1.0))) for k, q in enumerate(("total", "elastic", "capture"))}
away = {q: float(np.max(np.abs(xs[q] / fudge[k] - 1.0))) for k, q in enumerate(("total", "elastic", "capture"))}
check("NAPS=1, APL(l=1) = 7 fm, AP = 5 fm: closed form with P_1 at APL, max rel. diff "
      + ", ".join(f"{q} {v:.1e}" for q, v in worst.items()) + " (<= 1e-5)", max(worst.values()) <= 1e-5, worst)
check("the same with P_1 at AP (FUDGE's reading) is not the project: " + ", ".join(f"{q} {v:.1e}" for q, v in
      away.items()) + " (each > 1e-4)", min(away.values()) > 1e-4, away)
n_ch = sorted({(c.l, c.radius, c.radius_phase) for g in rec.groups for c in g.channels if c.pair == 2})
text = open(os.path.join(TMP, "apl_synthetic_naps1.azr")).read()
check(f"the record's neutron channels (l, APT, APE) {n_ch}: one radius per l; no phase_radius written; the note",
      n_ch == [(0, 0.5, 0.5), (1, 0.7, 0.7)] and "phase_radius" not in text and "channel_radius" in text
      and any("APL is the channel radius" in n for n in conv.notes), (n_ch, conv.notes))
rec0 = E.read(apl_file(0, "_naps0")).resonances()
a_d14 = RM.formula_radius(AWRI * M_N)
n_ch = sorted({(c.l, c.radius, c.radius_phase) for g in rec0.groups for c in g.channels if c.pair == 2})
check(f"NAPS=0 unchanged: eq. D.14's radius {a_d14:.6f} in P for every l, AP and APL in the phase ({n_ch})",
      len(n_ch) == 2 and all(abs(a - a_d14) < 1e-12 for _, a, _ in n_ch) and [c[2] for c in n_ch] == [0.5, 0.7], n_ch)
# ------------------------------------------------------------- (z) ZA and the file's mass name two mass numbers
print("(z) a file whose AWRI is another mass number than its ZA: told, and the separation energy follows ZA")
from pyazr.sources import masses  # noqa: E402
rec = records["86Kr"]
rec_za = dataclasses.replace(rec, za=rec.za + 1.0)
e_f = reference("n-036_Kr_086")[::8, 0]
with warnings.catch_warnings(record=True) as told:
    warnings.simplefilter("always")
    conv0, _, xs0 = cross_sections("86Kr", rec, "_za0", e_f)
    n0 = sum(1 for w in told if "names mass number" in str(w.message))
    conv1, _, xs1 = cross_sections("86Kr", rec_za, "_za1", e_f)
    n1 = sum(1 for w in told if "names mass number" in str(w.message))
check("ZA = 36086 with a mass of 86: no warning, no note",
      n0 == 0 and not any("names mass number" in n for n in conv0.notes), (n0, conv0.notes))
check("ZA = 36087 with a mass of 86: one warning, the same text as a note",
      n1 == 1 and sum(1 for n in conv1.notes if "names mass number 87" in n and "86Kr" in n) == 1, (n1, conv1.notes))
s86, s87 = (masses.separation_energy((0, 1), (36, a)) for a in (86, 87))
check(f"the separation energy is the ZA nuclide's: {conv1.separation_MeV:.6f} MeV = S_n of 87Kr + n ({s87:.6f}), "
      f"not of 86Kr + n ({s86:.6f})", abs(conv1.separation_MeV - s87) < 1e-12
      and abs(conv0.separation_MeV - s86) < 1e-12 and abs(s87 - s86) > 0.1,
      (conv0.separation_MeV, conv1.separation_MeV))
worst_f = max(float(np.max(np.abs(xs1[q] / xs0[q] - 1.0))) for q in xs0)
check(f"the cross sections follow the file's mass: max rel. change {worst_f:.1e} (<= 1e-8)", worst_f <= 1e-8, worst_f)

shutil.rmtree(TMP, ignore_errors=True)
print("PASS" if not failures else f"FAIL: {len(failures)} check(s): {failures}")
sys.exit(1 if failures else 0)
