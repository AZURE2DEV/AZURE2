#!/usr/bin/env python3
"""pyazr.endf, Breit-Wigner resolved-resonance files (docs/upgrade/endf.md section 13.18): LRF=2 (MLBW) and LRF=1
(SLBW) read by Material.resonances() and written by to_project as projects of AZURE2's Breit-Wigner mode
(use_mlbw=1 / use_slbw=1, use_brune=0, transform=0, use_shift=1).

(a) Two ENDF/B-VIII.1 neutron evaluations, their MF=2/MT=151 sections as published (tests/pyazr/data/endf/README.md):
    20Ne (LRF=2, NAPS=1, 13 levels, one below 0, three l) and 232U (LRF=2, NAPS=0, 43 levels with fission widths).
    Each is converted, and its total, elastic, capture (and fission) cross sections computed by the engine at 40
    energies >= 1 eV (lab) are compared with FUDGE 6.13.0's reconstruction at 0 K of the same file (the thinned
    reference *_fudge.csv): within 1e-4.
(b) The same records read as LRF=1 (SLBW: the record's lrf changed, so the project says use_slbw=1) are NOT FUDGE's
    MLBW (> 1e-4 in elastic): (a) tells the multilevel interference from its absence.
(c) 20Ne without the level shift (use_shift=0 in the project, SAMMY's form, which leaves out eq. D.9's term; its
    p and d waves have S != 0) is NOT FUDGE (> 1e-4); 20Ne with every GN sign flipped is FUDGE still (widths enter
    squared, the amplitudes' signs do not matter in Breit-Wigner).
(d) Refusals: NRO=1 with NAPS=1, NAPS=2, a negative AJ, LRX=1 with GT < GN + GG + GF (20Ne edited); writing the record as LRF=7.
(e) LRX=1 (no ENDF/B-VIII.1 file has it): 20Ne with LRX=1 in its l = 0 list, QX = -2.5 MeV (a threshold above
    the range) and GT = 1.1 (GN + GG + GF) on its first positive level: one competitive pair (MT=51, Q = QX) with
    GX = GT - (GN + GG + GF) on that level only, a note, and FUDGE's cross sections unchanged below the threshold
    (the competitive channel is closed there).  Its cross section above the threshold: tests/breit_wigner.
(f) NRO=1 (an energy-dependent scattering radius AP(E), p. 63; 52 ENDF/B-VIII.1 files, all LRF=2 with NAPS=0):
    232U (NAPS=0) with a TAB1 of AP(E) before its subsection.  A table of the file's own AP at every point is FUDGE's
    cross sections still, with phase_radius_table records and a note; a table that varies (0.6 to 1.4 of AP) gives at
    each of three energies the elastic and total cross sections of the record with the constant radius AP(E) there,
    and not FUDGE's; a table with another interpolation law than linear-linear is refused.
Exits 77 (skipped) without the compiled engine module.  Run from anywhere:  python3 tests/pyazr/endf_breit_wigner_test.py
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
    from pyazr.endf.records import form_classic
    from pyazr.endf.resonances import Level
except ImportError as e:
    print(f"skip: {e}")
    sys.exit(77)
from endf_testfiles import Writer, material

warnings.simplefilter("ignore")
DATA = os.path.join(HERE, "data", "endf")
TMP = tempfile.mkdtemp(prefix="endf_bw_")
failures = []
TOL = 1e-4
# name: (file stem, target, compound nucleus)
FILES = {"20Ne": ("n-010_Ne_020", "20Ne", "21Ne"), "232U": ("n-092_U_232", "232U", "233U")}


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
    rows = [l.rstrip("\n") for l in open(os.path.join(DATA, stem + "_mf2.endf"))]
    return [l[:66].ljust(66) for l in rows if l[72:75].strip() != "0"]


def wrap(stem, rows=None, tag=""):
    rows = rows if rows is not None else mf2_rows(stem)
    w = Writer("classic")
    w.rows = list(rows)
    head = open(os.path.join(DATA, stem + "_mf2.endf")).readline()
    za, awr, mat = E.read_float(head[0:11]), E.read_float(head[11:22]), int(head[66:70])
    return material(os.path.join(TMP, f"{stem}{tag}.endf"), {(2, 151): w}, mat=mat, za=za, awr=awr, awi=1.0,
                    nsub=10, lrp=1)


def put(row, col, text):
    """The 11-column field ``col`` (0-5) of a row replaced."""
    return row[:11 * col] + text.rjust(11) + row[11 * (col + 1):]


def compare(name, rec, tag="", config=None):
    """{quantity: max relative difference} of the record's project against the thinned FUDGE reference."""
    stem, tgt, cn = FILES[name]
    ref = np.loadtxt(os.path.join(DATA, stem + "_fudge.csv"), delimiter=",", skiprows=1)
    quantities = tuple(c[:-2] for c in open(os.path.join(DATA, stem + "_fudge.csv")).readline().strip().split(",")[1:])
    path = os.path.join(TMP, f"{stem}{tag}.azr")
    proj, conv = E.to_project(rec, path)
    if config:
        proj.set_config(**config)
    grid = "list " + " ".join(f"{x * 1e-6:.12g}" for x in ref[:, 0]) + " MeV lab"
    reactions = {"total": (f"{tgt}(n,n){tgt}", "sigma_total"), "elastic": (f"{tgt}(n,n){tgt}", "sigma"),
                 "capture": (f"{tgt}(n,g){cn}", "sigma"), "fission": (f"{tgt}(n,f){cn}", "sigma")}
    for q in quantities:
        proj.add("extrapolation", q, reaction=reactions[q][0], quantity=reactions[q][1], unit="b", energies=grid)
    proj.save()
    for d in ("output", "checks"):
        os.makedirs(os.path.join(TMP, d), exist_ok=True)
    s = pyazr.Session(path, extrapolations=True)
    ev = s.evaluate()
    worst = {q: float(np.max(np.abs(np.asarray(ev.data[k].model) / ref[:, k + 1] - 1.0)))
             for k, q in enumerate(quantities)}
    return conv, s, worst


# ---------------------------------------------------------------------------------------- (a) against FUDGE
print("(a) ENDF/B-VIII.1 MLBW files against FUDGE 6.13.0 (0 K), E >= 1 eV")
records = {}
for name, (stem, _, _) in FILES.items():
    rec = E.read(wrap(stem)).resonances()
    records[name] = rec
    conv, s, worst = compare(name, rec)
    opts = {k: s.options[k] for k in ("use_mlbw", "use_slbw", "use_brune", "use_shift", "transform", "use_rmc")}
    check(f"{name}: LRF={rec.lrf}, NAPS={rec.naps}; session use_mlbw=1 use_brune=0 use_shift=1 transform=0",
          rec.lrf == 2 and opts == dict(use_mlbw=True, use_slbw=False, use_brune=False, use_shift=True,
                                        transform=False, use_rmc=False), (rec.lrf, opts))
    check(f"{name}: max rel. diff " + ", ".join(f"{q} {v:.1e}" for q, v in worst.items()) + f" (<= {TOL:g})",
          max(worst.values()) <= TOL, worst)
    if name == "20Ne":
        # spin 0 target: one (J, s) per J of l = 0 ... 2 (J = 1/2; 1/2, 3/2; 3/2, 5/2), each a group
        js = sorted((c.l, g.J) for g in rec.groups for c in g.channels if c.pair == 2)
        check(f"20Ne: one level below 0 (|ER| in P and S), a group for every (l, J) of l = 0 ... 2 ({js})",
              sum(1 for g in rec.groups for lv in g.levels if lv.energy < 0) == 1
              and js == [(0, 0.5), (1, 0.5), (1, 1.5), (2, 1.5), (2, 2.5)], js)
    if name == "232U":
        kinds = [p.pair_kind for p in s.pairs]
        check(f"232U: a fission pair ({kinds}) and fission in the comparison", kinds.count("fission") == 1
              and "fission" in worst, kinds)

# ------------------------------------------------------------------------------------- (b) SLBW is not MLBW
print("(b) the records as LRF=1 (SLBW) are not FUDGE's MLBW")
for name in FILES:
    conv, s, worst = compare(name, dataclasses.replace(records[name], lrf=1), tag="_slbw")
    check(f"{name} as SLBW: session use_slbw=1; elastic max rel. diff {worst['elastic']:.1e} > {TOL:g}",
          s.options["use_slbw"] and not s.options["use_mlbw"] and worst["elastic"] > TOL, worst)

# -------------------------------------------------------------------------- (c) the level shift and the signs
print("(c) the level shift of eq. D.9 matters; the signs of the widths do not")
_, _, worst = compare("20Ne", records["20Ne"], tag="_noshift", config={"use_shift": 0})
check(f"20Ne with use_shift=0 (no E' shift; S = 0 for l = 0, so 232U's s-wave file could not tell): max rel. diff "
      f"{max(worst.values()):.1e} > {TOL:g}",
      max(worst.values()) > TOL, worst)
rec = records["20Ne"]
flipped = dataclasses.replace(rec, groups=tuple(dataclasses.replace(g, levels=tuple(
    Level(lv.energy, tuple(-v if c.pair == 2 else v for c, v in zip(g.channels, lv.gam))) for lv in g.levels))
    for g in rec.groups))
_, _, worst = compare("20Ne", flipped, tag="_flip")
check(f"20Ne with every GN negated: max rel. diff {max(worst.values()):.1e} <= {TOL:g}", max(worst.values()) <= TOL,
      worst)

# ------------------------------------------------------------------------------------------------ (d) refusals
print("(d) refusals")
rows = mf2_rows("n-010_Ne_020")
# rows: 0 HEAD, 1 isotope CONT, 2 range CONT (EL EH LRU LRF NRO NAPS), 3 SPI AP 0 0 NLS 0, 4 the first l-list's CONT
# (AWRI QX L LRX 6NRS NRS), 5... its levels (ER AJ GT GN GG GF)
first = next(k for k in range(5, len(rows)) if E.read_float(rows[k][0:11]) > 0)
for what, edit, parts in (
        ("NRO=1 with NAPS=1", {2: (4, "1")}, ("NRO=1", "NAPS=1")),
        ("NAPS=2", {2: (5, "2")}, ("NAPS=2",)),
        ("a negative AJ", {first: (1, "-5.000000-1")}, ("AJ=",)),
        ("LRX=1 with GT < GN + GG + GF", {4: (3, "1"), first: (2, "1.000000-9")}, ("GT",))):
    r = list(rows)
    for k, (col, text) in edit.items():
        r[k] = put(r[k], col, text)
    ok, text = raises(lambda: E.read(wrap("n-010_Ne_020", r, "_bad")).resonances(), pyazr.FormatRefused, *parts)
    check(f"refused: {what}", ok, text)
ok, text = raises(lambda: records["20Ne"].rows(), pyazr.FormatRefused, "Breit-Wigner")
check("refused: an LRF=2 record written as LRF=7", ok, text)

# -------------------------------------------------------------------------------------- (e) competitive width
print("(e) LRX=1: a competitive pair with GX = GT - (GN + GG + GF)")
r = list(rows)
gn, gg, gf = (E.read_float(r[first][11 * k:11 * k + 11]) for k in (3, 4, 5))
gt = 1.1 * (gn + gg + gf)                             # GX = 10 % of the rest, resolved by GT's 7 digits
r[4] = put(put(r[4], 1, "-2.500000+6"), 3, "1")      # QX: threshold at 2.5 MeV c.m., above the range (EH 2.2 MeV)
r[first] = put(r[first], 2, form_classic(gt))
rec = E.read(wrap("n-010_Ne_020", r, "_lrx")).resonances()
compet = [k for k, p in enumerate(rec.pairs, start=1) if p.mt == 51]
gx = [lv.gam[i] for g in rec.groups for lv in g.levels for i, c in enumerate(g.channels) if c.pair in compet]
gt_read = E.read_float(form_classic(gt))
check(f"20Ne LRX=1: one MT=51 pair with Q = QX = -2.5 MeV, GX {gx} on one level (GT - GN - GG - GF), a note",
      len(compet) == 1 and rec.pairs[compet[0] - 1].q == -2.5e6 and len([x for x in gx if x]) == 1
      and abs(max(gx) - (gt_read - gn - gg - gf)) < 1e-9 * gt and any("LRX=1" in n for n in rec.notes),
      (compet, gx, rec.notes))
_, s, worst = compare("20Ne", rec, tag="_lrx")
check(f"20Ne LRX=1: below the threshold FUDGE's still ({max(worst.values()):.1e} <= {TOL:g})",
      max(worst.values()) <= TOL, worst)

# ------------------------------------------------------------------------- (f) NRO=1: AP(E) as a phase radius
print("(f) NRO=1 with NAPS=0: the scattering radius AP(E) as the neutron channels' phase radius against energy")
rows = mf2_rows("n-092_U_232")
ap = E.read_float(rows[3][11:22])
e_tab = [1.0e-5, 1.0, 30.0, 100.0, 2.0e5]


def with_table(aps, law=2, tag="_nro"):
    w = Writer("classic")
    w.tab1(0.0, 0.0, 0, 0, [len(e_tab)], [law], e_tab, aps)
    r = rows[:2] + [put(rows[2], 4, "1")] + list(w.rows) + rows[3:]
    return E.read(wrap("n-092_U_232", r, tag)).resonances()


rec = with_table([ap] * len(e_tab))
conv, s, worst = compare("232U", rec, tag="_nro_flat")
text = open(os.path.join(TMP, "n-092_U_232_nro_flat.azr")).read()
check(f"232U, AP(E) = AP at every point: FUDGE's still ({max(worst.values()):.1e} <= {TOL:g}); the record holds the "
      "table, the project phase_radius_table records and no phase_radius, a note says NRO=1",
      max(worst.values()) <= TOL and len(rec.radius_table) == len(e_tab) and "phase_radius_table" in text
      and "phase_radius " not in text and any("NRO=1" in n for n in conv.notes), (worst, conv.notes))
aps = [0.6 * ap, 1.4 * ap, 0.8 * ap, 1.3 * ap, ap]
rec = with_table(aps, tag="_nro_var")
_, s_var, worst = compare("232U", rec, tag="_nro_var")
check(f"232U, AP(E) from 0.6 to 1.4 AP: not FUDGE's elastic ({worst['elastic']:.1e} > {TOL:g}); capture and fission "
      f"unchanged ({worst['capture']:.1e}, {worst['fission']:.1e})",
      worst["elastic"] > TOL and worst["capture"] <= TOL and worst["fission"] <= TOL, worst)
ref_e = np.loadtxt(os.path.join(DATA, "n-092_U_232_fudge.csv"), delimiter=",", skiprows=1)[:, 0]
model_var = {d.name: np.asarray(d.model) for d in s_var.evaluate().data}
worst_const = 0.0
for i in (3, len(ref_e) // 2, len(ref_e) - 4):
    a_here = float(np.interp(ref_e[i], e_tab, aps))
    const = dataclasses.replace(rec, radius_table=(), groups=tuple(dataclasses.replace(g, channels=tuple(
        dataclasses.replace(c, radius_phase=a_here) if c.pair == 2 else c for c in g.channels)) for g in rec.groups))
    _, s_c, _ = compare("232U", const, tag=f"_nro_const{i}")
    for d in s_c.evaluate().data:
        if d.name in ("total", "elastic"):
            worst_const = max(worst_const, abs(float(np.asarray(d.model)[i]) / float(model_var[d.name][i]) - 1.0))
check(f"232U, AP(E) varying: at three energies the total and elastic of the constant radius AP(E) there "
      f"(max rel. diff {worst_const:.1e} <= 1e-9)", worst_const <= 1e-9, worst_const)
ok, text = raises(lambda: with_table(aps, law=5, tag="_nro_log"), pyazr.FormatRefused, "NRO=1", "law")
check("refused: AP(E) with a log-log interpolation law", ok, text)

shutil.rmtree(TMP, ignore_errors=True)
print("PASS" if not failures else f"FAIL: {len(failures)} check(s): {failures}")
sys.exit(1 if failures else 0)
