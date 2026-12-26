#!/usr/bin/env python3
"""pyazr.endf.to_project_element (docs/upgrade/endf.md, "Several isotopes in one project"): several evaluations, each
its own ENDF-6 file, as ONE format-3 project with a compound nucleus per file.

The reference of every comparison is the same evaluation converted alone with pyazr.endf.to_project (the tested
one-nucleus path: endf_reich_moore_test.py, endf_breit_wigner_test.py, endf_model_test.py against FUDGE and the
engine).  Every cross section of every nuclide is computed in the merged project and in its own project at 20
energies and must agree within 1e-9 (relative).

(a) An element: 29Si and 30Si (ENDF/B-VIII.1 MF=2 sections, LRF=7 KRM=3; tests/pyazr/data/endf/README.md) given as two
    file paths.  Total, elastic and capture of each isotope, merged against alone; pair keys 1-2 and 3-4, level IDs
    of the second isotope after the first's, one use_rmc=1 in <config>, the notes of each isotope returned.
(b) Other nuclides given as records read with convention="fudge", in two projects: 30Si, 73As (LRF=3) and 86Kr
    (LRF=3, NAPS=0: channel_radius records with a phase radius); 29Si and 88Sr (seven external_r records).  Every
    cross section merged against alone (1e-9), and against FUDGE 6.13.0's reconstruction (1e-4, the limit of
    endf_reich_moore_test.py), so the merged project is checked against a code that is not AZURE2 as well.
(c) What the merge is for: a sample target on the project of (a) with the two isotopes and their abundances, and the
    transmission of "29Si(n,n)29Si + 30Si(n,n)30Si" through it, against exp(-n (w1 sigma1 + w2 sigma2)) with the
    totals of the two one-isotope projects (1e-9).  With the abundances exchanged it is not that (> 1e-3).
(d) Two multilevel Breit-Wigner files (20Ne; 232U with a fission pair; use_mlbw=1) in one project: merged against
    alone, 1e-9.
(e) Two LRF=7 KRM=4 records in the Brune basis (no option in <config>): 3He + 4He (the committed extract) and
    p + 12C (the record pyazr.endf.from_session makes of tests/upgrade/T1): merged against alone, 1e-9.
(f) Refusals (pyazr.FormatRefused with what/allowed/fix, both files named, nothing written): Reich-Moore with
    Breit-Wigner; Reich-Moore with the Brune basis; multilevel with single-level Breit-Wigner; SHF=0 with SHF=1; a
    nuclide twice; a file that exists.  A separation-energy list of the wrong length and no evaluation: ValueError.
Exits 77 (skipped) without the compiled engine module.  Run from anywhere:  python3 tests/pyazr/endf_element_test.py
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
except ImportError as e:
    print(f"skip: {e}")
    sys.exit(77)
from endf_testfiles import Writer, material

warnings.simplefilter("ignore")
DATA = os.path.join(HERE, "data", "endf")
TMP = tempfile.mkdtemp(prefix="endf_element_")
for d in ("output", "checks"):
    os.makedirs(os.path.join(TMP, d))
failures = []
TOL = 1e-9
TOL_FUDGE = 1e-4
N_ENERGIES = 20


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
    """A material file around the committed MF=2 section (MF=1 made by endf_testfiles.material)."""
    w = Writer("classic")
    w.rows = list(rows if rows is not None else mf2_rows(stem))
    head = open(os.path.join(DATA, stem + "_mf2.endf")).readline()
    za, awr, mat = E.read_float(head[0:11]), E.read_float(head[11:22]), int(head[66:70])
    return material(os.path.join(TMP, f"{stem}{tag}.endf"), {(2, 151): w}, mat=mat, za=za, awr=awr, awi=1.0,
                    nsub=10, lrp=1)


def fudge(stem):
    """(energies in eV, {quantity: b}) of the thinned FUDGE reference."""
    ref = np.loadtxt(os.path.join(DATA, stem + "_fudge.csv"), delimiter=",", skiprows=1)
    names = open(os.path.join(DATA, stem + "_fudge.csv")).readline().strip().split(",")[1:]
    return ref[:, 0], {n[:-2]: ref[:, k + 1] for k, n in enumerate(names)}


def specs(project, conv, charged=False):
    """[(label, reaction, quantity)] of every cross section of one conversion: its pairs by the keys they have in
    ``project`` (the first row is the incident pair).  A neutral elastic pair gives the total and the elastic cross
    section, a charged one the nuclear elastic cross section."""
    ent = conv.pairs[0]["key"]
    out = []
    for p in conv.pairs:
        reaction = project.reaction(ent, p["key"])
        if p["key"] != ent:
            out.append((f"MT={p['mt']}", reaction, "sigma"))
        elif charged:
            out.append(("elastic (nuclear)", reaction, "sigma_nuclear"))
        else:
            out += [("total", reaction, "sigma_total"), ("elastic", reaction, "sigma")]
    return out


def evaluate(project, rows, **fields):
    """{name: model values} of the extrapolations ``rows`` [(name, reaction, quantity, energies in MeV, unit)]."""
    for name, reaction, quantity, energies, unit in rows:
        project.add("extrapolation", name, reaction=reaction, quantity=quantity, unit=unit,
                    energies="list " + " ".join(f"{x:.12g}" for x in energies) + " MeV lab", **fields)
    project.save()
    ev = pyazr.Session(project.path, extrapolations=True).evaluate()
    return {row[0]: np.asarray(ev.dataset(row[0]).model) for row in rows}


def worst(a, b):
    """The largest |a/b - 1| (where b = 0, a must be 0 too: then 0, else infinity)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    zero = b == 0.0
    if np.any(a[zero] != 0.0) or not np.all(np.isfinite(a)) or not np.all(np.isfinite(b)):
        return float("inf")
    return float(np.max(np.abs(a[~zero] / b[~zero] - 1.0))) if np.any(~zero) else 0.0


def merged_against_alone(tag, records, names, energies, charged=(), **kwargs):
    """Converts ``records`` into one project and each alone; returns (project, conversions, {(name, label): (merged,
    alone)}), every cross section of every nuclide at its ``energies`` (MeV, lab)."""
    kw = dict(kwargs)
    seps = kw.pop("separation_energy", ["ame2020"] * len(records))
    path = os.path.join(TMP, f"{tag}_merged.azr")
    project, convs = E.to_project_element(records, path, separation_energy=seps, **kw)
    rows, keys = [], []
    for name, conv, en in zip(names, convs, energies):
        for k, (label, reaction, quantity) in enumerate(specs(project, conv, name in charged)):
            rows.append((f"x_{name}_{k}", reaction, quantity, en, "b"))
            keys.append((name, label))
    merged = evaluate(project, rows)
    out = {}
    for name, rec, sep, en in zip(names, records, seps, energies):
        rec = rec if isinstance(rec, E.LRF7) else E.read(rec).resonances()
        single, conv = E.to_project(rec, os.path.join(TMP, f"{tag}_{name}.azr"), separation_energy=sep)
        mine = [(f"x_{name}_{k}", r, q, en, "b") for k, (_, r, q) in enumerate(specs(single, conv, name in charged))]
        alone = evaluate(single, mine)
        for row, key in zip(rows, keys):
            if key[0] == name:
                out[key] = (merged[row[0]], alone[row[0]])
    return project, convs, out


def report(pairs, names):
    """Checks merged against alone for each nuclide; returns the largest difference."""
    top = 0.0
    for name in names:
        diffs = {label: worst(m, a) for (n, label), (m, a) in pairs.items() if n == name}
        sizes = {label: float(np.max(np.abs(a))) for (n, label), (m, a) in pairs.items() if n == name}
        text = ", ".join(f"{label} {d:.1e}" for label, d in diffs.items())
        check(f"{name}: merged against alone at {N_ENERGIES} energies, max rel. diff {text} (<= {TOL:g}); every "
              "cross section is nonzero somewhere", max(diffs.values()) <= TOL and min(sizes.values()) > 0.0,
              (diffs, sizes))
        top = max(top, max(diffs.values()))
    return top


def thin(energies_eV):
    """N_ENERGIES of the reference energies (eV), evenly spaced in the index, in MeV."""
    idx = np.unique(np.round(np.linspace(0, len(energies_eV) - 1, N_ENERGIES)).astype(int))
    return np.asarray(energies_eV)[idx] * 1e-6, idx


# ------------------------------------------------------------------------------------------- (a) an element
print("(a) 29Si + 30Si from two files in one project, against each isotope alone")
SI = {"29Si": "n-014_Si_029", "30Si": "n-014_Si_030"}
si_files = [wrap(stem) for stem in SI.values()]
si_energies = [thin(fudge(stem)[0])[0] for stem in SI.values()]
si_project, si_convs, si_pairs = merged_against_alone("si", si_files, list(SI), si_energies)
report(si_pairs, list(SI))
keys = [[p["key"] for p in c.pairs] for c in si_convs]
labels = {p.key: p.label for p in si_project.pairs()}
check(f"pair keys run on: {keys} = n+29Si, g+30Si, n+30Si, g+31Si",
      keys == [[1, 2], [3, 4]] and [labels[k] for k in (1, 2, 3, 4)] == ["n+29Si", "g+30Si", "n+30Si", "g+31Si"],
      (keys, labels))
levels = si_project.levels()
by_nucleus = {n: [lv for lv in levels if tuple(lv.nucleus) == n] for n in ((14, 30), (14, 31))}
ids = {n: sorted(i for lv in lvs for i in lv.ids) for n, lvs in by_nucleus.items()}
check(f"levels: {len(by_nucleus[(14, 30)])} of 30Si and {len(by_nucleus[(14, 31)])} of 31Si = the conversions' "
      f"{[len(c.levels) for c in si_convs]}; no level ID in both nuclei",
      [len(by_nucleus[(14, 30)]), len(by_nucleus[(14, 31)])] == [len(c.levels) for c in si_convs]
      and len(levels) == sum(len(c.levels) for c in si_convs) and not set(ids[(14, 30)]) & set(ids[(14, 31)]),
      (len(levels), ids))
si_text = open(si_project.path).read()
check("<config> holds use_rmc=1, use_brune=0, use_shift=0, transform=0 once each",
      all(si_text.count(k) == 1 for k in ("use_rmc=1", "use_brune=0", "use_shift=0", "transform=0")))
check("one Conversion per file, in order, each with its own notes (29Si: two spin groups without levels)",
      len(si_convs) == 2 and all(isinstance(c, E.Conversion) and c.notes for c in si_convs)
      and sum(1 for x in si_convs[0].skipped if "no level" in x) == 2
      and not any("no level" in x for x in si_convs[1].skipped) and all(c.path == si_project.path for c in si_convs),
      [c.skipped for c in si_convs])
check("the merged project validates without an error",
      not [d for d in si_project.validate() if d.get("severity") == "error"], si_project.validate())

# --------------------------------------------------------------------------- (b) other nuclides, and FUDGE
print("(b) LRF=7 and LRF=3 records in one project (channel radii; external R), against alone and FUDGE")
MT_NAME = {"MT=102": "capture", "MT=18": "fission"}


def sample(tag, stems):
    """Merges the records (FUDGE's reading) of ``stems`` {nuclide: file stem}; checks every cross section against
    the nuclide alone and against FUDGE; returns (project, conversions)."""
    records = [E.read(wrap(stem, tag="_b")).resonances(convention="fudge") for stem in stems.values()]
    thinned = [thin(fudge(stem)[0]) for stem in stems.values()]
    project, convs, pairs = merged_against_alone(tag, records, list(stems), [t[0] for t in thinned])
    report(pairs, list(stems))
    for (name, stem), (_, idx) in zip(stems.items(), thinned):
        ref = fudge(stem)[1]
        diffs = {MT_NAME.get(label, label): worst(m, ref[MT_NAME.get(label, label)][idx])
                 for (n, label), (m, a) in pairs.items() if n == name}
        check(f"{name}: merged against FUDGE, max rel. diff " + ", ".join(f"{q} {d:.1e}" for q, d in diffs.items())
              + f" (<= {TOL_FUDGE:g})", max(diffs.values()) <= TOL_FUDGE and set(diffs) == set(ref), diffs)
    keys = [p["key"] for c in convs for p in c.pairs]
    check(f"pair keys 1 ... {len(keys)}, each once", keys == list(range(1, len(keys) + 1)), keys)
    return project, convs


def record_names(project):
    kinds = {}
    for r in project.records().values():
        kinds.setdefault(r.record_kind, []).append(r.record_name)
    return kinds


kr_project, kr_convs = sample("kr", {"30Si": "n-014_Si_030", "73As": "n-033_As_073", "86Kr": "n-036_Kr_086"})
kinds = record_names(kr_project)
kr_key = kr_convs[2].pairs[0]["key"]
check(f"channel_radius records named with 86Kr's pair key {kr_key} and listed in its notes",
      kr_key == 5 and any(n.startswith(f"radius_p{kr_key}_") for n in kinds.get("channel_radius", []))
      and any("records of this evaluation" in n and f"radius_p{kr_key}_" in n for n in kr_convs[2].notes), kinds)
sr_project, sr_convs = sample("sr", {"29Si": "n-014_Si_029", "88Sr": "n-038_Sr_088"})
kinds = record_names(sr_project)
check(f"{len(kinds.get('external_r', []))} external_r records (88Sr's seven backgrounds), on pair key 3 "
      "(n+88Sr), listed in 88Sr's notes",
      len(set(kinds.get("external_r", []))) == 7 and all(sr_project[n]["pair"] == "n+88Sr" for n in kinds["external_r"])
      and any("records of this evaluation" in n and "rext_7" in n for n in sr_convs[1].notes)
      and not any("records of this evaluation" in n for n in sr_convs[0].notes), kinds)

# -------------------------------------------------------------------------- (c) a sample of the two isotopes
print("(c) the transmission of a sample of both isotopes, on the project of (a)")
N_ATOMS, W = 0.08, {"29Si": 0.4, "30Si": 0.6}   # atoms/b; made-up abundances (not natural silicon's)
e_c = si_energies[0]
sig = {n: evaluate(pyazr.Project.open(os.path.join(TMP, f"si_{n}.azr")),
                   [("t_tot", f"{n}(n,n){n}", "sigma_total", e_c, "b")])["t_tot"] for n in SI}
REACTION = "29Si(n,n)29Si + 30Si(n,n)30Si"


def transmission(name, weights):
    si_project.add("target", name, kind="sample", active="29Si", areal_density=f"{N_ATOMS} atoms/b fixed",
                   isotope=[f"{n} {w} fixed" for n, w in weights.items()], isotope_sum="none")
    return evaluate(si_project, [("tr_" + name, REACTION, "transmission", e_c, "1")], target=name)["tr_" + name]


t_mix = transmission("S", W)
expected = np.exp(-N_ATOMS * sum(W[n] * sig[n] for n in SI))
d_c = worst(t_mix, expected)
check(f"T of {REACTION}, {N_ATOMS} atoms/b, abundances {W}: against exp(-n sum w sigma) of the one-isotope "
      f"projects, max rel. diff {d_c:.1e} (<= {TOL:g}); T from {expected.min():.3f} to {expected.max():.3f}",
      d_c <= TOL and expected.max() - expected.min() > 0.05, (t_mix, expected))
t_swap = transmission("S2", {"29Si": W["30Si"], "30Si": W["29Si"]})
check(f"with the abundances exchanged it is not that: {worst(t_swap, expected):.1e} > 1e-3",
      worst(t_swap, expected) > 1e-3)

# ------------------------------------------------------------------------------------- (d) Breit-Wigner files
print("(d) two multilevel Breit-Wigner files in one project")
BW = {"20Ne": "n-010_Ne_020", "232U": "n-092_U_232"}
bw_files = [wrap(stem) for stem in BW.values()]
bw_project, bw_convs, bw_pairs = merged_against_alone("bw", bw_files, list(BW),
                                                       [thin(fudge(stem)[0])[0] for stem in BW.values()])
report(bw_pairs, list(BW))
check("<config> holds use_mlbw=1 once, no use_rmc; 232U's fission pair (kind 30) has key 4",
      open(bw_project.path).read().count("use_mlbw=1") == 1 and "use_rmc" not in open(bw_project.path).read()
      and [p.key for p in bw_project.pairs() if p.kind == 30] == [4]
      and 4 in [p["key"] for p in bw_convs[1].pairs], [(p.key, p.kind) for p in bw_project.pairs()])

# ----------------------------------------------------------------------------------------- (e) the Brune basis
print("(e) two LRF=7 KRM=4 records (Brune basis): 3He + 4He and p + 12C")
he_material = E.read(os.path.join(DATA, "h-002_He_004_extract.endf"))
he = he_material.resonances()
t1_dir = os.path.join(TMP, "T1")
shutil.copytree(os.path.join(ROOT, "tests", "upgrade", "T1"), t1_dir,
                ignore=shutil.ignore_patterns("output*", "checks*"))
for d in ("output", "checks"):
    os.makedirs(os.path.join(t1_dir, d), exist_ok=True)
cwd = os.getcwd()
os.chdir(t1_dir)
try:
    s_t1 = pyazr.Session("T1.azr")
    c12, _ = E.from_session(s_t1)
    ent_t1 = next(p.to_dict() for p in s_t1.pairs if p.is_entrance)
finally:
    os.chdir(cwd)
BRUNE = ["4He", "12C"]
brune_energies = [np.linspace(max(he.el, 0.05 * he.eh), 0.95 * he.eh, N_ENERGIES) * 1e-6,
                  np.linspace(0.3, 1.7, N_ENERGIES)]
brune_project, brune_convs, brune_pairs = merged_against_alone(
    "brune", [he, c12], BRUNE, brune_energies, charged=BRUNE,
    separation_energy=["ame2020", ent_t1["sep_energy"] + ent_t1["excitation"]])
report(brune_pairs, BRUNE)
brune_text = open(brune_project.path).read()
check(f"no basis option in <config> (the engine's default, Brune); compound nuclei "
      f"{sorted({tuple(lv.nucleus) for lv in brune_project.levels()})} = 7Be and 13N",
      not any(k in brune_text for k in ("use_rmc", "use_brune", "use_mlbw", "use_slbw"))
      and {tuple(lv.nucleus) for lv in brune_project.levels()} == {(4, 7), (7, 13)}, brune_text[:400])

# ------------------------------------------------------------------------------------------------ (f) refusals
print("(f) refusals")
si29, si30 = (E.read(f).resonances() for f in si_files)
ne20, u232 = (E.read(f).resonances() for f in bw_files)
out = os.path.join(TMP, "refused.azr")


def refused(name, records, *parts, **kw):
    ok, text = raises(lambda: E.to_project_element(records, out, **kw), pyazr.FormatRefused, *parts)
    check(name + "; nothing written", ok and not os.path.exists(out), text)


refused("Reich-Moore (30Si) with multilevel Breit-Wigner (20Ne): refused, both files and both option sets named",
        [si_files[1], bw_files[0]], "n-014_Si_030.endf", "n-010_Ne_020.endf", "use_rmc=1", "use_mlbw=1",
        "record 2", "record 1")
refused("Reich-Moore (29Si) with an LRF=7 KRM=4 record (3He + 4He, Brune basis): refused",
        [si29, he], "use_rmc=1", "the defaults (Brune basis)", "h-002_He_004_extract.endf")
refused("multilevel (232U) with single-level (20Ne read as LRF=1) Breit-Wigner: refused",
        [u232, dataclasses.replace(ne20, lrf=1)], "use_mlbw=1", "use_slbw=1")
# 30Si with SHF=1 on its neutron pair (the edit of endf_reich_moore_test.py (e)): use_shift=1
si = mf2_rows("n-014_Si_030")
vals = "".join(si[5:9])
fields = [vals[11 * i:11 * i + 11] for i in range(len(vals) // 11)]
fields[12 + 8] = "1".rjust(11)          # pair 2: SHF, the 9th of MA MB ZA ZB IA IB Q PNT SHF MT PA PB (p. 71)
flat = "".join(fields)
si30_shf = E.read(wrap("n-014_Si_030", si[:5] + [flat[66 * i:66 * i + 66] for i in range(4)] + si[9:],
                       "_shf")).resonances()
refused("SHF=0 (29Si) with SHF=1 (30Si edited): refused, use_shift=0 and use_shift=1 named",
        [si29, si30_shf], "use_shift=0", "use_shift=1", "n-014_Si_030_shf.endf")
refused("30Si twice: refused, the target nuclide (Z = 14, A = 30) named",
        [si_files[1], si_files[0], si_files[1]], "same target nuclide", "Z = 14, A = 30", "record 3", "record 1")
ok, text = raises(lambda: E.to_project_element(si_files, si_project.path), pyazr.FormatRefused, "exists")
check("an existing file is refused without overwrite", ok, text)
proj_over, _ = E.to_project_element(si_files, os.path.join(TMP, "si_29Si.azr"), overwrite=True)
check("... and replaced with overwrite=True (both nuclei in it)",
      {tuple(lv.nucleus) for lv in pyazr.Project.open(proj_over.path).levels()} == {(14, 30), (14, 31)})
for name, call in (("a separation-energy list of the wrong length", lambda: E.to_project_element(
        si_files, out, separation_energy=[10.6])), ("no evaluation", lambda: E.to_project_element([], out))):
    try:
        call()
        check(f"{name}: ValueError", False, "nothing raised")
    except ValueError as e:
        check(f"{name}: ValueError", not isinstance(e, pyazr.FormatRefused) and not os.path.exists(out), e)

shutil.rmtree(TMP, ignore_errors=True)
print("FAILED: " + "; ".join(failures) if failures else "all checks passed")
sys.exit(1 if failures else 0)
