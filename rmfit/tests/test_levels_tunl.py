"""rmfit.tunl and the TUNL part of rmfit.levels (2026-12-14): the TUNL evaluations of the compound nucleus and its
mirror are listed in LEVELS.md, their comparison with the ENSDF table is open until recorded (--tunl-checked), a newer
TUNL document re-opens it, and the polish gate names it.  Engine-free and offline (a chain page in the layout of
nucldata.tunl.duke.edu/nucldata/chain/17.shtml and 07.shtml, a hand-written levels.json, a two-page PDF made here when
PyMuPDF is installed); seconds."""
import json
import os
import sys
import tempfile

sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from rmfit import levels as lv  # noqa: E402
from rmfit import tunl as tu  # noqa: E402

fails = []


def check(cond, msg, info=""):
    print(("  ok    " if cond else "  FAIL  ") + msg + ("" if cond or not info else f"  -- {info}"))
    if not cond:
        fails.append(msg)


CHAIN17 = """<a HREF="/nucldata/chain/16.shtml">16</a>
<a href="/nucldata/PDF/A=17/17O_2026.pdf">17O</a> <a href="/nucldata/PDF/A=17/17F_2026.pdf">17F</a>
<a HREF="/nucldata/tunl/A17_full_2026.pdf">full</a> <a href="/nucldata/ENSDF/17O.pdf">ENSDF</a>
<a href="/nucldata/HTML/A=17/17O_EL.pdf">EL</a> <a href="/nucldata/HTML/A=17/17O_1993.shtml">1993</a>
<a href="/nucldata/HTML/A=17/17Ne_1993.shtml">17Ne</a> <a href="/nucldata/fas/17_1986.pdf">fas</a>
<a href="/nucldata/General_Tables/17o.shtml">GT</a>"""
CHAIN07 = """<a href="/nucldata/HTML/A=7/07Li_2002.shtml">7Li 2002</a> <a href="/nucldata/HTML/A=7/07Li_1988.shtml">1988</a>
<a href="/nucldata/ourpubs/07_2002.pdf">pub</a> <a href="/nucldata/HTML/A=7/07Be_2002.shtml">7Be</a>
<a href="/nucldata/ENSDF/18Ne_07_31_2024.pdf">other chain</a>"""


def main():
    check(tu.nuclide("17O") == ("17O", 17) and tu.nuclide("o17") == ("17O", 17) and tu.nuclide("7li") == ("7Li", 7)
          and tu.nuclide("nonsense") is None, "nuclide names: 17O, o17, 7li; not a name")

    d17 = tu.parse_chain(CHAIN17, "17O", 17)
    files = {d["file"]: d for d in d17}
    check(set(files) == {"17O_2026.pdf", "A17_full_2026.pdf", "17O.pdf", "17O_EL.pdf", "17O_1993.shtml", "17_1986.pdf"},
          "17O: its own documents and the whole-chain ones; not 17F, 17Ne, other chains or the reference lists", sorted(files))
    check(files["17O_2026.pdf"]["kind"] == "TUNL evaluation (PDF)" and files["17O_2026.pdf"]["date"] == "2026"
          and files["17O.pdf"]["kind"].startswith("ENSDF-format") and files["17O.pdf"]["date"] is None
          and files["17O_EL.pdf"]["kind"] == "energy-level diagram" and files["A17_full_2026.pdf"]["kind"] == "whole A chain (PDF)"
          and files["17O_1993.shtml"]["kind"] == "TUNL review (HTML)", "kinds and dates from the file names")
    files["17O.pdf"]["date"] = "2022-04-25"                                   # as documents() fills it from Last-Modified
    res = dict(nuclide="17O", A=17, chain=tu.CHAIN.format(A=17), note="",
               docs=sorted(d17, key=lambda d: (d["date"] or "0000", d["url"].endswith(".pdf")), reverse=True))
    check(tu.newest(res)["file"] == "17O_2026.pdf", "newest: the 2026 evaluation, not the whole chain or the level diagram")
    check(tu.CHAIN.format(A=7).endswith("/chain/07.shtml"), "chain pages are two-digit (07.shtml)")

    d7 = tu.parse_chain(CHAIN07, "7Li", 7)
    f7 = {d["file"]: d for d in d7}
    check(set(f7) == {"07Li_2002.shtml", "07Li_1988.shtml", "07_2002.pdf"}, "7Li: zero-padded names (07Li_2002), the published "
          "chain review; not 7Be or an 18Ne file whose date looks like 07_31", sorted(f7))
    check(f7["07_2002.pdf"]["kind"] == "whole A chain (PDF)" and f7["07Li_2002.shtml"]["date"] == "2002", "7Li kinds and dates")
    r7 = dict(nuclide="7Li", A=7, docs=sorted(d7, key=lambda d: (d["date"] or "0000", d["url"].endswith(".pdf")), reverse=True))
    check(tu.newest(r7)["file"] == "07Li_2002.shtml", "7Li newest: the 2002 review of 7Li itself, not the chain PDF")
    check(tu.page_ranges([3, 4, 5, 9, 11, 12]) == "3-5, 9, 11-12", "page ranges")
    REVIEW = """<p><input type="button" value="Table Prev." alt="Table Preview"> 14.10 [ Table of Energy Levels ] (in
<a href="/nucldata/HTML/A=14/14_10_1991.pdf">PDF</a> or <a href="/nucldata/HTML/A=14/14_10_1991.ps">PS</a>)
<p><input type="button"> 14.11 [ Radiative decays in <sup>14</sup>N ] (in <a href="/nucldata/HTML/A=14/14_11_1991.pdf">PDF</a>)
<p> 14.11 (in <a href="/nucldata/HTML/A=14/14_11_1991.pdf">PDF</a>) <p> 14.10 [ Table of Energy Levels ] (in
<a href="/nucldata/HTML/A=14/14_10_1991.pdf">PDF</a>)"""
    lt = tu.level_tables(REVIEW)
    check([(t["file"], t["label"]) for t in lt] == [("14_10_1991.pdf", "14.10")]
          and lt[0]["url"] == tu.BASE + "/nucldata/HTML/A=14/14_10_1991.pdf",
          "an HTML review: its Table of Energy Levels PDF (once), not the other tables", lt)
    UNTITLED = """<a href='/nucldata/HTML/A=11/11_01_2012.pdf'><img alt="Table 1 preview"></a> <a href='/nucldata/HTML/A=11/11_18_2012.pdf'>
<img alt="Table 11.18 preview"></a> 11.18 (in PDF) <a href="/nucldata/HTML/A=11/11_07_1985.pdf">PDF</a> <a href='/nucldata/HTML/A=11/11_19_2012.pdf'>x</a>"""
    tc = tu.table_candidates(UNTITLED, "2012")
    check(tu.level_tables(UNTITLED) == [] and [t["file"] for t in tc] == ["11_01_2012.pdf", "11_18_2012.pdf", "11_19_2012.pdf"]
          and tc[1]["label"] == "11.18", "no titled link (A = 11, 2012): the review year's table PDFs are the candidates", tc)
    out = tu.documents("24Mg")
    check(out["docs"] == [] and "outside" in out["note"], "A = 24: outside TUNL's range, no lookup", out["note"])

    try:
        import pymupdf
    except ImportError:
        pymupdf = None
    if pymupdf is not None:
        with tempfile.TemporaryDirectory() as tmp:
            pdf = os.path.join(tmp, "x.pdf")
            doc = pymupdf.open()
            buf = pymupdf.Font("cjk").buffer                                   # a built-in font with the Greek letters

            def page(*lines):
                pg = doc.new_page()
                pg.insert_font(fontname="uni", fontbuffer=buf)
                for i, t in enumerate(lines):
                    pg.insert_text((72, 120 + 20 * i), t, fontname="uni", fontsize=9)
            page("Adopted Levels, Gammas  Q(beta-)=...")
            page("E(level)  Jπ  T1/2 or Γ  XREF  Comments", "0  5/2+  stable  ABC")
            page("E(level)  Jπ  T1/2  Comments")                                 # another dataset: no XREF column
            doc.save(pdf)
            check(tu.adopted_pages(pdf) == [2], "adopted-levels pages: the table with an XREF column only", tu.adopted_pages(pdf))
            t1 = pymupdf.open(); page_t = t1.new_page(); page_t.insert_text((72, 72), "Table 11.18 from (2012KE01): Energy levels of 11B")
            t2 = pymupdf.open(); page_t = t2.new_page(); page_t.insert_text((72, 72), "Table 11.19 from (2012KE01): Radiative decays in 11B")
            check(tu._is_level_table(t1.tobytes(), "11B") and not tu._is_level_table(t2.tobytes(), "11B")
                  and not tu._is_level_table(t1.tobytes(), "11C"), "the level table is told by its title (11B, not 11C)")
            png = tu.render_pages(pdf, [2])
            check(len(png) == 1 and png[0].endswith("x_p002.png") and os.path.getsize(png[0]) > 1000
                  and os.path.dirname(png[0]) == os.path.join(tmp, "png"), "a page rendered as PNG next to the PDF", png)
    else:
        print("  skip  adopted_pages (PyMuPDF not installed)")

    # LEVELS.md, the recorded comparison and the gate
    newest = dict(files["17O_2026.pdf"], local="/x/A=17/17O_2026.pdf", adopted_pages=[3, 4, 5], preliminary=True)
    info = {"17O": dict(res, newest=newest), "17F": dict(nuclide="17F", A=17, chain=None, docs=[], newest=None, note="no 17F document")}
    with tempfile.TemporaryDirectory() as tmp:
        tl = lv.tunl_entries(["17O", "17F"], None, info)
        check([t["nuclide"] for t in lv.tunl_open(tl)] == ["17O"], "open: 17O (a document, not compared); 17F has none")
        rd = dict(cn="17O", ex=[4.1, 8.0], ex_given=True, model=os.path.join(tmp, "m.azr"), source="test", rows=[], extra=[],
                  mirror=dict(cn=None, shift=0.0, npairs=0, window_kev=lv.MIRROR_KEV, note=""), mirror_rows=[], tunl=tl)
        json.dump(rd, open(os.path.join(tmp, "levels.json"), "w"))
        lv.write_table(os.path.join(tmp, "LEVELS.md"), "17O", (4.1, 8.0), [], [], "m.azr", tunl=tl)
        md = open(os.path.join(tmp, "LEVELS.md")).read()
        check("## TUNL evaluations" in md and "17O_2026.pdf" in md and "pages 3-5" in md and "preliminary" in md
              and "comparison: **OPEN**" in md and "TUNL comparison **open** (17O)" in md, "LEVELS.md: the TUNL section, open")
        g = lv.gate_reason(tmp)
        check(g is not None and "TUNL" in g and "17O" in g, "the gate names the open TUNL comparison", g)
        hit = lv.set_tunl_checked(tmp, "Ex above S_n differ by mass-number conversion; levels from Cierjacks E_n", "test")
        check(len(hit) == 1 and lv.gate_reason(tmp) is None, "--tunl-checked closes it and the gate opens")
        md = open(os.path.join(tmp, "LEVELS.md")).read()
        check("comparison: checked" in md and "Cierjacks" in md and "**open**" not in md, "LEVELS.md shows the recorded check")
        old = json.load(open(os.path.join(tmp, "levels.json")))
        again = lv.tunl_entries(["17O", "17F"], old, info)
        check(not lv.tunl_open(again) and again[0]["checked"]["who"] == "test", "the check is carried over on a re-run")
        info2 = dict(info, **{"17O": dict(info["17O"], newest=dict(newest, url=newest["url"].replace("2026", "2027"),
                                                                     file="17O_2027.pdf"))})
        check([t["nuclide"] for t in lv.tunl_open(lv.tunl_entries(["17O"], old, info2))] == ["17O"],
              "a newer TUNL document re-opens the comparison")
        try:
            lv.set_tunl_checked(tmp, "", "test")
            check(False, "an empty note is refused")
        except SystemExit:
            check(True, "an empty note is refused")
    print(f"{'FAIL' if fails else 'PASS'}: {len(fails)} failure(s)" + (f": {fails}" if fails else ""))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
