"""TUNL nuclear data evaluations (A = 3-20) for the level list: find, download and point to the adopted levels.

Why (the evaluator 2026-12-14): "Make sure our R-matrix fits are also checking the TUNL evaluation when available, because it
is often more up to date and complete than ENSDF."  Example: the 17O evaluation in ENSDF (2021, the one LiveChart and the
NNDC API serve) converted lab resonance energies with mass-number ratios; TUNL's 2026 evaluation (submitted to NNDC,
"Preliminary Draft 09/30/2026", on the TUNL site) uses real masses and relativistic kinematics
(an archived campaign).

TUNL has no API and publishes no machine-readable files: each mass chain has a page
https://nucldata.tunl.duke.edu/nucldata/chain/<AA>.shtml (two digits) linking the evaluations of its nuclides -- new evaluations as
PDF (``PDF/A=17/17O_2026.pdf``, ``18Ne_07_31_2024.pdf``, ``20Al_2025_Evaluation_12_4_2025.pdf``), the ENSDF-format
evaluations as PDF (``ENSDF/17O.pdf``), the classic reviews as HTML (``HTML/A=17/17O_1993.shtml``) and whole-chain PDFs
(``tunl/A17_full_2026.pdf``).  This module lists them newest first, downloads the newest one for a nuclide and gives the
pages that hold its adopted-levels table (the ENSDF layout: E(level), J^pi, T1/2 or Gamma, XREF).  It does NOT read the
levels out of the PDF: the tables set fractions and superscripts as separate glyphs, and a reader tried on 17O_2026.pdf
(2026-12-14) recovered 98 of 131 adopted energies and 32 of 131 J^pi against the evaluator's ENSDF file.  The session
reads the pages and compares them with the ENSDF table of ``rmfit levels``.  Read them as IMAGES (``--png``): text
extraction also drops the rows whose Ex carries a footnote mark (13C "9499.71^c", 13N "10833^a" in the 2024 tables;
A=13 session, 2026-12-14), i.e. exactly the levels with a remark.  The classic HTML reviews (14N 1991, 16O 1993,
19F 1995, 20Ne 1998, 7Li 2002, 11B 2012, ...) hold no table themselves: their adopted levels are a separate PDF linked
as "<A>.<k> [ Table of Energy Levels ]" (``HTML/A=14/14_10_1991.pdf``), which is followed and downloaded too.

    python3 -m rmfit.tunl 17O                  # the documents for 17O, newest first
    python3 -m rmfit.tunl 17O --get            # also download the newest and list its adopted-levels pages
    python3 -m rmfit.tunl 14N --get --png      # ... and render those pages as PNG files to read

Downloads go to $RMFIT_TUNL_DIR or ~/.cache/rmfit/tunl/A=<A>/ (each file with a .json note of its URL,
date and fetch time; fetched again only when the site's Last-Modified changes).
"""
import json
import os
import re
import sys
import time
import urllib.request
from typing import List, Optional

BASE = "https://nucldata.tunl.duke.edu"
CHAIN = BASE + "/nucldata/chain/{A:02d}.shtml"     # two digits: 03.shtml ... 20.shtml
A_MIN, A_MAX = 3, 20
DEFAULT_DIR = "~/.cache/rmfit/tunl"
UA = "rmfit-tunl/1.0"
TIMEOUT = 60

_NUC = re.compile(r"^\s*(\d+)\s*([A-Za-z]{1,2})\s*$|^\s*([A-Za-z]{1,2})\s*-?\s*(\d+)\s*$")
_HREF = re.compile(r"""href\s*=\s*["']([^"']+)["']""", re.I)
_MDY = re.compile(r"_(\d{1,2})_(\d{1,2})_(\d{4})(?=[_.])")
_YEAR = re.compile(r"_(\d{4})(?=[_.])")


def nuclide(name: str):
    """("17O", 17) from "17O", "17o", "O17", "o-17"; None when not a nuclide name."""
    m = _NUC.match(name or "")
    if not m:
        return None
    a, el = (m.group(1), m.group(2)) if m.group(1) else (m.group(4), m.group(3))
    return f"{int(a)}{el[0].upper()}{el[1:].lower()}", int(a)


def _get(url: str, head: bool = False):
    req = urllib.request.Request(url, method="HEAD" if head else "GET", headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
        return r.headers, (b"" if head else r.read())


def _kind(path: str, base: str) -> str:
    if "_EL." in base or base.endswith("_EL.pdf"):
        return "energy-level diagram"
    if "/ENSDF/" in path:
        return "ENSDF-format evaluation (PDF)"
    if "/PDF/" in path:
        return "TUNL evaluation (PDF)"
    if path.endswith(".shtml") or path.endswith(".html"):
        return "TUNL review (HTML)"
    return "document (PDF)" if path.endswith(".pdf") else "document"


def _date_from_name(base: str) -> Optional[str]:
    m = _MDY.search(base)
    if m:
        return f"{int(m.group(3)):04d}-{int(m.group(1)):02d}-{int(m.group(2)):02d}"
    m = _YEAR.search(base)
    if m and 1950 <= int(m.group(1)) <= 2100:
        return m.group(1)
    return None


def parse_chain(html: str, nuc: str, A: int) -> List[dict]:
    """The documents of ``nuc`` (and the whole-chain documents of mass A) linked from a chain page's HTML.  Dates from
    the file names (YYYY or MM_DD_YYYY); None where the name has none (filled from Last-Modified by ``documents``)."""
    out, seen = [], set()
    for href in _HREF.findall(html):
        path = href if href.startswith("http") else BASE + (href if href.startswith("/") else "/nucldata/chain/" + href)
        base = path.rsplit("/", 1)[-1]
        stem = base.lower()
        own = any(stem.startswith(n.lower() + c) for n in (nuc, f"{A:02d}{nuc[len(str(A)):]}") for c in "_.")
        chain = (re.match(rf"^a=?{A}[_.]", stem) is not None                       # tunl/A17_full_2026.pdf, A13_upd_...
                 or (("/ourpubs/" in path or "/fas/" in path) and re.match(rf"^0?{A}_\d{{4}}\.pdf$", stem) is not None))
        if not (own or chain) or "/General_Tables/" in path or not re.search(r"\.(pdf|s?html)$", base, re.I) or path in seen:
            continue
        seen.add(path)
        out.append(dict(url=path, file=base, kind=("whole A chain (PDF)" if chain else _kind(path, base)),
                        date=_date_from_name(base), date_from="name" if _date_from_name(base) else None,
                        preliminary=bool(re.search(r"prelim|draft", base, re.I))))
    return out


def documents(name: str, lookup_dates: bool = True) -> dict:
    """{"nuclide", "A", "chain", "docs" (newest first), "note"} for a nuclide; docs empty (with a note) outside
    A = 3-20 or when the site cannot be reached."""
    nn = nuclide(name)
    if nn is None:
        return dict(nuclide=name, A=None, chain=None, docs=[], note=f"{name!r} is not read as a nuclide name")
    nuc, A = nn
    res = dict(nuclide=nuc, A=A, chain=CHAIN.format(A=A), docs=[], note="")
    if not A_MIN <= A <= A_MAX:
        res["note"] = f"A = {A} is outside TUNL's evaluations (A = {A_MIN}-{A_MAX}); ENSDF only."
        return res
    try:
        _, body = _get(res["chain"])
    except Exception as err:  # noqa: BLE001
        res["note"] = f"TUNL chain page not reachable ({type(err).__name__}: {err})."
        return res
    docs = parse_chain(body.decode("utf-8", "replace"), nuc, A)
    if lookup_dates:
        for d in docs:
            if d["date"] is None and d["url"].endswith(".pdf"):
                try:
                    h, _ = _get(d["url"], head=True)
                    lm = h.get("Last-Modified")
                    if lm:
                        d["date"] = time.strftime("%Y-%m-%d", time.strptime(lm, "%a, %d %b %Y %H:%M:%S %Z"))
                        d["date_from"] = "Last-Modified"
                except Exception:  # noqa: BLE001
                    pass
    res["docs"] = sorted(docs, key=lambda d: (d["date"] or "0000", d["url"].endswith(".pdf")), reverse=True)
    if not docs:
        res["note"] = f"no {nuc} document linked from the A = {A} chain page."
    return res


def newest(res: dict) -> Optional[dict]:
    """The newest evaluation of the nuclide itself (not a level diagram; a whole-chain PDF only if there is nothing
    else)."""
    own = [d for d in res.get("docs") or [] if d["kind"] not in ("energy-level diagram", "whole A chain (PDF)")]
    pool = own or [d for d in res.get("docs") or [] if d["kind"] == "whole A chain (PDF)"]
    return pool[0] if pool else None


def adopted_pages(pdf: str) -> List[int]:
    """1-based pages of a TUNL/ENSDF-layout PDF that hold the adopted-levels table (E(level), J^pi, T1/2, XREF headers;
    the XREF column appears only in the adopted table).  [] when PyMuPDF is missing or nothing matches."""
    try:
        import pymupdf
    except ImportError:
        try:
            import fitz as pymupdf  # older PyMuPDF
        except ImportError:
            return []
    pages = []
    with pymupdf.open(pdf) as d:
        for p in d:
            w = {x[4] for x in p.get_text("words")}
            if any(t.startswith("E(level)") for t in w) and {"Jπ", "T1/2", "XREF"} <= w:
                pages.append(p.number + 1)
    return pages


def page_ranges(pages: List[int]) -> str:
    out, i = [], 0
    while i < len(pages):
        j = i
        while j + 1 < len(pages) and pages[j + 1] == pages[j] + 1:
            j += 1
        out.append(f"{pages[i]}" if i == j else f"{pages[i]}-{pages[j]}")
        i = j + 1
    return ", ".join(out)


def level_tables(html: str) -> List[dict]:
    """The "[ Table of Energy Levels ]" PDFs an HTML review links (``... 14.10 [ Table of Energy Levels ] (in <a
    href="/nucldata/HTML/A=14/14_10_1991.pdf">PDF</a> ...``): [{"url", "file", "label"}], first occurrence each."""
    import html as _html
    out, seen = [], set()
    for m in re.finditer(r"""<a\s[^>]*href\s*=\s*["']([^"']+\.pdf)["']""", html, re.I):
        ctx = " ".join(_html.unescape(re.sub(r"<[^>]+>", " ", html[max(0, m.start() - 400):m.start()])).split())
        t = re.search(r"([\d.]+)\s*\[\s*Table of Energy Levels\s*\]\s*\(in\s*$", ctx, re.I)
        url = m.group(1) if m.group(1).startswith("http") else BASE + "/" + m.group(1).lstrip("/")
        if t and url not in seen:
            seen.add(url)
            out.append(dict(url=url, file=os.path.basename(url), label=t.group(1).rstrip(".")))
    return out


def table_candidates(html: str, year: str) -> List[dict]:
    """Every table PDF of the review's year that the page links (``HTML/A=11/11_18_2012.pdf``), in page order: where
    no link is titled "Table of Energy Levels" (the 2012 A = 11 reviews link Table 11.18 with a preview image only;
    2026-12-14), the level table is the one whose first page says "Energy levels of <nuclide>"."""
    out, seen = [], set()
    for m in re.finditer(r"""href\s*=\s*["']([^"']*/\d{1,2}_(\d{1,2})_(\d{4})\.pdf)["']""", html, re.I):
        url = m.group(1) if m.group(1).startswith("http") else BASE + "/" + m.group(1).lstrip("/")
        if m.group(3) == year and url not in seen:
            seen.add(url)
            out.append(dict(url=url, file=os.path.basename(url), label=f"{int(m.group(1).split('/')[-1].split('_')[0])}.{int(m.group(2))}"))
    return out


def _is_level_table(pdf_bytes: bytes, nuc: str) -> bool:
    """The first page's title is "Table <n> from (...): Energy levels of <nuclide>"."""
    try:
        import pymupdf
        with pymupdf.open(stream=pdf_bytes, filetype="pdf") as d:
            head = " ".join(d[0].get_text().split()[:40]) if d.page_count else ""
    except Exception:  # noqa: BLE001
        return False
    m = re.match(r"(\d+)([A-Za-z]+)$", nuc)
    return bool(m and re.search(rf"Energy\s*levels\s*of\s*{m.group(1)}\s*{m.group(2)}\b", head, re.I))


def _download(url: str, local: str, note: dict) -> None:
    """``url`` to ``local`` (with a .json note) unless the copy there has the same Last-Modified."""
    side = local + ".json"
    old = json.load(open(side)) if os.path.exists(side) and os.path.exists(local) else None
    h, _ = _get(url, head=True)
    lm = h.get("Last-Modified", "")
    if old is None or old.get("last_modified") != lm:
        _, body = _get(url)
        tmp = local + ".part"
        with open(tmp, "wb") as f:
            f.write(body)
        os.replace(tmp, local)
        json.dump(dict(note, url=url, last_modified=lm, fetched=time.strftime("%Y-%m-%d %H:%M")), open(side, "w"), indent=1)


def _npages(pdf: str) -> int:
    try:
        import pymupdf
        with pymupdf.open(pdf) as d:
            return d.page_count
    except Exception:  # noqa: BLE001
        return 0


def render_pages(pdf: str, pages: List[int], outdir: Optional[str] = None, dpi: int = 150) -> List[str]:
    """PNG files of the 1-based ``pages`` of ``pdf`` (in <pdf dir>/png/ by default; existing ones are kept), to read
    as images.  [] without PyMuPDF."""
    try:
        import pymupdf
    except ImportError:
        return []
    outdir = outdir or os.path.join(os.path.dirname(pdf), "png")
    os.makedirs(outdir, exist_ok=True)
    stem, out = os.path.splitext(os.path.basename(pdf))[0], []
    with pymupdf.open(pdf) as d:
        for n in pages:
            f = os.path.join(outdir, f"{stem}_p{n:03d}.png")
            if not os.path.exists(f) or os.path.getmtime(f) < os.path.getmtime(pdf):
                d[n - 1].get_pixmap(dpi=dpi).save(f)
            out.append(f)
    return out


def fetch(doc: dict, A: int, dest: Optional[str] = None, png: bool = False) -> dict:
    """Download ``doc`` to <dest>/A=<A>/ unless the copy there has the same Last-Modified; returns doc with "local",
    "adopted_pages" (PDF), "preliminary" (the first page says so), for an HTML review "level_tables" (its linked
    "Table of Energy Levels" PDFs, downloaded), and with ``png`` "png" (the table pages rendered)."""
    dest = os.path.join(os.path.expanduser(dest or os.environ.get("RMFIT_TUNL_DIR") or DEFAULT_DIR), f"A={A}")
    os.makedirs(dest, exist_ok=True)
    local = os.path.join(dest, doc["file"])
    _download(doc["url"], local, dict(kind=doc["kind"], date=doc["date"]))
    out = dict(doc, local=local)
    if re.search(r"\.s?html$", local):
        tabs, page = [], open(local, errors="replace").read()
        found = level_tables(page)
        if not found and doc.get("date"):
            for t in table_candidates(page, doc["date"][:4]):
                try:
                    if _is_level_table(_get(t["url"])[1], doc.get("nuclide") or os.path.basename(local).split("_")[0].lstrip("0")):
                        found = [t]
                        break
                except Exception:  # noqa: BLE001
                    continue
        for t in found:
            tl = os.path.join(dest, t["file"])
            _download(t["url"], tl, dict(kind=f"Table {t['label']} (Table of Energy Levels) of {doc['file']}", date=doc["date"]))
            tabs.append(dict(t, local=tl, pages=_npages(tl)))
        out["level_tables"] = tabs
        if png:
            out["png"] = [f for t in tabs for f in render_pages(t["local"], list(range(1, t["pages"] + 1)))]
    if local.endswith(".pdf"):
        out["adopted_pages"] = adopted_pages(local)
        try:
            import pymupdf
            with pymupdf.open(local) as d:
                out["preliminary"] = out.get("preliminary") or bool(re.search(r"Preliminary|Draft", d[0].get_text()))
        except Exception:  # noqa: BLE001
            pass
        if png and out["adopted_pages"]:
            out["png"] = render_pages(local, out["adopted_pages"])
    return out


def check(name: str, get: bool = True, dest: Optional[str] = None, png: bool = False) -> dict:
    """documents() plus, with ``get``, the newest evaluation downloaded ("newest": doc with local and adopted pages)."""
    res = documents(name)
    nw = newest(res)
    res["newest"] = None
    if nw is not None:
        if get:
            try:
                nw = fetch(dict(nw, nuclide=res["nuclide"]), res["A"], dest, png=png)
            except Exception as err:  # noqa: BLE001
                res["note"] = (res["note"] + " " if res["note"] else "") + f"download failed ({type(err).__name__}: {err})."
        res["newest"] = nw
    return res


def describe(res: dict) -> List[str]:
    """Markdown lines for one nuclide (used by LEVELS.md and the command line)."""
    L = []
    nw = res.get("newest")
    if nw:
        what = f"{nw['kind']}, {nw['date'] or 'undated'}" + (" (date from Last-Modified)" if nw.get("date_from") == "Last-Modified" else "")
        L.append(f"- **{res['nuclide']}**: newest TUNL document [{nw['file']}]({nw['url']}) ({what})"
                 + (" -- **preliminary / not reviewed: may change before it enters ENSDF**" if nw.get("preliminary") else ""))
        if nw.get("local"):
            ap, tabs = nw.get("adopted_pages") or [], nw.get("level_tables")
            if tabs:
                L.append(f"  - local copy `{nw['local']}`; adopted levels in "
                         + "; ".join(f"Table {t['label']} `{t['local']}` ({t['pages'] or '?'} pages)" for t in tabs))
            else:
                L.append(f"  - local copy `{nw['local']}`" + (f"; adopted levels on pages {page_ranges(ap)}" if ap else
                         "; adopted-levels pages not found (read the document)"))
            if nw.get("png"):
                L.append(f"  - those pages as images (read these; text extraction drops footnoted rows): "
                         f"`{os.path.dirname(nw['png'][0])}/` ({len(nw['png'])} PNG)")
    others = [d for d in res.get("docs") or [] if not nw or d["url"] != nw["url"]]
    if others:
        L.append(f"  - also on the A = {res['A']} page: " + "; ".join(f"{d['file']} ({d['date'] or '?'})" for d in others[:8])
                 + (" ..." if len(others) > 8 else ""))
    if res.get("note"):
        L.append(f"- {res['nuclide']}: {res['note']}")
    return L


def main(argv=None):
    import argparse
    p = argparse.ArgumentParser(prog="python3 -m rmfit.tunl", description=__doc__.split("\n\n")[0])
    p.add_argument("nuclide", nargs="+", help="e.g. 17O 17F")
    p.add_argument("--get", action="store_true", help="download the newest evaluation and list its adopted-levels pages")
    p.add_argument("--png", action="store_true", help="with --get: render the adopted-levels pages as PNG (<dest>/A=<A>/png/)")
    p.add_argument("--dest", default=None, help=f"download directory (default $RMFIT_TUNL_DIR or {DEFAULT_DIR})")
    a = p.parse_args(argv)
    for n in a.nuclide:
        res = check(n, get=a.get, dest=a.dest, png=a.png)
        print("\n".join(describe(res)) or f"{n}: nothing found")
        if res.get("chain"):
            print(f"  - chain page: {res['chain']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
