"""The NNDC ENSDF API's adopted-level records in LiveChart's spellings (``nds.fetch_levels`` with source "nndc" or the
"auto" fallback; https://www.nndc.bnl.gov/ensdf-api/).  No network here: :func:`level_fields` turns one ``/levels``
record into the fields of ``nds.Level``; ``nds`` pages through the API and builds the records."""

#: the ENSDF API's width units, to keV
WIDTH_TO_KEV = {"EV": 1e-3, "KEV": 1.0, "MEV": 1e3}


def limit(quantity):
    """LiveChart's ``operator_hl`` spelling of an API value's uncertainty: an upper limit "LT" (or "LE" when
    inclusive), a lower limit "GT" ("GE"), an approximate value "AP"; "" for a value with or without an error.
    The 19F levels of 2026-12-16 have the same counts both ways (22 LT, 6 LE, 1 GT, 8 AP of 191)."""
    u = (quantity or {}).get("uncertainty") or {}
    kind = u.get("type")
    if kind == "limit":
        inclusive = bool(u.get("isInclusive"))
        if u.get("limitType") == "lower":
            return "GE" if inclusive else "GT"
        return "LE" if inclusive else "LT"
    return "AP" if kind == "approximation" else ""


def level_fields(r, position):
    """The ``nds.Level`` fields of one API record ``r`` (``position``: its place in the answer, the index when the
    record has none), written as LiveChart writes them: a J^pi list ``"2+ 1+"`` / ``"(0+ 2+)"`` (the API says
    ``"2+,1+"`` / ``"(0+),(2+)"``), ``half_life`` the bare number (a half-life, else the total width) or "STABLE",
    with its limit and unit (the API's spelling is LiveChart's: keV, eV, fs, ps, ns); ``width_kev`` the total width in keV when ENSDF gives one, with its limit."""
    ds = r.get("datasetSummary") or {}
    e = r.get("energy") or {}
    unc = (e.get("uncertainty") or {}).get("value")
    hl = r.get("halflife") or {}
    w = (r.get("decayWidths") or {}).get("totalWidth") or {}
    half_life, half_life_limit, unit = "", "", ""
    if r.get("isStable"):
        half_life = "STABLE"
    elif hl.get("value") is not None:
        half_life, half_life_limit, unit = f"{hl['value']:g}", limit(hl), hl.get("unit") or ""  # LiveChart: the number alone
    elif w.get("value") is not None:
        half_life, half_life_limit, unit = f"{w['value']:g}", limit(w), w.get("unit") or ""     # a width, as LiveChart
    width = None
    if w.get("value") is not None and str(w.get("unit", "")).upper() in WIDTH_TO_KEV:
        width = float(w["value"]) * WIDTH_TO_KEV[str(w["unit"]).upper()]
    return dict(
        z=int(ds.get("z", 0)), n=int(ds.get("n", 0)), symbol=str(ds.get("elementSymbol", "")),
        index=int(r.get("levelIndex", position)),
        energy=float(e.get("value") or 0), energy_unc=float(unc or 0),
        jp=((r.get("spinParity") or {}).get("stringRepresentation") or "").replace("),(", " ").replace(",", " "),
        half_life=half_life, half_life_sec=float(r.get("halflifeSeconds") or 0),
        width_kev=width, source="nndc", half_life_limit=half_life_limit,
        width_limit=limit(w) if width is not None else "", half_life_unit=str(unit))
