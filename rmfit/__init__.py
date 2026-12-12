"""rmfit -- agent-operable global R-matrix fitting on top of AZURE2 / pyazr.

See README.md for the layout.  Every module imports pyazr from ``AZURE2_ROOT``.
"""
import os
import sys


def _containing_azure2():
    """The AZURE2 checkout this package sits in (rmfit/ at the top of an AZURE2 tree), else None."""
    parent = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if os.path.isfile(os.path.join(parent, "pyazr", "__init__.py")) and os.path.isfile(os.path.join(parent, "src", "AZURE2.cpp")):
        return parent
    return None


def _site_engine():
    """The site's shared engine pointer, resolved: ``<engines_dir>/current`` with ``engines_dir`` from $RMFIT_ENGINES_DIR or
    the site file's ``engines_dir`` key (rmfit/site.py); None when neither is set or the pointer is missing.  Resolved to
    the frozen engine it names, so that a campaign initialised here pins that engine, not the moving pointer."""
    d = os.environ.get("RMFIT_ENGINES_DIR")
    if not d:
        try:
            from . import site as _site
            d = _site.load().get("engines_dir")
        except Exception:  # noqa: BLE001 -- a malformed site file is reported where it is used, not at import
            d = None
    if not d:
        return None
    cur = os.path.join(os.path.expanduser(str(d)), "current")
    return os.path.realpath(cur) if os.path.isdir(cur) else None


def _resolve_root():
    """``(root, how)``: $AZURE2_ROOT; else the AZURE2 checkout rmfit sits in; else $AZURE2_ENGINE (set by a frozen engine's
    use_engine.sh); else the site's engine pointer (``engines_dir``/current); else ~/AZURE2 (a shared checkout, the old
    default: since its build was retired at some sites, ``rmfit.backend`` then explains how to choose an engine)."""
    for how, root in (("AZURE2_ROOT", os.environ.get("AZURE2_ROOT")), ("the AZURE2 checkout rmfit sits in", _containing_azure2()),
                      ("AZURE2_ENGINE", os.environ.get("AZURE2_ENGINE")), ("the site engine pointer", _site_engine())):
        if root:
            return root, how
    return os.path.expanduser("~/AZURE2"), "the default ~/AZURE2"


#: The AZURE2 tree pyazr is imported from, and which rule chose it (see ``_resolve_root``).
AZURE2_ROOT, AZURE2_ROOT_FROM = _resolve_root()
# A shell that sourced a frozen engine's use_engine.sh has AZURE2_ENGINE but not AZURE2_ROOT.  rmfit uses AZURE2_ENGINE
# then (2026-12-04; before, it fell through to ~/AZURE2) -- unless rmfit sits inside an AZURE2 checkout, which comes first:
# say so once.
_eng = os.environ.get("AZURE2_ENGINE")
if _eng and not os.environ.get("AZURE2_ROOT") and os.path.abspath(_eng) != os.path.abspath(AZURE2_ROOT) \
        and not os.environ.get("RMFIT_ENGINE_WARNED"):
    os.environ["RMFIT_ENGINE_WARNED"] = "1"          # once per process tree (worker processes inherit it)
    sys.stderr.write(f"rmfit: WARNING AZURE2_ENGINE is {_eng} but AZURE2_ROOT is not set: rmfit imports pyazr from "
                     f"{AZURE2_ROOT} ({AZURE2_ROOT_FROM}).  To use the engine: export AZURE2_ROOT=$AZURE2_ENGINE\n")
# pyazr must come from AZURE2_ROOT even when another directory on the path also has a pyazr package -- the directory
# rmfit was imported from, when that is a different AZURE2 checkout than the campaign's pinned engine.  rmfit itself is
# already imported, so moving AZURE2_ROOT to the front changes only where pyazr (and nothing of rmfit's) is found.
_root = os.path.abspath(AZURE2_ROOT)
sys.path[:] = [p for p in sys.path if not p or os.path.abspath(p) != _root]
sys.path.insert(0, AZURE2_ROOT)
# ...but a spawned worker (multiprocessing "spawn": Sharded shards, SingleSession) starts from THIS process's sys.path and
# imports rmfit afresh, so with AZURE2_ROOT first it finds AZURE2_ROOT/rmfit when that tree has one -- every clone of the
# upgrade branch tracks an old rmfit/ (workers on such a frozen engine copy ran it).
# Then import pyazr from AZURE2_ROOT now and put rmfit's own parent back in front: pyazr is bound to AZURE2_ROOT's copy
# from here on, and the worker finds this rmfit (whose import repeats the same two steps).
_parent = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if os.path.isdir(os.path.join(_root, "rmfit")) and _root != _parent:
    try:
        import pyazr  # noqa: F401
    except Exception:  # noqa: BLE001 -- not importable here: keep the order; rmfit.backend reports the error
        pass
    else:
        sys.path[:] = [p for p in sys.path if not p or os.path.abspath(p) != _parent]
        sys.path.insert(0, _parent)

#: AZURE2's own defaults for the R-matrix options (pyazr 2 ``azure2()``, pyazr 3 ``Session`` and the format-3 CLI all
#: have them on).  ``rmfit init`` without ``--flags`` resolves the flags from these and, on pyazr 3, the project's own
#: ``<config>`` keys, and writes them into campaign.json (2026-12-12; until then it used ARCHIVE_FLAGS, so a campaign
#: evaluated with the long-wavelength approximation off unless told otherwise, unlike AZURE2 on the same project).
ENGINE_DEFAULT_FLAGS = dict(use_long_wavelength=True, ignore_externals=True, use_brune=True)

#: Runtime options every CLI fit of one archive uses (``--no-long-wavelength --ignore-externals --use-brune``).  No
#: longer the default of a new campaign (ENGINE_DEFAULT_FLAGS is); kept as the reading of a campaign.json written
#: before init recorded its flags, so such a campaign evaluates as it always did.
ARCHIVE_FLAGS = dict(use_long_wavelength=False, ignore_externals=True, use_brune=True)

__version__ = "0.1.0"
