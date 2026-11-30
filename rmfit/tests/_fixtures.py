"""The fixture directory of the backend in use: ``fixtures/`` (pyazr 2, .azr text format) or ``fixtures_p3/`` (pyazr 3,
the same models converted to project format 3 with ``pyazr.convert_azr``; data files as in ``fixtures/``)."""
import os

from rmfit.backend import PYAZR3

DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures_p3" if PYAZR3 else "fixtures")


def fixture(*parts):
    return os.path.join(DIR, *parts)


def _azure2_src():
    """The AZURE2 source tree the tests take the 13N fixture (``tests/13N``) and the other AZURE2 test inputs from.

    $RMFIT_AZURE2_SRC when set; else ``AZURE2_ROOT`` when it has ``tests/13N`` (a checkout or an old full clone); else,
    for a frozen engine of ``AZURE2_engines`` (install products only, no ``tests/``; pyazr 3), the shared source export
    ``AZURE2_engines/current_source``; else ``~/AZURE2``.  The fixture may then come from another commit than the engine
    (the AZURE2 development session's p3 run of 2026-11-29 used the same arrangement, through a directory of links)."""
    from rmfit import AZURE2_ROOT
    env = os.environ.get("RMFIT_AZURE2_SRC")
    if env:
        return env
    if os.path.isdir(os.path.join(AZURE2_ROOT, "tests", "13N")):
        return AZURE2_ROOT
    if os.path.isfile(os.path.join(AZURE2_ROOT, "MANIFEST")):
        src = os.path.join(os.path.dirname(os.path.realpath(AZURE2_ROOT)), "current_source")
        if os.path.isdir(os.path.join(src, "tests", "13N")):
            return src
    return os.path.expanduser("~/AZURE2")


#: see _azure2_src
AZURE2_SRC = _azure2_src()
