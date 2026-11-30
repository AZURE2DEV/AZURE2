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
    for an install-only engine (a directory with a ``MANIFEST`` and no ``tests/``; pyazr 3), a source export named
    ``current_source`` beside it; else ``~/AZURE2``.  The fixture may then come from another commit than the engine."""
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
