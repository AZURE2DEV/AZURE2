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


def copy_13n():
    """A private copy of the AZURE2 13N fixture (``tests/13N`` of AZURE2_SRC) in a new temporary directory, without its
    ``output/`` and ``checks/``; returns the path of the copy's ``13N.azr``.  A test that evaluates the fixture works on
    such a copy: an evaluation writes ``output/intEC.dat`` beside the project (through a temporary file and a rename),
    and a test that ran on the source tree made the tests that copy ``tests/13N`` meet a file vanishing mid-copy."""
    import atexit
    import shutil
    import tempfile
    tmp = tempfile.mkdtemp(prefix="rmfit_13n_")
    atexit.register(shutil.rmtree, tmp, True)
    work = os.path.join(tmp, "13N")
    shutil.copytree(os.path.join(AZURE2_SRC, "tests", "13N"), work, ignore=shutil.ignore_patterns("output", "checks"),
                    copy_function=shutil.copyfile)          # no modes: the source may be a read-only frozen tree
    for d, _, _ in os.walk(work):
        os.chmod(d, 0o755)
    os.makedirs(os.path.join(work, "output"))
    os.makedirs(os.path.join(work, "checks"))
    return os.path.join(work, "13N.azr")
