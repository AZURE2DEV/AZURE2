#!/usr/bin/env python3
"""The capture of the engine's text (pyazr/engine_text.py, ``held``) when the temporary directory vanishes.

A batch job's own TMPDIR holds nothing but the unnamed temporary files of ``held``, which do not renew its date, so a
node that removes what is old in /tmp removes it under a run of many days; every later engine call then failed with
FileNotFoundError, and each failure left one copy of descriptor 1 open.

(a) With TMPDIR at a directory of this test: a call holds its line; the directory is removed; the next calls hold
    their lines again (in the directory ``tempfile`` chooses anew), with one warning, and no descriptor is left open.
(b) Where no temporary file can be made at all (``tempfile.TemporaryFile`` made to refuse): the block runs, its list
    stays empty, one warning in all, no descriptor left open, and descriptor 1 is the one it was.

No engine is needed: the module is loaded by its path.  Run: python3 tests/pyazr/engine_text_tmpdir_test.py
"""
import importlib.util
import logging
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
failures = 0


def check(name, ok, detail=""):
    global failures
    print(("  ok    " if ok else "  FAIL  ") + name + (": " + str(detail) if detail != "" else ""), file=sys.stderr)
    if not ok:
        failures += 1


def open_descriptors():
    """The number of open descriptors of this process, or None where it cannot be counted."""
    for path in ("/proc/self/fd", "/dev/fd"):
        try:
            return len(os.listdir(path))
        except OSError:
            continue
    return None


class Count(logging.Handler):
    def __init__(self):
        super().__init__(logging.WARNING)
        self.messages = []

    def emit(self, record):
        self.messages.append(record.getMessage())


def main():
    base = tempfile.mkdtemp(prefix="engine_text_tmpdir.")
    mine = os.path.join(base, "job_tmp")
    os.mkdir(mine)
    os.environ["TMPDIR"] = mine
    tempfile.tempdir = None
    source = os.path.join(ROOT, "pyazr", "engine_text.py")
    spec = importlib.util.spec_from_file_location("engine_text_under_test", source)
    text = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(text)
    seen = Count()
    text.LOGGER.addHandler(seen)
    text.LOGGER.propagate = False

    print("(a) the temporary directory is removed between two calls", file=sys.stderr)
    with text.held() as lines:
        os.write(1, b"line one\n")
    check("a call holds its line", lines == ["line one"], lines)
    check("the file was made in this test's directory", tempfile.gettempdir() == mine, tempfile.gettempdir())
    before = open_descriptors()
    os.rmdir(mine)
    held = []
    error = None
    try:
        for k in range(20):
            with text.held() as lines:
                os.write(1, b"line %d\n" % k)
            held.append(lines)
    except OSError as err:
        error = err
    check("twenty calls after the removal raise nothing", error is None, repr(error))
    check("each holds its own line", held == [["line %d" % k] for k in range(20)], held[:2])
    check("the files are made elsewhere", tempfile.gettempdir() != mine, tempfile.gettempdir())
    check("one warning", len(seen.messages) == 1 and "gone" in seen.messages[0], seen.messages)
    after = open_descriptors()
    if before is None:
        print("  skip  open descriptors cannot be counted here", file=sys.stderr)
    else:
        check("no descriptor is left open", after == before, "%s before, %s after" % (before, after))

    print("(b) no temporary file can be made", file=sys.stderr)
    del seen.messages[:]
    real = tempfile.TemporaryFile

    def refuse(*args, **kwargs):
        raise FileNotFoundError(2, "No such file or directory", "refused by the test")

    identity = os.fstat(1)
    before = open_descriptors()
    tempfile.TemporaryFile = refuse
    ran = 0
    error = None
    lines = None
    try:
        for _ in range(20):
            with text.held() as lines:
                ran += 1
    except OSError as err:
        error = err
    finally:
        tempfile.TemporaryFile = real
    check("the blocks run", ran == 20 and error is None, "%d ran, %r" % (ran, error))
    check("the list stays empty", lines == [], lines)
    check("one warning in all", len(seen.messages) == 1 and "standard output" in seen.messages[0], seen.messages)
    now = os.fstat(1)
    check("descriptor 1 is the one it was", (now.st_dev, now.st_ino) == (identity.st_dev, identity.st_ino))
    after = open_descriptors()
    if before is not None:
        check("no descriptor is left open", after == before, "%s before, %s after" % (before, after))
    with text.held() as lines:
        os.write(1, b"again\n")
    check("the capture works again afterwards", lines == ["again"], lines)

    os.rmdir(base)
    verdict = "all checks passed" if failures == 0 else "%d failure(s)" % failures
    print("engine_text_tmpdir: " + verdict, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
