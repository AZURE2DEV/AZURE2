#!/usr/bin/env python3
"""pyazr.Project.save writes the project whole or not at all (2026-11-28).

  1. a save gives the bytes of the project (round trip) and leaves no temporary file beside it;
  2. a save that fails part way -- here a file-size limit (RLIMIT_FSIZE) smaller than the project, in a child process,
     which is what a full disk does to a write -- raises OSError and leaves the old file byte for byte as it was, with
     no temporary file left; before the fix the file was opened with truncation first and the failure left it cut
     short (0 or a few kB of a 30 kB project);
  3. the old file's permission bits are kept, and a project reached through a symbolic link is written into the file
     the link names (the link stays a link).
Case 2 needs the POSIX resource module (skipped on Windows, said so); 1 and 3 run everywhere.  Needs the compiled
module (skips with 77 without it).  Run:  PYTHONPATH=<repo> PYAZR_ENGINE_DIR=<build>/pyazr-out python3 project_save_test.py
"""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
try:
    from pyazr import Project
except Exception as e:  # noqa: BLE001
    print(f"skip: pyazr not importable ({e})")
    sys.exit(77)

failures = []


def check(name, ok, detail=""):
    print(("  ok    " if ok else "  FAIL  ") + name + ("" if ok or not detail else f"  ({detail})"))
    if not ok:
        failures.append(name)


def leftovers(d):
    return sorted(f for f in os.listdir(d) if f.endswith(".tmp"))


def main():
    work = tempfile.mkdtemp(prefix="project_save_")
    try:
        src = os.path.join(ROOT, "tests", "13N")
        proj = os.path.join(work, "p")
        shutil.copytree(src, proj, ignore=shutil.ignore_patterns("output", "checks", "expected", "run.log"))
        path = os.path.join(proj, "13N.azr")
        original = open(path, "rb").read()

        # 1. round trip
        p = Project.open(path)
        p.save()
        check("1. save of an unedited project: the same bytes", open(path, "rb").read() == original)
        check("1. no temporary file left", leftovers(proj) == [], leftovers(proj))

        # 2. a write that fails part way
        if os.name == "posix":
            child = r'''
import os, resource, sys
sys.path.insert(0, sys.argv[1])
from pyazr import Project
p = Project.open(sys.argv[2])
resource.setrlimit(resource.RLIMIT_FSIZE, (4096, 4096))   # a write past 4 kB fails with EFBIG (SIGXFSZ is ignored by Python)
try:
    p.save()
except OSError as e:
    print("OSError", e.errno)
    sys.exit(3)
print("saved")
'''
            r = subprocess.run([sys.executable, "-c", child, ROOT, path], capture_output=True, text=True,
                               env=dict(os.environ, OMP_NUM_THREADS="1"))
            check("2. the save under a 4 kB file-size limit raises OSError (the project is larger)",
                  r.returncode == 3 and "OSError" in r.stdout, f"exit {r.returncode}: {r.stdout} {r.stderr[-400:]}")
            now = open(path, "rb").read()
            check("2. the old file is kept byte for byte", now == original,
                  f"{len(now)} bytes left of {len(original)}")
            check("2. no temporary file left", leftovers(proj) == [], leftovers(proj))
        else:
            print("  skip  2. (no POSIX resource limits on this system)")

        # 3. permission bits and a symbolic link
        os.chmod(path, 0o640)
        p = Project.open(path)
        p.save()
        check("3. the permission bits are kept (0640)", (os.stat(path).st_mode & 0o777) == 0o640,
              oct(os.stat(path).st_mode & 0o777))
        if hasattr(os, "symlink"):
            link = os.path.join(work, "link.azr")
            try:
                os.symlink(path, link)
            except OSError as e:
                print(f"  skip  3. symbolic link ({e})")
            else:
                q = Project.open(link)
                q.save()
                check("3. the link is still a link after a save through it", os.path.islink(link))
                check("3. the file it names holds the project", open(path, "rb").read() == original)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    print("FAILED: %d" % len(failures) if failures else "PASS")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
