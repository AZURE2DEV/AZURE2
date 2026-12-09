"""One worker process of :func:`pyazr.surrogate.evaluate_rows`:

    python -m pyazr.surrogate._worker POINTS.npz ROWS.npy CWD

opens a session of the project and options recorded in POINTS.npz (``spec``) with working directory CWD, evaluates the
objective's rows at its ``points`` and writes them to ROWS.npy.  Not a public command: evaluate_rows prepares its
directory and files.
"""
import json
import sys

import numpy as np


def main(argv):
    inp, out, cwd = argv
    with np.load(inp, allow_pickle=False) as z:
        points = np.array(z["points"], float)
        spec = json.loads(str(z["spec"]))
    from pyazr.surrogate.generate import SessionSpec, rows_at
    s = SessionSpec(spec["file"], spec["options"]).open(cwd=cwd)
    try:
        rows = rows_at(s, points)
    finally:
        s.close()
    np.save(out, rows)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
