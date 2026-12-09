"""The training set of a surrogate: engine evaluations of the objective's rows at design points.

Each point is evaluated with ``Session.objective().residuals(x)``: the objective's least-squares rows, whose sum of
squares is the objective (``Objective.residuals``).  The surrogate emulates these rows, so the objective's assembly --
normalisations, energy-shift and norm priors, covariance files -- stays the engine's.

Several workers run as separate Python processes (``python -m pyazr.surrogate._worker``, which reads its points from
a file and writes its rows to one, so nothing of the caller's script is imported again), each with its own session
in its own working directory: links to the project directory's entries, with private ``output/`` and ``checks/`` (a
session writes there, e.g. ``output/intEC.dat``; a cache already in the project's ``output/`` is copied in).  The rows
of a point do not depend on the worker that computed it, so a training set is the same for any number of workers.
For a cluster, :func:`generate` with ``shard=(k, K)`` evaluates one block of the points and writes it to
``out/shard_<k>_of_<K>.npz``; :meth:`TrainingSet.load` joins the shards.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

from ..errors import EngineError, ParameterError
from .provenance import provenance_of, check_provenance

_CACHE_FILES = ("intEC.dat", "intEC.dat.sig")


class SessionSpec:
    """What rebuilds a session in another process: the project file and the session's options in effect
    (``Session.options``).  ``SessionSpec.of(session)``."""

    def __init__(self, file, options):
        self.file = os.path.abspath(str(file))
        self.options = {k: v for k, v in dict(options).items() if k != "cwd"}

    @classmethod
    def of(cls, session):
        return cls(session.file, session.options)

    def open(self, cwd=None):
        from ..session import Session
        return Session(self.file, cwd=cwd, **self.options)

    def describe(self):
        return {"file": self.file, "options": dict(self.options)}


def _worker_dir(spec, base):
    """A private working directory: links to every entry of the project's directory but output/ and checks/, which
    are made fresh (with the project's EC cache copied in)."""
    src = os.path.dirname(spec.file)
    w = tempfile.mkdtemp(prefix="surrogate_", dir=base)
    for name in os.listdir(src):
        if name in ("output", "checks"):
            continue
        os.symlink(os.path.join(src, name), os.path.join(w, name))
    os.makedirs(os.path.join(w, "output"))
    os.makedirs(os.path.join(w, "checks"))
    for name in _CACHE_FILES:
        p = os.path.join(src, "output", name)
        if os.path.isfile(p):
            shutil.copy2(p, os.path.join(w, "output", name))
    return w


def rows_at(session, points):
    """The objective's rows (k, rows) at full free vectors ``points`` on ``session`` itself, in this process."""
    f = session.objective()
    return np.array([np.asarray(f.residuals(x), float) for x in np.atleast_2d(points)])


def _check_finite(rows, n):
    bad = np.where(~np.all(np.isfinite(rows), axis=1))[0]
    if len(bad):
        raise EngineError(f"surrogate: the engine returned non-finite rows at {len(bad)} of {n} points (first: point "
                          f"{int(bad[0])}); a failed point calculation is NaN (see the session's warnings). Move the "
                          "design inside the region the model can compute (smaller scale, other bounds).")


def evaluate_rows(spec, points, workers=1, scratch=None):
    """The objective's rows (k, rows) at full free vectors ``points`` (k, n_free), computed by ``workers`` separate
    processes, each on its own session of ``spec`` in a private directory under ``scratch`` (default: the system's
    temporary directory).  Raises :class:`pyazr.EngineError` naming the first point whose rows are not all finite,
    or a worker that failed (with the end of its error output)."""
    points = np.atleast_2d(np.asarray(points, float))
    workers = max(1, min(int(workers), len(points)))
    import pyazr
    package_parent = os.path.dirname(os.path.dirname(os.path.abspath(pyazr.__file__)))
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([package_parent] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    jobs = []
    try:
        for block in np.array_split(np.arange(len(points)), workers):
            w = _worker_dir(spec, scratch)
            inp, out = os.path.join(w, "surrogate_points.npz"), os.path.join(w, "surrogate_rows.npy")
            np.savez(inp, points=points[block], spec=json.dumps(spec.describe()))
            err = open(os.path.join(w, "surrogate_worker.log"), "w")
            proc = subprocess.Popen([sys.executable, "-m", "pyazr.surrogate._worker", inp, out, w], env=env,
                                    stdout=subprocess.DEVNULL, stderr=err)
            jobs.append((proc, w, out, err))
        parts = []
        for proc, w, out, err in jobs:
            code = proc.wait()
            err.close()
            if code != 0 or not os.path.isfile(out):
                tail = open(os.path.join(w, "surrogate_worker.log")).read()[-2000:]
                raise EngineError(f"surrogate: a worker failed (exit {code}) in {w}:\n{tail}")
            parts.append(np.load(out))
    finally:
        for proc, w, out, err in jobs:
            if proc.poll() is None:
                proc.kill()
                proc.wait()
            if not err.closed:
                err.close()
            shutil.rmtree(w, ignore_errors=True)
    rows = np.concatenate(parts, axis=0)
    _check_finite(rows, len(points))
    return rows


class TrainingSet:
    """Engine evaluations: full free vectors ``x`` (k, n_free), their rows ``rows`` (k, n_rows), and the provenance
    of the session that computed them (``provenance``: project and data checksums, engine module, options, names)."""

    BUILT_BY = "pyazr.surrogate.generate(session, points) or TrainingSet.load(directory)"

    def __init__(self, x, rows, provenance):
        self.x = np.atleast_2d(np.asarray(x, float))
        self.rows = np.atleast_2d(np.asarray(rows, float))
        self.provenance = dict(provenance)
        if len(self.x) != len(self.rows):
            raise ParameterError(f"TrainingSet: {len(self.x)} points but {len(self.rows)} row vectors.")

    def __len__(self):
        return len(self.x)

    def extend(self, other):
        """A new training set with ``other``'s points appended (same provenance required)."""
        check_provenance(self.provenance, other.provenance, "TrainingSet.extend")
        return TrainingSet(np.vstack([self.x, other.x]), np.vstack([self.rows, other.rows]), self.provenance)

    def save(self, path):
        import json
        np.savez(path, x=self.x, rows=self.rows, provenance=json.dumps(self.provenance, sort_keys=True))

    @classmethod
    def read(cls, path):
        import json
        with np.load(path, allow_pickle=False) as z:
            return cls(z["x"], z["rows"], json.loads(str(z["provenance"])))

    @classmethod
    def load(cls, directory):
        """Join the shards ``shard_<k>_of_<K>.npz`` of ``directory`` (all K of them, one provenance) in shard order."""
        import re
        names = sorted(f for f in os.listdir(directory) if re.fullmatch(r"shard_\d+_of_\d+\.npz", f))
        if not names:
            raise ParameterError(f"TrainingSet.load: no shard_<k>_of_<K>.npz in {directory}.")
        ks = [tuple(int(v) for v in re.findall(r"\d+", f)) for f in names]
        total = {K for _, K in ks}
        if len(total) != 1 or sorted(k for k, _ in ks) != list(range(1, total.pop() + 1)):
            raise ParameterError(f"TrainingSet.load: the shards in {directory} are incomplete or mixed: {names}.")
        parts = [cls.read(os.path.join(directory, f)) for _, f in sorted(zip(ks, names))]
        out = parts[0]
        for p in parts[1:]:
            out = out.extend(p)
        return out

    def describe(self):
        return {"points": len(self), "rows": int(self.rows.shape[1]), "provenance": dict(self.provenance)}


def generate(session, points, workers=1, out=None, shard=None, scratch=None):
    """Evaluate the objective's rows at ``points`` (k, n_free; :meth:`Design.points`) and return a
    :class:`TrainingSet`.

    Parameters
    ----------
    session : the :class:`pyazr.Session` the surrogate is for; it is rebuilt in each worker from its file and options.
    points : full free vectors, one row per point.
    workers : processes (1 = in this process, on ``session`` itself).
    out : a directory; with ``shard`` the block is written there as ``shard_<k>_of_<K>.npz`` (an existing complete
        shard with the same provenance and points is reused, so a resubmitted array task does no work twice).
    shard : ``(k, K)``, 1 <= k <= K: evaluate only the k-th of K contiguous blocks of ``points``.
    scratch : where the workers' private directories go.
    """
    points = np.atleast_2d(np.asarray(points, float))
    prov = provenance_of(session)
    path = None
    if shard is not None:
        k, K = (int(v) for v in shard)
        if not 1 <= k <= K:
            raise ParameterError(f"generate: shard must be (k, K) with 1 <= k <= K; got {shard}.")
        points = np.array_split(points, K)[k - 1]
        if out is None:
            raise ParameterError("generate: a shard needs out=<directory>.")
        os.makedirs(out, exist_ok=True)
        path = os.path.join(out, f"shard_{k}_of_{K}.npz")
        if os.path.isfile(path):
            old = TrainingSet.read(path)
            if old.provenance == prov and old.x.shape == points.shape and np.array_equal(old.x, points):
                return old
    if workers <= 1:
        rows = rows_at(session, points)
        _check_finite(rows, len(points))
    else:
        rows = evaluate_rows(SessionSpec.of(session), points, workers, scratch)
    ts = TrainingSet(points, rows, prov)
    if path is not None:
        ts.save(path)
    elif out is not None:
        os.makedirs(out, exist_ok=True)
        ts.save(os.path.join(out, "shard_1_of_1.npz"))
    return ts
