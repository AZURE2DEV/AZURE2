"""Provenance of a surrogate: what it was trained on, so that it is never used on anything else.

A surrogate stands for one engine on one project: the same model file, the same data files, the same options, the
same free parameters.  :func:`provenance_of` records them (SHA-256 checksums of the project file, of every active data
set's file and of the engine module, the pyazr version, the session's options and free parameter names), and
:func:`check_provenance` refuses a surrogate or a training set whose record differs, saying what differs.  A new
engine (the archive's pointer moving) therefore invalidates a saved surrogate until it is re-validated and saved again.
"""
import hashlib
import os

from ..errors import Error


class SurrogateMismatch(Error):
    """A surrogate or a training set used with a session it was not made for (another project, data file, engine
    build, option or parameter list).  The message names what differs."""


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def provenance_of(session):
    """Plain data identifying ``session``'s model: project and data checksums, engine module checksum, pyazr version,
    options in effect, free parameter names."""
    from .. import __version__, describe as package_describe
    d = session.describe()
    cwd = d["cwd"]
    data = {}
    for ds in d["datasets"]:
        if ds.get("active") and ds.get("data_file"):
            p = os.path.join(cwd, ds["data_file"])
            data[ds["data_file"]] = _sha256(p) if os.path.isfile(p) else "missing"
    module = package_describe()["engine"]["module"]
    return {"project": os.path.basename(session.file), "project_sha256": _sha256(session.file), "data_sha256": data,
            "engine_module_sha256": _sha256(module), "pyazr": __version__,
            "options": {k: v for k, v in session.options.items() if k != "cwd"},
            "free_parameters": list(session.objective().names)}


def check_provenance(expected, found, call):
    """Raise :class:`SurrogateMismatch` naming every field of ``found`` that differs from ``expected``."""
    diff = [k for k in sorted(set(expected) | set(found)) if expected.get(k) != found.get(k)]
    if diff:
        detail = "; ".join(f"{k}: {expected.get(k)!r} vs {found.get(k)!r}" if k not in ("data_sha256", "free_parameters")
                           else f"{k} differ" for k in diff)
        raise SurrogateMismatch(f"{call}: made for a different model or engine ({detail}). Train and validate a "
                                "surrogate on this session (pyazr.surrogate.generate, fit, validate).")
