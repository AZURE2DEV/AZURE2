"""Machine-checkable claims: the numbers and verdicts rmfit prints, each with the record it comes from.

``rmfit <dir> status``, ``rmfit <dir> review`` / ``python3 -m rmfit.review`` and ``python3 -m rmfit.bench score`` append one
JSON line per headline number or verdict to a ``claims.jsonl`` beside their output.  A session quotes a number from there
and cites its id in a readme as ``[claim:<id>]``; ``rmfit claimcheck`` then checks the verdict rules and, with
``--rederive``, re-derives every value from rmfit's own records (ledger, bench row, REVIEW.md, AZURE2 output).  A number
is emitted by the tool that knows its source, so its derive names the right record: hand-written derives named the wrong
one often enough to make re-checking by hand as cheap (DESIGN.md, 2026-12-05).

This module is engine-free except the ``output_points`` derive, which reads AZURE2 output through rmfit.review.

Claim schema (one JSON object per line)
---------------------------------------
  schema     1
  id         unique in the file: ``<tool>-<yymmdd-HHMMSS>-<name>``; a readme cites it as ``[claim:<id>]``
  name       the part of the id after the timestamp.  A claim whose last predecessor of the same tool and name has the
             same kind, scope, derive and value (within tol / atol) is not written again: the fact keeps its first id
  kind       number | model_chi2 | text | window | comparison | level_test | reopen | constraint
  value      the headline number (a string for ``text``; may be null for a verdict kind)
  scope      what the number is of (``model_chi2`` requires "all data")
  source     the record it was read from, in words
  derive     how to re-derive ``value`` (below); ``derive_<field>`` re-derives another field the same way
  tol, atol  relative / absolute tolerance of the re-derivation (a value read back from a rounded report needs ``atol``)
  tool, ts   the emitting command and the time
  plus the fields of its kind (below).  Paths in derives are relative to the claims file's directory (or ``base``).
  Types: ``CLAIM_FIELDS`` (below); a line with a wrongly typed field is refused when written and FAILs the check.

Derive specs
------------
  {"op": "incumbent", "campaign": D, "field": "cid" | "objective"}         the campaign's incumbent now (Campaign.incumbent)
  {"op": "structure_best", "campaign": D, "structure": S, "stages": [...], "field": ...}   Ledger.best, first stage present
  {"op": "score", "campaign": D, "cid": N, "stage": "verified", "field": "objective"}     a ledger score row
  {"op": "round_stat", "campaign": D, "round": R, "path": "local_gain.inside"}             a ledger round's stats
  {"op": "tsv_row", "file": F, "line": L, "column": C, "match": {...}}                     one row of a TSV (bench results)
  {"op": "regex", "file": F, "regex": X, "group": 1}       also the bare form {"file", "regex"} of hand-written claims
  {"op": "count", "file": F, "regex": X}                   number of matching lines
  {"op": "output_points", "azr": A, "output": O, "stat": S, "dataset": name | null}         per-point statistics
  a shell command string (hand-written claims): the last number it prints;  a number literal

Verdict rules (archive standing rules: fitting methods on trial items 3 and 4, the window-fit checks (a)-(e))
---------------------------------------------------------------------------------------------------------
  number, text  FAIL without a derive (a number without a source cannot be checked)
  model_chi2    FAIL unless scope is "all data": a window / data-restricted chi2 is a seed search, report it as ``window``
  window        summed_gain, merged_gain: FAIL without the merged re-score on all data; WARN when merged < 25 % of summed
                (the deficiency is shared: test background, a norm, a channel or a broad level next)
  comparison    a, b: {objective, stop ("converged" | "max_nfev" | ...) or converged (bool), nfev}, noise, verdict
                ("decided" | "not decided"): FAIL a decided verdict unless the pair is comparable (both converged, equal
                budget within budget_tol (0.15), or the one-sided cases of rmfit.diagnose.pair_verdict), the measured
                polish-path noise is given, and |a - b| exceeds it
  level_test    gain_in, gain_out (plain chi2 gain, positive = better, inside / outside E_R +- m Gamma), against
                ("control" = gains already measured against an equal-budget control, or "incumbent" with control_gain),
                verdict ("level" | "not a level" | "not decided"): FAIL "level" without the split, when the gain is
                mostly outside (a re-polish, not a level), or when the inside gain does not beat the control.  The
                trial's delta_in / delta_out / control_delta (chi2 changes, negative = better) are read too.
  reopen        saved_chi2, start_chi2: FAIL when the reopened fit does not reproduce the saved value (tol 1e-4): a bounds
                or round-trip bug comes before anything read from the fit
  constraint    name, violations, holds: FAIL when the count is missing, or > 0 for a claim that the constraint holds

Exit codes of ``check_file`` / ``rmfit claimcheck``: 0 all ok, 1 a FAIL, 2 a WARN and no FAIL.
"""
import json
import math
import os
import re
import sqlite3
import subprocess
import sys
import time
import urllib.parse
from typing import Dict, List, Optional, Sequence, Tuple

SCHEMA = 1
KINDS = ("number", "model_chi2", "text", "window", "comparison", "level_test", "reopen", "constraint")
FILENAME = "claims.jsonl"
CITE_RE = re.compile(r"\[claim:([^\]\s]+)\]")
_NUM = r"[-+]?(?:\d[\d,]*\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
BUDGET_TOL = 0.15          # rmfit.diagnose.pair_verdict's equal-budget tolerance
WINDOW_SHARE_WARN = 0.25

# The declared field table of a claim line (2026-12-09): JSON types per field ("num" admits an int).  A line whose
# field has the wrong type is refused when written (ClaimWriter.add raises) and FAILs the check, so a malformed claim
# is rejected instead of misread (a chi2 written as the string "195,221", a count as 3.0, a verdict as true).  Fields
# not named here are allowed: an emitter may add the fields its kind needs and a ``derive_<field>`` for each.
CLAIM_FIELDS = {
    "schema": ("int",), "id": ("str",), "name": ("str",), "kind": ("str",), "scope": ("str",), "source": ("str",),
    "derive": ("dict", "str", "num", "null"), "tol": ("num",), "atol": ("num",), "tool": ("str",), "ts": ("str",),
    "base": ("str",), "cid": ("int", "str", "null"), "case": ("str",), "run": ("str",), "n": ("int", "null"),
    # window
    "summed_gain": ("num", "null"), "merged_gain": ("num", "null"),
    # comparison
    "a": ("dict",), "b": ("dict",), "noise": ("num", "null"), "verdict": ("str",), "budget_tol": ("num",),
    "tool_comparable": ("bool", "null"), "tool_why": ("str", "null"),
    # level_test
    "gain_in": ("num", "null"), "gain_out": ("num", "null"), "delta_in": ("num", "null"), "delta_out": ("num", "null"),
    "control_gain": ("num", "null"), "control_delta": ("num", "null"), "against": ("str",),
    # reopen, constraint
    "saved_chi2": ("num", "null"), "start_chi2": ("num", "null"), "violations": ("int", "null"), "holds": ("bool",),
}
SIDE_FIELDS = {"objective": ("num", "null"), "nfev": ("int", "null"), "converged": ("bool", "null"), "stop": ("str", "null")}
VALUE_TYPES = {"number": ("num",), "model_chi2": ("num",), "text": ("str",)}
CHOICES = {"against": ("control", "incumbent")}


def _jt(v) -> str:
    if v is None:
        return "null"
    if isinstance(v, bool):
        return "bool"
    if isinstance(v, int):
        return "int"
    if isinstance(v, float):
        return "num"
    return {str: "str", list: "list", dict: "dict"}.get(type(v), type(v).__name__)


def _ok(v, types) -> bool:
    t = _jt(v)
    return t in types or (t == "int" and "num" in types)


def shape(c) -> List[Tuple[str, str]]:
    """The field table on one claim: [(level, message)], FAIL for a wrong type, WARN for another schema."""
    if not isinstance(c, dict):
        return [("FAIL", f"a claim line must be a JSON object, not {_jt(c)}")]
    out: List[Tuple[str, str]] = []
    for k, v in c.items():
        want = CLAIM_FIELDS.get(k) or (("dict", "str", "num") if k.startswith("derive_") else None)
        if want and not _ok(v, want):
            out.append(("FAIL", f"field {k!r} is {_jt(v)} {json.dumps(v)[:40]}, expected {' or '.join(want)}"))
        elif k in CHOICES and v not in CHOICES[k]:
            out.append(("FAIL", f"field {k!r} is {v!r}, expected one of {list(CHOICES[k])}"))
    for side in ("a", "b"):
        if isinstance(c.get(side), dict):
            for k, v in c[side].items():
                if k in SIDE_FIELDS and not _ok(v, SIDE_FIELDS[k]):
                    out.append(("FAIL", f"field {side}.{k} is {_jt(v)} {json.dumps(v)[:40]}, expected {' or '.join(SIDE_FIELDS[k])}"))
    vt = VALUE_TYPES.get(c.get("kind"))
    if vt and c.get("value") is not None and not _ok(c["value"], vt):
        out.append(("FAIL", f"value is {_jt(c['value'])} {json.dumps(c['value'])[:40]}, a {c.get('kind')} claim needs {' or '.join(vt)}"))
    for k in ("tol", "atol"):
        if _ok(c.get(k), ("num",)) and c[k] < 0:
            out.append(("FAIL", f"{k} {c[k]} is negative"))
    if "schema" in c and c["schema"] != SCHEMA and _ok(c["schema"], ("int",)):
        out.append(("WARN", f"schema {c['schema']}, this rmfit reads schema {SCHEMA}"))
    return out


# -- writing ------------------------------------------------------------------------------------------------------

class ClaimWriter:
    """Collect the claims of one command run and append the new ones to ``path`` in one write.

    Ids are ``<tool>-<stamp>-<name>``; a stamp already used in the file gets a suffix, so ids stay unique.  A claim is
    skipped as unchanged when the last claim in the file with the same tool and name has the same kind, scope, derive
    and value (within the new claim's tol / atol): watchers run ``status`` every few minutes, and one unchanged fact
    keeps the id it was first written with, which is the id a readme cites.  :meth:`add` returns that id."""

    def __init__(self, path: str, tool: str, stamp: Optional[str] = None):
        self.path = os.path.abspath(path)
        self.dir = os.path.dirname(self.path)
        self.tool = tool
        self.stamp = stamp or time.strftime("%y%m%d-%H%M%S")
        self.claims: List[dict] = []
        self.skipped = 0
        old = read_claims(self.path, bad=[]) if os.path.exists(self.path) else []
        self.last: Dict[str, dict] = {}            # name -> the last claim of this tool with that name
        for c in old:
            if c.get("tool") == tool:
                nm = claim_name(c)
                if nm:
                    self.last[nm] = c
        used = {c.get("id", "") for c in old}
        prefix = f"{tool}-{self.stamp}"
        k = 1
        while any(u.startswith(prefix + "-") for u in used):
            k += 1
            prefix = f"{tool}-{self.stamp}.{k}"
        self.prefix = prefix

    def rel(self, path: str) -> str:
        """``path`` relative to the claims file's directory (absolute when that is not possible)."""
        try:
            return os.path.relpath(os.path.abspath(path), self.dir)
        except ValueError:
            return os.path.abspath(path)

    def add(self, name: str, kind: str, value=None, scope: str = "", source: str = "", derive=None, **fields) -> str:
        """Queue a claim; returns its id, or the id of the unchanged claim already in the file."""
        if kind not in KINDS:
            raise ValueError(f"unknown claim kind {kind!r}")
        c = dict(schema=SCHEMA, id=f"{self.prefix}-{name}", name=name, kind=kind, value=_plain(value), scope=scope,
                 source=source, derive=_plain(derive), tool=self.tool, ts=time.strftime("%Y-%m-%d %H:%M:%S"))
        c.update({k: _plain(v) for k, v in fields.items()})
        bad = [m for lvl, m in shape(c) if lvl == "FAIL"]
        if bad:
            raise ValueError(f"claim {c['id']} refused: " + "; ".join(bad))
        prev = self.last.get(name)
        if prev is not None and unchanged(prev, c):
            self.skipped += 1
            return prev["id"]
        self.claims.append(c)
        self.last[name] = c
        return c["id"]

    def write(self) -> int:
        """Append the queued claims; returns the number written and says on stderr how many were unchanged."""
        if self.claims:
            os.makedirs(self.dir, exist_ok=True)
            text = "".join(json.dumps(c, default=_plain) + "\n" for c in self.claims)
            with open(self.path, "a") as fh:
                fh.write(text)
        if self.claims or self.skipped:
            _say(f"claims: {len(self.claims)} appended to {self.path}, {self.skipped} unchanged (skipped)")
        return len(self.claims)


def claim_name(c: dict) -> Optional[str]:
    """The part of a claim's id after its tool and timestamp (the ``name`` field when present)."""
    if c.get("name"):
        return c["name"]
    m = re.match(r"^[^-]+-\d{6}-\d{6}(?:\.\d+)?-(.+)$", str(c.get("id", "")))
    return m.group(1) if m else None


def unchanged(old: dict, new: dict) -> bool:
    """Same kind, scope, derive, every derive_<field> and candidate id, and the value within the new claim's tolerance (a
    re-verified objective under a new candidate id is a new claim: the old one's cid would no longer re-derive)."""
    if old.get("kind") != new.get("kind") or old.get("scope") != new.get("scope") or old.get("derive") != new.get("derive"):
        return False
    if any(old.get(k) != new.get(k) for k in {"cid"} | {k for k in set(old) | set(new) if k.startswith("derive_")}):
        return False
    a, b = old.get("value"), new.get("value")
    if a is None or b is None or isinstance(a, str) or isinstance(b, str):
        return a == b
    return _close(a, b, float(new.get("tol", 1e-3)), float(new.get("atol", 0.0)))


def _plain(v):
    """JSON-safe: numpy scalars to Python numbers, NaN/inf to None."""
    if v is None or isinstance(v, (str, bool)):
        return v
    if isinstance(v, dict):
        return {k: _plain(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    try:
        if hasattr(v, "item"):
            v = v.item()
    except Exception:  # noqa: BLE001
        pass
    if isinstance(v, float) and not math.isfinite(v):
        return None
    return v


def read_claims(path: str, bad: Optional[list] = None) -> List[dict]:
    """The claims of a file.  A line that is not a JSON object raises, or with ``bad`` (a list) is skipped and recorded
    there as (line number, message), so a check reports it and a writer still appends."""
    out = []
    with open(path) as fh:
        for i, line in enumerate(fh, 1):
            line = line.strip()
            if line and not line.startswith("#"):
                try:
                    c = json.loads(line)
                    if not isinstance(c, dict):
                        raise ValueError(f"a JSON {_jt(c)}, not an object")
                except ValueError as err:
                    if bad is None:
                        raise
                    bad.append((i, str(err)[:120]))
                    continue
                out.append(c)
    return out


def _say(msg: str):
    sys.stderr.write(f"rmfit: {msg}\n")


def safe_emit(fn, *a, **k) -> Optional[str]:
    """Run an emitter; a claims failure never stops the command that prints the numbers.  Returns the claims path."""
    try:
        path, _ = fn(*a, **k)              # ClaimWriter.write says how many were appended and skipped
        return path
    except Exception as err:  # noqa: BLE001
        _say(f"claims not written ({type(err).__name__}: {err})")
        return None


# -- deriving -------------------------------------------------------------------------------------------------------

def _ro(db_path: str) -> sqlite3.Connection:
    if not os.path.exists(db_path):
        raise FileNotFoundError(db_path)
    return sqlite3.connect(f"file:{urllib.parse.quote(os.path.abspath(db_path))}?mode=ro", uri=True, timeout=60)


def _campaign_structure(cdir: str, db: sqlite3.Connection) -> int:
    """The structure id of the campaign's current base model (Campaign.structure_id), read-only."""
    cfg = json.load(open(os.path.join(cdir, "campaign.json")))
    base = os.path.normpath(os.path.join(os.path.abspath(cdir), cfg["base_azr"]))
    for sid, azr in db.execute("SELECT id, azr FROM structures ORDER BY id"):
        if os.path.normpath(os.path.abspath(azr)) == base:
            return int(sid)
    raise ValueError(f"no ledger structure for the campaign's base model {base}")


def _best(db, sid: int, stage: str):
    r = db.execute("SELECT s.cid, MIN(s.objective) FROM scores s JOIN candidates c ON c.id = s.cid "
                   "WHERE c.structure_id=? AND s.stage=? AND c.status != 'rejected'", (sid, stage)).fetchone()
    return None if (not r or r[0] is None) else (int(r[0]), float(r[1]))


def _dig(obj, path: str):
    for part in path.split("."):
        if isinstance(obj, str):
            obj = json.loads(obj)
        if isinstance(obj, list):
            obj = obj[int(part)]
        else:
            if part not in obj:
                raise KeyError(f"{part!r} not in the record")
            obj = obj[part]
    return obj


def point_stats(resid, chi2) -> dict:
    """rmfit.review's per-point summary numbers: N, plain chi2, % within 1 and 2 sigma, median |r|, points carrying half."""
    import numpy as np
    r = np.abs(np.asarray(resid, float))
    c2 = np.asarray(chi2, float)
    n = int(r.size)
    srt = np.sort(c2)[::-1]
    tot = float(srt.sum())
    k50 = int(np.searchsorted(np.cumsum(srt), 0.5 * tot) + 1) if tot > 0 else 0
    return dict(n=n, chi2=tot, pct1=100.0 * float((r < 1).mean()) if n else 0.0, pct2=100.0 * float((r < 2).mean()) if n else 0.0,
                median_r=float(np.median(r)) if n else 0.0, k50=k50)


def derive(spec, base: str):
    """Re-derive one value from its record (see the module docstring)."""
    if spec is None:
        return None
    if isinstance(spec, bool):
        raise ValueError("bad derive spec: a boolean")
    if isinstance(spec, (int, float)):
        return float(spec)
    if isinstance(spec, str):
        out = subprocess.run(spec, shell=True, cwd=base, capture_output=True, text=True, timeout=600)
        nums = re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", out.stdout)
        if not nums:
            raise ValueError(f"derive command printed no number: {spec!r} -> {out.stdout[-200:]!r} {out.stderr[-200:]!r}")
        return float(nums[-1])
    if not isinstance(spec, dict):
        raise ValueError(f"bad derive spec {spec!r}")
    op = spec.get("op") or ("regex" if "file" in spec and "regex" in spec else None)
    path = lambda key: os.path.normpath(os.path.join(base, spec[key]))   # noqa: E731
    if op in ("incumbent", "structure_best", "score", "round_stat"):
        cdir = path("campaign")
        db = _ro(os.path.join(cdir, "ledger.sqlite"))
        try:
            if op == "incumbent":
                b = _best(db, _campaign_structure(cdir, db), "verified")
                if b is None:
                    raise ValueError("the ledger has no verified candidate")
                return float(b[0]) if spec.get("field", "objective") == "cid" else b[1]
            if op == "structure_best":
                for stage in spec.get("stages") or ["verified"]:
                    b = _best(db, int(spec["structure"]), stage)
                    if b is not None:
                        return float(b[0]) if spec.get("field", "objective") == "cid" else b[1]
                raise ValueError(f"structure {spec['structure']} has no score at stage(s) {spec.get('stages')}")
            if op == "score":
                field = spec.get("field", "objective")
                if field not in ("objective", "chi2", "penalty", "prior", "npts", "nfev"):
                    raise ValueError(f"bad score field {field!r}")
                r = db.execute(f"SELECT {field} FROM scores WHERE cid=? AND stage=? ORDER BY id",
                               (int(spec["cid"]), spec.get("stage", "verified"))).fetchone()
                if r is None:
                    raise ValueError(f"no {spec.get('stage', 'verified')} score of candidate {spec['cid']}")
                return float(r[0])
            r = db.execute("SELECT stats FROM rounds WHERE id=?", (int(spec["round"]),)).fetchone()
            if r is None:
                raise ValueError(f"no round {spec['round']}")
            v = _dig(json.loads(r[0] or "{}"), spec["path"])
            return v if isinstance(v, str) else float(v)
        finally:
            db.close()
    if op == "tsv_row":
        lines = open(path("file")).read().split("\n")
        head = lines[0].split("\t")
        ln = int(spec["line"])
        if ln < 2 or ln > len(lines) or not lines[ln - 1]:
            raise ValueError(f"{spec['file']} has no data line {ln}")
        row = dict(zip(head, lines[ln - 1].split("\t")))
        for k, v in (spec.get("match") or {}).items():
            if row.get(k) != str(v):
                raise ValueError(f"{spec['file']} line {ln} is not the claimed row ({k} {row.get(k)!r}, claimed {v!r})")
        v = row[spec["column"]]
        try:
            return float(v)
        except ValueError:
            return v
    if op == "regex":
        text = open(path("file"), errors="replace").read()
        m = re.search(spec["regex"], text, re.M)
        if not m:
            raise ValueError(f"regex not found in {spec['file']}: {spec['regex']!r}")
        return float(m.group(spec.get("group", 1)).replace(",", ""))
    if op == "count":
        rx = re.compile(spec["regex"])
        return float(sum(1 for line in open(path("file"), errors="replace") if rx.search(line)))
    if op == "output_points":
        from .review import table_from_output        # reads the .azr's segments: needs pyazr
        tab = table_from_output(path("azr"), path("output"))
        sel = slice(None) if not spec.get("dataset") else (tab.name == spec["dataset"])
        st = point_stats(tab.resid[sel], tab.chi2[sel])
        return float(st[spec["stat"]])
    raise ValueError(f"unknown derive op {op!r}")


# -- checking -------------------------------------------------------------------------------------------------------

def _num(v) -> Optional[float]:
    if v is None or isinstance(v, bool):
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _close(a, b, tol: float, atol: float = 0.0) -> bool:
    if isinstance(a, str) or isinstance(b, str):
        return str(a) == str(b)
    return abs(float(a) - float(b)) <= max(float(atol), float(tol) * max(abs(float(a)), abs(float(b)), 1e-300))


def _get(c: dict, field: str):
    try:
        return _dig(c, field)
    except Exception:  # noqa: BLE001
        return None


def _set(c: dict, field: str, value):
    parts = field.split(".")
    obj = c
    for p in parts[:-1]:
        obj = obj.setdefault(p, {})
    obj[parts[-1]] = value


def _stop(side: dict) -> Optional[str]:
    if side.get("stop"):
        return str(side["stop"])
    if side.get("converged") is True:
        return "converged"
    return None


def comparable(a: dict, b: dict, budget_tol: float = BUDGET_TOL) -> Tuple[Optional[bool], str]:
    """Is a pair of fits comparable (archive rule 4, as rmfit.diagnose.pair_verdict decides it)?  (True / False / None =
    not enough recorded to tell, why)."""
    sa, sb, na, nb = _stop(a), _stop(b), a.get("nfev"), b.get("nfev")
    try:
        delta = float(b["objective"]) - float(a["objective"])
    except (KeyError, TypeError, ValueError):
        return None, "objectives missing"
    if sa == "converged" and sb == "converged":
        return True, "both converged"
    if na and nb:
        hi = max(int(na), int(nb), 1)
        eq = abs(int(na) - int(nb)) <= budget_tol * hi
        if eq and (sa in (None, "max_nfev")) and (sb in (None, "max_nfev")):
            return True, f"equal budget ({na} and {nb} evaluations)"
        lose_stop, lose_n, win_n = (sa, int(na), int(nb)) if delta < 0 else (sb, int(nb), int(na))
        if delta != 0 and lose_stop == "converged":
            return True, f"the worse fit converged ({lose_n} evaluations); the better one can only improve"
        if delta != 0 and lose_stop == "max_nfev" and lose_n >= win_n * (1.0 - budget_tol):
            return True, f"the worse fit had at least the better one's budget ({lose_n} vs {win_n})"
        return False, f"unequal pair: {sa or '?'} after {na} evaluations vs {sb or '?'} after {nb}"
    if sa or sb:
        return False, f"unequal pair: {sa or '?'} vs {sb or '?'} (budgets not recorded)"
    return None, "stop reasons and budgets not recorded"


def rules(c: dict) -> List[Tuple[str, str]]:
    """The verdict rules of one claim on its stated fields: [(level, message)], level FAIL / WARN / ok."""
    out: List[Tuple[str, str]] = shape(c)
    if not isinstance(c, dict):
        return out
    k = c.get("kind")
    if not c.get("id"):
        out.append(("WARN", "claim without an id cannot be cited"))
    if k in ("number", "model_chi2", "text"):
        if c.get("value") is None:
            out.append(("FAIL", "no value"))
        if c.get("derive") is None:
            out.append(("FAIL", "no derive: a number without a source cannot be checked"))
        if k == "model_chi2" and c.get("scope") != "all data":
            out.append(("FAIL", f"chi2 reported as a model chi2 with scope {c.get('scope')!r}: a window / data-restricted chi2 is "
                                "a seed search, not a model; report it as kind 'window' with the merged re-score on all data"))
    elif k == "window":
        mg, sg = _num(c.get("merged_gain")), _num(c.get("summed_gain"))
        if mg is None:
            out.append(("FAIL", "window gains without the merged re-score on all data (check (e))"))
        elif sg and mg / sg < WINDOW_SHARE_WARN:
            out.append(("WARN", f"merged gain {mg:.6g} is {mg / sg:.0%} of the summed window gains {sg:.6g}: the deficiency is "
                                "shared (background, a norm, a missing channel or broad level); test that next"))
    elif k == "comparison":
        a, b = c.get("a") or {}, c.get("b") or {}
        v = str(c.get("verdict", "")).lower()
        if v in ("decided", "a better", "b better"):
            ok, why = comparable(a, b, float(c.get("budget_tol", BUDGET_TOL)))
            if ok is None and c.get("tool_comparable"):
                out.append(("WARN", f"comparability not re-checkable here ({why}); the emitting tool found: "
                                    f"{c.get('tool_why') or 'comparable'}"))
            elif not ok:
                out.append(("FAIL", f"decided from a pair that is not comparable ({why}): write 'not decided'"))
            noise = _num(c.get("noise"))
            try:
                diff = abs(float(a["objective"]) - float(b["objective"]))
            except (KeyError, TypeError, ValueError):
                diff = None
            if noise is None:
                out.append(("FAIL", "decided without the measured polish-path noise (measure it: remove a known level, add a "
                                    "useless one; rmfit policy.polish_noise)"))
            elif diff is not None and diff <= noise:
                out.append(("FAIL", f"difference {diff:.6g} within the polish-path noise {noise:g}: not decided"))
            if diff == 0:
                out.append(("FAIL", "decided on a zero difference"))
        elif v != "not decided":
            out.append(("FAIL", f"unknown comparison verdict {c.get('verdict')!r}"))
    elif k == "level_test":
        v = c.get("verdict")
        gi, go = _num(c.get("gain_in")), _num(c.get("gain_out"))
        if gi is None and _num(c.get("delta_in")) is not None:
            gi = -_num(c.get("delta_in"))
        if go is None and _num(c.get("delta_out")) is not None:
            go = -_num(c.get("delta_out"))
        cg = _num(c.get("control_gain"))
        if cg is None and _num(c.get("control_delta")) is not None:
            cg = -_num(c.get("control_delta"))
        if v == "level":
            if gi is None or go is None:
                out.append(("FAIL", "level verdict without the split of the gain inside / outside the level's window (item 3)"))
            elif go > gi:
                out.append(("FAIL", f"gain mostly outside the level ({go:+.6g} outside vs {gi:+.6g} inside): a re-polish, not a level"))
            if c.get("against") == "control":
                if gi is not None and gi <= 0:
                    out.append(("FAIL", f"no inside gain over the equal-budget control ({gi:+.6g})"))
            elif cg is None:
                out.append(("FAIL", "level verdict without an equal-budget control"))
            elif gi is not None and gi <= cg:
                out.append(("FAIL", f"inside gain {gi:+.6g} does not beat the control's {cg:+.6g}"))
        elif v not in ("not a level", "not decided"):
            out.append(("FAIL", f"unknown level_test verdict {v!r}"))
    elif k == "reopen":
        st, sv = _num(c.get("start_chi2")), _num(c.get("saved_chi2"))
        if st is None or sv is None:
            out.append(("FAIL", "reopened fit without its " + ("start" if st is None else "saved") + " chi2"))
        elif not _close(st, sv, float(c.get("tol", 1e-4))):
            out.append(("FAIL", f"reopened fit starts at {st:.10g}, saved {sv:.10g}: explain the jump (bounds, round trip or an "
                                "engine change) before reading anything from the fit"))
    elif k == "constraint":
        v = _num(c.get("violations"))
        if v is None:
            out.append(("FAIL", f"test of constraint {c.get('name')!r} without its violation count"))
        elif c.get("holds") and v > 0:
            out.append(("FAIL", f"constraint {c.get('name')!r} claimed to hold but {int(v)} parameters violate it"))
    else:
        out.append(("FAIL", f"unknown kind {k!r}"))
    return out


def check_claim(c: dict, base: str, rederive: bool = False) -> List[Tuple[str, str]]:
    """Rules, and with ``rederive`` the re-derivation of ``value`` and of every ``derive_<field>``."""
    c = json.loads(json.dumps(c))          # a copy: missing fields may be filled from the records below
    base = os.path.normpath(os.path.join(base, c["base"])) if c.get("base") else base
    out: List[Tuple[str, str]] = []
    if rederive:
        specs = [("value", c.get("derive"))] + [(key[len("derive_"):], c[key]) for key in sorted(c) if key.startswith("derive_")]
        tol, atol = float(c.get("tol", 1e-3)), float(c.get("atol", 0.0))
        for field, spec in specs:
            if spec is None:
                continue
            try:
                got = derive(spec, base)
            except Exception as err:  # noqa: BLE001
                out.append(("FAIL", f"{field}: could not re-derive ({type(err).__name__}: {err})"))
                continue
            have = _get(c, field)
            if have is None:
                _set(c, field, got)
                out.append(("ok", f"{field} taken from the records ({got})"))
            elif not _close(have, got, tol, atol):
                out.append(("FAIL", f"{field} {have} does not re-derive: the records give {got:.10g}" if not isinstance(got, str)
                                    else f"{field} {have!r} does not re-derive: the records give {got!r}"))
            else:
                out.append(("ok", f"{field} re-derives"))
    return rules(c) + out


def _worst(res) -> str:
    return "FAIL" if any(l == "FAIL" for l, _ in res) else "WARN" if any(l == "WARN" for l, _ in res) else "ok"


def readme_citations(path: str) -> List[Tuple[str, Optional[str], int]]:
    """(claim id, the number written right before the citation or None, line number) for every ``[claim:<id>]``."""
    out = []
    for i, line in enumerate(open(path, errors="replace"), 1):
        for m in CITE_RE.finditer(line):
            pre = re.search(rf"({_NUM})\s*%?\s*$", line[:m.start()])
            out.append((m.group(1), pre.group(1) if pre else None, i))
    return out


def _printed_matches(printed: str, value) -> bool:
    """Does a number as written in prose agree with the claim's value at the precision it was written with?"""
    s = printed.replace(",", "")
    try:
        p = float(s)
    except ValueError:
        return True
    mant = s.split("e")[0].split("E")[0]
    dec = len(mant.split(".")[1]) if "." in mant else 0
    exp = int(re.split("[eE]", s)[1]) if re.search("[eE]", s) else 0
    return abs(p - float(value)) <= 0.5 * 10.0 ** (exp - dec) * (1 + 1e-9) + 1e-12


def check_file(path: str, rederive: bool = False, readme: Optional[str] = None, ids: Sequence[str] = (),
               base: Optional[str] = None, out=None) -> int:
    """Check a claims file; print one line per claim and a summary; return the exit code (0 ok, 1 FAIL, 2 WARN)."""
    out = out or sys.stdout
    base = base or os.path.dirname(os.path.abspath(path))
    bad_lines: list = []
    claims = read_claims(path, bad=bad_lines)
    by_id: Dict[str, dict] = {}
    for c in claims:
        by_id[c.get("id", "")] = c                 # the last line of an id wins
    extra: List[Tuple[str, str, str]] = [("FAIL", f"line {i}", f"not a claim: {msg}") for i, msg in bad_lines]
    if readme:
        cites = readme_citations(readme)
        sel = []
        for cid, printed, ln in cites:
            c = by_id.get(cid)
            if c is None:
                extra.append(("FAIL", cid, f"cited in {os.path.basename(readme)} line {ln} but not in {os.path.basename(path)}"))
                continue
            if printed is not None and _num(c.get("value")) is not None and not _printed_matches(printed, c["value"]):
                extra.append(("FAIL", cid, f"{os.path.basename(readme)} line {ln} writes {printed}, the claim's value is {c['value']}"))
            if c not in sel:
                sel.append(c)
        claims = sel
        if not cites:
            extra.append(("WARN", "-", f"{os.path.basename(readme)} cites no claim id ([claim:<id>])"))
    if ids:
        missing = [i for i in ids if i not in by_id]
        claims = [c for c in claims if c.get("id") in set(ids)]
        extra += [("FAIL", i, "no such claim id") for i in missing]
    nfail = nwarn = 0
    for c in claims:
        res = check_claim(c, base, rederive=rederive)
        res += [(lvl, msg) for lvl, cid, msg in extra if cid == c.get("id")]
        w = _worst(res)
        nfail += w == "FAIL"
        nwarn += w == "WARN"
        msgs = [m for l, m in res if l != "ok"] if w != "ok" else [m for _, m in res] or ["rules hold"]
        out.write(f"{w:4s}  {c.get('id')} [{c.get('kind')}]  " + "; ".join(msgs) + "\n")
    shown = {c.get("id") for c in claims}
    for lvl, cid, msg in extra:
        if cid not in shown:
            out.write(f"{lvl:4s}  {cid}  {msg}\n")
            nfail += lvl == "FAIL"
            nwarn += lvl == "WARN"
    out.write(f"{len(claims)} claims checked{' (re-derived)' if rederive else ''}: {nfail} FAIL, {nwarn} WARN\n")
    return 1 if nfail else (2 if nwarn else 0)


# -- emitters (the numbers each command prints, with their records) -------------------------------------------------------

def _json_or_none(v):
    if not v:
        return None
    if isinstance(v, dict):
        return v
    try:
        return json.loads(v)
    except (TypeError, ValueError):
        return None


LEVEL_VERDICT = {"accept": "level", "accept-pending": "not decided"}


def level_round_claims(w: ClaimWriter, camp: str, r: dict):
    """The level_test and comparison claims of one ``level_add`` round of the ledger (Campaign.run_level_add's stats):
    the local gain split against the equal-budget control and the control-vs-level pair verdict."""
    st = r.get("stats") or {}
    outcome = st.get("outcome")
    if not outcome or outcome == "scan_failed":
        return
    rid = int(r["id"])
    where = f"level {st.get('jpi')} @ {st.get('energy_fit', st.get('energy'))} MeV (round {rid})"
    src = f"ledger round {rid} (level_add) stats"
    lg = _json_or_none(st.get("local_gain"))
    rs = lambda p: {"op": "round_stat", "campaign": camp, "round": rid, "path": p}   # noqa: E731
    lt = dict(verdict=LEVEL_VERDICT.get(outcome, "not a level"), rmfit_outcome=outcome, against="control",
              control_cid=st.get("control_cid"), tol=1e-9)
    # the gate's window: the data window when the round measured it (the evaluator 2026-12-16), else E_R +- 3 Gamma
    wd = (lg or {}).get("wide") or None
    if lg and wd:
        lt.update(gain_in=wd.get("inside"), gain_out=wd.get("outside"), m=lg.get("m"), ex_lo=wd.get("lo"), ex_hi=wd.get("hi"),
                  window="data", half_kev=1e3 * float(wd.get("half")), gain_in_3gamma=lg.get("inside"),
                  local_verdict=wd.get("verdict"), derive_gain_out=rs("local_gain.wide.outside"))
    elif lg:
        lt.update(gain_in=lg.get("inside"), gain_out=lg.get("outside"), m=lg.get("m"), ex_lo=lg.get("lo"), ex_hi=lg.get("hi"),
                  local_verdict=lg.get("verdict"), derive_gain_out=rs("local_gain.outside"))
    w.add(f"round{rid}.level_test", "level_test", (wd or lg).get("inside") if lg else None,
          scope=f"{where}: plain data chi2 gain over the equal-budget control inside / outside "
                + ("the data window E_R +- max(3 Gamma, 50 keV, 3 x point spacing)" if wd else "E_R +- m Gamma"),
          source=src, derive=(rs("local_gain.wide.inside") if wd else rs("local_gain.inside")) if lg else None, **lt)
    pair = _json_or_none(st.get("pair"))
    if pair:
        a = dict(pair.get("a") or {"objective": st.get("control_single") if st.get("control_single") is not None else st.get("control")})
        b = dict(pair.get("b") or {"objective": st.get("verified")})
        w.add(f"round{rid}.pair", "comparison", pair.get("delta"),
              scope=f"{where}: level (b) vs equal-budget control (a), objective",
              source=src, derive=rs("pair.delta"), a=a, b=b, noise=pair.get("noise"),
              verdict="decided" if pair.get("decided") else "not decided", tool_verdict=pair.get("verdict"),
              tool_comparable=pair.get("comparable"), tool_why=pair.get("why"), tol=1e-9)


def emit_status(campaign_dir: str, ledger, base_azr: str) -> Tuple[str, int]:
    """``rmfit <dir> status``: every structure's best verified / unverified objective, the incumbent, and the verdicts of
    the level tests among the rounds it prints.  Source: the ledger."""
    w = ClaimWriter(os.path.join(campaign_dir, FILENAME), "status")
    camp = w.rel(campaign_dir)
    st = ledger.status()
    inc_sid = next((s["id"] for s in ledger.structures()
                    if os.path.normpath(os.path.abspath(s["azr"])) == os.path.normpath(os.path.abspath(base_azr))), None)
    for s in st["structures"]:
        sid = s["id"]
        if s.get("best_verified"):
            cid, obj = s["best_verified"]
            w.add(f"s{sid}.best_verified", "number", obj, scope=f"structure {sid} ({s['name']}): best verified objective",
                  source="ledger scores, stage verified (Ledger.best)", cid=cid, tol=1e-9,
                  derive={"op": "structure_best", "campaign": camp, "structure": sid, "stages": ["verified"]},
                  derive_cid={"op": "structure_best", "campaign": camp, "structure": sid, "stages": ["verified"], "field": "cid"})
        if s.get("best_unverified"):
            cid, obj = s["best_unverified"]
            w.add(f"s{sid}.best_unverified", "number", obj,
                  scope=f"structure {sid} ({s['name']}): best unverified (sharded) objective, not a model score",
                  source="ledger scores, stage global else polish (Ledger.best)", cid=cid, tol=1e-9,
                  derive={"op": "structure_best", "campaign": camp, "structure": sid, "stages": ["global", "polish"]})
    if inc_sid is not None:
        b = ledger.best(inc_sid)
        if b is not None:
            cid, obj = b
            w.add("incumbent", "model_chi2", obj, scope="all data",
                  source=f"ledger: verified score of candidate {cid}, the best verified candidate of the base model's "
                         f"structure {inc_sid} (Campaign.incumbent)",
                  derive={"op": "score", "campaign": camp, "cid": cid, "stage": "verified", "field": "objective"},
                  cid=cid, structure=inc_sid, tol=1e-9,
                  derive_cid={"op": "incumbent", "campaign": camp, "field": "cid"})
    for r in st["rounds"]:
        if r.get("kind") == "level_add":
            level_round_claims(w, camp, r)
    return w.path, w.write()


def _dp(d: int) -> float:
    """Absolute tolerance of a value printed with ``d`` decimals."""
    return 0.5 * 10.0 ** (-d) * (1 + 1e-6)


SUMMARY_RE = (r"^(\d+) points, chi2 (" + _NUM + r") \(plain, correlations ignored\), chi2/N \S+; (\d+) % within 1 sigma, "
              r"(\d+) % within 2 sigma, median \|r\| (" + _NUM + r"); (\d+) points carry half of the chi2\.")
# group, print decimals of each summary number in REVIEW.md (Review.per_point)
SUMMARY_FIELDS = (("n", 1, 0, "points"), ("chi2", 2, 1, "plain chi2 (correlations ignored)"), ("pct1", 3, 0, "% of points within 1 sigma"),
                  ("pct2", 4, 0, "% of points within 2 sigma"), ("median_r", 5, 2, "median |r|"), ("k50", 6, 0, "points carrying half of the chi2"))


def emit_review(claims_path: str, review_md: str, tab, per_point_rows, counts: dict, *, campaign_dir: Optional[str] = None,
                cid=None, saved_objective=None, single_objective=None, azr: Optional[str] = None,
                output_dir: Optional[str] = None) -> Tuple[str, int]:
    """``rmfit review``: the per-point summary, each data set's plain chi2, the finding counts and, for a campaign
    review of a ledger candidate, its objective and the re-score of it (kind reopen: a fresh session must reproduce
    the ledger's verified objective).  Sources: the AZURE2 output (engine-free review, exact) or REVIEW.md (a campaign
    review: its point table lives only in the engine session, so the numbers are read back from the report at the
    precision printed) and the ledger."""
    w = ClaimWriter(claims_path, "review")
    md = w.rel(review_md)
    exact = azr is not None and output_dir is not None
    st = point_stats(tab.resid, tab.chi2)
    what = (f"review of candidate {cid}" if cid is not None else f"review of {os.path.basename(azr or review_md)}")
    if exact:
        src = f"AZURE2 output {w.rel(output_dir)} (AZUREOut_*.out)"
        dp = lambda stat, ds=None: {"op": "output_points", "azr": w.rel(azr), "output": w.rel(output_dir), "stat": stat, "dataset": ds}  # noqa: E731
    else:
        src = f"{md} per-point summary"
    for name, grp, dec, words in SUMMARY_FIELDS:
        v = st[name]
        kw = dict(tol=1e-9) if exact else dict(tol=0.0, atol=_dp(dec))
        w.add(f"points.{name}", "number", v, scope=f"{what}: {words}", source=src,
              derive=dp(name) if exact else {"op": "regex", "file": md, "regex": SUMMARY_RE, "group": grp}, **kw)
    for d in per_point_rows:
        nm = d["name"]
        safe = re.sub(r"[^A-Za-z0-9_.+-]", "_", nm)
        if exact:
            w.add(f"ds.{safe}.chi2", "number", d["chi2"], scope=f"{what}: plain chi2 of data set {nm}", source=src,
                  n=d["n"], tol=1e-9, derive=dp("chi2", nm), derive_n=dp("n", nm))
        else:
            rx = r"^\| " + re.escape(nm) + r" \| (\d+) \| \S+ \| (" + _NUM + r") \|"
            w.add(f"ds.{safe}.chi2", "number", d["chi2"], scope=f"{what}: plain chi2 of data set {nm}",
                  source=f"{md} per-point table", n=d["n"], tol=0.0, atol=_dp(1),
                  derive={"op": "regex", "file": md, "regex": rx, "group": 2},
                  derive_n={"op": "regex", "file": md, "regex": rx, "group": 1})
    for sev in ("HIGH", "MEDIUM"):
        w.add(f"findings.{sev}", "number", int(counts.get(sev, 0)), scope=f"{what}: {sev} findings", source=f"{md} findings",
              tol=0.0, derive={"op": "count", "file": md, "regex": r"^- \*\*" + sev + r"\*\* `"})
    if campaign_dir is not None and cid is not None and saved_objective is not None:
        camp = w.rel(campaign_dir)
        sc = {"op": "score", "campaign": camp, "cid": int(cid), "stage": "verified", "field": "objective"}
        w.add("objective", "model_chi2", saved_objective, scope="all data",
              source=f"ledger: verified score of candidate {cid}", derive=sc, cid=int(cid), tol=1e-9)
        if single_objective is not None:
            w.add("reopen", "reopen", single_objective,
                  scope=f"candidate {cid} re-scored on a fresh single session by the review vs its verified ledger score",
                  source="review session (start) and ledger (saved)", saved_chi2=saved_objective, start_chi2=single_objective,
                  cid=int(cid), tol=1e-4, derive_saved_chi2=sc)
    return w.path, w.write()


BENCH_COLUMNS = (("objective", "model_chi2", "the run's incumbent objective"),
                 ("reference_objective", "model_chi2", "the reference's incumbent objective"),
                 ("objective_rel_pct", "number", "objective relative to the reference, %"),
                 ("data_chi2", "number", "the run's data chi2 (ledger segment scores)"),
                 ("data_chi2_ref", "number", "the reference's data chi2"),
                 ("penalty", "number", "the run's penalty"), ("penalty_ref", "number", "the reference's penalty"),
                 ("sign_distance", "number", "sign distance between the incumbents"),
                 ("wait_decisions", "number", "wait decisions"), ("human_turns", "number", "human turns"),
                 ("node_hours", "number", "node hours"), ("verdict", "text", "recovery verdict"))


def emit_bench(claims_path: str, tsv_path: str, rows: Sequence[dict], lines: Sequence[int]) -> Tuple[str, int]:
    """``rmfit bench score``: the numbers and the verdict each row prints, derived from the row as written to results.tsv."""
    w = ClaimWriter(claims_path, "bench")
    f = w.rel(tsv_path)
    for row, ln in zip(rows, lines):
        tag = re.sub(r"[^A-Za-z0-9_.+-]", "_", f"{row.get('case')}.{row.get('run')}")
        match = {k: str(row.get(k, "")) for k in ("date", "case", "run")}
        for col, kind, words in BENCH_COLUMNS:
            v = row.get(col)
            if kind != "text" and (_num(v) is None or isinstance(v, str)):
                continue
            if v is None or v == "":
                continue
            w.add(f"{tag}.{col}", kind, v, scope=("all data" if kind == "model_chi2" else f"bench {row.get('case')} / {row.get('run')}: {words}"),
                  source=f"{f} line {ln} ({words})", tol=1e-9, case=row.get("case"), run=row.get("run"),
                  derive={"op": "tsv_row", "file": f, "line": int(ln), "column": col, "match": match})
    return w.path, w.write()


# -- command line -----------------------------------------------------------------------------------------------------

def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(prog="rmfit claimcheck", description="check a claims.jsonl: the verdict rules, and with --rederive "
                                 "every value against its record.  Exit 0 ok, 1 FAIL, 2 WARN.")
    ap.add_argument("claims")
    ap.add_argument("--rederive", action="store_true", help="re-run every derive and compare the values")
    ap.add_argument("--readme", help="check only the claims this file cites ([claim:<id>]); a number written right before a "
                                     "citation must agree with the claim at the precision written")
    ap.add_argument("--id", action="append", default=[], help="check only this claim id (repeatable)")
    ap.add_argument("--base", help="directory derive paths are relative to (default: the claims file's)")
    a = ap.parse_args(argv)
    return check_file(a.claims, rederive=a.rederive, readme=a.readme, ids=a.id, base=a.base)


if __name__ == "__main__":
    sys.exit(main())
