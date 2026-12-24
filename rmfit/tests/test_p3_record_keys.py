#!/usr/bin/env python3
"""Keys of shared format-3 records survive switching their first data set off (pyazr 3).

A shared ``normalization`` or ``energy_scale`` record is reported by the engine on its first ACTIVE data set.  Its
key was ``norm[seg<N>]`` / ``shift_fn[seg<N> a<j>]`` with that data set's number, so switching the data set off
renamed the key, and a vector carried by key (keys.take) started the record from the project's value instead of the
fitted one (shift_fn[seg220 a0] -> [seg90 a0] -> [seg132 a0], 2026-12-14).  Since 2026-12-17 such a parameter is keyed by
the record's name (``norm[N]``, ``shift_fn[F a0]``); its ``seg`` still says where the engine reports it.

Fixture: tests/fixtures_p3/shift_fn_groups/sfg.azr with segments 1 and 2 also sharing a fitted normalization record
N, and segment 5 a fitted norm of its own:
  (a) the record keys print by name and carry seg 1; the data sets' own parameters keep their seg keys;
  (b) segment 1 switched off (structure.dataset_off_variant): the record keys are equal to the base's, now on seg 2,
      and take() carries the fitted N, a0, a1, segment 2's shift and segment 5's norm; segment 1's shift is gone;
  (c) Sharded on the variant: the same keys, its norm lookup for segment 2 (the group's leader) is N's column, and its
      objective equals SingleSession's at the carried vector.
    AZURE2_ROOT=<build> python3 rmfit/tests/test_p3_record_keys.py      (about 20 s)"""
import os
import shutil
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..")))
from rmfit.backend import PYAZR3 as _PYAZR3  # noqa: E402
if not _PYAZR3:
    print("SKIP: a pyazr 3 test (format-3 records)")
    sys.exit(77)
from _fixtures import fixture  # noqa: E402
FIX = fixture("shift_fn_groups")
failures = []


def check(cond, what):
    print(("  ok    " if cond else "  FAIL  ") + what, flush=True)
    if not cond:
        failures.append(what)


def with_norm_record(azr):
    """Segments 1, 2 share a fitted normalization record N; segment 5 fits its own norm."""
    text = open(azr).read()
    text = text.replace("<data>\n", "<data>\nnormalization N\n    value          1 fit prior 1 10%\n\n", 1)
    parts = text.split("    norm           1 fixed\n")
    assert len(parts) == 7, len(parts)
    norms = ["    norm           N\n"] * 2 + ["    norm           1 fixed\n"] * 2 + \
        ["    norm           1 fit prior 1 5%\n", "    norm           1 fixed\n"]
    text = parts[0] + "".join(n + p for n, p in zip(norms, parts[1:]))
    open(azr, "w").write(text)


def main():
    from rmfit.engine import SingleSession, Sharded
    from rmfit.keys import take, norm_key
    from rmfit.structure import dataset_off_variant
    work = tempfile.mkdtemp(prefix="rmfit_reckeys_")
    try:
        fix = os.path.join(work, "fix")
        shutil.copytree(FIX, fix)
        for d in ("output", "checks"):
            os.makedirs(os.path.join(fix, d), exist_ok=True)
        azr = os.path.join(fix, "sfg.azr")
        with_norm_record(azr)
        S = SingleSession(azr, cwd=fix, name="base")
        try:
            names = [str(k) for k in S.keys]
            print("  base keys:", names, flush=True)
            want = {"norm[N]", "shift_fn[F a0]", "shift_fn[F a1]", "shift[seg1]", "shift[seg2]", "norm[seg5]"}
            check(set(names) == want, f"(a) keys by record name for N and F, by segment for the own parameters")
            rec = [k for k in S.keys if k.record]
            check(sorted(k.record for k in rec) == ["F", "F", "N"] and all(k.seg == 1 for k in rec),
                  "(a) the record keys carry seg 1, the records' first active data set")
            x1 = np.array(S.x0, float)
            fitted = {"norm[N]": 1.07, "shift_fn[F a0]": 0.0013, "shift_fn[F a1]": -0.0001, "shift[seg1]": 0.0007,
                      "shift[seg2]": -0.0011, "norm[seg5]": 0.95}
            for j, k in enumerate(S.keys):
                x1[j] = fitted[str(k)]
            base_keys = list(S.keys)
        finally:
            S.close()

        var = os.path.join(fix, "off1.azr")
        info = dataset_off_variant(azr, var, "xs_40_lin_mislabelled")
        check(info["segments"] == 1, f"(b) one data set switched off ({info['segments']})")
        V = SingleSession(var, cwd=fix, name="off1")
        try:
            vnames = [str(k) for k in V.keys]
            print("  variant keys:", vnames, flush=True)
            check(set(vnames) == want - {"shift[seg1]"}, "(b) the record keys keep their names; seg 1's shift is gone")
            vrec = [k for k in V.keys if k.record]
            check(all(k.seg == 2 for k in vrec), "(b) the engine now reports the records on seg 2")
            check(all(any(k == b for b in base_keys) for k in vrec), "(b) each record key equals the base's")
            xv = take(x1, base_keys, V.keys, V.x0)
            carried = {str(k): float(xv[j]) for j, k in enumerate(V.keys)}
            bad = {n: (carried[n], fitted[n]) for n in carried if carried[n] != fitted[n]}
            check(not bad, f"(b) take() carries every fitted value to the variant ({bad or 'all equal'})")
            oV = V.objective(xv)

            H = Sharded(var, os.path.join(work, "sh"), nshards=2)
            try:
                check([str(k) for k in H.keys] == vnames or set(map(str, H.keys)) == set(vnames),
                      "(c) Sharded has the same keys")
                col, _ = H._norm_owner(2)
                jN = [j for j, k in enumerate(H.keys) if str(k) == "norm[N]"]
                check(jN and col == jN[0], f"(c) Sharded's norm for seg 2 is N's column ({col} vs {jN})")
                check(H.keys.index(norm_key(H.norm_groups, 2)) == jN[0], "(c) norm_key(groups, 2) finds N")
                oH = H.objective(take(xv, V.keys, H.keys, H.x0))
                check(abs(oH - oV) < 1e-9 * oV, f"(c) objective Sharded {oH:.8f} = Single {oV:.8f}")
            finally:
                H.close()
        finally:
            V.close()
    finally:
        shutil.rmtree(work, ignore_errors=True)
    print(f"{'FAIL' if failures else 'PASS'}: {len(failures)} failure(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
