#!/usr/bin/env python3
"""edit.py IN OUT OLD NEW [OLD NEW ...]: copy the project IN to OUT with each text OLD (which must occur exactly once)
replaced by NEW.  Standard library only; the variants of check.sh are made with it."""
import sys

text = open(sys.argv[1]).read()
for old, new in zip(sys.argv[3::2], sys.argv[4::2]):
    if text.count(old) != 1:
        raise SystemExit(f"edit.py: {old!r} occurs {text.count(old)} times in {sys.argv[1]}")
    text = text.replace(old, new)
open(sys.argv[2], "w").write(text)
