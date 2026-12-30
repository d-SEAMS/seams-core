#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Fail if the generated C API reference is not what include/seams.h says."""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "docs"))

from render_capi import HEADER, OUT, SYMBOLS, book, parse_header  # noqa: E402


def names_in(text):
    return set(re.findall(r"\bseams_[A-Za-z0-9_]+\b", text))


def main():
    records = parse_header(HEADER.read_text(encoding="utf-8"))
    declared = [record["name"] for record in records]
    if len(declared) != len(set(declared)):
        raise SystemExit("include/seams.h declares a SEAMS_API name twice")
    listed = [line.strip() for line in SYMBOLS.read_text(encoding="utf-8").splitlines() if line.strip()]
    if sorted(listed) != sorted(declared) or len(listed) != len(set(listed)):
        raise SystemExit(
            "docs/capi/symbols.txt is not the SEAMS_API list in include/seams.h. "
            "Run python3 docs/render_capi.py."
        )
    pages = "\n".join(path.read_text(encoding="utf-8") for path in OUT.glob("*.rst"))
    present = names_in(pages)
    missing = [name for name in declared if name not in present]
    if missing:
        raise SystemExit("C API reference is missing:\n" + "\n".join(missing))
    stale = sorted(set(re.findall(r"\b(seams_[A-Za-z0-9_]+)\(", pages)) - set(declared))
    if stale:
        raise SystemExit("C API reference still names functions this header does not declare:\n" + "\n".join(stale))
    behind = [
        path.name for path, text in book(records).items()
        if not path.is_file() or path.read_text(encoding="utf-8") != text
    ]
    if behind:
        raise SystemExit(
            "The comments of include/seams.h are newer than: " + ", ".join(behind)
            + ". Run python3 docs/render_capi.py."
        )
    print("capi reference covers", len(declared), "exports from include/seams.h")
    return 0


if __name__ == "__main__":
    sys.exit(main() or 0)
