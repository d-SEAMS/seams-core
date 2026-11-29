#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""List ci/version/files.txt entries that exist in this tree.

A workflow_dispatch rebuild checks out an already-released tag. files.txt
names every copy on the current sources, including codemeta.json and
skills/d-seams/SKILL.md, which v2.14.1, v2.14.0, and v2.13.0 do not have.
The rebuild checks the copies that tag contains. The current sources
contain every listed path, and a tag push checks the full list, so a
missing copy there still fails.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILES = Path(__file__).resolve().parent / "files.txt"


def listed(text: str) -> list[str]:
    paths = []
    for line in text.splitlines():
        item = line.strip()
        if not item or item.startswith("#"):
            continue
        paths.append(item)
    return paths


def present(root: Path, paths: list[str]) -> list[str]:
    return [path for path in paths if (root / path).is_file()]


def selftest() -> int:
    paths = listed(FILES.read_text(encoding="utf-8"))
    missing = [path for path in paths if not (ROOT / path).is_file()]
    if missing:
        print("current sources are missing version copies: " + ", ".join(missing), file=sys.stderr)
        return 1
    if present(ROOT, paths) != paths:
        print("present list dropped a current copy", file=sys.stderr)
        return 1
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "a.txt").write_text("a\n", encoding="utf-8")
        (root / "sub").mkdir()
        (root / "sub" / "b.txt").write_text("b\n", encoding="utf-8")
        got = present(root, ["a.txt", "missing.txt", "sub/b.txt"])
        if got != ["a.txt", "sub/b.txt"]:
            print(got, file=sys.stderr)
            return 1
    print("present version copies: {} on the current sources".format(len(paths)))
    return 0


def main(argv: list[str]) -> int:
    if argv == ["--selftest"]:
        return selftest()
    if argv:
        print("usage: ci/version/present_copies.py [--selftest]", file=sys.stderr)
        return 2
    found = present(ROOT, listed(FILES.read_text(encoding="utf-8")))
    sys.stdout.write("".join(path + "\n" for path in found))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
