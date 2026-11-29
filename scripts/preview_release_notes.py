#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Print the notes the next release will contain.

A version directory that is already a CHANGELOG.md section has shipped.
Files at the top of changelog.d are the 2.14.0 release and are not the
next release. With no unreleased version directory, say so.
"""

from __future__ import annotations

import datetime as dt
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VERSION = re.compile(r"^\d+\.\d+\.\d+$")
HEADING = re.compile(r"^## \[([^\]]+)\]", re.M)
IGNORED = {"README.md", ".gitkeep"}
EMPTY = "next release has no fragments\n"


def released(root: Path) -> set[str]:
    changelog = root / "CHANGELOG.md"
    if not changelog.is_file():
        return set()
    return set(HEADING.findall(changelog.read_text(encoding="utf-8")))


def pending(root: Path) -> list[tuple[str, list[Path]]]:
    base = root / "changelog.d"
    if not base.is_dir():
        return []
    found = []
    shipped = released(root)
    for path in sorted(base.iterdir()):
        if not path.is_dir() or VERSION.fullmatch(path.name) is None or path.name in shipped:
            continue
        files = sorted(
            item
            for item in path.iterdir()
            if item.is_file() and item.suffix == ".md" and item.name not in IGNORED
        )
        if files:
            found.append((path.name, files))
    return found


def render(root: Path) -> tuple[str, int]:
    groups = pending(root)
    if not groups:
        return EMPTY, 0
    sys.path.insert(0, str(ROOT / "docs"))
    import check_towncrier

    directory, template = check_towncrier.read_config()
    parts = []
    for version, files in groups:
        section, error = check_towncrier.draft(
            version,
            dt.date.today().isoformat(),
            files,
            directory,
            template,
        )
        if error is not None:
            return error + "\n", 1
        parts.append(section.strip() + "\n")
    return "\n".join(parts), 0


def selftest() -> int:
    root_body = "ROOT_KEEP_BODY stays out of the preview."
    fresh = "FRESH_FRAGMENT_BODY is the unreleased note."
    with tempfile.TemporaryDirectory(prefix="seams-preview-") as tmp:
        tree = Path(tmp)
        (tree / "changelog.d").mkdir()
        (tree / "changelog.d" / "+root-keep.fixed.md").write_text(root_body + "\n", encoding="utf-8")
        (tree / "CHANGELOG.md").write_text("## [2.14.4] - 2026-11-25\n", encoding="utf-8")
        text, code = render(tree)
        if code != 0 or root_body in text or "## [2.14.4]" in text or "no fragments" not in text:
            sys.stderr.write(text)
            return 1
    with tempfile.TemporaryDirectory(prefix="seams-preview-") as tmp:
        tree = Path(tmp)
        fragment = tree / "changelog.d" / "9.9.9"
        fragment.mkdir(parents=True)
        shipped = "SHIPPED_2144_BODY is already a changelog section."
        (tree / "changelog.d" / "+root-keep.fixed.md").write_text(root_body + "\n", encoding="utf-8")
        shipped_dir = tree / "changelog.d" / "2.14.4"
        shipped_dir.mkdir()
        (shipped_dir / "+shipped.fixed.md").write_text(shipped + "\n", encoding="utf-8")
        (fragment / "+fresh.added.md").write_text(fresh + "\n", encoding="utf-8")
        (fragment / "+second.changed.md").write_text("SECOND_UNRELEASED_BODY is also pending.\n", encoding="utf-8")
        (tree / "CHANGELOG.md").write_text("## [2.14.4] - 2026-11-25\n", encoding="utf-8")
        text, code = render(tree)
        if (
            code != 0
            or fresh not in text
            or "SECOND_UNRELEASED_BODY" not in text
            or root_body in text
            or shipped in text
            or "## [2.14.4]" in text
        ):
            sys.stderr.write(text)
            return 1
    print("preview shows only unreleased version fragments")
    return 0


def main(argv: list[str]) -> int:
    if argv == ["--selftest"]:
        return selftest()
    if argv:
        print("usage: scripts/preview_release_notes.py [--selftest]", file=sys.stderr)
        return 2
    text, code = render(ROOT)
    sys.stdout.write(text)
    return code


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
