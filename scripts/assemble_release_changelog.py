#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Insert changelog.d/<version> into CHANGELOG.md.

The files at the top of changelog.d are the 2.14.0 release. A bump reads
changelog.d/<version> and leaves every fragment file in place. An empty
version still writes its heading, dated from CITATION.cff.
"""

from __future__ import annotations

import datetime as dt
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MARKER = "<!-- towncrier release notes start -->"
VERSION = re.compile(r"^\d+\.\d+\.\d+$")
IGNORED = {"README.md", ".gitkeep"}


def fragment_paths(version: str) -> list[Path]:
    directory = ROOT / "changelog.d" / version
    if not directory.is_dir():
        return []
    return sorted(
        path
        for path in directory.iterdir()
        if path.is_file() and path.suffix == ".md" and path.name not in IGNORED
    )


def insert(text: str, section: str) -> str:
    needle = MARKER + "\n"
    if needle not in text:
        raise ValueError("CHANGELOG.md start marker is not on its own line")
    block = section.strip() + "\n\n"
    return text.replace(needle, needle + "\n" + block, 1)


def ship_date() -> str:
    """The date cogapp just wrote, so the heading matches CITATION.cff."""
    citation = ROOT / "CITATION.cff"
    if citation.is_file():
        match = re.search(
            r'^date-released:\s*"?(\d{4}-\d{2}-\d{2})"?',
            citation.read_text(encoding="utf-8"),
            re.M,
        )
        if match:
            return match.group(1)
    return dt.date.today().isoformat()


def write_section(version: str, section: str) -> int:
    changelog = ROOT / "CHANGELOG.md"
    text = changelog.read_text(encoding="utf-8")
    if "## [{}]".format(version) in text:
        print("CHANGELOG.md already has [{}]".format(version), file=sys.stderr)
        return 1
    try:
        updated = insert(text, section)
    except ValueError as exc:
        print(str(exc), file=sys.stderr)
        return 1
    changelog.write_text(updated, encoding="utf-8")
    return 0


def main(argv: list[str]) -> int:
    if len(argv) != 1 or VERSION.fullmatch(argv[0]) is None:
        print("usage: scripts/assemble_release_changelog.py X.Y.Z", file=sys.stderr)
        return 2
    version = argv[0]
    paths = fragment_paths(version)
    if not paths:
        code = write_section(version, "## [{}] - {}\n".format(version, ship_date()))
        if code == 0:
            print(
                "changelog.d/{} has no fragments; wrote the {} heading and left the 2.14.0 root in place".format(
                    version, version
                )
            )
        return code
    sys.path.insert(0, str(ROOT / "docs"))
    import check_towncrier

    directory, template = check_towncrier.read_config()
    section, error = check_towncrier.draft(
        version,
        ship_date(),
        paths,
        directory,
        template,
    )
    if error is not None:
        print(error, file=sys.stderr)
        return 1
    code = write_section(version, section)
    if code == 0:
        print("inserted changelog.d/{} ({} fragments) into CHANGELOG.md".format(version, len(paths)))
    return code


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
