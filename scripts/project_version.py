#!/usr/bin/env python3
"""Read the project version from the Meson project declaration."""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def read_project_version(text: str) -> str:
    """The project() version, whether Meson wrote ``version:`` or ``version :``."""
    start = text.find("project(")
    if start < 0:
        raise RuntimeError("meson.build has no project(")
    depth = 0
    end = None
    for index in range(start, len(text)):
        char = text[index]
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
            if depth == 0:
                end = index + 1
                break
    if end is None:
        raise RuntimeError("meson.build project() is not closed")
    match = re.search(r"version\s*:\s*'([0-9]+\.[0-9]+\.[0-9]+)'", text[start:end])
    if match is None:
        raise RuntimeError("meson.build has no project version")
    return match.group(1)


def project_version(root: Path | None = None) -> str:
    base = ROOT if root is None else Path(root)
    return read_project_version((base / "meson.build").read_text(encoding="utf-8"))


def replace_project_version(text: str, version: str) -> str:
    """Write ``version`` into project(), keeping whichever spacing is already there."""
    start = text.find("project(")
    if start < 0:
        raise RuntimeError("meson.build has no project(")
    depth = 0
    end = None
    for index in range(start, len(text)):
        char = text[index]
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
            if depth == 0:
                end = index + 1
                break
    if end is None:
        raise RuntimeError("meson.build project() is not closed")
    span = text[start:end]
    updated, count = re.subn(
        r"(version\s*:\s*')[0-9]+\.[0-9]+\.[0-9]+(')",
        lambda match: match.group(1) + version + match.group(2),
        span,
        count=1,
    )
    if count != 1:
        raise RuntimeError("meson.build has no project version")
    return text[:start] + updated + text[end:]


if __name__ == "__main__":
    print(project_version())
