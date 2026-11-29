#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Meson's rewriter and every project-version reader must agree.

``meson rewrite kwargs set project / version`` reflows the project() call
and writes ``version : 'X.Y.Z'``. The readers, including the Nix extractor,
have to return that version.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGET = "2.15.0"


def nix_version(text: str) -> str:
    """The project() scan in nix/package.nix, including a space before the colon."""
    after = ("\n" + text).split("\nproject(", 1)[1]
    block = after.split(")", 1)[0]
    pattern = re.compile(r"^[ \t]*version[ \t]*:[ \t]*'([0-9]+\.[0-9]+\.[0-9]+)',?[ \t]*$")
    matches = [match.group(1) for line in block.splitlines() if (match := pattern.fullmatch(line))]
    if len(matches) != 1:
        raise SystemExit("nix reader matches {}".format(matches))
    return matches[0]


def readers(tree: Path) -> list[tuple[str, str]]:
    sys.path.insert(0, str(ROOT / "scripts"))
    sys.path.insert(0, str(ROOT / "docs"))
    import discoverability
    import video_tapes
    import doxygen_version_header
    import h2h_literature
    import project_version

    version = project_version.project_version(tree)
    parts = doxygen_version_header.source_version(tree)
    return [
        ("project_version", version),
        ("discoverability", discoverability.project_version(tree)),
        ("doxygen_version_header", ".".join(parts)),
        ("video_tapes", video_tapes.project_version(tree)),
        ("h2h_literature", h2h_literature.project_version(tree)),
        ("nix/package.nix", nix_version((tree / "meson.build").read_text(encoding="utf-8"))),
    ]


def main() -> int:
    meson = shutil.which("meson")
    if meson is None:
        print("meson is not on PATH", file=sys.stderr)
        return 1
    spaced = "project(\n  'seams-core',\n  ['cpp', 'c'],\nversion : '{}',\n)\n".format(TARGET)
    if nix_version(spaced) != TARGET:
        print("nix reader missed the spaced project version", file=sys.stderr)
        return 1
    sys.path.insert(0, str(ROOT / "scripts"))
    import project_version

    if project_version.read_project_version(spaced) != TARGET:
        print("shared reader missed the spaced project version", file=sys.stderr)
        return 1
    with tempfile.TemporaryDirectory(prefix="seams-rewrite-") as tmp:
        tree = Path(tmp)
        shutil.copy(ROOT / "meson.build", tree / "meson.build")
        ran = subprocess.run(
            [meson, "rewrite", "kwargs", "set", "project", "/", "version", TARGET],
            cwd=tree,
            text=True,
            capture_output=True,
        )
        if ran.returncode != 0:
            sys.stderr.write(ran.stderr)
            return ran.returncode
        found = readers(tree)
    bad = [name for name, version in found if version != TARGET]
    if bad:
        print("\n".join("{} returned {}".format(name, version) for name, version in found), file=sys.stderr)
        return 1
    print("meson rewrite {} is read by {}".format(TARGET, ", ".join(name for name, _version in found)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
