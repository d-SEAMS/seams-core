#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Choose the version check a tagged tree can run.

workflow_dispatch checks out the tag and overlays ci/version from the
workflow commit. scripts/check_release_version.py stays the tag's copy.
A tag that does not contain it reports the project version from
meson.build. A tag that contains it, including a tag push of current
sources, still runs the script.
"""

from __future__ import annotations

import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = Path("scripts") / "check_release_version.py"


def mode(root: Path) -> str:
    if (root / SCRIPT).is_file():
        return "script"
    return "meson"


def project_version(root: Path) -> str:
    text = (root / "meson.build").read_text(encoding="utf-8")
    match = re.search(r"^project\([^)]*?version\s*:\s*'([^']+)'", text, re.M | re.S)
    if match is None:
        raise SystemExit("meson.build has no project version")
    return match.group(1)


def selftest() -> int:
    if mode(ROOT) != "script":
        print("current sources dropped the release-version check", file=sys.stderr)
        return 1
    with tempfile.TemporaryDirectory(prefix="seams-tag-check-") as tmp:
        tree = Path(tmp)
        (tree / "scripts").mkdir()
        (tree / "meson.build").write_text("project('d-seams', version: '1.2.3')\n", encoding="utf-8")
        if mode(tree) != "meson":
            print("a tree without the script still selected it", file=sys.stderr)
            return 1
        if project_version(tree) != "1.2.3":
            print("project version was {}".format(project_version(tree)), file=sys.stderr)
            return 1
        (tree / SCRIPT).write_text("# present\n", encoding="utf-8")
        if mode(tree) != "script":
            print("a tree with the script selected meson", file=sys.stderr)
            return 1
    print("old tag uses the project version; current sources keep the script")
    return 0


def main(argv: list[str]) -> int:
    if argv == ["--selftest"]:
        return selftest()
    if argv == []:
        print(mode(ROOT))
        return 0
    if argv == ["--print"]:
        print(project_version(ROOT))
        return 0
    print("usage: ci/version/tag_release_check.py [--print|--selftest]", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
