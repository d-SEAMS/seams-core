#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""The bump hook must draft changelog.d/<version> and keep the 2.14.0 root.

``towncrier build --yes`` reads the top of changelog.d, writes those
fragments into the new section, and removes them. Those files are the
2.14.0 release. The hook in cog.toml has to leave them in place and
build the new section from changelog.d/<version>.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VERSION = "9.9.9"
ROOT_BODY = "ROOT_KEEP_BODY stays with the 2.14.0 fragments."
PATCH_BODY = "OLD_PATCH_BODY stays in the 2.14.4 directory."
FRESH_BODY = "FRESH_FRAGMENT_BODY is the note for the version being cut."


def notes_hook() -> str:
    data = tomllib.loads((ROOT / "cog.toml").read_text(encoding="utf-8"))
    chosen = [
        hook
        for hook in data["pre_bump_hooks"]
        if "{{version}}" in hook
        and ("towncrier" in hook or "assemble_release_changelog" in hook)
    ]
    if len(chosen) != 1:
        raise SystemExit("expected one notes hook, found {}".format(chosen))
    return chosen[0]


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def section(changelog: str, version: str) -> str:
    marker = "## [{}]".format(version)
    start = changelog.find(marker)
    if start < 0:
        return ""
    rest = changelog[start + len(marker) :]
    nxt = rest.find("\n## [")
    return changelog[start:] if nxt < 0 else changelog[start : start + len(marker) + nxt]


def main() -> int:
    hook = notes_hook().replace("{{version}}", VERSION)
    with tempfile.TemporaryDirectory(prefix="seams-bump-") as tmp:
        tree = Path(tmp)
        shutil.copy(ROOT / "towncrier.toml", tree / "towncrier.toml")
        write(
            tree / "docs" / "towncrier.md",
            (ROOT / "docs" / "towncrier.md").read_text(encoding="utf-8"),
        )
        for name in (
            "docs/check_changelog.py",
            "docs/check_towncrier.py",
            "scripts/assemble_release_changelog.py",
        ):
            source = ROOT / name
            if source.is_file():
                write(tree / name, source.read_text(encoding="utf-8"))
        write(tree / "changelog.d" / "+root-keep.fixed.md", ROOT_BODY + "\n")
        write(tree / "changelog.d" / "2.14.4" / "+old.fixed.md", PATCH_BODY + "\n")
        write(tree / "changelog.d" / VERSION / "+fresh.added.md", FRESH_BODY + "\n")
        write(
            tree / "CHANGELOG.md",
            "# Changelog\n\n<!-- towncrier release notes start -->\n\n"
            "## [2.14.4] - 2026-11-25\n\n### Fixed\n\n- {}\n".format(PATCH_BODY),
        )
        git = ["git", "-C", str(tree)]
        subprocess.run(git + ["init", "-q"], check=True)
        subprocess.run(git + ["add", "."], check=True)
        subprocess.run(git + ["commit", "-q", "-m", "fixture"], check=True)
        ran = subprocess.run(hook, shell=True, cwd=tree, text=True, capture_output=True)
        changelog = (tree / "CHANGELOG.md").read_text(encoding="utf-8")
        fresh = section(changelog, VERSION)
        problems = []
        if not (tree / "changelog.d" / "+root-keep.fixed.md").is_file():
            problems.append("hook removed changelog.d/+root-keep.fixed.md")
        if not (tree / "changelog.d" / "2.14.4" / "+old.fixed.md").is_file():
            problems.append("hook removed changelog.d/2.14.4/+old.fixed.md")
        if not (tree / "changelog.d" / VERSION / "+fresh.added.md").is_file():
            problems.append("hook removed changelog.d/{}/+fresh.added.md".format(VERSION))
        if FRESH_BODY not in fresh:
            problems.append("new section does not contain the version directory fragment")
        if ROOT_BODY in fresh:
            problems.append("new section contains a 2.14.0 root fragment")
        if problems:
            sys.stderr.write("hook: {}\nexit: {}\n".format(hook, ran.returncode))
            if ran.stdout.strip():
                sys.stderr.write(ran.stdout)
            if ran.stderr.strip():
                sys.stderr.write(ran.stderr)
            sys.stderr.write("\n".join(problems) + "\n")
            return 1
    print("bump keeps the 2.14.0 fragments and drafts the version directory")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
