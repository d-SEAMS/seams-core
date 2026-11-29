#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Point staged release notes at the version a bump is about to cut.

Fragments can be staged under a version before the bump chooses one: a fix
lands in changelog.d/2.14.4, then a feature makes the bump a minor, 2.15.0.
Run as the first pre-bump hook with the version cocogitto chose:

    python3 scripts/retarget_release.py X.Y.Z

Every changelog.d/<A.B.C> directory for a version newer than the newest
v* tag, other than X.Y.Z, moves into changelog.d/X.Y.Z. CHANGELOG.md loses
the sections newer than the newest tag, so the notes hook renders X.Y.Z from
its fragments. A series that loses an untagged release is rendered again as of
its newest tagged release: notes, page title, reference row and links.
"""

from __future__ import annotations

import importlib.util
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VERSION = re.compile(r"^\d+\.\d+\.\d+$")
SECTION = re.compile(r"^## \[(\d+\.\d+\.\d+)\][^\n]*\n", re.M)
IGNORED = {"README.md", ".gitkeep"}


def key(version: str) -> tuple[int, ...]:
    return tuple(int(part) for part in version.split("."))


def series(version: str) -> str:
    return ".".join(version.split(".")[:2])


def tagged() -> set[str]:
    out = subprocess.run(
        ["git", "-C", str(ROOT), "tag", "--list", "v*"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    return {tag[1:] for tag in out.split() if VERSION.fullmatch(tag[1:])}


def git_mv(source: Path, target: Path) -> None:
    tracked = subprocess.run(
        ["git", "-C", str(ROOT), "ls-files", "--error-unmatch", str(source)],
        capture_output=True,
    )
    target.parent.mkdir(parents=True, exist_ok=True)
    if tracked.returncode == 0:
        subprocess.run(
            ["git", "-C", str(ROOT), "mv", str(source), str(target)], check=True
        )
    else:
        source.rename(target)


def move_staged(target: str, tags: set[str]) -> list[str]:
    """Move untagged version directories into changelog.d/<target>."""
    fragments = ROOT / "changelog.d"
    moved = []
    newest = max(tags, key=key) if tags else "0.0.0"
    destination = fragments / target
    for directory in sorted(fragments.iterdir()) if fragments.is_dir() else []:
        name = directory.name
        if not directory.is_dir() or not VERSION.fullmatch(name):
            continue
        if name == target or name in tags or key(name) <= key(newest):
            continue
        for path in sorted(directory.iterdir()):
            if path.name in IGNORED:
                continue
            landing = destination / path.name
            if landing.exists():
                raise SystemExit(
                    "changelog.d/{}/{} and changelog.d/{}/{} share a name".format(
                        name, path.name, target, path.name
                    )
                )
            git_mv(path, landing)
        leftovers = [path for path in directory.iterdir() if path.name not in IGNORED]
        if leftovers:
            raise SystemExit("changelog.d/{} still holds {}".format(name, leftovers))
        for path in directory.iterdir():
            path.unlink()
        directory.rmdir()
        moved.append(name)
    return moved


def drop_untagged(tags: set[str]) -> list[str]:
    """Remove CHANGELOG.md sections newer than the newest tag.

    Older untagged sections are history from before releases were tagged,
    and stay."""
    changelog = ROOT / "CHANGELOG.md"
    if not changelog.is_file():
        return []
    text = changelog.read_text(encoding="utf-8")
    heads = list(SECTION.finditer(text))
    newest = max(tags, key=key) if tags else "0.0.0"
    dropped = []
    pieces = []
    last = 0
    for index, head in enumerate(heads):
        version = head.group(1)
        end = heads[index + 1].start() if index + 1 < len(heads) else len(text)
        if version in tags or key(version) <= key(newest):
            continue
        pieces.append(text[last : head.start()])
        last = end
        dropped.append(version)
    pieces.append(text[last:])
    if dropped:
        changelog.write_text("".join(pieces), encoding="utf-8")
    return dropped


def refresh(closed: set[str], tags: set[str]) -> list[str]:
    """Render each closed series again as of its newest tagged release."""
    if not closed:
        return []
    script = ROOT / "docs" / "check_changelog.py"
    if not script.is_file():
        return []
    spec = importlib.util.spec_from_file_location("check_changelog", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    errors = []
    for name in sorted(closed):
        page = ROOT / "docs" / "orgmode" / "reference" / "release-{}.org".format(name)
        released = [version for version in tags if series(version) == name]
        if not page.is_file() or not released:
            continue
        newest = max(released, key=key)
        errors.extend(module.refresh_series(newest))
        print("rendered the {} series as of {}".format(name, newest))
    return errors


def main(argv: list[str]) -> int:
    if len(argv) != 1 or VERSION.fullmatch(argv[0]) is None:
        print("usage: scripts/retarget_release.py X.Y.Z", file=sys.stderr)
        return 2
    target = argv[0]
    tags = tagged()
    if target in tags:
        print("v{} is already tagged".format(target), file=sys.stderr)
        return 1
    moved = move_staged(target, tags)
    dropped = drop_untagged(tags)
    for name in moved:
        print("moved changelog.d/{} into changelog.d/{}".format(name, target))
    for name in dropped:
        print("dropped the untagged CHANGELOG.md section [{}]".format(name))
    closed = {series(name) for name in moved + dropped} - {series(target)}
    errors = refresh(closed, tags)
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
