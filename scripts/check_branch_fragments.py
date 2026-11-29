#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Require a changelog fragment for changes since develop.

``towncrier check`` compares with origin/main. develop's CHANGELOG.md
differs from origin/main, so that command exits 0 with "Checks SKIPPED"
and never looks at fragments. This compares with origin/develop (or
develop) and still fails when the diff has no fragment, including when
the only edit is CHANGELOG.md. A fragment is a news file at the top of
changelog.d or in a version directory.
"""

from __future__ import annotations

import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FRAGMENT = re.compile(
    r"^(?:\+[A-Za-z0-9][A-Za-z0-9.-]*|[0-9]+)\."
    r"(?:added|changed|deprecated|removed|fixed|security)\.md$"
)


def git(repo: Path, *args: str, check: bool = True) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["git", "-C", str(repo), *args],
        check=check,
        capture_output=True,
        text=True,
    )


def resolve_base(repo: Path) -> str | None:
    for ref in ("origin/develop", "develop"):
        if git(repo, "rev-parse", "--verify", "--quiet", ref, check=False).returncode == 0:
            return ref
    return None


def is_fragment(path: str) -> bool:
    return path.startswith("changelog.d/") and FRAGMENT.fullmatch(Path(path).name) is not None


def check_diff(repo: Path) -> int:
    base = resolve_base(repo)
    if base is None:
        print("no develop ref to compare fragments against", file=sys.stderr)
        return 1
    changed = [
        line
        for line in git(repo, "diff", "--name-only", "{}...HEAD".format(base)).stdout.splitlines()
        if line
    ]
    if not changed:
        print("no changes against {}".format(base))
        return 0
    fragments = [path for path in changed if is_fragment(path)]
    if not fragments:
        print("no changelog fragment in the changes against {}".format(base), file=sys.stderr)
        return 1
    print("fragment check ran against {}: {} fragment(s)".format(base, len(fragments)))
    return 0


def commit(repo: Path, message: str) -> None:
    git(repo, "add", ".")
    git(repo, "commit", "-q", "-m", message)


def selftest() -> int:
    with tempfile.TemporaryDirectory(prefix="seams-fragments-") as tmp:
        repo = Path(tmp)
        git(repo, "init", "-q", "-b", "develop")
        (repo / "README.md").write_text("readme\n", encoding="utf-8")
        (repo / "CHANGELOG.md").write_text("old\n", encoding="utf-8")
        commit(repo, "base")
        git(repo, "checkout", "-q", "-b", "feature")
        (repo / "src.txt").write_text("code\n", encoding="utf-8")
        commit(repo, "code")
        if check_diff(repo) == 0:
            print("a code change without a fragment passed", file=sys.stderr)
            return 1
        (repo / "changelog.d").mkdir()
        (repo / "changelog.d" / "+note.fixed.md").write_text("A note.\n", encoding="utf-8")
        commit(repo, "note")
        if check_diff(repo) != 0:
            print("a fragment in the diff was rejected", file=sys.stderr)
            return 1
        git(repo, "checkout", "-q", "-b", "notes", "develop")
        (repo / "CHANGELOG.md").write_text("new section\n", encoding="utf-8")
        commit(repo, "changelog")
        if check_diff(repo) == 0:
            print("a changelog edit passed without a fragment", file=sys.stderr)
            return 1
        version = repo / "changelog.d" / "2.14.4"
        version.mkdir(parents=True)
        (version / "+kept.fixed.md").write_text("Kept.\n", encoding="utf-8")
        commit(repo, "version fragment")
        if check_diff(repo) != 0:
            print("a version-directory fragment was ignored", file=sys.stderr)
            return 1
    print("fragment check fails without a fragment and reads a version directory")
    return 0


def main(argv: list[str]) -> int:
    if argv == ["--selftest"]:
        return selftest()
    if argv:
        print("usage: scripts/check_branch_fragments.py [--selftest]", file=sys.stderr)
        return 2
    code = check_diff(ROOT)
    if code != 0:
        return code
    sys.path.insert(0, str(ROOT / "docs"))
    import check_towncrier

    return check_towncrier.main()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
