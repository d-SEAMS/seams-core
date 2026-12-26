#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""scripts/retarget_release.py moves staged notes to the version being cut.

The fixture is a git tree tagged v1.4.2 whose next notes were staged as
1.4.3, with an untagged [1.4.3] section already rendered, and a historical
untagged [1.0.1] section from before releases were tagged. Cutting 1.5.0
must move the 1.4.3 fragments into changelog.d/1.5.0, drop [1.4.3], keep
[1.0.1] and [1.4.2], and leave the tagged 1.4.2 directory alone.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STAGED = "A fix staged under 1.4.3."
SHIPPED = "A fix shipped in 1.4.2."


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def git(tree: Path, *args: str) -> None:
    """Run git in the fixture with its own identity.

    A commit starts git's automatic maintenance in the background. A repack
    there writes into .git while the directory of the fixture is removed, and
    the removal fails.
    """
    subprocess.run(
        [
            "git",
            "-C",
            str(tree),
            "-c",
            "user.name=seams-test",
            "-c",
            "user.email=seams-test@invalid",
            "-c",
            "maintenance.auto=false",
            *args,
        ],
        check=True,
        capture_output=True,
    )


def run(tree: Path, version: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(tree / "scripts" / "retarget_release.py"), version],
        cwd=tree,
        text=True,
        capture_output=True,
    )


def fixture(tree: Path) -> None:
    shutil.copytree(ROOT / "scripts", tree / "scripts", dirs_exist_ok=True)
    write(tree / "changelog.d" / "1.4.2" / "+shipped.fixed.md", SHIPPED + "\n")
    write(tree / "changelog.d" / "1.4.3" / "+staged.fixed.md", STAGED + "\n")
    write(
        tree / "CHANGELOG.md",
        "# Changelog\n\n<!-- towncrier release notes start -->\n\n"
        "## [1.4.3] - 2026-01-02\n\n### Fixed\n\n- {}\n\n"
        "## [1.4.2] - 2026-01-01\n\n### Fixed\n\n- {}\n\n"
        "## [1.0.1] - 2020-01-01\n\n### Fixed\n\n- An early fix.\n".format(
            STAGED, SHIPPED
        ),
    )
    git(tree, "init", "-q")
    git(tree, "add", ".")
    git(tree, "commit", "-q", "-m", "fixture")
    git(tree, "tag", "-a", "-m", "fixture", "v1.4.2")


def main() -> int:
    problems = []
    with tempfile.TemporaryDirectory(prefix="seams-retarget-") as tmp:
        tree = Path(tmp)
        fixture(tree)
        ran = run(tree, "1.5.0")
        changelog = (tree / "CHANGELOG.md").read_text(encoding="utf-8")
        if ran.returncode != 0:
            problems.append("exit {}: {}".format(ran.returncode, ran.stderr.strip()))
        if not (tree / "changelog.d" / "1.5.0" / "+staged.fixed.md").is_file():
            problems.append("the 1.4.3 fragment is not in changelog.d/1.5.0")
        if (tree / "changelog.d" / "1.4.3").exists():
            problems.append("changelog.d/1.4.3 is still there")
        if not (tree / "changelog.d" / "1.4.2" / "+shipped.fixed.md").is_file():
            problems.append("the tagged 1.4.2 fragment moved")
        if "## [1.4.3]" in changelog:
            problems.append("the untagged [1.4.3] section is still in CHANGELOG.md")
        for kept in ("## [1.4.2]", "## [1.0.1]"):
            if kept not in changelog:
                problems.append("{} was dropped".format(kept))
        again = run(tree, "1.5.0")
        if (
            again.returncode != 0
            or (tree / "CHANGELOG.md").read_text(encoding="utf-8") != changelog
        ):
            problems.append("a second run changed the tree")
        tagged = run(tree, "1.4.2")
        if tagged.returncode == 0:
            problems.append("retargeting to the tagged 1.4.2 was accepted")
    with tempfile.TemporaryDirectory(prefix="seams-retarget-clash-") as tmp:
        tree = Path(tmp)
        fixture(tree)
        write(tree / "changelog.d" / "1.5.0" / "+staged.fixed.md", "Another note.\n")
        clash = run(tree, "1.5.0")
        if clash.returncode == 0 or "share a name" not in clash.stderr + clash.stdout:
            problems.append("a fragment name clash was not refused")
        if not (tree / "changelog.d" / "1.4.3" / "+staged.fixed.md").is_file():
            problems.append("a refused retarget still moved the fragment")
    if problems:
        print("\n".join(problems), file=sys.stderr)
        return 1
    print("retarget moves staged notes to the version being cut")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
