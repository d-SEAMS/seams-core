#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""host_libraries.restart_with starts a script again only where Python starts.

A folder whose libc.so.6 is a text file stands for the folder of a host with
another C library: the loader of glibc stops at it, and Python does not start.
Another C library, and macOS, do not look for that name.
"""

from __future__ import annotations

import os
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
from host_libraries import RESTARTED  # noqa: E402

SCRIPT = """\
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
from host_libraries import RESTARTED, restart_with

restart_with(sys.argv[2:])
print(os.environ.get(RESTARTED, "0"), os.environ.get("LD_LIBRARY_PATH", ""))
"""


def expect(name: str, script: Path, folders: list[Path], restarted: bool) -> None:
    """Run SCRIPT with FOLDERS and compare what it prints at its end."""
    env = {key: value for key, value in os.environ.items() if key != RESTARTED}
    current = env.get("LD_LIBRARY_PATH", "")
    path = [str(folder) for folder in folders] if restarted else []
    want = "{} {}".format(int(restarted), ":".join([*path, *([current] if current else [])]))
    proc = subprocess.run(
        [sys.executable, str(script), str(TESTS), *map(str, folders)],
        env=env,
        capture_output=True,
        text=True,
    )
    if proc.stdout.strip() != want.strip():
        raise SystemExit(
            f"{name}: expected {want.strip()!r}, got {proc.stdout.strip()!r}, "
            f"exit status {proc.returncode}: {proc.stderr.strip()}"
        )


def main() -> None:
    with tempfile.TemporaryDirectory(prefix="seams-host-libraries-") as tmp:
        root = Path(tmp)
        script = root / "script.py"
        script.write_text(SCRIPT)
        usable, foreign = root / "usable", root / "foreign"
        usable.mkdir()
        foreign.mkdir()
        (foreign / "libc.so.6").write_text("no library\n")
        glibc = platform.libc_ver()[0] == "glibc"
        expect("no folder", script, [], restarted=False)
        expect("a usable folder", script, [usable], restarted=True)
        expect("a foreign C library", script, [foreign], restarted=not glibc)
    print("host_libraries self-test ok")


if __name__ == "__main__":
    main()
