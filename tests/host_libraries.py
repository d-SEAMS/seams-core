# Copyright (c) d-SEAMS developers
"""Start a test again with library folders of the host, for OVITO.

The Qt of OVITO looks up libGL by name. On Debian and Ubuntu that library is
in a folder that a Python of another package manager does not search.
"""

from __future__ import annotations

import os
import subprocess
import sys
from collections.abc import Sequence

RESTARTED = "SEAMS_OVITO_LIBS"


def restart_with(folders: Sequence[str]) -> None:
    """Run this script again with FOLDERS first in LD_LIBRARY_PATH.

    The call returns when there is no folder, when the script has restarted
    before, and when this Python does not start with that path. The last is a
    Python with its own C library, such as the one from Nix: the folder of the
    host has another C library in it.
    """
    if not folders or os.environ.get(RESTARTED) == "1":
        return
    env = dict(os.environ)
    current = env.get("LD_LIBRARY_PATH", "")
    env["LD_LIBRARY_PATH"] = ":".join([*folders, *([current] if current else [])])
    env[RESTARTED] = "1"
    env.setdefault("QT_QPA_PLATFORM", "offscreen")
    # The output counts, because LeakSanitizer changes the exit status.
    probe = subprocess.run(
        [sys.executable, "-c", "print('started')"],
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
    )
    if b"started" in probe.stdout:
        os.execve(sys.executable, [sys.executable, *sys.argv], env)
