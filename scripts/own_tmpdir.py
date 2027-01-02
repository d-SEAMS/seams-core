# Copyright (c) d-SEAMS developers
"""Run a test with an empty temporary directory of its own.

usage: own_tmpdir.py RECORD COMMAND [ARGS...]

The directory goes when the test ends. A test that leaves something there gets
a line in RECORD, with its command and the names. The exit status is the test's.
"""

import os
import shutil
import subprocess
import sys
import tempfile


def main(record, *command):
    root = tempfile.mkdtemp(prefix="seams-test-")
    status = subprocess.run(command, env={**os.environ, "TMPDIR": root}, check=False).returncode
    left = sorted(os.listdir(root))
    shutil.rmtree(root, ignore_errors=True)
    if left:
        with open(record, "a", encoding="utf-8") as lines:
            print(f"{', '.join(left)}: {' '.join(command)}", file=lines)
    # A shell gives a signal this status too, and Meson names the signal.
    return 128 - status if status < 0 else status


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
