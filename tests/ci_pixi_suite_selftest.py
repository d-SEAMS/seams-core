#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""What scripts/ci_pixi_suite.sh makes of the ways a suite can end.

The script runs in a tree of its own, with stand-ins for the programs that
fetch, build and test. Meson's stand-in runs one test under the wrapper it
gets and reports what a case asks for.
"""

from __future__ import annotations

import os
import shutil
import signal
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from host_tool_env import without_asan_preload  # noqa: E402

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"

STAND_INS = {
    "bin/pixi": 'case "$*" in "run -e cycles "*) echo python3 ;; esac\n',
    "bin/ninja": "exit 0\n",
    "bin/meson": (
        "case $1 in\n"
        "  setup) mkdir -p build ;;\n"
        "  test)\n"
        "    for wrapper; do :; done\n"
        '    eval "$wrapper sh scripts/one_test.sh"\n'
        '    printf "%s" "$SUITE_REPORT"\n'
        '    exit "$SUITE_STATUS" ;;\n'
        "esac\n"
    ),
    "scripts/one_test.sh": 'for name in $SUITE_LEAVES; do mkdir "$TMPDIR/$name"; done\n',
    "scripts/fetch_lammps_headers.sh": 'mkdir -p "$1/src" && cd "$1/src" && pwd\n',
    "scripts/install_pydseamslib.sh": "exit 0\n",
}


def report(*skipped: str, **counts: int) -> str:
    """The lines Meson prints for skipped tests, and its counts."""
    lines = [f" 1/9 seams-core:{name}      SKIP    0.03s   exit status 77\n" for name in skipped]
    totals = {"Ok": 1, "Fail": 0, **counts}
    lines += [f"{name.replace('_', ' ') + ':':<20}{count:<4}\n" for name, count in totals.items()]
    return "".join(lines)


# The suite, its report, the status of Meson, what its one test leaves in the
# temporary directory, and the refusal of the script.
CASES = [
    ("passes", report(), 0, "", None),
    ("skips a test", report("capi_abi", Skipped=1), 0, "", "skipped=capi_abi"),
    ("skips two tests", report("pin_host", "capi_abi", Skipped=2), 0, "", "skipped=pin_host, capi_abi"),
    ("has a failed test", report(Fail=1), 1, "", "failed=1"),
    ("has a test over its time limit", report(Timeout=1), 1, "", "failed=1"),
    ("passes where a failure is expected", report(Unexpected_Pass=1), 1, "", "failed=1"),
    ("ends with Meson", "", 139, "", ""),
    ("leaves a directory", report(), 0, "frames-1", "frames-1: sh scripts/one_test.sh"),
    ("leaves nothing again", report(), 0, "", None),
]

# How a test ends, and the exit status that Meson gets for it.
ENDS = [("exit 0", 0), ("exit 77", 77), ("kill -TERM $$", 128 + signal.SIGTERM)]


def stage(tree: Path) -> None:
    """The script and what it reads in TREE, and its programs in TREE/bin."""
    for name in ("bin", "scripts", "prefix", "tmp"):
        (tree / name).mkdir()
    for name in (
        "ci_pixi_suite.sh",
        "own_tmpdir.py",
        "strip_compiler_opt_flags.sh",
        "strip_compiler_opt_flags.py",
    ):
        shutil.copy(SCRIPTS / name, tree / "scripts" / name)
    for name, body in STAND_INS.items():
        (tree / name).write_text("#!/bin/sh\n" + body, encoding="utf-8")
        (tree / name).chmod(0o755)


def main() -> int:
    wrong = 0
    with tempfile.TemporaryDirectory(prefix="seams-ci-suite-") as tmp:
        tree = Path(tmp)
        stage(tree)
        env = without_asan_preload()
        for name in ("SEAMS_MESON_ARGS", "RUNNER_TEMP"):
            env.pop(name, None)
        env["CONDA_PREFIX"] = str(tree / "prefix")
        env["PATH"] = os.pathsep.join([str(tree / "bin"), env["PATH"]])
        env["TMPDIR"] = str(tree / "tmp")
        for what, text, status, leaves, refusal in CASES:
            run = subprocess.run(
                ["sh", "scripts/ci_pixi_suite.sh"],
                cwd=tree,
                env={
                    **env,
                    "SUITE_REPORT": text,
                    "SUITE_STATUS": str(status),
                    "SUITE_LEAVES": leaves,
                },
                text=True,
                capture_output=True,
            )
            if refusal is None:
                right = run.returncode == 0
            else:
                right = run.returncode != 0 and refusal in run.stderr
            kept = os.listdir(env["TMPDIR"])
            if not right or kept:
                wrong += 1
                print(f"a suite that {what}: exit status {run.returncode}, left {kept}", file=sys.stderr)
                print(run.stdout + run.stderr, file=sys.stderr)
        wrapper = [sys.executable, str(SCRIPTS / "own_tmpdir.py"), str(tree / "left")]
        for end, status in ENDS:
            run = subprocess.run([*wrapper, "sh", "-c", end], env=env)
            kept = os.listdir(env["TMPDIR"])
            if run.returncode != status or kept:
                wrong += 1
                print(f"a test with {end}: exit status {run.returncode}, left {kept}", file=sys.stderr)
    return 1 if wrong else 0


if __name__ == "__main__":
    raise SystemExit(main())
