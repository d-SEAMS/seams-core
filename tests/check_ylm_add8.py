#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Every harmonic kernel that steinhardt_parallel.cpp calls is in the library.

A compiler at -O0 keeps a call behind a flag that is constant false, so a
debug link fails when the kernel is built on some machines only. ylmAdd8 was
such a kernel. The archive named here is steinhardt_parallel.cpp at -O0, and
the library must define each seams::ylm function the archive leaves undefined.
"""

import subprocess
import sys


def symbols(*command):
    done = subprocess.run(["nm", *command], check=False, capture_output=True, text=True)
    if done.returncode != 0:
        sys.stderr.write(done.stderr)
        sys.exit("nm failed on {}".format(command[-1]))
    return {line.split()[-1] for line in done.stdout.splitlines() if "5seams3ylm" in line}


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: check_ylm_add8.py ARCHIVE LIBRARY")
    needed = symbols("-u", sys.argv[1])
    if not needed:
        sys.exit("the archive calls no seams::ylm function")
    # Apple's nm spells the defined-symbol filter -U.
    defined = "-U" if sys.platform == "darwin" else "--defined-only"
    missing = sorted(needed - symbols(defined, sys.argv[2]))
    if missing:
        sys.stderr.write("\n".join(missing) + "\n")
        sys.exit("the library lacks a harmonic kernel that the archive calls at -O0")
    print("the library defines the {} harmonic kernels called at -O0".format(len(needed)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
