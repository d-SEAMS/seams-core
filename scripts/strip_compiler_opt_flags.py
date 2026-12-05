#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Remove whole-token compiler -O flags from language flag variables.

Conda-forge compiler activation appends -O2 to CFLAGS, CXXFLAGS, FFLAGS,
FORTRANFLAGS, and CPPFLAGS. Meson places those variables after its own
optimization flag, so the toolchain level wins. -Wl,-O2 and
-D_FORTIFY_SOURCE=2 are different tokens and stay.
"""

from __future__ import annotations

import os
import shlex
import sys

FLAG_VARS = (
    "CFLAGS",
    "CXXFLAGS",
    "OBJCFLAGS",
    "OBJCXXFLAGS",
    "FFLAGS",
    "FCFLAGS",
    "FORTRANFLAGS",
    "CPPFLAGS",
    "DEBUG_CFLAGS",
    "DEBUG_CXXFLAGS",
    "DEBUG_OBJCFLAGS",
    "DEBUG_OBJCXXFLAGS",
    "DEBUG_FFLAGS",
    "DEBUG_FCFLAGS",
    "DEBUG_FORTRANFLAGS",
    "DEBUG_CPPFLAGS",
)

_OPT_REST = {"", "0", "1", "2", "3", "s", "z", "g", "fast"}


def is_opt_token(token: str) -> bool:
    return token.startswith("-O") and token[2:] in _OPT_REST


def opt_tokens(tokens: list[str]) -> list[str]:
    return [token for token in tokens if is_opt_token(token)]


def strip_flags(text: str) -> str:
    try:
        tokens = shlex.split(text, posix=True)
    except ValueError:
        tokens = text.split()
    return shlex.join(token for token in tokens if not is_opt_token(token))


def apply(env: dict[str, str] | None = None) -> dict[str, str]:
    target = os.environ if env is None else env
    for name in FLAG_VARS:
        if name in target:
            target[name] = strip_flags(target[name])
    return target


def self_check() -> None:
    sample = (
        "-march=nocona -O2 -D_FORTIFY_SOURCE=2 -Wl,-O2 -Ofast -Og "
        "-fopenmp -O3 -O -DNDEBUG"
    )
    got = strip_flags(sample)
    want = "-march=nocona -D_FORTIFY_SOURCE=2 -Wl,-O2 -fopenmp -DNDEBUG"
    if got != want:
        raise SystemExit(f"strip self-check failed: {got}")
    quoted = strip_flags('-O2 -DNAME="a b" -isystem "/p q"')
    if quoted != "'-DNAME=a b' -isystem '/p q'" or strip_flags(quoted) != quoted:
        raise SystemExit(f"quote self-check failed: {quoted}")
    if opt_tokens(shlex.split(sample)) != ["-O2", "-Ofast", "-Og", "-O3", "-O"]:
        raise SystemExit("opt token self-check failed")


def main(argv: list[str]) -> int:
    if len(argv) == 2 and argv[1] == "--self-check":
        self_check()
        return 0
    if len(argv) == 2 and argv[1] == "--apply":
        apply()
        return 0
    if len(argv) == 3 and argv[1] == "--strip-value":
        sys.stdout.write(strip_flags(argv[2]))
        return 0
    sys.stderr.write(
        "usage: strip_compiler_opt_flags.py --strip-value TEXT | --apply | --self-check\n"
    )
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
