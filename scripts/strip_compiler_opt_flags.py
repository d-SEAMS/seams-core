#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Remove whole-token compiler -O flags from language flag variables.

Conda-forge compiler activation appends -O2 to CFLAGS, CXXFLAGS, FFLAGS,
FORTRANFLAGS, and CPPFLAGS. Meson places those variables after its own
optimization flag, so the toolchain level wins. -Wl,-O2 is a different
token and stays.

The activation's -D_FORTIFY_SOURCE travels with its -O flag, and glibc
warns about a FORTIFY define without optimization; under -Werror that
warning stops an unoptimized build. A variable that loses an -O flag
therefore also loses its FORTIFY define, and the level it asked for is
reported through SEAMS_FORTIFY_SOURCE so an optimized build can put it
back (meson.build does). A FORTIFY define with no -O flag was the
caller's own and stays.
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
_FORTIFY = "-D_FORTIFY_SOURCE"
FORTIFY_VAR = "SEAMS_FORTIFY_SOURCE"


def is_opt_token(token: str) -> bool:
    return token.startswith("-O") and token[2:] in _OPT_REST


def is_fortify_token(token: str) -> bool:
    return token == _FORTIFY or token.startswith(_FORTIFY + "=")


def fortify_level(token: str) -> str:
    name, sep, level = token.partition("=")
    return level if sep and level else "2"


def opt_tokens(tokens: list[str]) -> list[str]:
    return [token for token in tokens if is_opt_token(token)]


def split_flags(text: str) -> list[str]:
    try:
        return shlex.split(text, posix=True)
    except ValueError:
        return text.split()


def strip_flags(text: str, levels: dict[str, str] | None = None) -> str:
    """Drop -O tokens and the FORTIFY define that came with them.

    ``levels`` collects the FORTIFY level of every define removed here, so
    a caller can restore the highest one for an optimized build. A value
    with no -O token comes back exactly as it was, so a caller can compare
    for a change without re-quoting flags it did not touch.
    """
    tokens = split_flags(text)
    if not opt_tokens(tokens):
        return text
    kept = []
    for token in tokens:
        if is_opt_token(token):
            continue
        if is_fortify_token(token):
            level = fortify_level(token)
            if levels is not None:
                levels[FORTIFY_VAR] = max(levels.get(FORTIFY_VAR, "0"), level)
            continue
        kept.append(token)
    return shlex.join(kept)


def apply(env: dict[str, str] | None = None) -> dict[str, str]:
    target = os.environ if env is None else env
    levels: dict[str, str] = {}
    for name in FLAG_VARS:
        if name in target:
            target[name] = strip_flags(target[name], levels)
    if FORTIFY_VAR in levels and FORTIFY_VAR not in target:
        target[FORTIFY_VAR] = levels[FORTIFY_VAR]
    return target


def exports(env: dict[str, str] | None = None) -> list[str]:
    """Shell assignments for the variables ``apply`` changes, in this process."""
    source = os.environ if env is None else env
    levels: dict[str, str] = {}
    lines = []
    for name in FLAG_VARS:
        if name not in source:
            continue
        stripped = strip_flags(source[name], levels)
        if stripped != source[name]:
            lines.append("{}={}".format(name, shlex.quote(stripped)))
            lines.append("export {}".format(name))
    if FORTIFY_VAR in levels and FORTIFY_VAR not in source:
        lines.append("{}={}".format(FORTIFY_VAR, shlex.quote(levels[FORTIFY_VAR])))
        lines.append("export {}".format(FORTIFY_VAR))
    return lines


def self_check() -> None:
    sample = (
        "-march=nocona -O2 -D_FORTIFY_SOURCE=2 -Wl,-O2 -Ofast -Og "
        "-fopenmp -O3 -O -DNDEBUG"
    )
    levels: dict[str, str] = {}
    got = strip_flags(sample, levels)
    want = "-march=nocona -Wl,-O2 -fopenmp -DNDEBUG"
    if got != want:
        raise SystemExit(f"strip self-check failed: {got}")
    if levels.get(FORTIFY_VAR) != "2":
        raise SystemExit(f"fortify level self-check failed: {levels}")
    quoted = strip_flags('-O2 -DNAME="a b" -isystem "/p q"')
    if quoted != "'-DNAME=a b' -isystem '/p q'" or strip_flags(quoted) != quoted:
        raise SystemExit(f"quote self-check failed: {quoted}")
    # Nothing to strip: the value is returned byte for byte.
    plain = '-DNAME="a b"  -isystem "/p q"'
    if strip_flags(plain) != plain:
        raise SystemExit(f"untouched self-check failed: {strip_flags(plain)}")
    # No -O to remove: a FORTIFY define on its own is the caller's, and stays.
    keep_levels: dict[str, str] = {}
    keep = strip_flags("-DNDEBUG -D_FORTIFY_SOURCE=3", keep_levels)
    if keep != "-DNDEBUG -D_FORTIFY_SOURCE=3" or keep_levels:
        raise SystemExit(f"fortify self-check failed: {keep} {keep_levels}")
    # The caller's level survives the round trip.
    lvl: dict[str, str] = {}
    if strip_flags("-O2 -D_FORTIFY_SOURCE=3", lvl) != "" or lvl.get(FORTIFY_VAR) != "3":
        raise SystemExit(f"fortify level 3 self-check failed: {lvl}")
    if opt_tokens(shlex.split(sample)) != ["-O2", "-Ofast", "-Og", "-O3", "-O"]:
        raise SystemExit("opt token self-check failed")


def main(argv: list[str]) -> int:
    if len(argv) == 2 and argv[1] == "--self-check":
        self_check()
        return 0
    if len(argv) == 2 and argv[1] == "--apply":
        apply()
        return 0
    if len(argv) == 2 and argv[1] == "--print-exports":
        for line in exports():
            print(line)
        return 0
    if len(argv) == 3 and argv[1] == "--strip-value":
        sys.stdout.write(strip_flags(argv[2]))
        return 0
    sys.stderr.write(
        "usage: strip_compiler_opt_flags.py"
        " --strip-value TEXT | --apply | --print-exports | --self-check\n"
    )
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
