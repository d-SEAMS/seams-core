#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Fail if a release compile command's last -O flag is not the one Meson set.

Meson writes its optimization flag first and appends CFLAGS, CXXFLAGS,
FFLAGS, and CPPFLAGS after it. The last whole-token -O flag is the one
the compiler uses. A per-target override (optimization=0 on the -O0
probe) is its own configured level: the first and last -O tokens match
each other and differ from the project level. -Wl,-O2 is not an -O token.
"""

from __future__ import annotations

import json
import shlex
import sys
from pathlib import Path

from strip_compiler_opt_flags import opt_tokens, self_check

_SOURCE_SUFFIXES = {
    ".c",
    ".cc",
    ".cp",
    ".cxx",
    ".cpp",
    ".c++",
    ".C",
    ".f",
    ".for",
    ".ftn",
    ".f90",
    ".f95",
    ".f03",
    ".f08",
    ".F",
    ".FOR",
    ".FTN",
    ".F90",
    ".F95",
    ".F03",
    ".F08",
}

_LEVEL_FLAG = {
    "0": "-O0",
    "1": "-O1",
    "2": "-O2",
    "3": "-O3",
    "g": "-Og",
}


def _option(build: Path, name: str):
    info = build / "meson-info" / "intro-buildoptions.json"
    if not info.is_file():
        raise SystemExit(f"release optimization flags: no {info}")
    for row in json.loads(info.read_text(encoding="utf-8")):
        if row.get("name") == name:
            return row.get("value")
    raise SystemExit(f"release optimization flags: build option {name} is missing")


def _compiler_id(build: Path) -> str:
    info = build / "meson-info" / "intro-compilers.json"
    if not info.is_file():
        return ""
    data = json.loads(info.read_text(encoding="utf-8"))
    host = data.get("host") or {}
    for lang in ("c", "cpp", "fortran"):
        row = host.get(lang) or {}
        ident = row.get("id")
        if ident:
            return str(ident)
    return ""


def flag_for_level(level: str, compiler_id: str) -> str | None:
    if level == "plain":
        return None
    if level == "s":
        if compiler_id in {"clang", "clang-cl", "llvm"}:
            return "-Oz"
        return "-Os"
    if level not in _LEVEL_FLAG:
        raise SystemExit(f"release optimization flags: unknown optimization {level}")
    return _LEVEL_FLAG[level]


def _command_tokens(entry: dict) -> list[str]:
    command = entry.get("command")
    if isinstance(command, str) and command:
        return shlex.split(command)
    arguments = entry.get("arguments")
    if isinstance(arguments, list):
        return [str(token) for token in arguments]
    return []


def _is_compiled_source(path: str) -> bool:
    return Path(path).suffix in _SOURCE_SUFFIXES


# The one target this project builds at -O0 on purpose: the archive the
# ylmAdd8 link probe checks (src/meson.build sets optimization=0).
_DELIBERATE_O0 = "libylm_o0_probe.a.p"


def project_o0_sources(commands_path: Path) -> list[str]:
    """Compiled sources whose last -O flag is -O0, outside the known probe.

    The ylm probe is a per-target override at -O0, so it is not the
    project's level. Any other source that ends on -O0 is.
    """
    entries = json.loads(Path(commands_path).read_text(encoding="utf-8"))
    found = []
    for entry in entries:
        source = str(entry.get("file") or "")
        if not _is_compiled_source(source):
            continue
        if _DELIBERATE_O0 in str(entry.get("output") or ""):
            continue
        flags = opt_tokens(_command_tokens(entry))
        if flags and flags[-1] == "-O0":
            found.append(source)
    return found


def check(build: Path) -> int:
    self_check()
    buildtype = _option(build, "buildtype")
    if buildtype != "release":
        print(f"release optimization flags: not a release build ({buildtype})")
        return 0
    level = str(_option(build, "optimization"))
    expected = flag_for_level(level, _compiler_id(build))
    commands_path = build / "compile_commands.json"
    if not commands_path.is_file():
        print(f"release optimization flags: no {commands_path}", file=sys.stderr)
        return 1
    entries = json.loads(commands_path.read_text(encoding="utf-8"))
    checked = 0
    overrides: dict[str, int] = {}
    mismatches: list[str] = []
    for entry in entries:
        source = str(entry.get("file") or "")
        if not _is_compiled_source(source):
            continue
        flags = opt_tokens(_command_tokens(entry))
        checked += 1
        if expected is None:
            if flags:
                mismatches.append(f"FAIL {source} last={flags[-1]} configured=none")
            continue
        if not flags:
            mismatches.append(f"FAIL {source} last=missing configured={expected}")
            continue
        configured = flags[0]
        last = flags[-1]
        if last != configured:
            mismatches.append(f"FAIL {source} last={last} configured={configured}")
            continue
        if configured != expected:
            overrides[configured] = overrides.get(configured, 0) + 1
    override_text = ",".join(f"{flag}:{count}" for flag, count in sorted(overrides.items()))
    if not override_text:
        override_text = "none"
    print(
        "release optimization flags: "
        + ("fail" if mismatches else "ok")
    )
    print(f"buildtype=release optimization={level} expected={expected or 'none'}")
    print(f"commands={checked} mismatched={len(mismatches)} overrides={override_text}")
    for line in mismatches[:20]:
        print(line)
    if len(mismatches) > 20:
        print(f"... {len(mismatches) - 20} more")
    if checked == 0:
        print("release optimization flags: no C, C++, or Fortran compile commands", file=sys.stderr)
        return 1
    return 1 if mismatches else 0


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print("usage: check_release_opt_flags.py BUILDDIR", file=sys.stderr)
        return 2
    return check(Path(argv[1]))


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
