#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Write seams_version.h for Doxygen from the Meson project version."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from project_version import read_project_version  # noqa: E402


def source_version(root=None):
    base = ROOT if root is None else Path(root)
    text = (base / "meson.build").read_text(encoding="utf-8")
    version = read_project_version(text)
    return version.split(".")


def main():
    try:
        major, minor, patch = source_version()
    except RuntimeError:
        print("meson project version is missing", file=sys.stderr)
        return 1
    version = "{}.{}.{}".format(major, minor, patch)
    dest = ROOT / "docs" / "source" / "doxygen-include"
    dest.mkdir(parents=True, exist_ok=True)
    number = (int(major) << 16) | (int(minor) << 8) | int(patch)
    body = (
        "#ifndef SEAMS_VERSION_H_\n"
        "#define SEAMS_VERSION_H_\n"
        "#define SEAMS_VERSION_MAJOR {major}\n"
        "#define SEAMS_VERSION_MINOR {minor}\n"
        "#define SEAMS_VERSION_PATCH {patch}\n"
        '#define SEAMS_VERSION_STRING "{version}"\n'
        "#define SEAMS_VERSION_NUMBER {number}\n"
        "#endif\n"
    ).format(major=major, minor=minor, patch=patch, version=version, number=number)
    (dest / "seams_version.h").write_text(body, encoding="utf-8")
    (dest / "Doxyfile_version.cfg").write_text(
        'PROJECT_NUMBER          = "v{}"\n'.format(version), encoding="utf-8"
    )
    (dest / "Doxyfile_version_plain.cfg").write_text(
        'PROJECT_NUMBER          = "{}"\n'.format(version), encoding="utf-8"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
