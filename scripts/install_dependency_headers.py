#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Install the public headers of a dependency bundled into libyodaLib."""

import os
from pathlib import Path
from shutil import copy2
import sys


def main():
    source, includedir, *headers = sys.argv[1:]
    destination = Path(includedir)
    if destination.is_absolute():
        destdir = os.environ.get("DESTDIR")
        if destdir:
            destination = Path(destdir).joinpath(*destination.parts[1:])
    else:
        destination = Path(os.environ["MESON_INSTALL_DESTDIR_PREFIX"]) / destination
    destination.mkdir(parents=True, exist_ok=True)
    for header in headers:
        copy2(Path(source) / header, destination / header)


if __name__ == "__main__":
    main()
