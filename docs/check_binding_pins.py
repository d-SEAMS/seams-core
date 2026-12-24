#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Compare docs/binding_pins.json with the newest release of every binding.

The language reference, the source archive and the Nix flake take the
bindings from that list. The lookup needs the network, so it runs in the
daily live check and not in the test suite.
"""

import json
import re
import subprocess
import sys
from pathlib import Path

PINS = Path(__file__).resolve().parent / "binding_pins.json"


def newest_release(listing):
    """Newest release tag and its commit in the output of ``git ls-remote --tags``.

    The line of an annotated tag names the tag object. The next line repeats
    the tag with ``^{}`` and names the commit.

    >>> newest_release(
    ...     "a1 refs/tags/v2.9.0\\n"
    ...     "b1 refs/tags/v2.20.1\\n"
    ...     "b2 refs/tags/v2.20.1^{}\\n"
    ...     "c1 refs/tags/v3.0.0-rc1\\n"
    ... )
    ('v2.20.1', 'b2')
    """
    releases = {}
    for line in listing.splitlines():
        commit, ref = line.split()
        match = re.fullmatch(r"refs/tags/(v(\d+)\.(\d+)\.(\d+))(?:\^\{\})?", ref)
        if match:
            releases[tuple(map(int, match.group(2, 3, 4)))] = (match.group(1), commit)
    return releases[max(releases)]


def main():
    pins = json.loads(PINS.read_text(encoding="utf-8"))
    errors = []
    for name, pin in pins.items():
        listing = subprocess.check_output(["git", "ls-remote", "--tags", pin["url"]], text=True)
        newest = newest_release(listing)
        listed = (pin["tag"], pin["rev"])
        if newest != listed:
            errors.append("{}: released {} {}, listed {} {}".format(name, *newest, *listed))
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    print("binding pins ok ({} releases)".format(len(pins)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
