#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""libyodaLib exports no symbol of the Rust archives it links.

Usage: rust_symbols.py <libyodaLib.so>

Exit 0 when it exports none, 1 otherwise, and 77 (a meson skip) when
neither nm nor readelf can list the library's exports.
"""

import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import capi_symbols  # noqa: E402

# Current Rust names start with _R, legacy names end in a 64-bit hash.
RUST = re.compile(r"_R.*|_ZN.*17h[0-9a-f]{16}E")


def main(argv):
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    exports = capi_symbols.exported(argv[1])
    if exports is None:
        print("neither nm nor readelf found; libyodaLib exports not checked", file=sys.stderr)
        return capi_symbols.SKIP
    rust = [name for name in exports if RUST.fullmatch(name)]
    if rust:
        print("exported by libyodaLib, private to Rust:\n" + "\n".join(rust[:20]), file=sys.stderr)
        print("{} in all; see src/libyodaLib.map".format(len(rust)), file=sys.stderr)
        return 1
    print("rust symbols ok ({} exports, none from Rust)".format(len(exports)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
