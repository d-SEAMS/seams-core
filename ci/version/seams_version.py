"""Release version for cog snippets, read from meson.build.

Meson's rewriter updates the project version in meson.build. Every copy
listed in ci/version/files.txt is regenerated from it:

    pixi run --frozen -e version release-cog
    pixi run --frozen -e version version-drift

Call cogapp through ``python -m cogapp``, because cocogitto also installs
a ``cog`` executable.
"""

import importlib.util
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _read_version(text: str) -> str:
    """Use the shared reader when this tree has it, including ``version :``."""
    script = ROOT / "scripts" / "project_version.py"
    if script.is_file():
        spec = importlib.util.spec_from_file_location("project_version", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module.read_project_version(text)
    start = text.find("project(")
    if start < 0:
        raise RuntimeError("meson.build has no project version")
    depth = 0
    end = None
    for index in range(start, len(text)):
        char = text[index]
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
            if depth == 0:
                end = index + 1
                break
    if end is None:
        raise RuntimeError("meson.build has no project version")
    match = re.search(r"version\s*:\s*'([0-9]+\.[0-9]+\.[0-9]+)'", text[start:end])
    if match is None:
        raise RuntimeError("meson.build has no project version")
    return match.group(1)


VERSION = _read_version((ROOT / "meson.build").read_text(encoding="utf-8"))

_DATE = re.compile(r'^date-released:\s*"?(\d{4}-\d{2}-\d{2})"?', re.MULTILINE)
_date_match = _DATE.search((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
if _date_match is None:
    raise RuntimeError("CITATION.cff has no release date")

RELEASE_DATE = os.environ.get("SEAMS_RELEASE_DATE", _date_match.group(1))
if re.fullmatch(r"\d{4}-\d{2}-\d{2}", RELEASE_DATE) is None:
    raise RuntimeError("SEAMS_RELEASE_DATE must be YYYY-MM-DD")
