#!/usr/bin/env python3
"""Place missing Doxyrest anchors in the API pages that own them.

Doxygen gives some enums and functions a group member id. Doxyrest links
that id from signatures and prose, and the group page does not emit the
anchor. The owning API page carries the target and the declaration's
brief description from Doxygen.
"""

from __future__ import annotations

import re
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path


def local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def text_of(el: ET.Element | None) -> str:
    if el is None:
        return ""
    parts = [t.strip() for t in el.itertext() if t and t.strip()]
    return " ".join(parts)


def main() -> int:
    source = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
    api = source / "api"
    xml_dir = source / "xml"
    if not api.is_dir() or not xml_dir.is_dir():
        print("doxyrest_targets: need api/ and xml/ under", source, file=sys.stderr)
        return 1

    ref_re = re.compile(r":ref:`[^`<]*<doxid-([^>]+)>`")
    explicit_re = re.compile(r"^\.\.\s+_doxid-([^:\s]+):", re.M)
    target_re = re.compile(r":target:`[^`<]*<doxid-([^>]+)>`")

    refs: set[str] = set()
    defined: set[str] = set()
    owners: dict[str, Path] = {}
    for path in api.glob("*.rst"):
        if path.name == "generated_targets.rst":
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        refs.update(ref_re.findall(text))
        explicit = explicit_re.findall(text)
        defined.update(explicit)
        for ident in explicit:
            owners[ident] = path
        defined.update(target_re.findall(text))
    missing = sorted(refs - defined)

    info: dict[str, tuple[str, str]] = {}
    for xml_path in xml_dir.glob("*.xml"):
        try:
            root = ET.parse(xml_path).getroot()
        except ET.ParseError:
            continue
        for el in root.iter():
            if local(el.tag) not in ("memberdef", "compounddef", "enumvalue"):
                continue
            ident = el.get("id")
            if not ident or ident not in missing or ident in info:
                continue
            name = ""
            brief = ""
            for child in list(el):
                tag = local(child.tag)
                if tag == "qualifiedname" and child.text:
                    name = child.text.strip()
                elif tag == "name" and child.text and not name:
                    name = child.text.strip()
                elif tag == "title" and child.text and not name:
                    name = child.text.strip()
                elif tag == "briefdescription" and not brief:
                    brief = text_of(child)
            if not name:
                name = ident
            info[ident] = (name, brief)

    pages: dict[Path, list[str]] = defaultdict(list)
    for ident in missing:
        owner = owners.get(ident.rpartition("_1")[0])
        if owner is None or ident not in info:
            print(f"doxyrest_targets: no declaration or owning page for {ident}", file=sys.stderr)
            return 1
        name, brief = info[ident]
        pages[owner].extend([f".. _doxid-{ident}:", "", f"``{name}``", ""])
        if brief:
            pages[owner].extend([brief, ""])

    for path, lines in pages.items():
        contents = path.read_text(encoding="utf-8").rstrip()
        declarations = "\n".join(["Related declarations", "~~~~~~~~~~~~~~~~~~~~", "", *lines])
        path.write_text(f"{contents}\n\n{declarations}", encoding="utf-8")

    index = api / "index.rst"
    text = index.read_text(encoding="utf-8")
    cleaned = re.sub(r"(?m)^[\t ]+generated_targets\.rst[\t ]*\n", "", text)
    if cleaned != text:
        index.write_text(cleaned, encoding="utf-8")
    print(f"doxyrest_targets: {len(missing)} anchors")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
