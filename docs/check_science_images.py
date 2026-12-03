#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Check that the HTML bundle embeds the generated science images."""

import re
import sys
from pathlib import Path
from urllib.parse import urlsplit

import discoverability as publication
from check_discoverability import _Page

SCIENCE_IMAGES = {
    "science/gallery.html": (
        "interface",
        "brine",
        "sh",
        "sii",
    ),
    "user/tutorials/paper-figures.html": (
        "gallery-interface",
        "gallery-brine",
        "gallery-nucleation",
        "gallery-rings",
        "overlay-web",
    ),
}


class SciencePage(_Page):
    def __init__(self):
        super().__init__()
        self.images = []

    def handle_starttag(self, tag, attrs):
        super().handle_starttag(tag, attrs)
        if self.article and tag == "img":
            src = dict(attrs).get("src")
            if src:
                self.images.append(src)


def science_image_problems(build):
    problems = []
    for route, expected in SCIENCE_IMAGES.items():
        page = build / route
        if not page.is_file():
            problems.append(f"{route} is missing")
            continue
        parser = SciencePage()
        parser.feed(page.read_text(encoding="utf-8"))
        sources = [urlsplit(src) for src in parser.images]
        for stem in expected:
            # Sphinx appends digits to duplicate basenames in _images.
            basename = re.compile(rf"{re.escape(stem)}\d*\.png")
            src = next(
                (url for url in sources if basename.fullmatch(Path(url.path).name)),
                None,
            )
            if src is None or src.scheme or src.netloc:
                problems.append(f"{route} does not embed a local {stem}.png")
                continue
            base = build if src.path.startswith("/") else page.parent
            image = base / src.path.lstrip("/")
            size = None
            if image.is_file():
                with image.open("rb") as stream:
                    header = stream.read(24)
                if len(header) == 24:
                    size = publication.png_size(header)
            if size is None or min(size) <= 1:
                problems.append(
                    f"{route} embeds missing or placeholder image {src.path}"
                )
    return problems


if __name__ == "__main__":
    problems = science_image_problems(Path(sys.argv[1]))
    if problems:
        raise SystemExit("\n".join(problems))
    print(f"Science images verified on {len(SCIENCE_IMAGES)} pages")
