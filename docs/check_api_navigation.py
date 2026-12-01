#!/usr/bin/env python3
"""Check that the generated reference stays within the site's API tree."""

import sys
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin, urlsplit


class ApiNavigation(HTMLParser):
    def __init__(self, page):
        super().__init__()
        self.page = page
        self.sidebar = False
        self.root_item = False
        self.problems = set()
        self.stylesheets = set()
        self.doxyyoda = False

    def handle_starttag(self, tag, attrs):
        attr = dict(attrs)
        if tag == "link" and attr.get("rel") == "stylesheet" and attr.get("href"):
            self.stylesheets.add(urlsplit(attr["href"]).path)
        if "grid-contents" in attr.get("class", "").split():
            self.doxyyoda = True
        if tag == "aside":
            self.sidebar = attr.get("id") == "lside"
        elif self.sidebar and tag == "li":
            self.root_item = "toctree-l1" in attr.get("class", "").split()
        elif tag == "a" and attr.get("href"):
            route = urlsplit(urljoin("/" + self.page, attr["href"]))
            if route.netloc:
                return
            path = route.path.rstrip("/").removesuffix(".html")
            if path == "/api/generated_targets":
                self.problems.add("links to the generated-targets redirect")
            elif self.sidebar and self.root_item and path.startswith("/api/") and path != "/api/index":
                self.problems.add(f"lists {path} at the top level of the site sidebar")

    def handle_endtag(self, tag):
        if tag == "aside":
            self.sidebar = False
        elif self.sidebar and tag == "li":
            self.root_item = False


def main():
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("build")
    reference = sorted((root / "api").glob("*.html"))
    if not any(path.name.lower() == "struct_gpu_footprint.html" for path in reference):
        print("Missing generated GpuFootprint reference page", file=sys.stderr)
        return 1
    pages = [root / "index.html", *reference]
    standalone = root / "api-cpp"
    theme = ApiNavigation("api-cpp/index.html")
    entry = standalone / "index.html"
    if entry.is_file():
        theme.feed(entry.read_text(encoding="utf-8"))
    stylesheet = standalone / "doxyYoda.min.css"
    failed = (
        not theme.doxyyoda
        or "doxyYoda.min.css" not in theme.stylesheets
        or not stylesheet.is_file()
        or not stylesheet.stat().st_size
    )
    if failed:
        print("Standalone API lacks the doxyYoda layout or stylesheet", file=sys.stderr)
    for file in pages:
        page = file.relative_to(root).as_posix()
        navigation = ApiNavigation(page)
        navigation.feed(file.read_text(encoding="utf-8"))
        for problem in sorted(navigation.problems):
            print(f"{page} {problem}", file=sys.stderr)
            failed = True
    if not failed:
        print(f"API navigation OK across {len(pages)} pages")
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
