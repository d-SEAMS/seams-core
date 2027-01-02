#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Render the current minor series' release notes and validate them.

changelog.d is the only source. The series is the major.minor of the
project version in meson.build. Top-level fragments are the base release
that has no version directory. changelog.d/<X.Y.Z> holds each later
release. A directory newer than meson.build can be staged before the
bump and is not part of the current notes. The rendering has one section
per release in the current series, newest first, and the newest heading
is the project version. The docs build writes
docs/source/reference/release-<series>-notes.rst. ``--check`` writes that
rendering to a temporary file instead and validates it.
"""

from __future__ import annotations

import importlib.util
import pathlib
import re
import sys
import tempfile
import tomllib

ROOT = pathlib.Path(__file__).resolve().parents[1]
CONFIG = ROOT / "towncrier.toml"
MINIMUM_FRAGMENTS = 100
IGNORED = {"README.md", ".gitkeep"}
CODE = re.compile(r"`([^`]+)`")
# A word with a last underscore is a link to the target of that name.
LINK = re.compile(r"(?:^|(?<=[\s'\"(\[{<\-/:]))[^\W_][\w.+:-]*_(?=$|[\s'\")\]}>\-/\\:.,;!?])", re.M)
VERSION_DIR = re.compile(r"^\d+\.\d+\.\d+$")
VERSION_RULE = "-"
TYPE_RULE = "~"


def read_config():
    data = tomllib.loads(CONFIG.read_text())
    towncrier = data.get("tool", {}).get("towncrier", {})
    directory = towncrier.get("directory")
    if not isinstance(directory, str) or not directory:
        raise ValueError("tool.towncrier.directory is missing")
    types = tuple(
        item.get("directory")
        for item in data.get("tool", {}).get("towncrier", {}).get("type", [])
        if isinstance(item.get("directory"), str)
    )
    if not types:
        raise ValueError("tool.towncrier.type is missing")
    prefix = towncrier.get("orphan_prefix")
    if not isinstance(prefix, str) or not prefix:
        raise ValueError("tool.towncrier.orphan_prefix is missing")
    headings = {
        item["directory"]: item.get("name", item["directory"].title())
        for item in data.get("tool", {}).get("towncrier", {}).get("type", [])
        if isinstance(item.get("directory"), str)
    }
    return ROOT / directory, types, prefix, headings


def project_version():
    """The release version, read the way docs/source/conf.py reads it."""
    script = ROOT / "scripts" / "project_version.py"
    spec = importlib.util.spec_from_file_location("project_version", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.project_version()


def version_key(version):
    return tuple(int(part) for part in version.split("."))


def minor_series(version):
    """The major.minor series of an X.Y.Z version."""
    major, minor, _patch = version.split(".")
    return "{}.{}".format(major, minor)


def series_base(version):
    """The .0 release of the series that contains ``version``."""
    return minor_series(version) + ".0"


def notes_paths(version):
    """Notes page and org page for the series that contains ``version``."""
    series = minor_series(version)
    notes = ROOT / "docs" / "source" / "reference" / "release-{}-notes.rst".format(series)
    page = ROOT / "docs" / "orgmode" / "reference" / "release-{}.org".format(series)
    return notes, page


def bind_series(version):
    """Point the module paths at the series that contains ``version``."""
    global NOTES, PAGE, SERIES, SERIES_BASE
    SERIES = minor_series(version)
    SERIES_BASE = series_base(version)
    NOTES, PAGE = notes_paths(version)


def changelog_headings(text):
    return re.findall(r"^## \[(\d+\.\d+\.\d+)\]", text, re.M)


def root_version(fragments_dir):
    """Version of the fragments that live at the top of changelog.d.

    Those files are the .0 release of the series that contains the oldest
    version directory already recorded in CHANGELOG.md, when that .0 release
    has no directory of its own.
    """
    changelog = ROOT / "CHANGELOG.md"
    released = set(changelog_headings(changelog.read_text(encoding="utf-8"))) if changelog.is_file() else set()
    versions = [
        path.name
        for path in fragments_dir.iterdir()
        if path.is_dir() and VERSION_DIR.fullmatch(path.name) and path.name in released
    ]
    if versions:
        base = series_base(min(versions, key=version_key))
        if not (fragments_dir / base).is_dir():
            return base
    return series_base(project_version())


def with_current(releases, version):
    """The release list, with the project version present even when it has no fragments."""
    if version and version not in releases:
        releases = sorted(set(releases) | {version}, key=version_key, reverse=True)
    return releases


def ensure_series_page(version):
    """Give the current series an org page whose title is the project version."""
    notes, page = notes_paths(version)
    title = "#+TITLE: {} release notes".format(version)
    include = ".. include:: {}".format(notes.name)
    if page.is_file():
        text = page.read_text(encoding="utf-8")
        text = re.sub(r"^#\+TITLE:.*$", title, text, count=1, flags=re.M)
        if include not in text:
            text = text.rstrip() + "\n\n#+begin_export rst\n{}\n#+end_export\n".format(include)
        page.write_text(text, encoding="utf-8")
        return
    page.parent.mkdir(parents=True, exist_ok=True)
    page.write_text(
        "\n".join(
            [
                title,
                "#+OPTIONS: toc:nil num:nil",
                "",
                "These notes describe the user-visible changes in this release.",
                "",
                "#+begin_export rst",
                include,
                "#+end_export",
                "",
            ]
        ),
        encoding="utf-8",
    )


def released_series():
    """Major.minor series recorded in CHANGELOG.md or a release-*.org page."""
    found = set()
    changelog = ROOT / "CHANGELOG.md"
    if changelog.is_file():
        for version in changelog_headings(changelog.read_text(encoding="utf-8")):
            found.add(minor_series(version))
    reference = ROOT / "docs" / "orgmode" / "reference"
    if reference.is_dir():
        for path in reference.glob("release-*.org"):
            match = re.fullmatch(r"release-(\d+\.\d+)\.org", path.name)
            if match:
                found.add(match.group(1))
    return found


def since_baseline(version):
    """The version the front page says this series changed since.

    A non-zero minor keeps the previous minor's .0 release. A new major has
    no previous minor, so the baseline is the newest released series below
    ``version``. No earlier series is an error, not a negative component.
    """
    major, minor, _patch = version.split(".")
    minor_number = int(minor)
    if minor_number > 0:
        return "{}.{}.0".format(major, minor_number - 1)
    current = version_key(series_base(version))
    prior = [series for series in released_series() if version_key(series + ".0") < current]
    if not prior:
        raise ValueError(
            "no earlier release series below {} for the since baseline".format(version)
        )
    newest = max(prior, key=lambda series: version_key(series + ".0"))
    return newest + ".0"


def link_series_page(version):
    """Name the current series once in the reference toctree and the front page.

    Returns a list of errors. The since baseline is never a negative version.
    A front page whose since clause does not match is an error.
    """
    try:
        baseline = since_baseline(version)
    except ValueError as exc:
        return [str(exc)]
    series = minor_series(version)
    entry = "release-{}".format(series)
    reference = ROOT / "docs" / "orgmode" / "reference" / "index.org"
    if reference.is_file():
        text = reference.read_text(encoding="utf-8")
        updated = text
        link = "[[file:{}.org][{} release notes]]".format(entry, version)
        row = re.compile(r"^(\| )\[\[file:{}\.org\]\[[^\]]*\]\]".format(re.escape(entry)), re.M)
        if row.search(updated):
            updated = row.sub(r"\1" + link, updated, count=1)
        else:
            lines = updated.splitlines()
            spot = None
            for index, line in enumerate(lines):
                if line.startswith("| [[file:release-"):
                    spot = index
            if spot is not None:
                lines.insert(
                    spot + 1,
                    "| {} | Changes in the {} series |".format(link, series),
                )
                updated = "\n".join(lines) + ("\n" if updated.endswith("\n") else "")
        needle = "   {}".format(entry)
        if needle not in updated.splitlines():
            lines = updated.splitlines()
            spot = None
            for index, line in enumerate(lines):
                if line.startswith("   release-"):
                    spot = index
            if spot is None:
                for index, line in enumerate(lines):
                    if line.startswith("   ../"):
                        spot = index - 1
                        break
            if spot is not None:
                lines.insert(spot + 1, needle)
                updated = "\n".join(lines) + ("\n" if updated.endswith("\n") else "")
        if updated != text:
            reference.write_text(updated, encoding="utf-8")
    front = ROOT / "docs" / "orgmode" / "index.org"
    if front.is_file():
        text = front.read_bytes().decode("utf-8")
        match = re.search(
            r"\[\[file:reference/release-\d+\.\d+\.org\]\[The [\d.]+ notes\]\]"
            r" are the changes(?:\r\n|\n|\r)since [\d.]+\.",
            text,
        )
        if match is None:
            return ["{} has no since clause to update".format(front.relative_to(ROOT).as_posix())]
        ending = re.search(r"\r\n|\n|\r", match.group(0)).group(0)
        sentence = (
            "[[file:reference/{}.org][The {} notes]] are the changes{}"
            "since {}."
        ).format(entry, version, ending, baseline)
        updated = text[: match.start()] + sentence + text[match.end() :]
        if updated != text:
            front.write_bytes(updated.encode("utf-8"))
    return []


def load_directory(directory, version, errors, found):
    for path in sorted(directory.iterdir()):
        if path.is_dir() and directory == FRAGMENTS:
            continue
        if not path.is_file():
            errors.append("{} is not a news fragment".format(path.relative_to(FRAGMENTS).as_posix()))
            continue
        if path.name in IGNORED:
            continue
        name = path.relative_to(FRAGMENTS).as_posix()
        if path.suffix != ".md":
            errors.append("{} is not a news fragment".format(name))
            continue
        match = NAME.fullmatch(path.name)
        if match is None:
            errors.append("{} does not match fragment naming rules".format(name))
            continue
        body = path.read_text().strip()
        if not body:
            errors.append("{} is empty".format(name))
            continue
        for link in LINK.findall(CODE.sub("", body)):
            errors.append("{} has {} outside backticks, which renders as a link".format(name, link))
        found.append((version, match.group(2), name, body))


def load():
    """Return (errors, fragments) with fragments as (version, type, name, body)."""
    errors = []
    found = []
    if not FRAGMENTS.is_dir():
        return ["missing {}".format(FRAGMENTS.relative_to(ROOT).as_posix())], []
    current = project_version()
    current_key = version_key(current)
    series = minor_series(current)
    base_key = version_key(series_base(current))
    changelog = ROOT / "CHANGELOG.md"
    released = set(changelog_headings(changelog.read_text(encoding="utf-8"))) if changelog.is_file() else set()
    load_directory(FRAGMENTS, root_version(FRAGMENTS), errors, found)
    for path in sorted(p for p in FRAGMENTS.iterdir() if p.is_dir()):
        version = path.name
        if not VERSION_DIR.fullmatch(version):
            errors.append("{} is not a release directory".format(path.relative_to(ROOT).as_posix()))
            continue
        key = version_key(version)
        in_series = version.startswith(series + ".") and base_key <= key <= current_key
        upcoming = key > current_key
        historical = key < base_key and version in released
        if not in_series and not upcoming and not historical:
            errors.append(
                "{} is not a {} patch release".format(path.relative_to(ROOT).as_posix(), series)
            )
            continue
        before = len(found)
        load_directory(path, version, errors, found)
        if len(found) == before:
            errors.append("{} has no fragments".format(path.relative_to(ROOT).as_posix()))
    seen = {}
    for _version, _typ, name, body in found:
        key = " ".join(body.split())
        if key in seen:
            errors.append("{} repeats {}".format(name, seen[key]))
        else:
            seen[key] = name
    return errors, found


def continuation_bullet(body):
    """The bullet towncrier writes into CHANGELOG.md.

    The first line gains ``- ``. Each later content line gains two spaces,
    the continuation indent that keeps a wrapped paragraph inside the
    list item. A blank line stays blank. Internal spaces are left as
    written, so a double space is not the same text.
    """
    text = body.replace("\r\n", "\n").replace("\r", "\n")
    if text.endswith("\n"):
        text = text[:-1]
    lines = text.split("\n")
    rendered = ["- " + lines[0]]
    for extra in lines[1:]:
        rendered.append("  " + extra if extra else "")
    return "\n".join(rendered)


def changelog_section(changelog, version):
    text = changelog.replace("\r\n", "\n").replace("\r", "\n")
    pattern = re.compile(r"^## \[" + re.escape(version) + r"\](?:[ \t].*)?$", re.M)
    match = pattern.search(text)
    if match is None:
        return ""
    next_heading = re.search(r"^## ", text[match.end() :], re.M)
    return (
        text[match.start() :]
        if next_heading is None
        else text[match.start() : match.end() + next_heading.start()]
    )


def section_bullets(section):
    """Whole top-level bullets in one CHANGELOG.md release section.

    Each bullet starts on a line with a Markdown bullet marker and owns its
    indented continuation lines, including blank lines that sit between
    continuation lines. Line endings are normalised to LF and internal
    spaces are kept verbatim.
    """
    text = section.replace("\r\n", "\n").replace("\r", "\n")
    bullets = []
    current = None
    blanks = []

    def close():
        nonlocal current, blanks
        if current is not None:
            bullets.append("\n".join(current))
        current = None
        blanks = []

    for line in text.split("\n"):
        if line.startswith(("- ", "* ", "+ ")):
            close()
            current = [line]
            continue
        if current is None:
            continue
        if not line.strip():
            blanks.append("")
            continue
        if line[0] in (" ", "\t"):
            current.extend(blanks)
            blanks = []
            current.append(line)
            continue
        if not blanks and not line.startswith(("#", "<!--")):
            current.append(line)
            continue
        close()
    close()
    return bullets


def missing_versioned(changelog, fragments, current=None):
    """Versioned fragments whose towncrier bullet is absent from CHANGELOG.md.

    A match is an exact whole bullet equal to :func:`continuation_bullet`
    inside that version's release section. Substring and prefix matches do
    not count, and internal whitespace is not folded away. A directory newer
    than ``current`` with no section yet is staged for the next bump.
    """
    missing = {}
    current_key = version_key(current) if current else None
    for directory in sorted(path for path in fragments.iterdir() if path.is_dir()):
        version = directory.name
        if not VERSION_DIR.fullmatch(version):
            continue
        if (
            current_key is not None
            and version_key(version) > current_key
            and changelog_section(changelog, version) == ""
        ):
            continue
        bullets = set(section_bullets(changelog_section(changelog, version)))
        absent = [
            path.name
            for path in sorted(directory.glob("*.md"))
            if path.name not in IGNORED
            and continuation_bullet(path.read_text(encoding="utf-8")) not in bullets
        ]
        if absent:
            missing[version] = absent
    return missing


def ordered(fragments):
    """Fragments in rendering order: newest release, then towncrier type."""
    releases = sorted({item[0] for item in fragments}, key=version_key, reverse=True)
    result = []
    for version in releases:
        for typ in TYPES:
            result.extend(
                item for item in fragments if item[0] == version and item[1] == typ
            )
    return releases, result


def rst_body(body):
    """Markdown code spans become reStructuredText literals."""
    return CODE.sub(lambda match: "``{}``".format(match.group(1)), body)


def render(fragments, version=None):
    lines = [
        ".. Generated from the news fragments.",
        ".. Edit the fragment, not this file.",
        "",
    ]
    releases, items = ordered(fragments)
    releases = with_current(releases, version)
    for version in releases:
        lines.append(version)
        lines.append(VERSION_RULE * len(version))
        lines.append("")
        for typ in TYPES:
            bodies = [body for ver, kind, _name, body in items if ver == version and kind == typ]
            if not bodies:
                continue
            title = HEADINGS[typ]
            lines.append(title)
            lines.append(TYPE_RULE * len(title))
            lines.append("")
            for body in bodies:
                text = rst_body(body).splitlines()
                lines.append("- {}".format(text[0]))
                for extra in text[1:]:
                    lines.append("  {}".format(extra) if extra.strip() else "")
                lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def parse(text):
    """Read a rendering back as (errors, releases, entries).

    entries are (version, type, body) with literals restored to Markdown.
    """
    errors = []
    releases = []
    entries = []
    kinds = {title: typ for typ, title in HEADINGS.items()}
    version = None
    kind = None
    current = None

    def close():
        nonlocal current
        if current is None:
            return
        body = "\n".join(current).strip()
        entries.append((version, kind, re.sub(r"``([^`]+)``", r"`\1`", body)))
        current = None

    lines = text.splitlines()
    index = 0
    while index < len(lines):
        line = lines[index]
        rule = lines[index + 1] if index + 1 < len(lines) else ""
        number = index + 1
        index += 1
        if line.startswith(".. "):
            if version is not None:
                errors.append("line {}: comment inside the notes".format(number))
            continue
        if line.strip() == "":
            if current is not None and rule.startswith("  ") and rule.strip():
                current.append("")
            else:
                close()
            continue
        if line.startswith("- "):
            close()
            if kind is None:
                errors.append("line {}: note outside a type section".format(number))
            current = [line[2:]]
            continue
        if line.startswith("  ") and current is not None:
            current.append(line[2:])
            continue
        if rule and len(rule) == len(line) and set(rule) == {VERSION_RULE}:
            close()
            index += 1
            if not VERSION_DIR.fullmatch(line):
                errors.append("line {}: release heading {!r} is not X.Y.Z".format(number, line))
            releases.append(line)
            version = line
            kind = None
            continue
        if rule and len(rule) == len(line) and set(rule) == {TYPE_RULE}:
            close()
            index += 1
            if line not in kinds:
                errors.append("line {}: {!r} is not a towncrier type".format(number, line))
            if version is None:
                errors.append("line {}: type heading before a release heading".format(number))
            kind = kinds.get(line)
            continue
        close()
        errors.append("line {}: unexpected text {!r}".format(number, line[:60]))
    close()
    return errors, releases, entries


def _root_for_minimum():
    """The top-level release, or None when this tree cannot name it."""
    try:
        fragments = FRAGMENTS
    except NameError:
        return None
    try:
        if not isinstance(fragments, pathlib.Path) or not fragments.is_dir():
            return None
        return root_version(fragments)
    except (OSError, RuntimeError, ValueError):
        return None


def _root_fragment_count():
    """How many top-level fragments the root release still has on disk."""
    name = _root_for_minimum()
    if not name:
        return None
    try:
        _errors, found = load()
    except (OSError, RuntimeError, ValueError, NameError):
        return None
    return name, sum(1 for item in found if item[0] == name)


def check(fragments, text, version):
    errors = []
    # The floor stays on the top-level fragment set, counted from disk.
    # The notes passed in are only the current series, so a new minor
    # with none of its own does not look empty.
    counted = _root_fragment_count()
    if counted is not None:
        root_name, count = counted
        if count < MINIMUM_FRAGMENTS:
            errors.append(
                "expected at least {} towncrier fragments for {}, found {}".format(
                    MINIMUM_FRAGMENTS, root_name, count
                )
            )
    syntax, releases, parsed = parse(text)
    errors.extend(syntax)
    wanted_releases, items = ordered(fragments)
    wanted_releases = with_current(wanted_releases, version)
    if releases != wanted_releases:
        errors.append(
            "release headings are {}, fragments give {}".format(releases, wanted_releases)
        )
    if not releases or releases[0] != version:
        errors.append(
            "newest release heading is {}, meson.build version is {}".format(
                releases[0] if releases else None, version
            )
        )
    if len(set(releases)) != len(releases):
        errors.append("a release heading repeats: {}".format(releases))
    wanted = [(ver, typ, body) for ver, typ, _name, body in items]
    names = {(ver, typ, body): name for ver, typ, name, body in items}
    if parsed != wanted:
        missing = [entry for entry in wanted if entry not in parsed]
        extra = [entry for entry in parsed if entry not in wanted]
        repeated = [entry for entry in wanted if parsed.count(entry) > 1]
        for entry in missing:
            errors.append("orphan fragment: {}".format(names[entry]))
        for entry in extra:
            errors.append(
                "note is not a fragment of {} {}: {}".format(
                    entry[0], entry[1], entry[2].splitlines()[0][:80]
                )
            )
        for entry in repeated:
            errors.append("duplicate note: {}".format(names[entry]))
        if not missing and not extra and not repeated:
            errors.append("rendered notes are not in release and type order")
    changelog_path = ROOT / "CHANGELOG.md"
    if changelog_path.is_file():
        absent = missing_versioned(
            changelog_path.read_text(encoding="utf-8"), FRAGMENTS, version
        )
        for release, missing_names in absent.items():
            errors.append(
                "CHANGELOG.md [{}] is missing the towncrier bullet for: {}".format(
                    release, ", ".join(missing_names)
                )
            )
    page = PAGE.read_text()
    if ".. include:: {}".format(NOTES.name) not in page:
        errors.append("{} does not include {}".format(PAGE.name, NOTES.name))
    title = re.search(r"^#\+TITLE:\s*(.+?)\s*$", page, re.M)
    expected = "{} release notes".format(version)
    if title is None or title.group(1) != expected:
        errors.append(
            "{} title is {!r}, expected {!r}".format(
                PAGE.name, title.group(1) if title else None, expected
            )
        )
    return errors


def configure():
    """Read the towncrier settings the loaders and renderers use."""
    global FRAGMENTS, TYPES, HEADINGS, NAME
    FRAGMENTS, TYPES, orphan_prefix, HEADINGS = read_config()
    NAME = re.compile(
        r"^(" + re.escape(orphan_prefix) + r"[A-Za-z0-9][A-Za-z0-9.-]*|[0-9]+)\.("
        + "|".join(TYPES)
        + r")\.md$"
    )


def refresh_series(version):
    """Render a closed series as of ``version``, its newest release.

    The notes page, the org page title and every org link that names a
    release of the series move to ``version``. The front page's since
    clause belongs to the current series and is left alone. Returns a list
    of errors.
    """
    configure()
    bind_series(version)
    errors, fragments = load()
    if errors:
        return errors
    base_key = version_key(SERIES_BASE)
    current_key = version_key(version)
    notes = [
        item
        for item in fragments
        if item[0].startswith(SERIES + ".") and base_key <= version_key(item[0]) <= current_key
    ]
    NOTES.parent.mkdir(parents=True, exist_ok=True)
    NOTES.write_text(render(notes, version))
    ensure_series_page(version)
    link = re.compile(
        r"(\[\[file:[^\]]*release-{}\.org\]\[){}\.\d+( release notes)?\]\]".format(
            re.escape(SERIES), re.escape(SERIES)
        )
    )
    for page in (ROOT / "docs" / "orgmode").rglob("*.org"):
        text = page.read_text(encoding="utf-8")
        updated = link.sub(lambda m: "{}{}{}]]".format(m.group(1), version, m.group(2) or ""), text)
        if updated != text:
            page.write_text(updated, encoding="utf-8")
    return check(notes, NOTES.read_text(), version)


def render_archived_notes(current, fragments):
    """Write includes for published series linked from the reference."""
    latest = {}
    for version in changelog_headings((ROOT / "CHANGELOG.md").read_text()):
        series = minor_series(version)
        if version_key(version) >= version_key(current) or series == minor_series(current):
            continue
        if series not in latest or version_key(version) > version_key(latest[series]):
            latest[series] = version
    try:
        for series, version in latest.items():
            notes_path, page = notes_paths(version)
            if not page.is_file() or notes_path.is_file():
                continue
            bind_series(version)
            notes = [item for item in fragments if minor_series(item[0]) == series]
            notes_path.write_text(render(notes, version), encoding="utf-8")
    finally:
        bind_series(current)


def main(argv):
    if argv not in ([], ["--check"]):
        print("usage: docs/check_changelog.py [--check]", file=sys.stderr)
        return 2
    try:
        configure()
    except ValueError as exc:
        print(str(exc), file=sys.stderr)
        return 1
    version = project_version()
    bind_series(version)
    errors, fragments = load()
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    current_key = version_key(version)
    base_key = version_key(SERIES_BASE)
    notes = [
        item
        for item in fragments
        if item[0].startswith(SERIES + ".") and base_key <= version_key(item[0]) <= current_key
    ]
    rendered = render(notes, version)
    link_errors = []
    if not argv:
        NOTES.parent.mkdir(parents=True, exist_ok=True)
        NOTES.write_text(rendered)
        ensure_series_page(version)
        link_errors = link_series_page(version)
    with tempfile.TemporaryDirectory() as scratch:
        target = pathlib.Path(scratch) / NOTES.name if argv else NOTES
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(rendered)
        errors = check(notes, target.read_text(), version)
    if argv == ["--check"] and NOTES.is_file() and NOTES.read_text(encoding="utf-8") != rendered:
        errors.append(
            "{} differs from the fragment render".format(NOTES.relative_to(ROOT).as_posix())
        )
    errors.extend(link_errors)
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    if not argv:
        render_archived_notes(version, fragments)
    releases, _items = ordered(notes)
    releases = with_current(releases, version)
    counts = ", ".join(
        "{} {}".format(ver, sum(1 for item in notes if item[0] == ver)) for ver in releases
    )
    print(
        "{} release notes render {} fragments from {} ({})".format(
            version, len(notes), FRAGMENTS.relative_to(ROOT).as_posix(), counts
        )
    )
    return 0


try:
    bind_series(project_version())
except (OSError, RuntimeError, ValueError):
    NOTES = ROOT / "docs" / "source" / "reference" / "release-notes.rst"
    PAGE = ROOT / "docs" / "orgmode" / "reference" / "release.org"
    SERIES = ""
    SERIES_BASE = ""


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
