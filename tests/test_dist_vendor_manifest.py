#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""dist_vendor writes the source root's tracked files, whatever git env it inherits."""

from __future__ import annotations

import importlib.util
import os
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load_dist_vendor():
    path = ROOT / "scripts" / "dist_vendor.py"
    spec = importlib.util.spec_from_file_location("dist_vendor", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


dist_vendor = _load_dist_vendor()

REPO_VARS = (
    "GIT_DIR",
    "GIT_WORK_TREE",
    "GIT_INDEX_FILE",
    "GIT_COMMON_DIR",
    "GIT_OBJECT_DIRECTORY",
    "GIT_ALTERNATE_OBJECT_DIRECTORIES",
    "GIT_NAMESPACE",
    "GIT_PREFIX",
    "GIT_IMPLICIT_WORK_TREE",
)


def _clean_env() -> dict[str, str]:
    env = {key: value for key, value in os.environ.items() if key not in REPO_VARS}
    env["GIT_CONFIG_NOSYSTEM"] = "1"
    env["GIT_CONFIG_GLOBAL"] = os.devnull
    return env


def _make_repo(path: Path, files: list[str]) -> None:
    env = _clean_env()
    path.mkdir(parents=True)
    subprocess.run(["git", "init", "--quiet", str(path)], check=True, env=env)
    for name in files:
        target = path / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(name + "\n", encoding="utf-8")
    subprocess.run(["git", "-C", str(path), "add", "--", *files], check=True, env=env)


def _assert(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def _foreign_git_dir_and_index_are_ignored() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp).resolve()
        source = base / "source"
        foreign = base / "foreign"
        dist = base / "dist"
        _make_repo(source, ["README.md", "docs/source/page.rst"])
        _make_repo(foreign, ["foreign-only.txt", "docs/foreign.md"])
        dist.mkdir()

        foreign_index = foreign / ".git" / "index"
        index_bytes = foreign_index.read_bytes()
        saved = {key: os.environ.get(key) for key in ("GIT_DIR", "GIT_INDEX_FILE")}
        os.environ["GIT_DIR"] = str(foreign / ".git")
        os.environ["GIT_INDEX_FILE"] = str(foreign_index)
        try:
            dist_vendor.write_tracked_manifest(source, dist)
        finally:
            for key, old in saved.items():
                if old is None:
                    os.environ.pop(key, None)
                else:
                    os.environ[key] = old

        manifest = dist / "docs" / ".cache" / "tracked-files.zlist"
        rows = sorted(row.decode() for row in manifest.read_bytes().split(b"\0") if row)
        _assert(
            rows == ["README.md", "docs/source/page.rst"],
            "manifest did not list only the source root's tracked files: {}".format(rows),
        )
        _assert(foreign_index.read_bytes() == index_bytes, "foreign GIT_INDEX_FILE was modified")


LOCK_FIXTURE = """\
[[package]]
name = "cfg-if"
version = "1.0.5"
source = "registry+https://github.com/rust-lang/crates.io-index"

[[package]]
name = "linkcell"
version = "0.6.0"

[[package]]
name = "wasip2"
version = "1.0.4+wasi-0.2.12"
source = "registry+https://github.com/rust-lang/crates.io-index"
"""


def _assert_raises(message_part: str, fn) -> None:
    try:
        fn()
    except SystemExit as exc:
        text = str(exc)
        _assert(message_part in text, "expected {!r} in {!r}".format(message_part, text))
        return
    raise RuntimeError("expected SystemExit containing {!r}".format(message_part))


def _lock_names_come_from_the_lock() -> None:
    got = dist_vendor.lock_sourced_crates(LOCK_FIXTURE)
    _assert(
        got == [("cfg-if", "1.0.5"), ("wasip2", "1.0.4+wasi-0.2.12")],
        "sourced crates were {}".format(got),
    )


def _crate(directory: Path, name: str, version: str) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "Cargo.toml").write_text(
        '[package]\nname = "{}"\nversion = "{}"\n'.format(name, version),
        encoding="utf-8",
    )


def _vendor_must_hold_every_lock_crate() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        project = Path(tmp) / "linkcell"
        project.mkdir()
        (project / "Cargo.lock").write_text(LOCK_FIXTURE, encoding="utf-8")
        _assert_raises("cfg-if 1.0.5", lambda: dist_vendor.require_lock_vendored(project))
        vendor = project / "vendor"
        _crate(vendor / "cfg-if", "cfg-if", "1.0.5")
        _crate(vendor / "wasip2", "wasip2", "1.0.4+wasi-0.2.12")
        dist_vendor.require_lock_vendored(project)


PATH_LOCK = """\
version = 4

[[package]]
name = "cfg-if"
version = "1.0.5"
source = "registry+https://github.com/rust-lang/crates.io-index"
checksum = "aa"

[[package]]
name = "linkcell"
version = "0.6.0"
dependencies = [
 "cfg-if",
 "rgsafemath-core 0.20.5",
]

[[package]]
name = "rgsafemath-core"
version = "0.20.5"

[[package]]
name = "rgsafemath-core"
version = "0.7.0"
source = "registry+https://github.com/rust-lang/crates.io-index"
checksum = "bb"
dependencies = [
 "cfg-if",
]
"""


def _only_path_versions_may_differ() -> None:
    def plain(text):
        return dist_vendor.lock_without_path_versions(text)

    def changed(*pairs):
        text = PATH_LOCK
        for old, new in pairs:
            _assert(old in text, "{!r} is not in the fixture".format(old))
            text = text.replace(old, new)
        return plain(text)

    want = plain(PATH_LOCK)
    _assert(changed(("0.20.5", "0.26.0")) == want, "a path version was compared")
    _assert(changed(("0.20.5", "0.26.0"), ("0.6.0", "0.7.0")) == want, "two were compared")
    path_crate = '\n[[package]]\nname = "extra"\nversion = "0.1.0"\n'
    for what, pairs in {
        "a sourced version": [('"1.0.5"', '"1.0.6"')],
        "a sourced version of the same name": [('"0.7.0"', '"0.7.1"')],
        "a checksum": [('"aa"', '"ab"')],
        "a source": [('index"\nchecksum = "bb"', 'mirror"\nchecksum = "bb"')],
        "a source that is gone": [
            ('source = "registry+https://github.com/rust-lang/crates.io-index"\nchecksum = "bb"\n', "")
        ],
        "a dependency that is gone": [(' "cfg-if",\n "rg', ' "rg')],
        "a new dependency": [(' "cfg-if",\n "rg', ' "cfg-if",\n "libc",\n "rg')],
        "a reference to the sourced crate": [('core 0.20.5"', 'core 0.7.0"')],
        "a reference to no crate": [('core 0.20.5"', 'core 0.26.0"')],
        "a new path crate": [('\n[[package]]\nname = "linkcell"', path_crate + '\n[[package]]\nname = "linkcell"')],
        "a new name": [('name = "linkcell"', 'name = "linkcells"')],
        "the format": [("version = 4", "version = 3")],
    }.items():
        _assert(changed(*pairs) != want, "{} was not compared".format(what))


DUP_LOCK = LOCK_FIXTURE + """
[[package]]
name = "cfg-if"
version = "1.0.4"
source = "registry+https://github.com/rust-lang/crates.io-index"
"""


def _unversioned_dir_does_not_satisfy_another_version() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        project = Path(tmp) / "linkcell"
        project.mkdir()
        (project / "Cargo.lock").write_text(DUP_LOCK, encoding="utf-8")
        vendor = project / "vendor"
        _crate(vendor / "cfg-if", "cfg-if", "1.0.5")
        _crate(vendor / "wasip2", "wasip2", "1.0.4+wasi-0.2.12")
        _assert_raises("cfg-if 1.0.4", lambda: dist_vendor.require_lock_vendored(project))
        _crate(vendor / "cfg-if-1.0.4", "cfg-if", "9.9.9")
        _assert_raises("cfg-if 1.0.4", lambda: dist_vendor.require_lock_vendored(project))
        _crate(vendor / "cfg-if-1.0.4", "other", "1.0.4")
        _assert_raises("cfg-if 1.0.4", lambda: dist_vendor.require_lock_vendored(project))
        _crate(vendor / "cfg-if-1.0.4", "cfg-if", "1.0.4")
        dist_vendor.require_lock_vendored(project)


def _install_copies_the_vendored_tree() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        dist = base / "dist"
        dest = base / "dest"
        src = dist / "subprojects" / "linkcell"
        _crate(src / "vendor" / "cfg-if", "cfg-if", "1.0.5")
        _crate(src / "vendor" / "wasip2", "wasip2", "1.0.4+wasi-0.2.12")
        (src / ".cargo").mkdir()
        (src / ".cargo" / "config.toml").write_text(dist_vendor.VENDOR_CONFIG, encoding="utf-8")
        (src / "Cargo.lock").write_text(LOCK_FIXTURE, encoding="utf-8")
        target = dest / "subprojects" / "linkcell"
        target.mkdir(parents=True)
        (target / "Cargo.lock").write_text(LOCK_FIXTURE, encoding="utf-8")
        (target / "vendor").mkdir()
        dist_vendor.install_vendored_cargo(dist, dest)
        _assert((target / "vendor" / "cfg-if").is_dir(), "cfg-if was not installed")
        _assert((target / ".cargo" / "config.toml").is_file(), "cargo config was not installed")
        newer = LOCK_FIXTURE.replace('"0.6.0"', '"0.7.0"')
        (target / "Cargo.lock").write_text(newer, encoding="utf-8")
        dist_vendor.install_vendored_cargo(dist, dest)
        _assert((target / "Cargo.lock").read_text(encoding="utf-8") == newer, "lock was replaced")
        (target / "Cargo.lock").write_text(LOCK_FIXTURE + "\n", encoding="utf-8")
        _assert_raises(
            "Cargo.lock does not match",
            lambda: dist_vendor.install_vendored_cargo(dist, dest),
        )


def _install_rejects_an_empty_dist() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        (base / "dist" / "subprojects").mkdir(parents=True)
        (base / "dest").mkdir()
        _assert_raises(
            "no cargo vendor directories",
            lambda: dist_vendor.install_vendored_cargo(base / "dist", base / "dest"),
        )


def main() -> int:
    _foreign_git_dir_and_index_are_ignored()
    _lock_names_come_from_the_lock()
    _only_path_versions_may_differ()
    _vendor_must_hold_every_lock_crate()
    _unversioned_dir_does_not_satisfy_another_version()
    _install_copies_the_vendored_tree()
    _install_rejects_an_empty_dist()
    print("dist_vendor manifest checks ok")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
