# Copyright (c) d-SEAMS developers
"""source_tree_untracked.py must ask ps when /proc cannot read an ancestor,
and must fail with a message, not a traceback, when ps is missing too.

/proc is replaced by a directory that has self/stat but no entry for the
meson test process, or whose entry cannot be read, and PATH holds either a
stand-in ps that reports that process as ``meson test`` or no ps at all.
ps must run in the C locale, whose lstart is five words.

With that stand-in, a source root that is not a git checkout must still be
checked rather than skipped, and an untracked name that is not UTF-8 must
survive the snapshot. A filesystem that refuses such a name (APFS returns
EILSEQ) gets a non-ASCII UTF-8 name instead.

Usage: source_tree_untracked_selftest.py GIT
"""

import contextlib
import errno
import io
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path
from unittest import mock

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import source_tree_untracked as stu  # noqa: E402
from host_tool_env import without_asan_preload  # noqa: E402

LSTART = "Fri Nov 20 16:33:00 2026"
FAKE_PS = """#!/bin/sh
echo "$@" >> "{log}"
echo "LC_ALL=${{LC_ALL-}}" >> "{log}.env"
echo "1 {lstart} /opt/bin/python3 /opt/bin/meson test"
"""
UNKNOWN = "cannot identify the meson test run that launched this test"


def call(argv: list[str]) -> tuple[int, str, str]:
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stderr(err), contextlib.redirect_stdout(out):
        code = stu.main(argv)
    return code, out.getvalue(), err.getvalue()


def untracked_names(repo: Path) -> tuple[str, str]:
    """Create an untracked file in REPO; return the kind of its name and a name to leave.

    The UTF-8 fallbacks have no Unicode decomposition, so a filesystem that
    normalizes names lists them as written.
    """
    name = os.fsdecode(b"bad-\xff-name")
    try:
        (repo / name).write_text("not UTF-8\n")
    except OSError as exc:
        if exc.errno != errno.EILSEQ:
            raise
        name = "bad-\u00f0-name"
        (repo / name).write_text("not ASCII\n")
        return "non-ASCII", "new-\u00fe"
    return "non-UTF-8", os.fsdecode(b"new-\xfe")


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    git = argv[1]
    failures = []
    ppid = os.getppid()
    gen = f"{ppid}-{LSTART.replace(' ', '_')}-{os.environ.get('MESON_TEST_ITERATION', '1')}"
    with tempfile.TemporaryDirectory(prefix="seams-untracked-self-") as tmp:
        tmp = Path(tmp)
        # git may be a launcher that looks the real program up in PATH. The cases
        # below narrow PATH to choose the ps, and git keeps the PATH of this process.
        launcher = tmp / "git"
        launcher.write_text(
            f"#!/bin/sh\nPATH={shlex.quote(os.environ.get('PATH', os.defpath))}\nexport PATH\n"
            f'exec {shlex.quote(git)} "$@"\n'
        )
        launcher.chmod(0o755)
        git = str(launcher)
        repo = tmp / "repo"
        repo.mkdir()
        subprocess.run([git, "init", "-q", str(repo)], check=True, env=without_asan_preload())
        cleaned = without_asan_preload(
            base={
                "LD_PRELOAD": "/tmp/libasan.so",
                "DYLD_INSERT_LIBRARIES": "/tmp/libasan.dylib",
                "ASAN_TEST_PRELOAD": "/tmp/libasan.so",
                "ASAN_OPTIONS": "halt_on_error=1",
                "LSAN_OPTIONS": "suppressions=/tmp/lsan.supp",
                "UBSAN_OPTIONS": "print_stacktrace=1",
                "PATH": "/usr/bin",
            },
            extra={"LC_ALL": "C"},
        )
        if any(k in cleaned for k in ("LD_PRELOAD", "DYLD_INSERT_LIBRARIES", "ASAN_TEST_PRELOAD")):
            failures.append(f"without_asan_preload kept preload vars: {sorted(cleaned)}")
        if (
            cleaned.get("ASAN_OPTIONS") != "halt_on_error=1"
            or cleaned.get("LSAN_OPTIONS") != "suppressions=/tmp/lsan.supp"
            or cleaned.get("UBSAN_OPTIONS") != "print_stacktrace=1"
            or cleaned.get("LC_ALL") != "C"
        ):
            failures.append(f"without_asan_preload dropped non-preload vars: {cleaned}")
        proc = tmp / "proc"
        (proc / "self").mkdir(parents=True)
        (proc / "self" / "stat").write_text("1 (self) S 0\n")
        (proc / str(ppid)).mkdir()
        bin_ps, bin_none = tmp / "bin-ps", tmp / "bin-none"
        bin_ps.mkdir()
        bin_none.mkdir()
        ps_log = tmp / "ps.log"
        (bin_ps / "ps").write_text(FAKE_PS.format(log=ps_log, lstart=LSTART))
        (bin_ps / "ps").chmod(0o755)
        real_read_text = Path.read_text

        def denied(path, *args, **kwargs):
            if path.parent == proc / str(ppid):
                raise PermissionError(13, "Permission denied", str(path))
            return real_read_text(path, *args, **kwargs)

        # label, /proc root, PATH, deny reads of the parent's entry, exit, stderr must contain
        cases = [
            ("absent /proc entry, ps on PATH", proc, bin_ps, False, 0, []),
            ("unreadable /proc entry, ps on PATH", proc, bin_ps, True, 0, []),
            ("unreadable /proc entry, no ps", proc, bin_none, True, 1, [UNKNOWN, "ps is not on PATH"]),
            ("no /proc, no ps", tmp / "no-proc", bin_none, False, 1, [UNKNOWN, "ps is not on PATH"]),
            ("absent /proc entry, no ps", proc, bin_none, False, 1, [UNKNOWN, "ps is not on PATH"]),
        ]
        for i, (label, proc_root, path, deny, want, said) in enumerate(cases):
            ps_log.unlink(missing_ok=True)
            Path(f"{ps_log}.env").unlink(missing_ok=True)
            state = tmp / f"state-{i}"
            with contextlib.ExitStack() as stack:
                stack.enter_context(mock.patch.object(stu, "PROC", proc_root))
                stack.enter_context(mock.patch.dict(os.environ, {"PATH": str(path), "LC_ALL": "de_DE.UTF-8"}))
                if deny:
                    stack.enter_context(mock.patch.object(Path, "read_text", denied))
                else:
                    (proc / str(ppid)).rmdir()
                try:
                    results = {mode: call(["source_tree_untracked.py", mode, git, str(repo), str(state)])
                               for mode in ("snapshot", "check")}
                except Exception as exc:  # noqa: BLE001
                    failures.append(f"{label}: raised {type(exc).__name__}: {exc}")
                    continue
                finally:
                    (proc / str(ppid)).mkdir(exist_ok=True)
            for mode, (code, out, err) in results.items():
                if code != want:
                    failures.append(f"{label}: {mode} exited {code}, wanted {want}; stderr: {err.strip()}")
                for text in said:
                    if text not in err:
                        failures.append(f"{label}: {mode} stderr lacks {text!r}: {err.strip()}")
                if want == 0 and f"run {gen}:" not in out:
                    failures.append(f"{label}: {mode} did not run as {gen}: {out.strip()}")
            if want == 0:
                asked = ps_log.read_text().split() if ps_log.exists() else []
                if asked[-2:] != ["-p", str(ppid)]:
                    failures.append(f"{label}: ps was not asked about the parent {ppid}: {asked}")
                env = Path(f"{ps_log}.env")
                locales = set(env.read_text().split()) if env.exists() else set()
                if locales != {"LC_ALL=C"}:
                    failures.append(f"{label}: ps ran with {sorted(locales)}, wanted LC_ALL=C")
            print(f"{label}: snapshot {results['snapshot'][0]}, check {results['check'][0]}")

        # label, source root, file to leave between snapshot and check, exit
        plain = tmp / "plain"
        (plain / "sub").mkdir(parents=True)
        (plain / "sub" / "kept.txt").write_text("present before the snapshot\n")
        (plain / ".gitignore").write_text("*.ignored\n")
        kind, left_name = untracked_names(repo)
        roots = [
            ("not a git checkout, nothing left", plain, None, 0),
            ("not a git checkout, ignored file left", plain, "sub/out.ignored", 0),
            ("not a git checkout, file left", plain, "sub/left.txt", 1),
            (f"{kind} untracked name", repo, None, 0),
            (f"{kind} untracked name, file left", repo, left_name, 1),
        ]
        for i, (label, root, leave, want) in enumerate(roots):
            state = tmp / f"root-state-{i}"
            with contextlib.ExitStack() as stack:
                stack.enter_context(mock.patch.object(stu, "PROC", proc))
                stack.enter_context(mock.patch.dict(os.environ, {"PATH": str(bin_ps)}))
                (proc / str(ppid)).rmdir()
                try:
                    snap = call(["source_tree_untracked.py", "snapshot", git, str(root), str(state)])
                    if leave is not None:
                        (root / leave).write_text("left by a test\n")
                    chk = call(["source_tree_untracked.py", "check", git, str(root), str(state)])
                except Exception as exc:  # noqa: BLE001
                    failures.append(f"{label}: raised {type(exc).__name__}: {exc}")
                    continue
                finally:
                    (proc / str(ppid)).mkdir(exist_ok=True)
                    if leave is not None:
                        (root / leave).unlink(missing_ok=True)
            if snap[0] != 0:
                failures.append(f"{label}: snapshot exited {snap[0]}, wanted 0; {snap[1].strip()} {snap[2].strip()}")
            if chk[0] != want:
                failures.append(f"{label}: check exited {chk[0]}, wanted {want}; {chk[1].strip()} {chk[2].strip()}")
            if want == 1 and f"left in the source tree: {leave}" not in chk[2]:
                failures.append(f"{label}: check did not name {leave!r}: {chk[2].strip()}")
            print(f"{label}: snapshot {snap[0]}, check {chk[0]}")
        # Files written inside an unignored build directory under the source root
        # are not source-tree leaks, while files beside it still fail check.
        build_dir = repo / "unignored-build"
        build_dir.mkdir()
        build_state = build_dir / "source-tree-untracked"
        with contextlib.ExitStack() as stack:
            stack.enter_context(mock.patch.object(stu, "PROC", proc))
            stack.enter_context(mock.patch.dict(os.environ, {"PATH": str(bin_ps)}))
            (proc / str(ppid)).rmdir()
            try:
                snap_rc, _, snap_err = call([
                    "source_tree_untracked.py", "snapshot", git, str(repo), str(build_state), str(build_dir)
                ])
                (build_dir / "ok-artifact.txt").write_text("in build dir\n")
                chk_ok_rc, _, chk_ok_err = call([
                    "source_tree_untracked.py", "check", git, str(repo), str(build_state), str(build_dir)
                ])
                snap2_rc, _, snap2_err = call([
                    "source_tree_untracked.py", "snapshot", git, str(repo), str(build_state), str(build_dir)
                ])
                leak = repo / "leaked.txt"
                leak.write_text("in source tree\n")
                chk_fail_rc, _, chk_fail_err = call([
                    "source_tree_untracked.py", "check", git, str(repo), str(build_state), str(build_dir)
                ])
                leak.unlink(missing_ok=True)
            finally:
                (proc / str(ppid)).mkdir(exist_ok=True)
        if snap_rc != 0 or chk_ok_rc != 0:
            failures.append(f"unignored build dir: snapshot={snap_rc} ({snap_err.strip()}), check={chk_ok_rc} ({chk_ok_err.strip()})")
        if snap2_rc != 0 or chk_fail_rc != 1 or "left in the source tree: leaked.txt" not in chk_fail_err:
            failures.append(f"source tree leak beside unignored build dir: snapshot={snap2_rc} ({snap2_err.strip()}), check={chk_fail_rc} ({chk_fail_err.strip()})")
        print(f"unignored build dir: build_ok={chk_ok_rc}, source_leak={chk_fail_rc}")
    for f in failures:
        print(f"FAIL: {f}", file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
