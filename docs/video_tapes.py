#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Run every docs/videos tape headless and check the spoken numbers."""

import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from tape_parse import parse_tape  # noqa: E402
from shared_library import built_library  # noqa: E402
from project_version import read_project_version  # noqa: E402
from temporary_root import temporary_root  # noqa: E402

NUMBER = re.compile(r"(?<![\d.])(\d+(?:\.\d+)?)(?![\d.])")
def leaked(text):
    bad = ("/" + "tmp", "/" + "home", "/" + "agent", "cursor" + "/")
    return any(item in text for item in bad)


def fail(message):
    print(message, file=sys.stderr)
    raise SystemExit(1)


def tokens(text):
    return NUMBER.findall(text)


def present(number, text):
    return re.search(r"(?<![\d.])" + re.escape(number) + r"(?![\d.])", text) is not None


def project_version(root):
    text = (Path(root) / "meson.build").read_text(encoding="utf-8")
    try:
        return read_project_version(text)
    except RuntimeError:
        fail("meson.build has no project version")


def expand_version(text, version):
    return text.replace("<version>", version)


# OpenMM's Reference platform draws the three random numbers of a velocity as
# the arguments of one constructor. C++ leaves their order open: GCC takes the
# last one first, clang the first one. The same seed therefore gives other
# speeds on macOS, where clang builds OpenMM, and the three frames of the brine
# tutorial have counts of their own there. A frame made on macOS has the same
# counts when Linux reads it.
MACOS_COUNTS = {
    "brine": (
        ("frame 0 hexagonal 93 water 152", "frame 0 hexagonal 94 water 144"),
        ("frame 1 hexagonal 160 water 86", "frame 1 hexagonal 160 water 90"),
        ("frame 2 hexagonal 218 water 38", "frame 2 hexagonal 224 water 32"),
    ),
}


def as_printed_here(folder, text):
    """The recorded text of a folder with the counts this system prints."""
    if sys.platform == "darwin":
        for recorded, printed in MACOS_COUNTS.get(folder.name, ()):
            text = text.replace(recorded, printed)
    return text


def stable(text):
    """Drop run-to-run timers and the LAMMPS release banner. The census lines stay exact."""
    text = re.sub(r"LAMMPS \([^)]*\)", "LAMMPS (VERSION)", text)
    text = re.sub(
        r"using \d+ OpenMP thread\(s\) per MPI task",
        "using N OpenMP thread(s) per MPI task",
        text,
    )
    text = re.sub(
        r"Per MPI rank memory allocation \(min/avg/max\) = .*",
        "Per MPI rank memory allocation (min/avg/max) = MEM",
        text,
    )
    # A package that registers a citation prints a banner. A serial
    # build of the same release may not. The source path is src/ or
    # src/src/ depending on how that LAMMPS was configured.
    text = re.sub(
        r"\n*CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE\n"
        r".*?"
        r"\nCITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE-CITE\n*",
        "\n",
        text,
        flags=re.S,
    )
    text = text.replace("(src/src/", "(src/")
    # Older LAMMPS prints the citation banner. Current LAMMPS omits it.
    text = re.sub(r"\n+CITE BLOCK\n+", "\n", text)
    text = re.sub(r"overhead_s \S+", "overhead_s TIME", text)
    text = re.sub(r"Loop time of \S+ on \d+ procs", "Loop time of TIME on N procs", text)
    text = re.sub(r"Loop time of \S+", "Loop time of TIME", text)
    text = re.sub(r"Performance:.*", "Performance: TIME", text)
    text = re.sub(r"[\d.]+% CPU use.*", "CPU TIME", text)
    text = re.sub(r"Total wall time:.*", "Total wall time: TIME", text)
    text = re.sub(r"read_data CPU = \S+ seconds", "read_data CPU = TIME", text)
    text = re.sub(r"(?m)^((?:Pair|Neigh|Comm|Output|Modify|Other)\s+\|).*$", r"\1 TIME", text)
    # LAMMPS notes an unset OMP_NUM_THREADS; the thread count line follows.
    text = re.sub(r"(?m)^OMP_NUM_THREADS environment is not set\..*\n", "", text)
    # LAMMPS warning text is the build's, not the census. A later LAMMPS
    # splits "atoms won't move" into that warning plus a docs URL. The
    # seams lines (lammps calls / hexagonal / six-rings / q6) stay exact.
    text = re.sub(
        r"(?m)^For more information see https://docs\.lammps\.org/\S*[^\n]*\n",
        "",
        text,
    )
    text = re.sub(r"(?m)^WARNING:.*\n", "", text)
    # gmx grompp draws a quote and a seed, and mdrun's timer row moves.
    text = re.sub(r"Setting the LD random seed to \S+", "Setting the LD random seed to SEED", text)
    text = re.sub(r"GROMACS reminds you:.*", "GROMACS reminds you: QUOTE", text)
    text = re.sub(r"(?m)^[ \t]*Time:.*", "       Time: TIME", text)
    return text


def clean(text):
    kept = []
    for line in text.splitlines():
        if leaked(line):
            continue
        kept.append(line)
    return "\n".join(kept).strip()


def lua_is_54(program):
    done = subprocess.run([program, "-v"], capture_output=True, text=True)
    return "Lua 5.4" in done.stdout + done.stderr


def prepare(root, seams, libdir, langdir, build):
    root = Path(root)
    build = Path(build)
    out = build / "video-runs"
    out.mkdir(parents=True, exist_ok=True)
    shim = build / "video-bin"
    shim.mkdir(parents=True, exist_ok=True)
    links = [("seams", seams), ("python3", sys.executable)]
    # The lua tapes type lua5.4, the Debian name. conda-forge and Homebrew
    # install the same interpreter as lua.
    lua = shutil.which("lua5.4") or shutil.which("lua")
    if lua and (os.path.basename(lua) == "lua5.4" or lua_is_54(lua)):
        links.append(("lua5.4", lua))
    # Tape shells cannot carry libclang_rt.tsan. luajit dlopens the
    # binding, so it has to map the runtime itself.
    luajit = shutil.which("luajit")
    if luajit:
        links.append(("luajit", luajit))
    for name, target in links:
        link = shim / name
        if link.is_symlink() or link.exists():
            link.unlink()
        if name in ("python3", "lua5.4", "luajit"):
            # A symlink makes Python compute its prefix from the shim directory
            # and miss the suite environment's site-packages. The shell that
            # runs a tape cannot carry libclang_rt.tsan (it segfaults), so
            # the interpreter shim maps that runtime before exec.
            link.write_text(
                "#!/bin/sh\n"
                "if [ -n \"${{TSAN_RUNTIME:-}}\" ] && [ -f \"$TSAN_RUNTIME\" ]; then\n"
                "  case \":${{LD_PRELOAD:-}}:\" in\n"
                "    *\"$TSAN_RUNTIME\"*) ;;\n"
                "    *) LD_PRELOAD=$TSAN_RUNTIME${{LD_PRELOAD:+:$LD_PRELOAD}}\n"
                "       export LD_PRELOAD ;;\n"
                "  esac\n"
                "fi\n"
                "exec {} \"$@\"\n".format(shlex.quote(str(target)))
            )
            link.chmod(0o755)
        else:
            link.symlink_to(target)
    # The C and C++ scenes type gcc and g++. Replayed, those are the
    # compilers that built the library, with the consumer link line the
    # snippet tests use, not whatever the environment puts first on PATH.
    link_line = os.environ.get("SEAMS_OPENMP_LINK", "")
    for name, var in (("gcc", "CC"), ("g++", "CXX")):
        wrapper = shim / name
        if wrapper.is_symlink() or wrapper.exists():
            wrapper.unlink()
        real = os.environ.get(var, "").strip()
        if real:
            # A bare `gcc` on PATH would be this shim once it is installed.
            resolved = real if os.path.isabs(real) else shutil.which(real)
            if resolved:
                wrapper.write_text(
                    '#!/bin/sh\nexec {} "$@" {}\n'.format(shlex.quote(resolved), link_line)
                )
                wrapper.chmod(0o755)
    env = os.environ.copy()
    env["PATH"] = str(shim) + os.pathsep + env.get("PATH", "")
    env["NO_COLOR"] = "1"
    env["SEAMS"] = str(seams)
    env["SEAMS_BUILD"] = str(build)
    env["SEAMS_BUILD_SRC"] = str(libdir)
    env["SEAMS_LIBDIR"] = str(libdir)
    env["SEAMS_LANGDIR"] = str(langdir)
    env["VIDEO_OUT"] = str(out)
    env["DSEAMS_ROOT"] = str(root)
    lang = built_library(langdir, "seams_lang", "SEAMS_LANG_LIB")
    if lang is not None:
        env["SEAMS_LANG_LIB"] = str(lang)
    env["SEAMS_LIB_DIR"] = str(libdir)
    env["SEAMS_INCLUDE"] = str(root / "bindings" / "cxx")
    env["LD_LIBRARY_PATH"] = os.pathsep.join(
        [
            str(libdir),
            str(langdir),
            str(build / "chemfiles-prefix" / "lib"),
            str(build / "subprojects" / "readcon-core"),
            str(build / "subprojects" / "readcon-db"),
            env.get("LD_LIBRARY_PATH", ""),
        ]
    )
    return root, env


MOVED_TAPES = ("fortran", "julia", "lua", "r", "rust")


class Absent(Exception):
    """A step exited 77: its engine or input frame is not on this machine."""


def run_command(command, env, cwd):
    cubic = env.get("SEAMS_CUBIC_TRAJ")
    public_cubic = "input/traj/mW_cubic.lammpstrj"
    actual = command.replace(public_cubic, cubic) if cubic else command
    done = subprocess.run(
        actual,
        shell=True,
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
    )
    if done.returncode != 0:
        detail = (done.stderr or done.stdout or "")
        if done.returncode == 77:
            lines = (done.stdout + done.stderr).strip().splitlines()
            raise Absent("{}: {}".format(command, lines[-1] if lines else "exit 77"))
        if done.returncode == 127 or "cannot open shared object file" in detail or "No such file or directory" in detail and "lmp" in command:
            print("skipped: {}".format(detail.strip().splitlines()[-1] if detail.strip() else command), file=sys.stderr)
            raise SystemExit(77)
        fail("exit {} for {}\n{}".format(done.returncode, command, detail[-800:]))
    output = done.stdout
    if cubic:
        output = output.replace(cubic, public_cubic)
    return output


def scenes_of(folder):
    tapes = sorted(folder.glob("scene-*.tape"))
    if not tapes:
        fail("no tapes in {}".format(folder.name))
    parsed = []
    for tape in tapes:
        try:
            item = parse_tape(tape.read_text())
        except ValueError as exc:
            fail("{}: {}".format(tape.name, exc))
        item["name"] = tape.name
        parsed.append(item)
    return parsed


def check_captions(folder):
    srt = (folder / "captions.srt").read_text()
    vtt = (folder / "captions.vtt").read_text()
    if "WEBVTT" not in vtt or "line:95%" not in vtt:
        fail("{} captions.vtt is missing the track cue".format(folder.name))
    if srt.replace(",", ".") not in vtt.replace(" line:95% align:center size:80%", ""):
        # The VTT is the SRT with comma timestamps rewritten and cue settings added.
        body = []
        for block in srt.strip().split("\n\n"):
            rows = block.splitlines()
            rows[1] = rows[1].replace(",", ".")
            body.append("\n".join(rows))
        for block in body:
            timing = block.splitlines()[1]
            if timing not in vtt:
                fail("{} vtt was not converted from srt ({})".format(folder.name, timing))


def check_static_folder(folder, version):
    parsed = scenes_of(folder)
    narration = (folder / "narration.txt").read_text().strip()
    paragraphs = [part.strip() for part in re.split(r"\n\s*\n", narration) if part.strip()]
    if len(paragraphs) != len(parsed):
        fail("{} narration has {} paragraphs for {} scenes".format(folder.name, len(paragraphs), len(parsed)))
    script = (folder / "script.md").read_text()
    if leaked(script) or leaked(narration):
        fail("{} contains a local path".format(folder.name))
    check_captions(folder)
    path = folder / "recorded.txt"
    have = path.read_text() if path.is_file() else ""
    expanded = expand_version(have, version)
    for item in parsed:
        for expect in item["expects"]:
            needle = expand_version(expect, version)
            if needle not in expanded:
                fail("{} {} missing {!r} in recorded.txt".format(folder.name, item["name"], needle))
    missing = [number for number in tokens(narration) if not present(number, expanded)]
    if missing:
        fail("{} narration numbers missing from recorded.txt: {}".format(folder.name, ", ".join(missing)))


def check_folder(folder, env, root, record, absent, version):
    parsed = scenes_of(folder)
    narration = (folder / "narration.txt").read_text().strip()
    paragraphs = [part.strip() for part in re.split(r"\n\s*\n", narration) if part.strip()]
    if len(paragraphs) != len(parsed):
        fail("{} narration has {} paragraphs for {} scenes".format(folder.name, len(paragraphs), len(parsed)))
    script = (folder / "script.md").read_text()
    if leaked(script) or leaked(narration):
        fail("{} contains a local path".format(folder.name))
    check_captions(folder)
    recorded = []
    held = False
    for item in parsed:
        if not 0.2 <= item["lead"] <= 0.45:
            fail("{} {} lead {:.2f} is outside 0.20-0.45".format(folder.name, item["name"], item["lead"]))
        if not item["commands"]:
            fail("{} {} has no command".format(folder.name, item["name"]))
        for name in item["tests"]:
            if name not in script:
                fail("{} script.md does not name {}".format(folder.name, name))
        stdout = []
        try:
            for command in item["commands"]:
                if leaked(command):
                    fail("{} command contains a local path".format(folder.name))
                try:
                    stdout.append(run_command(command, env, root))
                except SystemExit:
                    if held and "test -s" in command:
                        raise Absent(
                            "rendered report was not produced because an earlier scene was skipped"
                        )
                    raise
        except Absent as exc:
            held = True
            absent.append("{} {}: {}".format(folder.name, item["name"], exc))
            continue
        text = "\n".join(stdout)
        for expect in item["expects"]:
            needle = as_printed_here(folder, expand_version(expect, version))
            if needle not in text:
                fail("{} {} missing {!r}\n{}".format(folder.name, item["name"], needle, text[-500:]))
        recorded.append("## {}\n{}".format(item["name"], clean(text)))
    path = folder / "recorded.txt"
    have = path.read_text() if path.is_file() else ""
    if len(recorded) < len(parsed):
        # A skipped scene leaves the transcript partial: each scene that ran
        # still matches its own section, the narration, which quotes the
        # skipped scene too, is not checked, and --record does not rewrite it.
        sections = {}
        for block in re.split(r"(?m)^(?=## )", as_printed_here(folder, expand_version(have, version))):
            if block.startswith("## "):
                sections[block.splitlines()[0]] = block.rstrip() + "\n"
        for block in recorded:
            head = block.splitlines()[0]
            if stable(sections.get(head, "")) != stable(block.rstrip() + "\n"):
                fail("{} recorded.txt does not match the tape output for {}".format(folder.name, head[3:]))
        print(folder.name, "scenes", len(recorded), "of", len(parsed), "ran")
        return
    got = "\n".join(recorded).rstrip() + "\n"
    if folder.name == "migrate" and " method nauty " in got:
        path = folder / "recorded-nauty.txt"
        have = path.read_text() if path.is_file() else ""
    expanded = expand_version(have, version)
    # A system with counts of its own leaves the recorded text as it is.
    if record and as_printed_here(folder, expanded) == expanded:
        path.write_text(got)
        expanded = expand_version(got, version)
    if stable(as_printed_here(folder, expanded)) != stable(got):
        fail("{} recorded.txt does not match the tape output".format(folder.name))
    missing = [number for number in tokens(narration) if not present(number, expanded)]
    if missing:
        fail("{} narration numbers missing from recorded.txt: {}".format(folder.name, ", ".join(missing)))
    print(folder.name, "scenes", len(parsed), "recorded ok")


def check_embeds(root):
    """A claim in embed.txt is an /$/embed/ iframe. No claim renders nothing.

    The VTT file stays in the tree and is named in docs/videos/README.md.
    The reader page does not link it.
    """
    from video_page import (
        CARDS,
        CLAIMS,
        CUTS,
        check_player_markup,
        check_reader_copy,
        players_rst,
        read_claim,
        slugs,
    )

    videos = root / "docs" / "videos"
    if (videos / "lua-fennel").exists():
        fail("lua-fennel should be the lua slug")
    page = (root / "docs" / "orgmode" / "videos" / "index.org").read_text()
    readme = (videos / "README.md").read_text()
    bindings = (root / "docs" / "orgmode" / "user" / "howto" / "bindings.org").read_text()
    if "huggingface.co/datasets/d-SEAMS/docs-videos" in page:
        fail("videos page still points at the old dataset")
    check_reader_copy(page, readme, bindings)
    html = players_rst(videos)
    check_player_markup(html)
    found = slugs(videos)
    if set(found) != set(CUTS):
        fail("video cuts are {}, reader list is {}".format(
            ", ".join(found), ", ".join(CUTS)))
    claimed = 0
    for slug in found:
        folder = videos / slug
        if not (folder / "captions.vtt").is_file():
            fail("{} is missing captions.vtt".format(slug))
        claim = read_claim(folder)
        expected = CLAIMS.get(slug)
        if expected is None:
            if claim is not None:
                fail("{} has a claim that was not supplied".format(slug))
        else:
            name, claim_id = expected.split(":", 1)
            if claim != (name, claim_id):
                fail("{} embed.txt is not {}".format(slug, expected))
        marker = 'id="video-{}"'.format(slug)
        if claim is None:
            if marker in html:
                fail("{} has no claim and should render nothing".format(slug))
            continue
        claimed += 1
        src = "https://odysee.com/$/embed/{}:{}".format(claim[0], claim[1])
        title, sentence = CARDS[slug]
        if src not in html:
            fail("{} iframe is missing".format(slug))
        if marker not in html:
            fail("{} card is missing".format(slug))
        if "<h2>{}</h2>".format(title) not in html and '<h2 id="{}">{}</h2>'.format(slug, title) not in html:
            fail("{} title is missing".format(slug))
        if "<p>{}</p>".format(sentence) not in html:
            fail("{} description is missing".format(slug))
        if 'title="{}"'.format(title) not in html:
            fail("{} player title is missing".format(slug))
    if html.count('id="video-') != claimed:
        fail("player count {} does not match {} claims".format(
            html.count('id="video-'), claimed))
    print("video embeds ok")


def main():
    record = "--record" in sys.argv
    args = [item for item in sys.argv[1:] if item != "--record"]
    if len(args) != 5:
        fail("usage: video_tapes.py [--record] ROOT SEAMS LIBDIR LANGDIR BUILD")
    root, env = prepare(*args)
    from video_page import CUTS, NOTES
    check_embeds(root)
    videos = root / "docs" / "videos"
    names = sorted(path.name for path in videos.iterdir() if path.is_dir() and (path / "script.md").is_file())
    if set(names) != set(CUTS) | set(NOTES):
        fail("video folders are {}, cuts plus notes are {}".format(
            ", ".join(names), ", ".join(sorted(set(CUTS) | set(NOTES)))))
    if len(CUTS) != 20:
        fail("expected 20 cuts, found {}".format(len(CUTS)))
    # The Fortran, Julia, Lua, R and Rust recordings stay on the docs pages,
    # but their tapes build and run sources that moved to the binding
    # repositories (dseams-fortran, Dseams.jl, yodaStruct, dseams-r,
    # dseams-rs). Those repositories replay them; this tree checks only
    # their embeds above.
    version = project_version(root)
    for name in MOVED_TAPES:
        check_static_folder(videos / name, version)
    folders = [videos / name for name in CUTS if name not in MOVED_TAPES]
    absent = []
    for folder in folders:
        check_folder(folder, env, root, record, absent, version)
    if absent:
        for line in absent:
            print("skipped:", line)
        raise SystemExit(77)


if __name__ == "__main__":
    with temporary_root("seams-tapes-"):
        main()
