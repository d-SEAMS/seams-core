"""A frame range with a frame that fails exits 2 and says why.

usage: failed_frame.py SEAMS EXT

EXT is lammpstrj, gro, or con. For that one format the script writes three
frames of eight atoms and runs three ranges over them:

  * `seams ions --per-atom PATH` with a PATH that can be written exits 0,
    prints a line per frame, and writes a block per frame.
  * The same command with a PATH below a directory that does not exist exits
    2, prints nothing, and says on stderr that it cannot write PATH.
  * `seams read` on a copy whose second frame does not parse exits 2 and says
    on stderr what is wrong with it. A dump is read through its index, so the
    third frame is printed too. The other two readers go from frame to frame
    and end at the broken one.
"""

import os
import subprocess
import sys
import tempfile


# The corners of a cube of 3 Angstrom in a cell of 20 Angstrom.
ATOMS = [(x, y, z) for x in (4.0, 7.0) for y in (4.0, 7.0) for z in (4.0, 7.0)]
SIDE = 20.0
FRAMES = 3
BROKEN = 2


def lammpstrj(frame, broken):
    rows = [f"{i} 1 {x + 0.1 * frame:.3f} {y} {z}\n" for i, (x, y, z) in enumerate(ATOMS, 1)]
    if broken:
        rows.pop()
    return (
        f"ITEM: TIMESTEP\n{frame}\nITEM: NUMBER OF ATOMS\n{len(ATOMS)}\n"
        f"ITEM: BOX BOUNDS pp pp pp\n0 {SIDE}\n0 {SIDE}\n0 {SIDE}\n"
        "ITEM: ATOMS id type x y z\n" + "".join(rows)
    )


def gro(frame, broken):
    rows = []
    for i, (x, y, z) in enumerate(ATOMS, 1):
        first = "     one" if broken and i == 2 else f"{(x + 0.1 * frame) / 10:8.3f}"
        rows.append(f"{i:5d}{'SOL':<5}{'OW':>5}{i:5d}{first}{y / 10:8.3f}{z / 10:8.3f}\n")
    box = f"{SIDE / 10:10.5f}" * 3
    return f"frame {frame}\n{len(ATOMS):5d}\n" + "".join(rows) + box + "\n"


def con(frame, broken):
    rows = []
    for i, (x, y, z) in enumerate(ATOMS):
        first = "one" if broken and i == 1 else f"{x + 0.1 * frame:.3f}"
        rows.append(f"{first} {y} {z} 0 {i}\n")
    return (
        'Random Number Seed\n{"con_spec_version":2}\n'
        f"{SIDE}\t{SIDE}\t{SIDE}\n90.0\t90.0\t90.0\n0 0\n218 0 1\n1\n{len(ATOMS)}\n"
        "15.999\nO\nCoordinates of Component 1\n" + "".join(rows)
    )


# How a frame is written, which frames are printed when the second does not
# parse, and what the command says about it.
FORMATS = {
    "lammpstrj": (lammpstrj, [1, 3],
                  "LAMMPS dump frame is truncated: expected 8 atoms, read 7."),
    "gro": (gro, [1], "cannot read frame {frame} of {path}: "),
    "con": (con, [1], "cannot read frame {frame} of {path}: line "),
}


def check(command, status, lines, said):
    """Run a command and compare its exit, its printed lines, and its message."""
    try:
        proc = subprocess.run(command, capture_output=True, text=True, timeout=30)
    except subprocess.TimeoutExpired as exc:
        return "timed out: " + " ".join(command) + "\nstderr " + repr(exc.stderr)
    printed = proc.stdout.splitlines()
    same = len(printed) == len(lines) and all(
        got.startswith(want) for got, want in zip(printed, lines)
    )
    if proc.returncode == status and same and said in proc.stderr:
        print("ok " + " ".join(command[1:]))
        return None
    return (
        "command " + " ".join(command) + "\n"
        "exit " + str(proc.returncode) + "\n"
        "stdout " + repr(proc.stdout) + "\n"
        "stderr " + repr(proc.stderr) + "\n"
        "expected exit " + str(status) + ", lines that start with " + repr(lines)
        + ", and on stderr " + repr(said)
    )


def main():
    if len(sys.argv) != 3 or sys.argv[2] not in FORMATS:
        print("usage: failed_frame.py SEAMS " + "|".join(FORMATS), file=sys.stderr)
        return 2
    seams, ext = sys.argv[1:]
    write, readable, reason = FORMATS[ext]
    span = [seams, "--frame", "1", "--last", str(FRAMES)]
    with tempfile.TemporaryDirectory(prefix="failed-frame-" + ext + "-") as tmp:
        whole = os.path.join(tmp, "whole." + ext)
        torn = os.path.join(tmp, "torn." + ext)
        with open(whole, "w", encoding="ascii") as handle:
            handle.write("".join(write(f, False) for f in range(1, FRAMES + 1)))
        with open(torn, "w", encoding="ascii") as handle:
            handle.write("".join(write(f, f == BROKEN) for f in range(1, FRAMES + 1)))

        written = os.path.join(tmp, "state.lammpstrj")
        nowhere = os.path.join(tmp, "absent", "state.lammpstrj")
        ions = span + ["ions", whole, "--ion-types", "99", "--per-atom"]
        found = [
            check(ions + [written], 0, ["nop 8 "] * FRAMES, ""),
            check(ions + [nowhere], 2, [], "cannot write per-atom dump " + nowhere),
            check(span + ["read", torn], 2, [f"nop 8 frame {f} " for f in readable],
                  reason.format(frame=BROKEN, path=torn)),
        ]
        blocks = 0
        if os.path.exists(written):
            with open(written, encoding="ascii") as handle:
                blocks = handle.read().count("ITEM: TIMESTEP\n")
        if blocks != FRAMES:
            found.append(f"{written} holds {blocks} blocks, expected {FRAMES}")
    failures = [detail for detail in found if detail is not None]
    for detail in failures:
        print(detail, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
