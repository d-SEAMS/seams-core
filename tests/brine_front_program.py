"""brine_front reads every frame of a dump and labels the waters of the first.

usage: brine_front_program.py BRINE_FRONT SEAMS

The crystal waters of each frame are compared with the census that
`seams chill-plus` prints for it, and the label file with the atoms of the dump.
"""

import math
import os
import subprocess
import sys
import tempfile

BRINE = "input/traj/nacl_front.lammpstrj"
THREE = "input/traj/nucleation_three.lammpstrj"
CRYSTAL = ("cubic", "hexagonal", "reCubic", "reHex")

failures = []


def check(holds, what):
    """Note a statement that does not hold."""
    print(("ok " if holds else "wrong: ") + what)
    if not holds:
        failures.append(what)


def run(*command):
    """Standard output of a command that has to succeed."""
    proc = subprocess.run(command, capture_output=True, text=True, timeout=120)
    if proc.returncode != 0:
        raise SystemExit("exit " + str(proc.returncode) + ": " + " ".join(command) + "\n"
                         + proc.stdout[-600:] + proc.stderr[-600:])
    return proc.stdout


def named(line):
    """The values of a line `name value name value ...` by their names."""
    words = line.split()
    return dict(zip(words[0::2], words[1::2]))


def walk(brine_front, dump, *options):
    """The frames that brine_front prints and the number its summary gives."""
    lines = run(brine_front, dump, *options).splitlines()
    foreign = [line for line in lines
               if not line.startswith(("frame ", "pocket_sizes ", "summary "))]
    check(not foreign, "no line but rows on its standard output" + "".join(foreign[:1]))
    frames = [named(line) for line in lines if line.startswith("frame ")]
    summary = [line.split() for line in lines if line.startswith("summary frames ")]
    return frames, int(summary[0][2]) if len(summary) == 1 else -1


def census(seams, dump, frame):
    """Crystal waters of one frame by the command."""
    text = run(seams, "--frame", str(frame), "chill-plus", dump, "--type", "1", "--cutoff", "3.5")
    counts = named(next(line for line in text.splitlines() if line.startswith("nop ")))
    return sum(int(counts.get(name, 0)) for name in CRYSTAL)


def waters(dump):
    """Place of each atom of type 1 in the first frame of a dump `id type x y z`."""
    places = {}
    with open(dump, encoding="ascii") as lines:
        for line in lines:
            if line.startswith("ITEM: ATOMS id type x y z"):
                break
        for line in lines:
            if line.startswith("ITEM:"):
                break
            atom, kind, *place = line.split()
            if kind == "1":
                places[int(atom)] = [float(word) for word in place]
    return places


def main():
    if len(sys.argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    brine_front, seams = sys.argv[1:]

    with tempfile.TemporaryDirectory(prefix="brine-front-") as tmp:
        labels = os.path.join(tmp, "labels.txt")
        frames, count = walk(brine_front, BRINE, "--labels", labels)
        check(len(frames) == 1 and count == 1, "one frame of the brine dump")
        crystal = census(seams, BRINE, 1)
        check(crystal > 0 and [int(f["n_crystal"]) for f in frames] == [crystal],
              "its crystal waters are the " + str(crystal) + " of the command")
        ions = [sum(int(f["n_" + side + "_ion"]) for side in ("ice", "front", "liquid"))
                for f in frames]
        check(ions == [9], "each of its nine ions is in the ice, at the front or in the liquid")
        with open(labels, encoding="ascii") as handle:
            rows = [line.split() for line in handle if not line.startswith("#")]
        places = waters(BRINE)
        check(len(rows) == 864 and {int(row[1]) for row in rows} == set(places),
              "a label for each of its 864 waters")
        check(all(math.isclose(float(word), value, abs_tol=1e-4)
                  for row in rows for word, value in zip(row[2:5], places[int(row[1])])),
              "the places in the label file are those of the dump")
        check(sum(int(row[6]) for row in rows) == crystal,
              "the label file marks the same number of crystal waters")

    frames, count = walk(brine_front, THREE, "--every", "100", "--dt-ps", "0.5")
    check(len(frames) == 3 and count == 3, "three frames of the nucleation dump")
    check([int(f["n_crystal"]) for f in frames] == [census(seams, THREE, k) for k in (1, 2, 3)],
          "their crystal waters are those of the command")
    check(all(math.isclose(float(f["t_ns"]), 0.05 * k, abs_tol=1e-9)
              for k, f in enumerate(frames)), "their times are 0, 0.05 and 0.1 ns")
    frames, count = walk(brine_front, THREE, "--max-frames", "2")
    check(len(frames) == 2 and count == 2, "--max-frames 2 stops after two")
    frames, count = walk(brine_front, THREE, "--max-frames", "5")
    check(len(frames) == 3 and count == 3, "--max-frames 5 stops after the last of three")

    for what in failures:
        print("wrong: " + what, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
