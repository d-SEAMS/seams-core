# Copyright (c) d-SEAMS developers
"""Run plumed driver on ice.xyz. Skip only when plumed itself is absent.

The deck of the documentation has to find the ice. The same crystal in other
periodic images, in another cell of its lattice, turned and mirrored then has
to give the same values, and the bias on q6 the same forces and virial along
the turned axes. A DUMP file that cannot be written ends the run.
"""

import errno
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from e2e_common import external_library, temporary_root  # noqa: E402

if shutil.which("plumed") is None:
    print("plumed is not installed")
    sys.exit(77)

build = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("build")
plugin = external_library(build, "libSeamsPlumed.so")
if plugin is None:
    print("plumed is installed but libSeamsPlumed.so was not built")
    sys.exit(1)

here = Path(__file__).resolve().parent
XYZ = here / "ice.xyz"


def started(work_dir, deck, frames, *options):
    """plumed driver on the frames of an xyz file, as a finished process."""
    work = work_dir / "plumed.driver.dat"
    work.write_text(deck)
    env = os.environ.copy()
    env["PLUMED_NUM_THREADS"] = env.get("PLUMED_NUM_THREADS", "1")
    # Preloading libasan into this plumed binary dies with SIGILL inside
    # the runtime, before the plugin is opened. The plugin is linked to
    # libasan, so the runtime arrives when plumed dlopens it. That order
    # is what verify_asan_link_order accepts.
    env.pop("LD_PRELOAD", None)
    asan = env.get("ASAN_OPTIONS", "")
    if "verify_asan_link_order" not in asan:
        env["ASAN_OPTIONS"] = "verify_asan_link_order=0" + ((":" + asan) if asan else "")
    return subprocess.run(
        ["plumed", "driver", "--plumed", str(work), "--ixyz", str(frames), *options],
        check=False,
        capture_output=True,
        text=True,
        cwd=work_dir,
        env=env,
    )


def driver(work_dir, deck, frames, *options):
    """plumed driver on the frames of an xyz file. Returns what it printed."""
    done = started(work_dir, deck, frames, *options)
    if done.returncode != 0:
        sys.stderr.write(done.stdout)
        sys.stderr.write(done.stderr)
        sys.exit(done.returncode)
    return done.stdout


def colvar_rows(path, printed):
    """The numbers of a colvar file, one list per frame, without the time."""
    if not path.is_file():
        sys.stderr.write(printed)
        sys.exit("plumed driver wrote no colvar")
    return [[float(word) for word in line.split()[1:]]
            for line in path.read_text().splitlines()
            if line and not line.startswith("#")]


def documented_deck(work_dir):
    """The deck beside this file finds cubic ice in every atom."""
    # FILE=colvar is relative. Two drivers in one meson run used to share
    # engines/plumed/colvar and PLUMED's bck.* rename. The deck and the
    # colvar stay in a private directory, and FILE= is absolute.
    colvar = work_dir / "colvar"
    deck = (here / "plumed.dat").read_text().replace("./libSeamsPlumed.so", str(plugin))
    printed = driver(work_dir, deck.replace("FILE=colvar", "FILE=" + str(colvar)), XYZ)
    rows = colvar_rows(colvar, printed)
    ice = rows[-1][1] if rows and len(rows[-1]) >= 2 else None
    if ice is None or abs(ice - 1.0) > 1e-6:
        sys.stderr.write(colvar.read_text())
        sys.exit(f"seams.ice is {ice}, expected 1")
    print(printed)
    print("seams.ice", ice)


def times(matrix, vector):
    return [sum(m * v for m, v in zip(row, vector)) for row in matrix]


def product(left, right):
    return [[sum(row[k] * right[k][j] for k in range(3)) for j in range(3)] for row in left]


def transposed(matrix):
    return [list(column) for column in zip(*matrix)]


def about(axis, degrees):
    """The rotation about the axis x (0), y (1) or z (2)."""
    angle = math.radians(degrees)
    c, s = math.cos(angle), math.sin(angle)
    j, k = (axis + 1) % 3, (axis + 2) % 3
    out = [[float(row == column) for column in range(3)] for row in range(3)]
    out[j][j], out[j][k], out[k][j], out[k][k] = c, -s, s, c
    return out


def crystal():
    """Edge and atoms of ice.xyz. The atoms are displaced by up to 0.004 nm,
    because the forces of the perfect crystal are zero."""
    lines = XYZ.read_text().splitlines()
    edge = float(lines[1].split()[0])
    atoms = [[float(word) for word in line.split()[1:4]] for line in lines[2:2 + int(lines[0])]]
    return edge, [[x + 0.004 * math.sin(1.7 * i + 2.3 * d) for d, x in enumerate(atom)]
                  for i, atom in enumerate(atoms)]


def forces_of(path, count):
    """Virial (three rows) and forces of each frame of a forces file."""
    lines = path.read_text().splitlines()
    frames = []
    for at in range(0, len(lines), 2 + count):
        if int(lines[at]) != count:
            sys.exit(f"{path}: {lines[at]} atoms, expected {count}")
        # --dump-full-virial puts all nine components on one line.
        nine = [float(word) for word in lines[at + 1].split()]
        rows = [line.split()[1:] for line in lines[at + 2:at + 2 + count]]
        frames.append(([nine[k:k + 3] for k in (0, 3, 6)],
                       [[float(word) for word in row] for row in rows]))
    return frames


def largest(rows):
    return max(abs(x) for row in rows for x in row)


def apart(rows, others):
    return max(abs(x - y) for row, other in zip(rows, others) for x, y in zip(row, other))


def other_frames(work_dir):
    """One crystal, given in several ways, is one crystal."""
    edge, atoms = crystal()
    cube = [[edge, 0.0, 0.0], [0.0, edge, 0.0], [0.0, 0.0, edge]]
    # a, a + b and c - a + b span the same lattice.
    leaning = [[edge, 0.0, 0.0], [edge, edge, 0.0], [-edge, edge, edge]]
    elsewhere = [[x + edge * (i // 3 ** d % 3 - 1) for d, x in enumerate(atom)]
                 for i, atom in enumerate(atoms)]
    still = about(2, 0.0)
    about_z = about(2, 30.0)
    any_way = product(about(2, 40.0), product(about(0, 65.0), about(1, -20.0)))
    exchange = [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
    cases = [
        ("the cube", cube, atoms, still),
        ("atoms in other images", cube, elsewhere, still),
        ("another cell of the lattice", leaning, atoms, still),
        ("turned by 30 degrees about z", cube, atoms, about_z),
        ("another cell, turned about z", leaning, atoms, about_z),
        ("turned about two axes", leaning, atoms, any_way),
        ("mirrored", leaning, atoms, exchange),
        ("mirrored and turned", leaning, atoms, product(any_way, exchange)),
    ]
    frames = work_dir / "frames.xyz"
    with frames.open("w") as out:
        for _, cell, places, turn in cases:
            rows = [times(turn, row) for row in cell]
            out.write(f"{len(places)}\n")
            out.write(" ".join(f"{x:.17g}" for row in rows for x in row) + "\n")
            for place in places:
                out.write("O " + " ".join(f"{x:.17g}" for x in times(turn, place)) + "\n")
    colvar = work_dir / "colvar.frames"
    forces = work_dir / "forces"
    printed = driver(work_dir, f"""LOAD FILE={plugin}
seams: SEAMS ATOMS=1-{len(atoms)} CUTOFF=3.5
RESTRAINT ARG=seams.q6 AT=0.5 KAPPA=10.0
PRINT ARG=seams.q6,seams.ice,seams.ring,seams.hexagonal,seams.six FILE={colvar} FMT=%.15g
""", frames, "--dump-forces", str(forces), "--dump-forces-fmt", "%.15g", "--dump-full-virial")
    values = colvar_rows(colvar, printed)
    pushed = forces_of(forces, len(atoms))
    if len(values) != len(cases) or len(pushed) != len(cases):
        sys.exit(f"{len(values)} rows and {len(pushed)} sets of forces for {len(cases)} frames")
    virial, force = pushed[0]
    if values[0][1] != 1.0 or largest(force) < 1e-3 or largest(virial) < 1e-3:
        sys.exit(f"the displaced crystal has ice {values[0][1]}, force {largest(force)}, "
                 f"virial {largest(virial)}")
    wrong = 0
    # q6 comes from angles alone, so a cell that grows evenly does no work.
    trace = sum(virial[d][d] for d in range(3))
    if abs(trace) > 1e-5 * largest(virial):
        wrong += 1
        print(f"the trace of the virial is {trace}, its largest component {largest(virial)}",
              file=sys.stderr)
    for (name, _, _, turn), row, (tensor, vectors) in zip(cases, values, pushed):
        gaps = {
            "q6": abs(row[0] - values[0][0]),
            "counts": max(abs(x - y) for x, y in zip(row[1:], values[0][1:])),
            "force": apart(vectors, [times(turn, f) for f in force]) / largest(force),
            "virial": apart(tensor, product(turn, product(virial, transposed(turn))))
                      / largest(virial),
        }
        print(f"{name}: q6 {row[0]:.12f} ice {row[1]:g} six {row[4]:g}, apart by "
              + ", ".join(f"{key} {gap:.1e}" for key, gap in gaps.items()))
        limits = {"q6": 1e-10, "counts": 0.0, "force": 1e-7, "virial": 1e-7}
        far = [key for key, gap in gaps.items() if not gap <= limits[key]]
        if far:
            wrong += 1
            print(f"{name}: {', '.join(far)} differ from those of the cube", file=sys.stderr)
    if wrong:
        sys.exit(f"{wrong} of the checks on the turned frames failed")


def lost_dumps(work_dir):
    """A DUMP without a place, and one on a full device where there is one."""
    cases = [(work_dir / "absent" / "frames.lammpstrj", errno.ENOENT)]
    if os.path.exists("/dev/full"):
        cases.append((Path("/dev/full"), errno.ENOSPC))
    for place, why in cases:
        done = started(work_dir, f"""LOAD FILE={plugin}
seams: SEAMS ATOMS=1-64 CUTOFF=3.5 DUMP={place}
PRINT ARG=seams.q6 FILE={work_dir / "colvar.lost"}
""", XYZ)
        said = f"cannot write DUMP file {place}: {os.strerror(why)}"
        if done.returncode == 0 or said not in done.stdout + done.stderr:
            sys.stderr.write(done.stdout + done.stderr)
            sys.exit(f"plumed driver ended with {done.returncode}, expected an error and {said!r}")
        print(said)


with temporary_root("seams-driver-") as name:
    documented_deck(Path(name))
    other_frames(Path(name))
    lost_dumps(Path(name))
