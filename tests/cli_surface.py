"""Exercise each seams command and the errors a user can hit.

usage: cli_surface.py SEAMS
"""

import gzip
import json
import os
import subprocess
import sys
import tempfile


def run(seams, args, env=None):
    return subprocess.run([seams, *args], capture_output=True, text=True, env=env)


def _peak(seams, args):
    # The exit status of one run and its largest resident size, which every
    # system counts in a unit of its own.
    child = subprocess.Popen([seams, *args], stdout=subprocess.DEVNULL,
                             stderr=subprocess.DEVNULL)
    _, status, usage = os.wait4(child.pid, 0)
    child.returncode = os.waitstatus_to_exitcode(status)
    return child.returncode, usage.ru_maxrss


def _write_interface(path):
    source = "input/traj/interface_f0.lammpstrj"
    with open(source, encoding="ascii") as src, open(path, "w", encoding="ascii") as dst:
        dst.write(src.read())


def _write_gro(path):
    with open(path, "w", encoding="ascii") as handle:
        handle.write(
            "frame one\n    1\n"
            "    1SOL     OW    1   0.000   0.000   0.000\n"
            "   2.00000   2.00000   2.00000\n"
            "frame two\n    1\n"
            "    1SOL     OW    1   0.100   0.100   0.000\n"
            "   2.00000   2.00000   2.00000\n"
        )


def _write_pdb(path):
    with open(path, "w", encoding="ascii") as handle:
        handle.write(
            "ATOM      1  OW  SOL     1       0.000   0.000   0.000"
            "  1.00  0.00           O\nEND\n"
        )


def _write_run(path):
    # Frame 1 is a molecule, frame 2 is empty, frame 3 is a molecule.
    # A strict read must keep the empty frame's failure after frame 3.
    chunks = []
    for step, n in ((0, 1), (1, 0), (2, 1)):
        body = "" if n == 0 else "1 1 0 0 0\n"
        chunks.append(
            f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{n}\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
            "ITEM: ATOMS id type x y z\n" + body
        )
    with open(path, "w", encoding="ascii") as handle:
        handle.write("".join(chunks))


def _write_gap(path):
    with open(path, "w", encoding="ascii") as handle:
        handle.write(
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
            "ITEM: ATOMS id type x y z\n1 1 0 0 0\n"
            "ITEM: TIMESTEP\n1\nITEM: NUMBER OF ATOMS\n0\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
            "ITEM: ATOMS id type x y z\n"
        )


def _write_three_types(path):
    with open(path, "w", encoding="ascii") as handle:
        handle.write(
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n3\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\n"
            "ITEM: ATOMS id type x y z\n"
            "1 1 0.0 0.0 0.0\n"
            "2 2 3.0 0.0 0.0\n"
            "3 3 0.0 3.0 0.0\n"
        )


def _plain(text):
    import re
    return re.sub(r"\x1b\[[0-9;]*m", "", text)


def _shell(text):
    import re
    match = re.search(r"shell\s+([0-9.]+)", _plain(text))
    return float(match.group(1)) if match else None


def _write_two_water(path):
    rows = [
        "ITEM: TIMESTEP",
        "0",
        "ITEM: NUMBER OF ATOMS",
        "5",
        "ITEM: BOX BOUNDS pp pp pp",
        "0 20",
        "0 20",
        "0 20",
        "ITEM: ATOMS id mol type x y z",
        "1 1 9 10 10 10",
        "2 2 1 12 10 10",
        "3 3 1 10 12 10",
        "4 4 2 8 10 10",
        "5 5 2 10 8 10",
    ]
    with open(path, "w", encoding="ascii") as handle:
        handle.write("\n".join(rows) + "\n")


def _write_four_site(path):
    # Two equal frames of two waters. The oxygen (type 2) and the charge site
    # (type 3) stand once in a molecule each, so only --water-types tells which
    # of them bonds.
    rows = []
    for step in (0, 1):
        rows += ["ITEM: TIMESTEP", str(step), "ITEM: NUMBER OF ATOMS", "8",
                 "ITEM: BOX BOUNDS pp pp pp", "0 20", "0 20", "0 20",
                 "ITEM: ATOMS id mol type x y z",
                 "1 1 2 5.0 10.0 10", "2 1 1 5.8 10.6 10", "3 1 1 4.2 10.6 10", "4 1 3 5.0 10.2 10",
                 "5 2 2 8.0 10.0 10", "6 2 1 8.8 10.6 10", "7 2 1 7.2 10.6 10", "8 2 3 8.0 10.2 10"]
    with open(path, "w", encoding="ascii") as handle:
        handle.write("\n".join(rows) + "\n")


def _write_named_ice(path, step=1, second=1):
    # Two equal frames of the ice with two hydrogens behind each oxygen. The
    # hydrogens are of type 2 and every second oxygen is of the type `second`,
    # so the names alone tell the oxygens. The IDs are `step` apart.
    with open("input/traj/ice1h.lammpstrj", encoding="ascii") as handle:
        lines = handle.read().splitlines()
    atoms = []
    for k, line in enumerate(lines[9:]):
        x, y, z = (float(word) for word in line.split()[2:5])
        atoms += [(second if k % 2 else 1, "O", x, y, z),
                  (2, "H", x + 0.6, y + 0.7, z), (2, "H", x - 0.6, y + 0.7, z)]
    frame = [*lines[:3], str(len(atoms)), *lines[4:8], "ITEM: ATOMS id type element x y z"]
    frame += [f"{step * k + 1} {kind} {name} {x:.8f} {y:.8f} {z:.8f}"
              for k, (kind, name, x, y, z) in enumerate(atoms)]
    with open(path, "w", encoding="ascii") as handle:
        handle.write("\n".join(frame + frame) + "\n")


def _write_bonded_waters(path):
    # Two equal frames of two waters with one hydrogen bond. The names tell that
    # the oxygens are of type 1 and the hydrogens of type 2.
    rows = []
    for step in (0, 1):
        rows += ["ITEM: TIMESTEP", str(step), "ITEM: NUMBER OF ATOMS", "6",
                 "ITEM: BOX BOUNDS pp pp pp", "0 20", "0 20", "0 20",
                 "ITEM: ATOMS id mol type element x y z",
                 "1 1 1 O 5.00 10.00 10", "2 1 2 H 5.96 10.00 10", "3 1 2 H 4.76 10.93 10",
                 "4 2 1 O 7.80 10.00 10", "5 2 2 H 8.40 10.76 10", "6 2 2 H 8.40 9.24 10"]
    with open(path, "w", encoding="ascii") as handle:
        handle.write("\n".join(rows) + "\n")


def _write_example(path, molecules):
    # Two equal frames of the example trajectory, with or without its column of
    # molecules.
    with open("input/traj/exampleTraj.lammpstrj", encoding="ascii") as handle:
        lines = handle.read().splitlines()
    column = lines[8].split().index("mol") - 2
    rows = lines[:8]
    rows.append(lines[8] if molecules else lines[8].replace(" mol", ""))
    for line in lines[9:]:
        words = line.split()
        if not molecules:
            del words[column]
        rows.append(" ".join(words))
    with open(path, "w", encoding="ascii") as handle:
        handle.write("\n".join(rows + rows) + "\n")


def _write_chains(path, ids):
    # A chain of three atoms across the edge of the cell, a pair and a single
    # atom. Neighbours are 3 Angstrom apart.
    places = ("29 2 2", "2 2 2", "5 2 2", "2 15 2", "5 15 2", "20 20 20")
    with open(path, "w", encoding="ascii") as handle:
        handle.write(
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n6\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 30\n0 30\n0 30\n"
            "ITEM: ATOMS id type x y z\n"
        )
        for number, place in zip(ids, places):
            handle.write(f"{number} 1 {place}\n")


def _write_mixed_waters(path):
    # Two waters with one hydrogen bond in frames that differ in the order of
    # the atoms and in what tells the oxygens: type 2 for O and 1 for H, names
    # of the elements, or nothing. Two types of named oxygens are refused.
    waters = [("O", 1, "5.00 10.00 10"), ("H", 1, "5.96 10.00 10"), ("H", 1, "4.76 10.93 10"),
              ("O", 2, "7.80 10.00 10"), ("H", 2, "8.40 10.76 10"), ("H", 2, "8.40 9.24 10")]
    frames = (
        ((0, 1, 2, 3, 4, 5), "2 1 1 2 1 1", ""),
        ((1, 0, 2, 3, 4, 5), "2 1 1 2 1 1", ""),
        ((4, 1, 0, 2, 3, 5), "3 2 2 3 2 2", " element"),
        ((0, 1, 2, 3, 4, 5), "3 4 4 3 4 4", ""),
        ((2, 1, 0, 5, 4, 3), "1 2 2 3 2 2", " element"),
        ((5, 4, 3, 2, 1, 0), "2 1 1 2 1 1", " element"),
    )
    rows = []
    for step, (order, kinds, names) in enumerate(frames):
        rows += ["ITEM: TIMESTEP", str(step), "ITEM: NUMBER OF ATOMS", "6",
                 "ITEM: BOX BOUNDS pp pp pp", "0 20", "0 20", "0 20",
                 f"ITEM: ATOMS id mol type x y z{names}"]
        for k in order:
            name, molecule, place = waters[k]
            rows.append(f"{k + 1} {molecule} {kinds.split()[k]} {place}"
                        + (f" {name}" if names else ""))
    with open(path, "w", encoding="ascii") as handle:
        handle.write("\n".join(rows) + "\n")
    return len(frames)


def _write_pdb_ion(path):
    # A potassium ion with two of three waters beside it. The file has no cell.
    places = (("K", 5.0, 5.0, 5.0), ("O", 7.4, 5.0, 5.0), ("O", 5.0, 2.6, 5.0),
              ("O", 5.0, 5.0, 14.0))
    with open(path, "w", encoding="ascii") as handle:
        for number, (element, *place) in enumerate(places, start=1):
            x, y, z = place
            handle.write(
                f"ATOM  {number:5d} {element:<4s} SOL  {number:4d}    {x:8.3f}{y:8.3f}{z:8.3f}"
                f"  1.00  0.00          {element:>2s}\n")
        handle.write("END\n")


def _write_sheets(path, heights):
    # One frame of two atoms for each height of the cell. Zero is no cell.
    rows = []
    for step, height in enumerate(heights):
        rows += ["ITEM: TIMESTEP", str(step), "ITEM: NUMBER OF ATOMS", "2",
                 "ITEM: BOX BOUNDS pp pp pp", "0 20", "0 20", f"0 {height}",
                 "ITEM: ATOMS id type x y z", "1 1 5 5 0", "2 1 8 5 0"]
    with open(path, "w", encoding="ascii") as handle:
        handle.write("\n".join(rows) + "\n")


def _write_leaning_ice(path, tilts):
    # Cubic ice of 64 waters. The second and the third edge of the cell lean by
    # these multiples of the edge: xy, xz and yz. Without them the cell is upright.
    edge = 8 * 2.75 / 3 ** 0.5
    sites = ((0, 0, 0), (2, 2, 0), (2, 0, 2), (0, 2, 2), (1, 1, 1), (3, 3, 1), (3, 1, 3), (1, 3, 3))
    rows = ["ITEM: TIMESTEP", "0", "ITEM: NUMBER OF ATOMS", "64"]
    if tilts is None:
        rows += ["ITEM: BOX BOUNDS pp pp pp", *[f"0 {edge!r}"] * 3]
    else:
        xy, xz, yz = (edge * tilt for tilt in tilts)
        corners = (0.0, xy, xz, xy + xz)
        rows += ["ITEM: BOX BOUNDS xy xz yz pp pp pp",
                 f"{min(corners)!r} {edge + max(corners)!r} {xy!r}",
                 f"{min(0.0, yz)!r} {edge + max(0.0, yz)!r} {xz!r}", f"0 {edge!r} {yz!r}"]
    rows.append("ITEM: ATOMS id type x y z")
    for number in range(64):
        block, site = divmod(number, 8)
        corner = (block & 1, block >> 1 & 1, block >> 2)
        place = ((4 * c + s) / 8 * edge for c, s in zip(corner, sites[site]))
        rows.append(f"{number + 1} 1 " + " ".join(map(repr, place)))
    with open(path, "w", encoding="ascii") as handle:
        handle.write("\n".join(rows) + "\n")


def _write_ions(path):
    with open(path, "w", encoding="ascii") as handle:
        handle.write(
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\n"
            "ITEM: ATOMS id type x y z\n"
            "1 1 0.0 0.0 0.0\n"
            "2 2 2.0 0.0 0.0\n"
        )


# Every command that analyses a frame, with the options that it cannot do without.
_ANALYSES = (
    ["chill"], ["chill-plus"], ["ovito-chill+"], ["symmetry"], ["cages"], ["rings"], ["prisms"],
    ["cluster"], ["fingerprint"], ["steinhardt"], ["rdf"], ["cn"], ["density-z"],
    ["ions", "--ion-types", "2"], ["f4", "--htype", "2"], ["hbonds", "--htype", "2"],
    ["pairs", "--site", "1=cationHead,2=anion"], ["domains", "--site", "1=polar,2=apolar"],
)


def surface(work):
    seams = sys.argv[1]
    ice = "input/traj/ice1h.lammpstrj"
    aliased = run(seams, ["rdf", ice, "--types", "1,1", "--cutoff", "3.5"])
    paired = run(seams, ["rdf", ice, "--pair-types", "1,1", "--cutoff", "3.5"])
    if (aliased.returncode != 0 or paired.returncode != 0
            or aliased.stdout != paired.stdout):
        sys.stderr.write(
            "types alias output\n" + aliased.stdout + paired.stdout
            + aliased.stderr + paired.stderr)
        return 1
    if "--types is deprecated; use --pair-types" not in aliased.stderr:
        sys.stderr.write("types alias warning\n" + aliased.stderr)
        return 1
    if "deprecated" in paired.stderr:
        sys.stderr.write("pair-types warning\n" + paired.stderr)
        return 1
    help_run = run(seams, ["--help"])
    help_text = _plain(help_run.stdout)
    if (help_run.returncode != 0 or "--color-types" not in help_text
            or "--colour-types" in help_text):
        sys.stderr.write("colour-types help\n" + help_text + help_run.stderr)
        return 1
    # Six digits hide the rounding by which the two SOAP routes differ. A
    # name that is no route fails, so a passing run did read the option.
    spectra = [run(seams, ["soap", ice, "--type", "1"] + route)
               for route in ([], ["--soap-route", "component"], ["--soap-route", "angle"])]
    first = [line.split() for line in _plain(spectra[0].stdout).splitlines()]
    if (any(r.returncode != 0 or r.stdout != spectra[0].stdout for r in spectra)
            or first[0] != ["nop", "128", "width", "50"] or len(first) != 11
            or any(len(row) != 7 for row in first[1:]) or float(first[1][2]) <= 0.0):
        sys.stderr.write("soap routes\n" + "".join(r.stdout + r.stderr for r in spectra))
        return 1
    colored = run(seams, ["fingerprint", ice, "--type", "1", "--hops", "1", "--color-types"])
    british = run(seams, ["fingerprint", ice, "--type", "1", "--hops", "1", "--colour-types"])
    plain = run(seams, ["fingerprint", ice, "--type", "1", "--hops", "1"])
    if (colored.returncode != 0 or british.returncode != 0 or plain.returncode != 0
            or colored.stdout != british.stdout or colored.stderr != british.stderr
            or colored.stdout == plain.stdout):
        sys.stderr.write(
            "colour-types alias\n" + colored.stdout + british.stdout + plain.stdout
            + colored.stderr + british.stderr + plain.stderr)
        return 1
    # Without a type the names of a dump give the oxygens, in one frame and in a
    # range, and the command prints what it prints for the ice alone.
    both = ["--frame", "1", "--last", "2", "--jobs", "2"]
    for step in (1, 2):
        named = os.path.join(work, f"named{step}.lammpstrj")
        _write_named_ice(named, step)
        for guess, asked in (
            (["read", named], ["read", ice]),
            (["chill-plus", named], ["chill-plus", ice, "--type", "1"]),
            ([*both, "chill-plus", named], [*both, "chill-plus", named, "--type", "1"]),
        ):
            got = run(seams, guess)
            want = run(seams, asked)
            if (got.returncode != 0 or want.returncode != 0 or not want.stdout
                    or got.stdout != want.stdout):
                sys.stderr.write(
                    "oxygens by name " + " ".join(guess) + "\n" + got.stdout + got.stderr
                    + want.stdout + want.stderr)
                return 1
    several = os.path.join(work, "several.lammpstrj")
    _write_named_ice(several, second=3)
    reason = (f"cannot read frame 1 of {several}: the atoms named oxygen have the types 1, 3; "
              "ask for one type")
    refused = run(seams, ["read", several])
    scored = run(seams, ["chill-plus", several])
    single = run(seams, ["read", several, "--type", "1"])
    if (refused.returncode != 2 or refused.stdout or reason not in _plain(refused.stderr)
            or scored.returncode != 2 or reason not in _plain(scored.stdout)
            or single.returncode != 0 or not _plain(single.stdout).startswith("nop 64 ")):
        sys.stderr.write(
            "oxygens of two types\n" + refused.stdout + refused.stderr + scored.stdout
            + scored.stderr + single.stdout + single.stderr)
        return 1
    # --htype is 1 when it is not given, and one type is not both the oxygens
    # and the hydrogens of a guess.
    waters = os.path.join(work, "waters.lammpstrj")
    _write_bonded_waters(waters)
    vacant = os.path.join(work, "vacant.lammpstrj")
    _write_gap(vacant)
    equal = "oxygens and hydrogens both have type 1; pass --type and --htype"
    for args, status, line, said in (
        (["hbonds", waters, "--type", "1", "--htype", "2"], 0, "nop 2 hbonds 1\n", ""),
        (["hbonds", waters, "--htype", "2"], 0, "nop 2 hbonds 1\n", ""),
        (["hbonds", waters], 2, "", equal),
        ([*both, "hbonds", waters], 2, "", equal),
        (["hbonds", ice], 2, "", equal),
        (["--frame", "2", "hbonds", vacant], 0, "nop 0 hbonds 0\n", ""),
    ):
        got = run(seams, args)
        if (got.returncode != status or _plain(got.stdout) != line
                or said not in _plain(got.stderr)):
            sys.stderr.write(
                "types of a bond " + " ".join(args) + " " + str(got.returncode) + "\n"
                + got.stdout + got.stderr)
            return 1
    # The atoms of a dump have the same bonds and the same F4 with and without a
    # column of molecules, alone and in a range.
    copies = [os.path.join(work, name) for name in ("labelled.lammpstrj", "bare.lammpstrj")]
    for path, column in zip(copies, (True, False)):
        _write_example(path, column)
    asked = (["hbonds"], "nop 250 hbonds 460\n"), (["hbonds", "--donors"],
             "nop 250 hbonds 460\n"), (["f4"], "nop 750 f4 ")
    for span in (["--frame", "2"], both):
        for (command, *flags), wanted in asked:
            labelled, bare = (
                run(seams, [*span, command, path, "--type", "2", "--htype", "1", *flags])
                for path in copies)
            if (labelled.returncode != 0 or bare.returncode != 0
                    or wanted not in _plain(labelled.stdout) or "nan" in labelled.stdout
                    or bare.stdout != labelled.stdout):
                sys.stderr.write(
                    "without molecules " + " ".join([*span, command, *flags]) + "\n"
                    + labelled.stdout + labelled.stderr + bare.stdout + bare.stderr)
                return 1
    # The hydrogen is 1.06 from an atom of type 3 and 1.5 from an oxygen, which
    # does not hold it.
    beside = os.path.join(work, "beside.lammpstrj")
    with open(beside, "w", encoding="ascii") as handle:
        handle.write(
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n4\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\n"
            "ITEM: ATOMS id type x y z\n"
            "1 1 5.0 5.0 5.0\n2 3 6.5 6.06 5.0\n3 1 8.4 5.0 5.0\n4 2 6.5 5.0 5.0\n"
        )
    held = run(seams, ["hbonds", beside, "--type", "1", "--htype", "2", "--donors"])
    if held.returncode != 0 or _plain(held.stdout) != "nop 2 hbonds 0\n":
        sys.stderr.write("hydrogen of another type\n" + held.stdout + held.stderr)
        return 1
    # The largest cluster is the chain, whatever the IDs of its atoms are.
    chains = os.path.join(work, "chains.lammpstrj")
    for ids in ((1, 2, 3, 4, 5, 6), (4, 7, 10, 13, 16, 19), (6, 5, 4, 3, 2, 1)):
        _write_chains(chains, ids)
        joined = run(seams, ["cluster", chains, "--type", "1", "--cutoff", "3.5"])
        if (joined.returncode != 0
                or joined.stdout != "nop 6 largest 3 subset 6 percolation 0.5\n"):
            sys.stderr.write(f"cluster of the IDs {ids}\n" + joined.stdout + joined.stderr)
            return 1
    # A frame that holds every type gives the cluster of one of them, the asked
    # one or that of the first atom. An XYZ file names no molecules, and the
    # hydrogens bond by their places.
    molecules = os.path.join(work, "molecules.xyz")
    oxygens = "O 5.0 10.0 10.0\nO 7.8 10.0 10.0\n"
    hydrogens = ("H 5.96 10.0 10.0\nH 4.76 10.93 10.0\n"
                 "H 8.4 10.76 10.0\nH 8.4 9.24 10.0\n")
    for atoms, asked in ((oxygens + hydrogens, []), (hydrogens + oxygens, ["--type", "2"])):
        with open(molecules, "w", encoding="ascii") as handle:
            handle.write('6\nLattice="20 0 0 0 20 0 0 0 20"\n' + atoms)
        joined = run(seams, ["cluster", molecules, "--cutoff", "3.5", *asked])
        if (joined.returncode != 0
                or joined.stdout != "nop 6 largest 2 subset 2 percolation 1\n"):
            sys.stderr.write("cluster of one type\n" + joined.stdout + joined.stderr)
            return 1
        types = ("2", "1") if asked else ("1", "2")
        bonded = run(seams, ["hbonds", molecules, "--type", types[0], "--htype", types[1]])
        if bonded.returncode != 0 or _plain(bonded.stdout) != "nop 6 hbonds 1\n":
            sys.stderr.write("bonds of an XYZ file\n" + bonded.stdout + bonded.stderr)
            return 1
    # The comment line of an XYZ file names the columns. A list without a place is
    # refused.
    numbered = "".join(
        f"{k} {line}\n" for k, line in enumerate((oxygens + hydrogens).splitlines(), 1))
    for place, status, said in (
        ("pos", 0, "nop 6 largest 2 subset 2 percolation 1\n"),
        ("velo", 2, 'XYZ Properties="id:I:1:species:S:1:velo:R:3" names no column pos:R:3.\n'),
    ):
        with open(molecules, "w", encoding="ascii") as handle:
            handle.write(f'6\nProperties="id:I:1:species:S:1:{place}:R:3" '
                         'Lattice="20 0 0 0 20 0 0 0 20"\n' + numbered)
        joined = run(seams, ["cluster", molecules, "--cutoff", "3.5"])
        told = _plain(joined.stderr if status else joined.stdout)
        if joined.returncode != status or told != said:
            sys.stderr.write("columns of an XYZ file\n" + joined.stdout + joined.stderr)
            return 1
    # Without a type each frame of a range gives what it gives alone, whatever
    # atom comes first. seams read shows every atom of the frames of a range.
    mixed = os.path.join(work, "mixed.lammpstrj")
    count = _write_mixed_waters(mixed)
    span = ["--frame", "1", "--last", str(count)]
    for command, premise in (
        (["cluster", mixed, "--cutoff", "3.5"], "nop 2 largest 2 "),
        (["hbonds", mixed], "nop 2 hbonds 1\n"),
        (["cn", mixed, "--cutoff", "3.5"], "types 2 2 "),
        (["rdf", mixed, "--cutoff", "3.5", "--bins", "2"], "types 2 2 "),
        (["prisms", mixed], "nop 2\n"),
        (["symmetry", mixed], ""),
        (["chill-plus", mixed], ""),
    ):
        asked = ["--format", "json", *command]
        single = [run(seams, ["--frame", str(k), *asked]) for k in range(1, count + 1)]
        for jobs in ("1", "2"):
            got = run(seams, [*span, "--jobs", jobs, *asked])
            if (premise not in json.loads(single[1].stdout)["text"]
                    or got.returncode != max(one.returncode for one in single)
                    or got.stdout != "".join(one.stdout for one in single)):
                sys.stderr.write(
                    f"range without a type, --jobs {jobs}, " + " ".join(command)
                    + f" {got.returncode}\n" + got.stdout + got.stderr
                    + "".join(one.stdout + one.stderr for one in single))
                return 1
    whole = run(seams, [*span, "read", mixed])
    if whole.returncode != 0 or whole.stdout.count("nop 6 ") != count:
        sys.stderr.write("every atom of a range\n" + whole.stdout + whole.stderr)
        return 1
    # seams reads the first frame of an XYZ file. Any other one is empty, like a
    # frame that a dump does not have.
    pair = os.path.join(work, "pair.xyz")
    with open(pair, "w", encoding="ascii") as handle:
        for edge in (9, 8):
            handle.write(f'1\nLattice="{edge} 0 0 0 {edge} 0 0 0 {edge}"\nO 1 2 3\n')
    for number in (1, 2, 3, 0):
        there = number == 1
        line = "nop 1 frame 1 box 9 9 9\n" if there else f"nop 0 frame {number} box \n"
        lost = f"input frame {number} contains no atoms\n"
        plain = run(seams, ["--frame", str(number), "read", pair])
        strict = run(seams, ["--strict-input", "--frame", str(number), "read", pair])
        if (plain.returncode != 0 or plain.stdout != line
                or (f"not frame {number} of {pair}" in plain.stderr) == there
                or strict.returncode != (0 if there else 2)
                or strict.stdout != (line if there else lost)):
            sys.stderr.write(
                f"frame {number} of an XYZ file\n" + plain.stdout + plain.stderr
                + strict.stdout + strict.stderr)
            return 1
    # An analysis names a frame without a periodic cell, which gives zeros, and
    # an XYZ frame whose box is the extent of its atoms. seams read does not.
    flat = "frame {} of {} has no periodic cell, which neighbour lists and densities need"
    extent = ("the box of frame {} of {} is the extent of its atoms, and the analysis takes it"
              " for a periodic cell")
    for name, comment, heights, said in (
        ("celled.xyz", 'Lattice="20 0 0 0 20 0 0 0 20"', (1.0, 1.5, 4.3), None),
        ("spanned.xyz", "", (1.0, 1.5, 4.3), extent),
        ("flat.xyz", "", (1.0, 1.0, 1.0), flat),
    ):
        path = os.path.join(work, name)
        first, second, third = heights
        with open(path, "w", encoding="ascii") as handle:
            handle.write(f"4\n{comment}\nO 1.0 1.0 {first}\nO 3.8 1.0 {first}\n"
                         f"H 1.0 3.8 {second}\nH 3.8 3.8 {third}\n")
        for command in _ANALYSES:
            got = run(seams, [*command, path, "--type", "1", "--cutoff", "3.5"])
            lines = [line for line in _plain(got.stderr).splitlines() if path in line]
            if (got.returncode not in (0, 2)
                    or lines != ([] if said is None else [said.format(1, path)])):
                sys.stderr.write(f"cell of {name} in {' '.join(command)}, exit "
                                 f"{got.returncode}\n" + got.stdout + got.stderr)
                return 1
        shown = run(seams, ["read", path])
        if shown.returncode != 0 or path in shown.stderr:
            sys.stderr.write(f"cell of {name} in read\n" + shown.stdout + shown.stderr)
            return 1
    # A range names each frame without a cell, here the second and the third.
    sheets = os.path.join(work, "sheets.lammpstrj")
    _write_sheets(sheets, (20, 0, 0, 20))
    for jobs in ("1", "2"):
        got = run(seams, ["--frame", "1", "--last", "4", "--jobs", jobs, "cluster", sheets,
                          "--type", "1", "--cutoff", "3.5"])
        if (got.returncode != 0 or got.stdout.splitlines() != [
                f"nop 2 largest {size} subset 2 percolation {part}"
                for size, part in ((2, "1"), (1, "0.5"), (1, "0.5"), (2, "1"))]
                or sorted(line for line in _plain(got.stderr).splitlines() if sheets in line)
                != [flat.format(number, sheets) for number in (2, 3)]):
            sys.stderr.write(f"cells of a range, --jobs {jobs}\n" + got.stdout + got.stderr)
            return 1
    # A crystal has one space group, first shell and set of labels, whatever cell
    # of its lattice the frame has.
    leaning = os.path.join(work, "leaning.lammpstrj")
    upright = None
    for tilts in (None, (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 1, 1), (5, 0, 0)):
        _write_leaning_ice(leaning, tilts)
        got = run(seams, ["symmetry", leaning, "--type", "1"])
        lines = [line for line in _plain(got.stdout).splitlines()
                 if line.startswith(("space-group", "shells"))]
        lines += [line.split()[:2] for line in got.stdout.splitlines() if line.startswith("shell ")]
        upright = upright or lines
        if (got.returncode != 0 or lines != upright or len(lines) != 3
                or "shells ice-Ic 64 unmatched 0" not in lines):
            sys.stderr.write(f"symmetry of a cell with the tilts {tilts}\n" + got.stdout
                             + got.stderr)
            return 1
    missing_xyz = run(seams, ["--frame", "2", "read", os.path.join(work, "nowhere.xyz")])
    if missing_xyz.returncode != 2 or missing_xyz.stdout:
        sys.stderr.write("missing XYZ file\n" + missing_xyz.stdout + missing_xyz.stderr)
        return 1
    # A range may end far behind the last frame, up to the largest number. What
    # it keeps follows the frames of the file.
    near = _peak(seams, ["--frame", "1", "--last", "2", "read", ice])
    far = _peak(seams, ["--frame", "1", "--last", "20000000", "read", ice])
    if near[0] != 0 or far[0] != 0 or far[1] > 3 * near[1]:
        sys.stderr.write(f"size of a long range: {near} {far}\n")
        return 1
    alone = run(seams, ["read", ice])
    for first in ("1", "0", "-5"):
        for source in ([ice], [ice, "--jobs", "2"]):
            got = run(seams, ["--frame", first, "--last", "2147483647", "read", *source])
            if got.returncode != 0 or got.stdout != alone.stdout:
                sys.stderr.write(
                    f"range from {first} to the largest number: {got.returncode}\n"
                    + got.stdout + got.stderr)
                return 1
    # A strict range fails at each frame without atoms and at the first one that
    # the file does not have. It prints the other frames as before.
    three_frames = os.path.join(work, "three-frames.lammpstrj")
    _write_run(three_frames)
    nowhere = os.path.join(work, "nowhere.lammpstrj")
    one_xyz = "input/xyz/configuration.xyz"
    for path, first, last, lost in (
        (ice, 1, 3, [2]),
        (ice, 5, 6, [5]),
        (ice, 0, 1, [0]),
        (ice, 1, 2147483647, [2]),
        (nowhere, 1, 2, [1]),
        (one_xyz, 1, 2, [2]),
        (one_xyz, 2, 3, [2]),
        (three_frames, 1, 3, [2]),
        (three_frames, 1, 9, [2, 4]),
        (three_frames, 3, 4, [4]),
        ("input/traj/cubic-real-7.fixture.lammpstrj", 6, 7, []),
    ):
        for jobs in ("1", "2"):
            asked = ["--format", "json", "--jobs", jobs, "--frame", str(first), "--last", str(last)]
            loose = run(seams, [*asked, "read", path])
            strict = run(seams, ["--strict-input", *asked, "read", path])
            want = {}
            for line in loose.stdout.splitlines():
                record = json.loads(line)
                want[record["frame"]] = (record["status"], record["text"])
            for frame in lost:
                want[frame] = (2, f"input frame {frame} contains no atoms\n")
            got = [json.loads(line) for line in strict.stdout.splitlines()]
            if (loose.returncode != 0 or strict.returncode != (2 if lost else 0)
                    or [(one["frame"], (one["status"], one["text"])) for one in got]
                    != sorted(want.items())):
                sys.stderr.write(
                    f"strict range {first} to {last} of {path}, --jobs {jobs}: "
                    f"{loose.returncode} {strict.returncode}\n" + loose.stdout + strict.stdout
                    + strict.stderr)
                return 1
    short = run(seams, ["--strict-input", "--frame", "1", "--last", "3", "read", ice])
    if (short.returncode != 2
            or short.stdout != alone.stdout + "input frame 2 contains no atoms\n"):
        sys.stderr.write("strict range in text\n" + short.stdout + short.stderr)
        return 1
    # The dump reader unpacks nothing. The first bytes tell a compressed file,
    # and a dump of plain text can have any name.
    with open(ice, "rb") as handle:
        text = handle.read()
    for name, data in (
        ("run.lammpstrj.gz", gzip.compress(text)),
        ("gzipped.lammpstrj", gzip.compress(text)),
        ("run.lammpstrj.bz2", b"BZh91AY&SY" + text),
        ("run.lammpstrj.xz", b"\xfd7zXZ\x00" + text),
        ("run.lammpstrj.zst", b"\x28\xb5\x2f\xfd" + text),
        ("slice.xz", text),
    ):
        path = os.path.join(work, name)
        with open(path, "wb") as handle:
            handle.write(data)
        reason = f"cannot read frame 1 of {path}: the file is compressed; decompress it"
        for args in (["read", path], [*both, "read", path], ["--format", "json", "read", path],
                     ["chill-plus", path, "--type", "1"]):
            got = run(seams, args)
            if data == text:
                wrong = got.returncode != 0 or got.stdout != run(
                    seams, [ice if arg == path else arg for arg in args]).stdout
            else:
                wrong = got.returncode != 2 or got.stdout or reason not in _plain(got.stderr)
            if wrong:
                sys.stderr.write(
                    "compressed dump " + " ".join(args) + " " + str(got.returncode) + "\n"
                    + got.stdout + got.stderr)
                return 1
    if os.environ.get("SEAMS_HAS_CHEMFILES", "0") != "1":
        for args in (
            ["read", "missing-cli.pdb"],
            ["read", "missing-cli.gro"],
            ["--frame", "1", "--last", "2", "read", "missing-cli.pdb"],
            ["--frame", "1", "--last", "2", "read", "missing-cli.dcd"],
        ):
            probed = run(seams, args)
            if (probed.returncode != 2
                    or "chemfiles is not in this build" not in probed.stderr):
                sys.stderr.write(
                    "missing chemfiles reader " + " ".join(args) + " "
                    + str(probed.returncode) + "\n" + probed.stderr)
                return 1
        # The rest of this surface reads pdb, gro, and dcd.
        return 77
    # The shell of an ion takes no cell.
    loose = os.path.join(work, "loose.pdb")
    _write_pdb_ion(loose)
    shell = run(seams, ["ions", loose, "--type", "8", "--ion-types", "19"])
    if (shell.returncode != 0 or _shell(shell.stdout) != 2.0
            or flat.format(1, loose) not in _plain(shell.stderr)):
        sys.stderr.write(f"ions without a cell, exit {shell.returncode}\n" + shell.stdout
                         + shell.stderr)
        return 1
    # A refused spectrum prints none of its result.
    for route in ("component", "angle"):
        refused = run(seams, ["soap", loose, "--type", "8", "--soap-route", route])
        if refused.returncode != 2 or "width" in _plain(refused.stdout):
            sys.stderr.write(f"soap without a cell, exit {refused.returncode}\n"
                             + refused.stdout + refused.stderr)
            return 1
    tip = "input/traj/exampleTraj.lammpstrj"
    cubic = "input/traj/cubic-real-7.fixture.lammpstrj"
    guest = "input/traj/genice_sI.lammpstrj"
    three = os.path.join(work, "three.lammpstrj")
    _write_three_types(three)
    empty = os.path.join(work, "empty.lammpstrj")
    with open(empty, "w", encoding="ascii") as handle:
        handle.write(
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n0\n"
            "ITEM: BOX BOUNDS pp pp pp\n0.0 10.0\n0.0 10.0\n0.0 10.0\n"
            "ITEM: ATOMS id type x y z\n"
        )
    per_atom = os.path.join(work, "per-atom.lammpstrj")
    classes = os.path.join(work, "classes.lammpstrj")
    cages_atom = os.path.join(work, "cages.lammpstrj")
    gap = os.path.join(work, "gap.lammpstrj")
    _write_gap(gap)
    run_path = os.path.join(work, "run.lammpstrj")
    _write_run(run_path)
    nodot = os.path.join(work, "nodot")
    with open(nodot, "w", encoding="ascii") as handle:
        handle.write(
            "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
            "ITEM: ATOMS id type x y z\n1 1 0 0 0\n"
        )
    xyz = "input/xyz/configuration.xyz"
    ok = [
        ["read", tip],
        ["--frame", "1", "read", xyz],
        ["read", nodot],
        ["--frame", "2", "read", xyz],
        ["--frame", "1", "--last", "1", "read", xyz],
        ["--format", "json", "read", tip],
        ["--frame", "1", "--last", "2", "--jobs", "2", "read", cubic],
        ["chill", tip, "--cutoff", "3.5", "--type", "2"],
        ["chill-plus", tip, "--cutoff", "3.5", "--type", "2"],
        ["ovito-chill+", tip, "--cutoff", "3.5", "--type", "2"],
        ["chill_plus", ice, "--type", "1"],
        ["chill-plus", ice, "--rule", "examples/chill-plus.lua", "--type", "1"],
        ["chill-plus", tip, "--graph", "mutual", "--type", "2"],
        ["chill-plus", tip, "--layers", "--type", "2"],
        ["cages", tip, "--type", "2"],
        ["rings", tip, "--type", "2"],
        ["prisms", ice, "--type", "1"],
        ["cluster", tip, "--type", "2"],
        ["cages", tip, "--graph", "cutoff", "--cutoff", "3.5", "--type", "2"],
        ["cages", ice, "--graph", "mutual", "--type", "1", "--signature", "512"],
        ["fingerprint", tip, "--type", "2", "--hops", "1"],
        ["fingerprint", tip, "--type", "2", "--by-atom"],
        ["f4", tip, "--type", "2", "--htype", "1"],
        ["steinhardt", tip, "--type", "2", "--cutoff", "3.5"],
        ["soap", tip, "--type", "2"],
        ["soap", tip, "--type", "2", "--soap-route", "angle", "--soap-n", "2"],
        ["rdf", tip, "--type", "2", "--cutoff", "6", "--bins", "8"],
        ["cn", tip, "--pair-types", "2,2", "--cutoff", "3.5"],
        ["hbonds", tip, "--type", "2", "--htype", "1"],
        ["density-z", tip, "--type", "2", "--axis", "x"],
        ["density-z", tip, "--axis", "y", "--bins", "4"],
        ["cages", ice, "--type", "1", "--signature", "512", "--incomplete"],
        ["fingerprint", tip, "--type", "2", "--by-atom"],
        ["ions", tip, "--ion-types", "1,2", "--site", "1=cationHead,2=anion", "--type", "2"],
        ["pairs", tip, "--site", "1=cationHead,2=anion"],
        ["domains", tip, "--site", "1=polar,2=apolar", "--subset", "apolar"],
        ["hbonds", tip, "--type", "2", "--htype", "1", "--donors"],
        ["--tpp", "2", "--block", "32", "--resident", "0.5", "--cell", "4", "read", tip],
        ["chill-plus", ice, "--type", "1", "--tum-layers"],
        ["steinhardt", ice, "--type", "1"],
        ["cages", ice, "--type", "1", "--signature", "hc", "--cage-edge", "none"],
        ["--print-config"],
        ["--features"],
        ["--version"],
        ["--help"],
        ["--format", "json", "chill-plus", ice, "--type", "1"],
        ["--frame", "1", "--last", "2", "--jobs", "1", "--rebuild", "read", cubic],
        ["--strict-input", "read", tip],
        ["--axis", "X", "density-z", tip, "--type", "2"],
        ["--axis", "0", "density-z", tip],
        ["--axis", "1", "density-z", tip],
        ["--axis", "z", "density-z", tip, "--type", "0", "--bins", "4"],
        ["--water-types", "2", "chill", tip, "--type", "2"],
        ["--water-types", "1,2", "chill-plus", tip],
        ["rdf", tip, "--pair-types", "2,1", "--cutoff", "6", "--bins", "4"],
        ["cn", tip, "--pair-types", "1,2", "--cutoff", "3.5", "--bins", "4"],
        ["cn", tip, "--ions", "--site", "1=cationHead,2=anion", "--cutoff", "3.5"],
        ["f4", empty, "--type", "1"],
        ["steinhardt", empty, "--type", "1"],
        ["soap", empty, "--type", "1"],
        ["cages", empty, "--type", "1"],
        ["cages", empty, "--signature", "512", "--type", "1"],
        ["fingerprint", empty, "--type", "1"],
        ["chill", empty, "--type", "1"],
        ["rdf", empty, "--type", "1"],
        ["cages", guest, "--type", "1", "--signature", "512+51268", "--incomplete"],
        ["cages", guest, "--type", "1", "--signature", "512", "--guest-types", "1",
         "--guest-radius", "4"],
        ["cages", guest, "--type", "1", "--signature", "512", "--guest-types", "1",
         "--inside"],
        ["cages", guest, "--type", "1", "--signature", "512", "--shape",
         "--cage-edge", "2.0,4.0"],
        ["cages", "input/traj/nucleation_f1.lammpstrj", "--type", "1", "--per-atom", cages_atom],
        ["cages", ice, "--type", "1", "--per-atom", cages_atom],
        ["cages", ice, "--type", "1", "--graph", "cutoff", "--water-types", "1"],
        ["fingerprint", ice, "--type", "1", "--hops", "1", "--color-types"],
        ["fingerprint", ice, "--type", "1", "--hops", "1", "--per-atom", classes],
        ["fingerprint", ice, "--type", "1", "--graph", "mutual", "--hops", "1"],
        ["ions", tip, "--ion-types", "1", "--ion-cutoff", "3.0",
         "--site", "1=cationHead,2=anion", "--per-atom", per_atom],
        ["domains", tip, "--site", "1=polar,2=apolar", "--subset", "polar"],
        ["domains", tip, "--site", "1=polar,2=apolar", "--subset", "tail"],
        ["hbonds", tip, "--type", "2", "--htype", "1", "--hdist", "2.5",
         "--hangle", "30"],
        ["read", "input/xyz/configuration.xyz"],
        ["-k", "4", "cages", ice, "--type", "1", "--graph", "mutual"],
        ["--water-types", "1", "cages", ice, "--type", "1"],
        ["--water-types", "1", "cages", ice, "--type", "1", "--graph", "mutual",
         "--signature", "512"],
        ["--frame", "1", "--last", "2", "read", "input/xyz/configuration.xyz"],
        ["f4", tip, "--type", "0", "--htype", "1"],
        ["--frame", "1", "--last", "2", "--jobs", "1", "cages", cubic, "--type", "1"],
        ["--frame", "1", "--last", "1", "read", "input/xyz/configuration.xyz"],
        ["hbonds", empty, "--type", "1", "--htype", "1"],
        ["ions", empty, "--ion-types", "1", "--site", "1=cationHead,2=anion"],
        ["steinhardt", tip, "--type", "2"],
    ]
    failed = False
    published = run(seams, ["chill-plus", tip, "--cutoff", "3.5", "--type", "2"])
    if published.returncode != 0 or "interClathrate 9" not in published.stdout or "water 241" not in published.stdout:
        sys.stderr.write("published counts\n" + published.stdout + published.stderr)
        return 1
    mutual = run(seams, ["chill-plus", tip, "--graph", "mutual", "--cutoff", "3.5", "--type", "2"])
    if mutual.returncode != 0 or "interClathrate 7" not in mutual.stdout or "water 242" not in mutual.stdout:
        sys.stderr.write("mutual counts\n" + mutual.stdout + mutual.stderr)
        return 1
    checked = [
        (["ovito-chill+", ice, "--type", "1"], "hexagonal"),
        (["ovito-chill+", ice, "--type", "1", "--rule", "chill+"], "hexagonal"),
        (["ovito_chill_plus", ice, "--type", "1"], "hexagonal"),
        (["--frame", "1", "--last", "2", "--type", "1", "read", cubic], "nop"),
        (["--frame", "1", "--last", "2", "--type", "0", "read", cubic], "nop"),
        (["--frame", "1", "--last", "2", "--type", "0", "density-z", tip, "--bins", "2"], "rho"),
        (["cages", empty, "--type", "1"], "both"),
        (["cages", empty, "--type", "1"], "water"),
        (["domains", tip, "--site", "1=polar,2=apolar"], "subset"),
        (["--water-types", "1", "cages", ice, "--type", "1", "--signature", "512", "--graph", "cutoff"], "signature"),
        (["cages", ice, "--type", "1", "--signature", "512", "--graph", "cutoff"], "signature"),
        (["--family", "ionicLiquid", "read", tip, "--type", "2"], "nop"),
        (["cages", cubic, "--type", "1", "--graph", "cutoff"], "cubic 4096"),
        (["cages", "input/traj/genice_sI.lammpstrj", "--type", "1", "--signature", "512",
          "--guest-types", "1", "--guest-radius", "2"], "occ 0:2"),
    ]
    hinted = run(seams, ["--type", "-1", "read", three])
    if hinted.returncode != 0 or "more than two" not in hinted.stderr:
        sys.stderr.write("three types\n" + hinted.stdout + hinted.stderr)
        return 1
    for args, needle in checked:
        result = run(seams, args)
        if result.returncode != 0 or needle not in result.stdout:
            sys.stderr.write("miss " + " ".join(args) + "\n" + result.stdout + result.stderr)
            return 1
    for args in ok:
        result = run(seams, args)
        if result.returncode != 0:
            sys.stderr.write("fail " + " ".join(args) + "\n" + result.stderr)
            failed = True
    absent = os.path.join(work, "absent.lammpstrj")
    missing = run(seams, ["--format", "json", "read", absent])
    if (missing.returncode != 0 or not missing.stdout.startswith("{")
            or missing.stdout.count("\n") != 1 or absent not in missing.stderr):
        sys.stderr.write("missing dump in json\n" + missing.stdout + missing.stderr)
        return 1
    bad = [
        ["nope", tip],
        ["chill-plus", tip, "--rule", "nope"],
        ["chill", tip, "--graph", "banana"],
        ["--format", "yaml", "read", tip],
        ["rdf", tip, "--bins", "-1"],
        ["soap", tip, "--type", "2", "--soap-route", "banana"],
        ["soap", tip, "--type", "2", "--soap-n", "0"],
        ["soap", tip, "--type", "2", "--soap-sigma", "0"],
        ["rdf", tip, "--pair-types", "2,x"],
        ["density-z", tip, "--axis", "q"],
        ["domains", tip, "--subset", "nope", "--site", "1=tail"],
        ["--strict-input", "read", "missing-file.lammpstrj"],
        ["--strict-input", "--frame", "1", "--last", "2", "read", gap],
        ["--strict-input", "--frame", "1", "--last", "3", "read", run_path],
        ["fingerprint", tip, "--type", "2", "--graph", "seedex"],
        ["fingerprint", tip, "--type", "2", "--graph", "seede"],
        ["fingerprint", tip, "--type", "2", "--graph", "seededX"],
        ["chill", tip, "--type", "2", "--graph", "seedex"],
        ["chill", tip, "--type", "2", "--graph", "seede"],
        ["chill", ice, "--type", "1", "--graph", "seededX"],
        ["domains", tip],
        ["pairs", tip],
        ["ions", tip],
        ["--cage-edge", "nope", "cages", ice, "--type", "1"],
        ["--family", "not-a-family", "read", tip],
        ["--family", "moltenSalt", "chill", tip, "--type", "2"],
        ["--site", "9=nope", "pairs", tip],
        ["cn", tip, "--ions"],
        [],
        ["read"],
        ["--frame", "zz", "read", tip],
        ["--axis", "   ", "density-z", tip],
        ["--axis", "yy", "density-z", tip],
        ["--axis", "yY", "density-z", tip],
        ["--axis", "zz", "density-z", tip],
        ["--axis", "11", "density-z", tip],
        ["--site", "nocolon", "pairs", tip],
        ["--site", "abc=cationHead", "pairs", tip],
        ["--per-atom", os.path.join(work, "no-such-dir", "out.lammpstrj"),
         "fingerprint", ice, "--type", "1", "--hops", "1"],
        ["chill", ice, "--type", "1", "--graph", "knn-union"],
        ["--pair-types", ",", "rdf", tip],
        ["--pair-types", "2,", "cn", tip],
        ["--site", "1=", "pairs", tip],
        ["--site", "=anion", "pairs", tip],
    ]
    ok.extend([
        ["--axis", "Z", "density-z", tip, "--type", "2"],
        ["--axis", "2", "density-z", tip],
        ["--axis", "Y", "density-z", tip],
        ["ovito_chill_plus", ice, "--type", "1"],
        ["ovito-chill+", ice, "--type", "1", "--rule", "chill+"],
        ["--site", "family=waterIce,1=waterO,2=waterH", "pairs", tip],
        ["--site", "1=unspecified,2=donorH,3=acceptor,4=solvent", "pairs", tip],
        ["--water-types", "1,,2", "chill", tip, "--type", "2"],
        ["cages", "input/traj/clathrate-thf.lammpstrj", "--type", "1", "--guest-types", "2"],
    ])
    emitted = run(seams, ["--emit-library", "hex", "fingerprint", ice, "--type", "1", "--hops", "1"])
    if emitted.returncode != 0 or not emitted.stdout.strip():
        sys.stderr.write("emit library failed\n" + emitted.stderr)
        return 1
    lib_a = os.path.join(work, "hex.txt")
    lib_b = os.path.join(work, "deep.txt")
    with open(lib_a, "w", encoding="ascii") as handle:
        handle.write(emitted.stdout)
    deeper = run(seams, ["--emit-library", "deep", "fingerprint", ice, "--type", "1", "--hops", "2"])
    if deeper.returncode != 0:
        sys.stderr.write("emit deep library failed\n" + deeper.stderr)
        return 1
    with open(lib_b, "w", encoding="ascii") as handle:
        handle.write(deeper.stdout)
    matched = [
        ["--library", lib_a, "fingerprint", ice, "--type", "1", "--hops", "1"],
        ["--library", lib_a, "--per-atom", per_atom, "fingerprint", ice, "--type", "1", "--hops", "1"],
        ["--library", lib_a + "," + lib_b, "fingerprint", ice, "--type", "1"],
        ["--library", lib_a + ",,", "fingerprint", ice, "--type", "1", "--hops", "1"],
    ]
    for args in matched:
        result = run(seams, args)
        if result.returncode != 0:
            sys.stderr.write("fail " + " ".join(args) + "\n" + result.stderr)
            return 1
    miss = os.path.join(work, "miss.txt")
    with open(lib_a, encoding="ascii") as handle:
        header = handle.readline()
    with open(miss, "w", encoding="ascii") as handle:
        handle.write(header)
        handle.write("deadbeef nomatch\n")
    unmatched = run(seams, ["--library", miss, "--per-atom", per_atom,
                            "fingerprint", ice, "--type", "1", "--hops", "1"])
    if unmatched.returncode != 0 or "unmatched" not in unmatched.stdout:
        sys.stderr.write("unmatched library\n" + unmatched.stdout + unmatched.stderr)
        return 1
    blank = os.path.join(work, "blank.txt")
    with open(blank, "w", encoding="ascii") as handle:
        handle.write(header.replace(" hops 1 ", " hops 3 "))
    deep_match = run(seams, ["--library", lib_a + "," + blank, "--per-atom", per_atom,
                             "fingerprint", ice, "--type", "1"])
    if deep_match.returncode != 0 or "depth" not in deep_match.stdout:
        sys.stderr.write("depth library\n" + deep_match.stdout + deep_match.stderr)
        return 1
    mixed_depth = run(seams, ["--library", lib_a + "," + blank,
                                "fingerprint", tip, "--type", "2"])
    if mixed_depth.returncode != 0 or "depth" not in mixed_depth.stdout:
        sys.stderr.write("mixed depth\n" + mixed_depth.stdout + mixed_depth.stderr)
        return 1
    ion_is_water = run(seams, ["ions", tip, "--type", "1", "--ion-types", "1,2",
                               "--site", "1=cationHead,2=anion"])
    if ion_is_water.returncode != 0:
        sys.stderr.write("ion type is the water type\n" + ion_is_water.stderr)
        return 1
    env = os.environ.copy()
    env["CHILL_PLUS_RULE"] = "ovito-chill+"
    ruled = run(seams, ["chill-plus", ice, "--type", "1"], env)
    if ruled.returncode != 0:
        sys.stderr.write("env rule failed\n" + ruled.stderr)
        return 1
    off = os.environ.copy()
    off["SEAMS_OFFLOAD"] = "1"
    reached = run(seams, ["cages", ice, "--type", "1", "--graph", "cutoff"], off)
    if reached.returncode != 0 or "nop" not in reached.stdout:
        sys.stderr.write("offload cages aborted\n" + reached.stdout)
        return 1
    weird = run(seams, ["--emit-library", 'say "hi"\\\t', "fingerprint", ice,
                        "--type", "1", "--hops", "1"])
    if weird.returncode == 0 and weird.stdout.strip():
        weird_path = os.path.join(work, "weird.txt")
        with open(weird_path, "w", encoding="utf-8") as handle:
            handle.write(weird.stdout)
        escaped = run(seams, ["--format", "json", "--library", weird_path,
                              "fingerprint", ice, "--type", "1", "--hops", "1"])
        if escaped.returncode != 0:
            sys.stderr.write("json escape aborted " + str(escaped.returncode) + "\n")
            return 1
    missing_lib = run(seams, ["--library", os.path.join(work, "absent.txt"),
                              "fingerprint", ice, "--type", "1"])
    if missing_lib.returncode == 0:
        sys.stderr.write("missing library was accepted\n")
        failed = True
    label = "say\"hi\\\t\r\x01"
    weird_json = run(seams, ["--format", "json", "--emit-library", label,
                             "fingerprint", ice, "--type", "1", "--hops", "1"])
    if weird_json.returncode != 0 or "\\u00" not in weird_json.stdout:
        sys.stderr.write("json escape did not print the control character\n")
        failed = True
    interface = os.path.join(work, "interface.lammpstrj")
    ions = os.path.join(work, "ions.lammpstrj")
    gro = os.path.join(work, "two.gro")
    pdb = os.path.join(work, "one.pdb")
    gap = os.path.join(work, "gap.lammpstrj")
    _write_interface(interface)
    _write_ions(ions)
    _write_gro(gro)
    _write_pdb(pdb)
    _write_gap(gap)
    bare = "input/baretraj"
    with open(ice, encoding="ascii") as src, open(bare, "w", encoding="ascii") as dst:
        dst.write(src.read())
    for args in (
        ["read", "input/traj/agi_water_tiny.lammpstrj"],
        ["chill-plus", interface, "--type", "1"],
        ["chill", interface, "--type", "1"],
        ["--water-types", "1", "chill-plus", interface, "--type", "1", "--graph", "mutual"],
        ["cn", ions, "--ions", "--site", "1=cationHead,2=anion", "--cutoff", "6"],
        ["pairs", ions, "--site", "1=cationHead,2=anion"],
        ["pairs", ions, "--site", "1=unspecified"],
        ["pairs", ions, "--site", "1=donorH"],
        ["pairs", ions, "--site", "1=acceptor"],
        ["pairs", ions, "--site", "1=waterO"],
        ["pairs", ions, "--site", "1=waterH"],
        ["pairs", ions, "--site", "1=solvent"],
        ["--frame", "5", "--last", "6", "read", "input/xyz/configuration.xyz"],
        ["read", "input/baretraj"],
        ["--frame", "1", "--last", "2", "read", "input/baretraj"],
        ["f4", ions, "--type", "0", "--htype", "1"],
        ["rdf", ions, "--type", "0"],
        ["cn", ions, "--type", "0"],
        ["cages", ice, "--type", "1", "--signature", "512", "--guest-types", "9", "--guest-radius", "0.1"],
        ["ions", ions, "--ion-types", "1", "--site", "1=cationHead,2=anion", "--type", "2"],
        ["cages", interface, "--type", "1", "--signature", "512", "--graph", "cutoff",
         "--water-types", "1"],
        ["cages", ice, "--type", "1", "--guest-types", "1", "--shape"],
        ["read", bare],
        ["--frame", "1", "--last", "1", "read", "input/xyz/configuration.xyz"],
        ["chill", ice, "--type", "1", "--graph", "seeded"],
        ["chill-plus", empty, "--type", "1"],
        ["f4", ice, "--type", "1", "--htype", "1"],
        ["f4", ice, "--type", "0", "--htype", "9"],
        ["rdf", tip, "--pair-types", " 2 , 2 "],
        ["--water-types", ",,", "chill", tip, "--type", "2"],
        ["--water-types", "1", "ions", tip, "--ion-types", "1",
         "--site", "1=cationHead,2=anion"],
        ["--site", " , 1=cationHead", "pairs", tip],
        ["--site", "family=ionicLiquid,1=cationHead,2=anion", "pairs", tip],
        ["--site", "1=tail,2=polar,3=apolar", "pairs", "input/traj/agi_water_tiny.lammpstrj"],
        ["cages", ice, "--type", "1", "--graph", "knn-union", "--signature", "512"],
        ["--format", "json", "chill", empty, "--type", "1"],
        ["--jobs", "1", "--frame", "1", "--last", "2", "read", cubic],
        ["density-z", tip, "--type", "2", "--bins", "0"],
        ["rdf", tip, "--bins", "0", "--type", "2"],
        ["cn", empty, "--type", "1"],
        ["hbonds", ice, "--type", "1", "--htype", "1", "--hdist", "0.1"],
        ["read", gro],
        ["read", pdb],
        ["--frame", "1", "--last", "2", "read", gro],
        ["--frame", "1", "--last", "3", "read", gro],
        ["--frame", "1", "--last", "2", "read", pdb],
        ["--type", "0", "read", pdb],
        ["--type", "-1", "read", gro],
        ["--format", "json", "--frame", "1", "--last", "2", "read", gro],
        ["--jobs", "2", "--frame", "1", "--last", "2", "read", "input/xyz/configuration.xyz"],
        ["rdf", empty, "--type", "0"],
        ["rdf", empty, "--type", "-1"],
        ["rdf", "missing-volume.lammpstrj", "--type", "0", "--bins", "2", "--cutoff", "1"],
        ["density-z", pdb, "--bins", "0"],
        ["density-z", pdb, "--type", "0", "--bins", "0", "--axis", "x"],
        ["--water-types", "1,2", "f4", tip, "--type", "0", "--htype", "1"],
        ["--water-types", "1", "f4", ice, "--type", "0", "--htype", "1"],
        ["cn", ions, "--ions", "--site", "9=cationHead", "--cutoff", "6"],
        ["cn", ions, "--ions", "--site", "1=cationHead,2=anion", "--cutoff", "0.01"],
        ["ions", ions, "--ion-types", "1", "--type", "1", "--site", "1=cationHead,2=anion"],
        ["ions", ice, "--ion-types", "9", "--type", "1"],
        ["--graph", "", "fingerprint", ice, "--type", "1", "--hops", "1"],
        ["--graph", "seeded", "fingerprint", ice, "--type", "1", "--hops", "1"],
        ["--graph", "", "chill", ice, "--type", "1"],
        ["cages", ice, "--type", "1", "--signature", "512", "--graph", "mutual"],
        ["--guest-types", "1,,2", "cages", ice, "--type", "1", "--signature", "512"],
        ["--ion-types", "1,,2", "ions", tip, "--site", "1=cationHead,2=anion"],
        ["cages", ice, "--type", "1", "--graph", "knn", "--signature", "512"],
        ["fingerprint", ice, "--type", "1", "--graph", "knn", "--hops", "1"],
        ["fingerprint", ice, "--type", "1", "--graph", "knn-union", "--hops", "1"],
        ["--water-types", "1", "cages", tip, "--type", "2", "--per-atom", cages_atom],
        ["ions", ice, "--ion-types", "1", "--type", "1", "--per-atom", per_atom],
        ["cages", ice, "--type", "1", "--signature", "512", "--guest-types", "9",
         "--guest-radius", "1", "--shape"],
        ["--frame", "1", "--last", "2", "chill", gro, "--type", "0"],
        ["density-z", empty, "--type", "0", "--bins", "0", "--axis", "z"],
        ["cn", pdb, "--type", "0", "--bins", "0"],
        ["rdf", pdb, "--type", "-1", "--bins", "2"],
        ["steinhardt", pdb, "--type", "0"],
        ["f4", pdb, "--type", "-1", "--htype", "8"],
        ["cages", pdb, "--type", "0", "--signature", "512", "--incomplete", "--shape"],
        ["domains", ions, "--site", "1=polar,2=apolar", "--subset", "polar", "--cutoff", "6"],
        ["--axis", "x", "density-z", tip, "--type", "2", "--bins", "0"],
        ["--axis", "y", "density-z", tip, "--type", "2", "--bins", "0"],
        ["--axis", "z", "density-z", tip, "--type", "2", "--bins", "0"],
    ):
        result = run(seams, args)
        if result.returncode != 0:
            sys.stderr.write("aborted " + " ".join(args) + " " + str(result.returncode) + "\n")
            failed = True
    for args in (
        ["read", "missing-cli.pdb"],
        ["read", "missing-cli.gro"],
        ["--frame", "1", "--last", "2", "read", "missing-cli.pdb"],
        ["--frame", "1", "--last", "2", "read", "missing-cli.dcd"],
        ["--frame", "1", "--last", "2", "read", "missing-range.gro"],
        ["--frame", "1", "--last", "2", "read", "missing-range.dcd"],
        ["--type", "0", "read", "missing-type.pdb"],
        ["--type", "2", "read", "missing-type.pdb"],
        ["--type", "-1", "read", "missing-type.gro"],
        ["read", "missing-edge.pdb"],
        ["read", "missing-edge.gro"],
        ["read", "missing-edge.dcd"],
        ["--frame", "1", "--last", "2", "read", "missing-edge.pdb"],
        ["--type", "2", "read", pdb],
        ["hbonds", pdb, "--type", "0", "--htype", "1", "--donors"],
        ["read", "missing-edge.con"],
        ["--pair-types", "nope", "rdf", tip],
        ["--site", "zz=cationHead", "pairs", tip],
        ["--cage-edge", "9", "cages", ice, "--type", "1"],
        ["--family", "nope", "read", tip],
        ["--frame", "1", "--last", "2", "read", "missing-range.con"],
        ["--pair-types", "2,zz", "rdf", ice, "--type", "1"],
        ["rdf", ions, "--pair-types", "2,zz"],
        ["rdf", tip, "--pair-types", "2,2,2"],
        ["cn", tip, "--pair-types", ","],
        ["cages", ice, "--type", "1", "--signature", "+"],
        ["--strict-input", "--frame", "1", "--last", "2", "read", gap],
        ["--strict-input", "--frame", "1", "--last", "3", "read", run_path],
        ["--strict-input", "--frame", "1", "--last", "3", "read", gro],
        ["fingerprint", tip, "--type", "2", "--graph", "seedex"],
        ["fingerprint", tip, "--type", "2", "--graph", "seede"],
        ["fingerprint", tip, "--type", "2", "--graph", "seededX"],
        ["chill", tip, "--type", "2", "--graph", "seedex"],
        ["chill", tip, "--type", "2", "--graph", "seede"],
        ["chill", ice, "--type", "1", "--graph", "seededX"],
        ["--water-types", "9", "chill", tip, "--type", "2"],
        ["--water-types", "9", "cages", ice, "--type", "1"],
        ["--mol", "nope", "chill", tip, "--type", "2"],
        ["--mol", "0-1", "chill", tip],
    ):
        result = run(seams, args)
        if result.returncode != 2:
            sys.stderr.write("bad exit " + " ".join(args) + " " + str(result.returncode) + "\n")
            failed = True
    # A list of types is checked for every command, also for one that takes no
    # types of this kind.
    for option in ("--water-types", "--ion-types", "--guest-types"):
        result = run(seams, [option, "1,x", "read", tip])
        if result.returncode != 2 or "bad " + option + " '1,x'" not in _plain(result.stderr):
            sys.stderr.write("took " + option + " 1,x: exit " + str(result.returncode) + "\n"
                             + result.stderr)
            failed = True
    for args in bad:
        result = run(seams, args)
        if result.returncode == 0:
            sys.stderr.write("accepted " + " ".join(args) + "\n")
            failed = True
    if os.path.exists("input/baretraj"):
        os.remove("input/baretraj")
    fault_lib = os.path.join(os.path.dirname(os.path.abspath(seams)), "bindings", "libseams_test_fault.so")
    # The fault allocator replaces operator new. An ASan runtime has to
    # stay first in the preload list, so this block stays on the ordinary build.
    if os.path.exists(fault_lib) and "ASAN_OPTIONS" not in os.environ:
        def fault_env(base=None):
            env = (base or os.environ).copy()
            prior = env.get("LD_PRELOAD", "")
            # An instrumented seams needs libasan ahead of the fault allocator.
            env["LD_PRELOAD"] = prior + ":" + fault_lib if prior else fault_lib
            return env

        count_env = fault_env()
        count_env["SEAMS_TEST_KIND"] = "count"
        counted = subprocess.run([seams, "read", ice, "--type", "1"], capture_output=True, text=True, env=count_env)
        serial = 0
        for line in counted.stderr.splitlines():
            if line.startswith("fault-serial "):
                serial = int(line.split()[1])
        if serial < 50 or counted.returncode != 0:
            sys.stderr.write("fault count\n" + counted.stderr)
            return 1

        def serial_of(args):
            env = fault_env()
            env["SEAMS_TEST_KIND"] = "count"
            proc = subprocess.run([seams, *args], capture_output=True, text=True, env=env)
            found = 0
            for line in proc.stderr.splitlines():
                if line.startswith("fault-serial "):
                    found = int(line.split()[1])
            return found, proc.returncode

        def throw_at(args, at):
            env = fault_env()
            env["SEAMS_TEST_KIND"] = "bad_alloc"
            env["SEAMS_TEST_AT"] = str(at)
            return subprocess.run([seams, *args], capture_output=True, text=True, env=env)

        long_token = "n" * 64
        loud_sets = (
            ["rdf", tip, "--pair-types", long_token + ",1"],
            ["pairs", tip, "--site", long_token + "=cationHead"],
        )
        for loud_args in loud_sets:
            env = fault_env()
            env["SEAMS_TEST_KIND"] = "count"
            env["SEAMS_TRACE_SIZE"] = "1"
            traced = subprocess.run([seams, *loud_args], capture_output=True, text=True, env=env)
            sized = []
            for line in traced.stderr.splitlines():
                parts = line.split()
                if len(parts) == 3 and parts[0] == "size-serial" and parts[2] == "65":
                    sized.append(int(parts[1]))
            if not sized:
                sys.stderr.write("fault trace\n" + traced.stderr[-400:])
                return 1
            hit = False
            for at in sized:
                probed = throw_at(loud_args, at)
                if probed.returncode == 2 and "bad_alloc" in probed.stderr:
                    hit = True
            if not hit:
                sys.stderr.write("fault mismatch " + " ".join(loud_args) + "\n")
                return 1
        for kind, needle in (("int", "unknown error"), ("bad_alloc", "bad_alloc")):
            env = fault_env()
            env["SEAMS_TEST_KIND"] = kind
            env["SEAMS_TEST_AT"] = str(serial - 20)
            probed = subprocess.run([seams, "read", ice, "--type", "1"], capture_output=True, text=True, env=env)
            if probed.returncode != 2 or needle not in probed.stderr:
                sys.stderr.write("fault " + kind + " " + str(probed.returncode) + "\n" + probed.stderr)
                return 1
    by_atom = run(seams, ["fingerprint", ice, "--type", "1", "--by-atom", "--hops", "1"])
    if by_atom.returncode != 0 or "atom " not in by_atom.stdout or "coord " not in by_atom.stdout:
        sys.stderr.write("by-atom fingerprint\n" + by_atom.stdout + by_atom.stderr)
        return 1
    class_dump = os.path.join(work, "classes.lammpstrj")
    classed = run(seams, ["fingerprint", ice, "--type", "1", "--hops", "1", "--per-atom", class_dump])
    if classed.returncode != 0 or not os.path.exists(class_dump):
        sys.stderr.write("class dump\n" + classed.stdout + classed.stderr)
        return 1
    cage_dump = os.path.join(work, "cages-atom.lammpstrj")
    cage_atoms = run(seams, ["cages", ice, "--type", "1", "--per-atom", cage_dump])
    if cage_atoms.returncode != 0 or "hexagonal" not in cage_atoms.stdout:
        sys.stderr.write("cage per-atom\n" + cage_atoms.stdout + cage_atoms.stderr)
        return 1
    signed = run(seams, ["cages", ice, "--type", "1", "--signature", "512",
                         "--guest-types", "1", "--guest-radius", "4"])
    if signed.returncode != 0 or "occ " not in signed.stdout:
        sys.stderr.write("guest occupancy\n" + signed.stdout + signed.stderr)
        return 1
    bare_ions = run(seams, ["ions", tip, "--type", "2", "--ion-types", "1",
                            "--site", "1=cationHead,2=anion"])
    if bare_ions.returncode != 0 or "ions " not in bare_ions.stdout:
        sys.stderr.write("ions without water types\n" + bare_ions.stdout + bare_ions.stderr)
        return 1
    typed_ions = run(seams, ["--water-types", "2", "ions", tip, "--type", "2",
                             "--ion-types", "1", "--site", "1=cationHead,2=anion"])
    if typed_ions.returncode != 0 or "ions " not in typed_ions.stdout:
        sys.stderr.write("ions with water types\n" + typed_ions.stdout + typed_ions.stderr)
        return 1
    two_water = os.path.join(work, "two-water.lammpstrj")
    _write_two_water(two_water)
    both_types = run(seams, ["--water-types", "1,2", "ions", two_water, "--ion-types", "9",
                             "--cutoff", "3.5"])
    one_type = run(seams, ["--water-types", "1", "ions", two_water, "--ion-types", "9",
                           "--cutoff", "3.5"])
    if (both_types.returncode != 0 or one_type.returncode != 0 or
            _shell(both_types.stdout) != 4.0 or _shell(one_type.stdout) != 2.0):
        sys.stderr.write("two water types\n" + both_types.stdout + both_types.stderr +
                         one_type.stdout + one_type.stderr)
        return 1
    four_site = os.path.join(work, "four-site.lammpstrj")
    _write_four_site(four_site)
    asked = ["--mol", "water", "--water-types", "2", "chill", four_site]
    single = [run(seams, ["--frame", str(frame), *asked]) for frame in (1, 2)]
    walked = run(seams, ["--frame", "1", "--last", "2", *asked])
    if (any(one.returncode != 0 or "nop 2" not in _plain(one.stdout) for one in single)
            or walked.returncode != 0
            or walked.stdout != single[0].stdout + single[1].stdout):
        sys.stderr.write("water types of each frame\n" + single[0].stdout + single[1].stdout
                         + walked.stdout + walked.stderr)
        return 1
    ranged = run(seams, ["--frame", "1", "--last", "2", "read", cubic])
    if ranged.returncode != 0:
        sys.stderr.write("two-frame read\n" + ranged.stderr)
        return 1
    shaped = run(seams, ["cages", ice, "--type", "1", "--signature", "hc", "--shape"])
    if shaped.returncode != 0 or "off" not in shaped.stdout:
        sys.stderr.write("cage shape\n" + shaped.stdout + shaped.stderr)
        return 1
    seeded = run(seams, ["--graph", "seeded", "chill-plus", ice, "--type", "1"])
    plain = run(seams, ["chill-plus", ice, "--type", "1"])
    if seeded.returncode != 0 or plain.returncode != 0 or seeded.stdout != plain.stdout:
        sys.stderr.write("seeded chill-plus\n" + seeded.stdout + plain.stdout)
        return 1
    axis_y = run(seams, ["--axis", "Y", "density-z", ice, "--type", "1", "--bins", "3"])
    axis_x = run(seams, ["--axis", "x", "density-z", ice, "--type", "1", "--bins", "3"])
    if axis_y.returncode != 0 or "# z rho" not in axis_y.stdout or axis_y.stdout == axis_x.stdout:
        sys.stderr.write("axis Y\n" + axis_y.stdout + axis_x.stdout)
        return 1
    framed = run(seams, ["--frame", "zz", "read", ice])
    if framed.returncode != 2 or "not a number" not in framed.stderr:
        sys.stderr.write("frame zz\n" + framed.stderr)
        return 1
    bad_types = run(seams, ["--pair-types", "2,zz", "rdf", ice, "--type", "1"])
    if bad_types.returncode != 2 or "bad --pair-types" not in bad_types.stderr:
        sys.stderr.write("bad types\n" + bad_types.stderr)
        return 1
    bad_site = run(seams, ["--site", "zz=cationHead", "pairs", ice])
    if bad_site.returncode != 2 or "not an integer" not in bad_site.stderr:
        sys.stderr.write("bad site\n" + bad_site.stderr)
        return 1
    return 1 if failed else 0


def main():
    with tempfile.TemporaryDirectory(prefix="dseams-cli-") as work:
        return surface(work)


if __name__ == "__main__":
    raise SystemExit(main())
