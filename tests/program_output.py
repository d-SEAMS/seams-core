"""The installed programs say so when their results are lost.

usage: program_output.py SEAMS BRINE_FRONT SCIENCE_FRONT NUCLEATION_PATHWAY

Each output of a program in turn has no place to go: a file below a directory
that does not exist, a directory below a plain file, and, where the system has
/dev/full, a link to that device or standard output on it. The program has to
exit with its error status and to name the output and the reason. The same
commands with a usable place exit 0.
"""

import errno
import os
import subprocess
import sys
import tempfile

ONE = "input/traj/nucleation_f1.lammpstrj"
THREE = "input/traj/nucleation_three.lammpstrj"
BRINE = "input/traj/nacl_front.lammpstrj"
RANGE = ["--frame", "1", "--last", "3"]
FULL = "/dev/full"

# The tables of science-front, with the dump each of its two commands reads.
TABLES = {
    "interface": ("input/traj/interface_f0.lammpstrj", [
        "interface-atoms.csv",
        "interface-causes.csv",
        "interface-fronts.csv",
        "interface-layers.csv",
        "interface-velocity.csv",
    ]),
    "nucleation": (ONE, [
        "nucleation-causes.csv",
        "nucleation-clusters.csv",
        "nucleation-summary.csv",
        "nucleus-atoms.csv",
    ]),
}

failures = []


def check(command, status=0, said="", lost=False):
    """Run a command and note a wrong exit status or a missing message.

    With `lost` its standard output is the full device. Some commands of
    seams print an error in place of the result, so the message may stand on
    either stream.
    """
    with open(FULL if lost else os.devnull, "wb") as full:
        try:
            proc = subprocess.run(command, stdout=full if lost else subprocess.PIPE,
                                  stderr=subprocess.PIPE, text=True, timeout=120)
        except subprocess.TimeoutExpired:
            failures.append("timed out: " + " ".join(command))
            return
    if proc.returncode == status and said in (proc.stdout or "") + proc.stderr:
        print("ok " + str(status) + " " + " ".join([os.path.basename(command[0]), *command[1:]]))
        return
    failures.append(
        "command " + " ".join(command) + (" > " + FULL if lost else "") + "\n"
        "exit " + str(proc.returncode) + ", expected " + str(status) + "\n"
        "stderr " + repr(proc.stderr[-600:]) + "\n"
        "expected " + repr(said)
    )


def without_a_place(seams, brine_front, science_front, pathway, tmp):
    """Paths that no user can write to."""
    nowhere = os.path.join(tmp, "absent", "result")
    why = nowhere + ": " + os.strerror(errno.ENOENT)
    ions = ["--ion-types", "9", "--per-atom", nowhere]
    check([seams, "ions", ONE, *ions], 2, "cannot write per-atom dump " + why)
    check([seams, *RANGE, "ions", THREE, *ions], 2, "cannot write per-atom dump " + why)
    check([brine_front, BRINE, "--labels", nowhere], 1, "cannot write " + why)
    check([pathway, ONE, "--out", nowhere], 1, "cannot write " + why)
    check([pathway, ONE, "--summary", nowhere], 1, "cannot write " + why)
    plain = os.path.join(tmp, "plain")
    with open(plain, "w", encoding="ascii") as handle:
        handle.write("a file\n")
    below = os.path.join(plain, "tables")
    for command, (dump, _) in TABLES.items():
        check([science_front, command, dump, "--out-dir", below], 1,
              "cannot make directory " + below)


def on_a_full_device(seams, brine_front, science_front, pathway, tmp):
    """Outputs that open and take nothing."""
    why = ": " + os.strerror(errno.ENOSPC)
    for command in (
        ["--help"],
        ["--version"],
        ["--features"],
        ["--print-config"],
        ["read", ONE],
        [*RANGE, "read", THREE],
        ["--format", "json", *RANGE, "read", THREE],
        # More than a buffer holds, so a write fails before the end.
        ["rdf", ONE, "--type", "1", "--bins", "5000"],
    ):
        check([seams, *command])
        check([seams, *command], 2, "cannot write standard output" + why, lost=True)
    for program in ([brine_front, BRINE], [pathway, ONE]):
        check(program)
        check(program, 1, "cannot write standard output" + why, lost=True)

    link = os.path.join(tmp, "full")
    os.symlink(FULL, link)
    for command in (
        ["ions", ONE, "--ion-types", "9"],
        [*RANGE, "ions", THREE, "--ion-types", "9"],
        ["chill", ONE, "--type", "1"],
        ["chill-plus", ONE, "--type", "1"],
        ["cages", ONE, "--type", "1"],
        ["fingerprint", ONE, "--type", "1", "--hops", "1"],
    ):
        check([seams, *command, "--per-atom", link], 2,
              "cannot write per-atom dump " + link + why)
    check([brine_front, BRINE, "--labels", link], 1, "cannot write " + link + why)
    check([pathway, ONE, "--out", link], 1, "cannot write " + link + why)
    check([pathway, ONE, "--summary", link], 1, "cannot write " + link + why)

    for command, (dump, names) in TABLES.items():
        good = os.path.join(tmp, command)
        check([science_front, command, dump, "--out-dir", good])
        written = sorted(os.listdir(good)) if os.path.isdir(good) else []
        if written != names:
            failures.append(command + " wrote " + repr(written) + ", expected " + repr(names))
        for name in names:
            place = os.path.join(tmp, command + "-" + name)
            os.mkdir(place)
            os.symlink(FULL, os.path.join(place, name))
            check([science_front, command, dump, "--out-dir", place], 1,
                  "cannot write " + os.path.join(place, name) + why)


def main():
    if len(sys.argv) != 5:
        print(__doc__, file=sys.stderr)
        return 2
    programs = sys.argv[1:]
    with tempfile.TemporaryDirectory(prefix="program-output-") as tmp:
        without_a_place(*programs, tmp)
        if os.path.exists(FULL):
            on_a_full_device(*programs, tmp)
        else:
            print("no " + FULL + " here: the outputs on a full device are not run")
    for detail in failures:
        print(detail, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
