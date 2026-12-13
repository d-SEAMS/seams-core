"""Serial scaling of the smooth hex-basal, prism, cage-label and equatorial counts.

Frames are interface_f0, its 2x2x2 and 3x3x3 tiles, and the thermal
nucleation_f1 frame. The switch is (r0=0.3, d0=2.6, n=6, m=12, on=3.0,
max=3.5). One process, one thread. The scaling run is
``taskset -c 0 python3 benchmarks/smooth_cage_cv.py``. Each system and
skin is its own process, so the peak RSS is that pair. Each repeat times
the rebuild and the first value of every kind together. Set SEAMS_BENCH_CSV
to write the table. ``--perturb 6`` times the 110592-atom cell. Each
repeat shifts even atoms by 0.002 A, which changes bond weights and
leaves the zero pattern, then evaluates prism, cage and equator.
"""

import csv
import ctypes
import os
import re
import resource
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TRAJ = ROOT / "input" / "traj"
KINDS = ("HEX_BASAL_PAIRS", "PRISM_STACKS", "CAGE_LABEL", "EQUATOR_COUNT")
ARGS = {"HEX_BASAL_PAIRS": 0, "PRISM_STACKS": 0, "CAGE_LABEL": 1, "EQUATOR_COUNT": 0}
SYSTEMS = (
    "ice1h",
    "genice_sI",
    "interface_f0",
    "cubic-real-7",
    "cubic-real-7-2x2x2",
    "cubic-real-7-3x3x3",
)
SWITCH = (0.3, 2.6, 6, 12, 3.0, 3.5)


def _kinds():
    text = (ROOT / "include" / "seams.h").read_text(encoding="utf-8")
    found = {}
    for name in KINDS:
        match = re.search(r"SEAMS_CV_%s\s*=\s*(\d+)" % name, text)
        if match is None:
            raise NotImplementedError("SEAMS_CV_%s is not in include/seams.h" % name)
        found[name] = int(match.group(1))
    if (
        found["HEX_BASAL_PAIRS"] != 2
        or found["PRISM_STACKS"] != 7
        or found["CAGE_LABEL"] != 8
        or found["EQUATOR_COUNT"] != 9
    ):
        raise RuntimeError("kind numbers are %s" % found)
    return found


def _library():
    named = os.environ.get("SEAMS_LIB", "")
    candidates = []
    if named:
        candidates.append(Path(named))
    candidates.append(ROOT / "build" / "src" / "libseams.so")
    candidates.append(ROOT / "bbdir-release" / "src" / "libseams.so")
    for path in candidates:
        if path.is_file():
            return path
    raise NotImplementedError("libseams.so is not built")


def _load_lammps(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    n = 0
    lo = [0.0, 0.0, 0.0]
    hi = [0.0, 0.0, 0.0]
    i = 0
    atoms_at = None
    while i < len(lines):
        line = lines[i]
        if line.startswith("ITEM: NUMBER OF ATOMS"):
            n = int(lines[i + 1])
            i += 2
            continue
        if line.startswith("ITEM: BOX BOUNDS"):
            for d in range(3):
                parts = lines[i + 1 + d].split()
                lo[d] = float(parts[0])
                hi[d] = float(parts[1])
            i += 4
            continue
        if line.startswith("ITEM: ATOMS"):
            atoms_at = i + 1
            columns = line.split()[2:]
            break
        i += 1
    if atoms_at is None or n <= 0:
        raise RuntimeError("no atoms in %s" % path)
    xi = columns.index("x")
    yi = columns.index("y")
    zi = columns.index("z")
    rows = []
    for line in lines[atoms_at : atoms_at + n]:
        parts = line.split()
        rows.append((int(parts[0]), float(parts[xi]), float(parts[yi]), float(parts[zi])))
    rows.sort(key=lambda row: row[0])
    xyz = []
    for row in rows:
        xyz.extend((row[1], row[2], row[3]))
    return xyz, lo, [hi[d] - lo[d] for d in range(3)]


def _tile(xyz, lengths, nx, ny, nz):
    n = len(xyz) // 3
    out = []
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                shift = (ix * lengths[0], iy * lengths[1], iz * lengths[2])
                for a in range(n):
                    out.append(xyz[3 * a] + shift[0])
                    out.append(xyz[3 * a + 1] + shift[1])
                    out.append(xyz[3 * a + 2] + shift[2])
    scaled = [nx * lengths[0], ny * lengths[1], nz * lengths[2]]
    return out, scaled


def _frame(system):
    if system == "ice1h":
        xyz, origin, lengths = _load_lammps(TRAJ / "ice1h.lammpstrj")
        reps = (1, 1, 1)
    elif system == "genice_sI":
        xyz, origin, lengths = _load_lammps(TRAJ / "genice_sI.lammpstrj")
        reps = (1, 1, 1)
    elif system == "interface_f0":
        xyz, origin, lengths = _load_lammps(TRAJ / "interface_f0.lammpstrj")
        reps = (1, 1, 1)
    elif system == "interface_f0-2x2x2":
        xyz, origin, lengths = _load_lammps(TRAJ / "interface_f0.lammpstrj")
        reps = (2, 2, 2)
    elif system == "interface_f0-3x3x3":
        xyz, origin, lengths = _load_lammps(TRAJ / "interface_f0.lammpstrj")
        reps = (3, 3, 3)
    elif system == "nucleation_f1":
        xyz, origin, lengths = _load_lammps(TRAJ / "nucleation_f1.lammpstrj")
        reps = (1, 1, 1)
    elif system == "cubic-real-7":
        xyz, origin, lengths = _load_lammps(TRAJ / "cubic-real-7.fixture.lammpstrj")
        reps = (1, 1, 1)
    elif system == "cubic-real-7-2x2x2":
        xyz, origin, lengths = _load_lammps(TRAJ / "cubic-real-7.fixture.lammpstrj")
        reps = (2, 2, 2)
    elif system == "cubic-real-7-3x3x3":
        xyz, origin, lengths = _load_lammps(TRAJ / "cubic-real-7.fixture.lammpstrj")
        reps = (3, 3, 3)
    else:
        raise RuntimeError("unknown system %s" % system)
    shifted = []
    for a in range(len(xyz) // 3):
        for d in range(3):
            shifted.append(xyz[3 * a + d] - origin[d])
    tiled, lengths = _tile(shifted, lengths, *reps)
    box = [0.0, 0.0, 0.0, lengths[0], lengths[1], lengths[2], 0.0, 0.0, 0.0]
    return tiled, box


class _Workspace:
    def __init__(self, lib, kinds, system):
        self.lib = lib
        self.kinds = kinds
        xyz, box = _frame(system)
        self.n = len(xyz) // 3
        self.xyz = (ctypes.c_double * len(xyz))(*xyz)
        self.box = (ctypes.c_double * 9)(*box)
        lib.seams_system_create.restype = ctypes.c_void_p
        lib.seams_system_destroy.argtypes = [ctypes.c_void_p]
        lib.seams_system_set_atoms.argtypes = [
            ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_size_t,
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_size_t,
            ctypes.c_void_p,
            ctypes.c_void_p,
        ]
        lib.seams_system_set_atoms.restype = ctypes.c_int
        lib.seams_cv_create.argtypes = [
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_void_p),
        ]
        lib.seams_cv_create.restype = ctypes.c_int
        lib.seams_cv_destroy.argtypes = [ctypes.c_void_p]
        lib.seams_cv_rebuild.argtypes = [
            ctypes.c_void_p,
            ctypes.c_void_p,
            ctypes.c_int,
            ctypes.c_void_p,
            ctypes.c_size_t,
            ctypes.c_double,
        ]
        lib.seams_cv_rebuild.restype = ctypes.c_int
        lib.seams_cv_value.argtypes = [
            ctypes.c_void_p,
            ctypes.c_void_p,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_size_t,
        ]
        lib.seams_cv_value.restype = ctypes.c_int
        self.sys = lib.seams_system_create()
        if not self.sys:
            raise RuntimeError("seams_system_create failed")
        rc = lib.seams_system_set_atoms(self.sys, self.xyz, self.n, self.box, 9, None, None)
        if rc != 0:
            raise RuntimeError("seams_system_set_atoms returned %s" % rc)
        self.cv = ctypes.c_void_p()
        rc = lib.seams_cv_create(*SWITCH, 6, ctypes.byref(self.cv))
        if rc != 0:
            raise RuntimeError("seams_cv_create returned %s" % rc)
        self.grad = (ctypes.c_double * (3 * self.n))()
        self.value = ctypes.c_double()

    def rebuild(self, skin=0.0):
        rc = self.lib.seams_cv_rebuild(self.cv, self.sys, 0, None, 0, float(skin))
        if rc != 0:
            self.lib.seams_last_error.restype = ctypes.c_char_p
            err = self.lib.seams_last_error()
            detail = err.decode() if err else ""
            raise RuntimeError("seams_cv_rebuild returned %s %s" % (rc, detail))

    def evaluate(self, name, gradient):
        kind = self.kinds[name]
        grad = self.grad if gradient else None
        glen = len(self.grad) if gradient else 0
        rc = self.lib.seams_cv_value(
            self.cv, self.sys, kind, ARGS[name], ctypes.byref(self.value), grad, glen
        )
        if rc != 0:
            self.lib.seams_last_error.restype = ctypes.c_char_p
            err = self.lib.seams_last_error()
            detail = err.decode() if err else ""
            raise RuntimeError("seams_cv_value %s returned %s %s" % (name, rc, detail))
        return self.value.value

    def close(self):
        self.lib.seams_cv_destroy(self.cv)
        self.lib.seams_system_destroy(self.sys)


def _rss_kb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


SCALING = (
    "interface_f0",
    "interface_f0-2x2x2",
    "interface_f0-3x3x3",
    "nucleation_f1",
)
SKINS = (0.0, 0.5, 1.0)
FIELDS = (
    "system",
    "atoms",
    "skin",
    "repeat",
    "kind",
    "phase",
    "seconds",
    "value",
    "rss_kb",
)


def _threads():
    for name, value in (
        ("OMP_NUM_THREADS", "1"),
        ("OMP_DYNAMIC", "FALSE"),
        ("RAYON_NUM_THREADS", "1"),
    ):
        os.environ[name] = value


def _row(system, atoms, skin, repeat, kind, phase, seconds, value, rss):
    text = "%.17g" % value if value != "" else ""
    return {
        "system": system,
        "atoms": atoms,
        "skin": "%.1f" % skin,
        "repeat": repeat,
        "kind": kind,
        "phase": phase,
        "seconds": "%.9f" % seconds,
        "value": text,
        "rss_kb": rss,
    }


def _one(system, skin, reps):
    _threads()
    kinds = _kinds()
    lib = ctypes.CDLL(str(_library()))
    ws = _Workspace(lib, kinds, system)
    rows = []
    try:
        for repeat in range(reps):
            t0 = time.perf_counter()
            ws.rebuild(skin)
            measured = []
            for name in KINDS:
                t1 = time.perf_counter()
                value = ws.evaluate(name, False)
                measured.append((name, time.perf_counter() - t1, value))
            seconds = time.perf_counter() - t0
            rss = _rss_kb()
            rows.append(_row(system, ws.n, skin, repeat, "path", "path", seconds, "", rss))
            print(
                "repeat %s system %s atoms %s skin %.1f kind path phase path seconds %.9f rss_kb %s"
                % (repeat, system, ws.n, skin, seconds, rss),
                flush=True,
            )
            for name, kind_seconds, value in measured:
                rows.append(
                    _row(system, ws.n, skin, repeat, name, "value", kind_seconds, value, rss)
                )
                print(
                    "repeat %s system %s atoms %s skin %.1f kind %s phase value value %.17g seconds %.9f rss_kb %s"
                    % (repeat, system, ws.n, skin, name, value, kind_seconds, rss),
                    flush=True,
                )
    finally:
        ws.close()
    return rows


def _perturb(reps):
    if reps < 6:
        raise RuntimeError("reps is %s" % reps)
    _threads()
    kinds = _kinds()
    lib = ctypes.CDLL(str(_library()))
    lib.seams_system_set_positions.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_size_t,
        ctypes.c_void_p,
        ctypes.c_size_t,
    ]
    lib.seams_system_set_positions.restype = ctypes.c_int
    ws = _Workspace(lib, kinds, "cubic-real-7-3x3x3")
    names = ("PRISM_STACKS", "CAGE_LABEL", "EQUATOR_COUNT")
    try:
        ws.rebuild(0.5)
        t0 = time.perf_counter()
        for name in names:
            ws.evaluate(name, False)
        cold = time.perf_counter() - t0
        print(
            "perturb cold atoms %s seconds %.9f rss_kb %s" % (ws.n, cold, _rss_kb()),
            flush=True,
        )
        for repeat in range(reps):
            for atom in range(ws.n):
                if atom % 2 == 0:
                    ws.xyz[3 * atom] += 0.002
            rc = lib.seams_system_set_positions(ws.sys, ws.xyz, ws.n, None, 0)
            if rc != 0:
                raise RuntimeError("seams_system_set_positions returned %s" % rc)
            parts = []
            t0 = time.perf_counter()
            for name in names:
                t1 = time.perf_counter()
                value = ws.evaluate(name, False)
                parts.append((name, time.perf_counter() - t1, value))
            seconds = time.perf_counter() - t0
            text = " ".join("%s %.9f %.17g" % item for item in parts)
            print(
                "perturb repeat %s atoms %s seconds %.9f rss_kb %s %s"
                % (repeat, ws.n, seconds, _rss_kb(), text),
                flush=True,
            )
    finally:
        ws.close()


def main():
    if len(sys.argv) >= 2 and sys.argv[1] == "--perturb":
        reps = int(sys.argv[2]) if len(sys.argv) >= 3 else 6
        _perturb(reps)
        return
    if len(sys.argv) >= 4 and sys.argv[1] == "--one":
        system = sys.argv[2]
        skin = float(sys.argv[3])
        reps = int(sys.argv[4]) if len(sys.argv) >= 5 else 6
        rows = _one(system, skin, reps)
        writer = csv.DictWriter(sys.stdout, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
        return
    _threads()
    reps = int(os.environ.get("SEAMS_BENCH_REPS", "6"))
    if reps < 6:
        raise RuntimeError("SEAMS_BENCH_REPS is %s" % reps)
    print("reps %s" % reps, flush=True)
    rows = []
    for system in SCALING:
        for skin in SKINS:
            proc = subprocess.run(
                [sys.executable, str(Path(__file__).resolve()), "--one", system, str(skin), str(reps)],
                check=False,
                capture_output=True,
                text=True,
            )
            sys.stdout.write(proc.stdout)
            sys.stderr.write(proc.stderr)
            if proc.returncode != 0:
                raise RuntimeError("%s skin %s exited %s" % (system, skin, proc.returncode))
            lines = [line for line in proc.stdout.splitlines() if line and not line.startswith("repeat ")]
            if not lines or lines[0].split(",")[0] != "system":
                raise RuntimeError("%s skin %s wrote no table" % (system, skin))
            reader = csv.DictReader(lines)
            got = list(reader)
            if len(got) != reps * (1 + len(KINDS)):
                raise RuntimeError("%s skin %s rows %s" % (system, skin, len(got)))
            rows.extend(got)
    csv_path = os.environ.get("SEAMS_BENCH_CSV", "")
    if csv_path:
        with open(csv_path, "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)


class SmoothCageCv:
    """One frame from the scaling series. asv times cached evaluations."""

    params = list(SYSTEMS)
    param_names = ["system"]

    def setup(self, system):
        for name, value in (
            ("OMP_NUM_THREADS", "1"),
            ("OMP_DYNAMIC", "FALSE"),
            ("RAYON_NUM_THREADS", "1"),
        ):
            os.environ[name] = value
        self.ws = _Workspace(ctypes.CDLL(str(_library())), _kinds(), system)
        self.ws.rebuild()
        for name in KINDS:
            self.ws.evaluate(name, True)

    def teardown(self, system):
        self.ws.close()

    def time_hex_basal_value(self, system):
        self.ws.evaluate("HEX_BASAL_PAIRS", False)

    def time_hex_basal_gradient(self, system):
        self.ws.evaluate("HEX_BASAL_PAIRS", True)

    def time_prism_value(self, system):
        self.ws.evaluate("PRISM_STACKS", False)

    def time_prism_gradient(self, system):
        self.ws.evaluate("PRISM_STACKS", True)

    def time_cage_label_value(self, system):
        self.ws.evaluate("CAGE_LABEL", False)

    def time_cage_label_gradient(self, system):
        self.ws.evaluate("CAGE_LABEL", True)

    def time_equator_value(self, system):
        self.ws.evaluate("EQUATOR_COUNT", False)

    def time_equator_gradient(self, system):
        self.ws.evaluate("EQUATOR_COUNT", True)

    def peakmem_equator_gradient(self, system):
        self.ws.evaluate("EQUATOR_COUNT", True)


if __name__ == "__main__":
    try:
        main()
    except NotImplementedError as exc:
        print(exc, file=sys.stderr)
        sys.exit(1)
