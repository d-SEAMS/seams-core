"""Peak resident set of one bcc coverage ring search.

The deposited bcc frame has 432 atoms. This benchmark uses the 4 by 4
by 5 conventional-cell block of frame 0 of
input/traj/bcc-real-30.fixture.lammpstrj. That block has 160 atoms. It
is the smallest rectangular block of the frame whose maximum degree is
above 128.

The timed region is seams_rings_find at a 3.5 angstrom cutoff and depth
6, on one thread, for every atom. Airspeed Velocity records the maximum
resident set of the process.

This block's ring census, 2,064,520, stays under the library's
50,000,000-ring streaming limit (kStoredRingLimit in
src/seams_api.cpp), so seams_rings_find stores the full ring list here
on every library this repository has shipped. A regression past that
limit would not move this benchmark's peak; tests/test_bcc_ring_memory.cpp
already caps the allocator for a census past it.
"""

import os
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_DYNAMIC", "FALSE")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("RAYON_NUM_THREADS", "1")

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "input" / "traj" / "bcc-real-30.fixture.lammpstrj"
# Conventional cells along x, y, z. 4, 4, 5 is degree 130 on this frame.
BLOCK = (4, 4, 5)
CUTOFF = 3.5
MAX_DEPTH = 6


def _cell_index(coord, lattice):
    """Index of a corner or body site in the deposited frame."""
    scaled = coord / lattice
    nearest = int(round(scaled))
    if abs(scaled - nearest) < 0.15:
        return nearest
    return int(scaled)


def _frame0(path):
    """Coordinates and orthorhombic box of the first dump frame.

    The box is origin x, y, z and edge lengths lx, ly, lz.
    """
    lines = path.read_text().splitlines()
    try:
        start = lines.index("ITEM: NUMBER OF ATOMS")
    except ValueError as exc:
        raise NotImplementedError(f"{path.name} has no atom count") from exc
    n = int(lines[start + 1])
    bounds = lines.index("ITEM: BOX BOUNDS pp pp pp")
    origin = []
    length = []
    for row in lines[bounds + 1 : bounds + 4]:
        lo, hi = (float(part) for part in row.split())
        origin.append(lo)
        length.append(hi - lo)
    atoms_at = None
    for i, line in enumerate(lines):
        if line.startswith("ITEM: ATOMS"):
            atoms_at = i + 1
            break
    if atoms_at is None:
        raise NotImplementedError(f"{path.name} has no atom rows")
    coords = []
    for line in lines[atoms_at : atoms_at + n]:
        parts = line.split()
        coords.append((float(parts[3]), float(parts[4]), float(parts[5])))
    return coords, origin, length


def bcc_block(path=FIXTURE, block=BLOCK):
    """Atoms of one rectangular block, and the box around that block.

    The lattice constant is the deposited cell edge divided by six, which
    is the number of conventional cells along each edge of the fixture.
    """
    coords, origin, length = _frame0(path)
    lattice = length[0] / 6.0
    chosen = []
    for x, y, z in coords:
        ix = _cell_index(x, lattice)
        iy = _cell_index(y, lattice)
        iz = _cell_index(z, lattice)
        if 0 <= ix < block[0] and 0 <= iy < block[1] and 0 <= iz < block[2]:
            chosen.append((x, y, z))
    if len(chosen) != 2 * block[0] * block[1] * block[2]:
        raise RuntimeError(f"bcc block has {len(chosen)} atoms")
    edges = [block[i] * lattice for i in range(3)]
    box = [
        origin[0], origin[1], origin[2],
        edges[0], edges[1], edges[2],
        0.0, 0.0, 0.0,
    ]
    flat = [value for point in chosen for value in point]
    return flat, box


class BccCoverage:
    """One coverage call on the 160-atom bcc block."""

    def setup(self):
        import ctypes

        try:
            os.sched_setaffinity(0, {0})
        except (AttributeError, OSError):
            pass
        so = ROOT / "bbdir-release" / "src" / "libseams.so"
        yoda = so.parent / "libyodaLib.so"
        if not so.is_file() or not yoda.is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        if not FIXTURE.is_file():
            raise NotImplementedError("the bcc fixture is not in the tree")
        flat, box = bcc_block()
        ctypes.CDLL(str(yoda), mode=ctypes.RTLD_GLOBAL)
        lib = ctypes.CDLL(str(so))
        lib.seams_set_num_threads.argtypes = [ctypes.c_int]
        lib.seams_set_num_threads.restype = ctypes.c_int
        lib.seams_system_create.restype = ctypes.c_void_p
        lib.seams_system_destroy.argtypes = [ctypes.c_void_p]
        lib.seams_system_set_atoms.argtypes = [
            ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_size_t,
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_size_t,
            ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_int),
        ]
        lib.seams_system_set_atoms.restype = ctypes.c_int
        lib.seams_rings_find.argtypes = [
            ctypes.c_void_p, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            ctypes.POINTER(ctypes.c_void_p),
        ]
        lib.seams_rings_find.restype = ctypes.c_int
        lib.seams_rings_destroy.argtypes = [ctypes.c_void_p]
        lib.seams_last_error.restype = ctypes.c_char_p
        lib.seams_set_num_threads(1)
        n = len(flat) // 3
        xyz = (ctypes.c_double * len(flat))(*flat)
        box9 = (ctypes.c_double * 9)(*box)
        types = (ctypes.c_int * n)(*([1] * n))
        ids = (ctypes.c_int * n)(*range(1, n + 1))
        sys = lib.seams_system_create()
        if not sys:
            raise RuntimeError("seams_system_create failed")
        rc = lib.seams_system_set_atoms(
            sys, xyz, n, box9, 9, types, ids)
        if rc != 0:
            err = lib.seams_last_error()
            text = err.decode() if err else str(rc)
            lib.seams_system_destroy(sys)
            raise RuntimeError(text)
        self._lib = lib
        self._sys = sys
        self._xyz = xyz
        self._box = box9
        self._types = types
        self._ids = ids
        self._n = n

    def peakmem_coverage(self):
        import ctypes

        rings = ctypes.c_void_p()
        rc = self._lib.seams_rings_find(
            self._sys, CUTOFF, 0, 0, MAX_DEPTH, ctypes.byref(rings))
        if rc != 0:
            err = self._lib.seams_last_error()
            text = err.decode() if err else str(rc)
            raise RuntimeError(text)
        count = rings.value
        self._lib.seams_rings_destroy(rings)
        if not count:
            raise RuntimeError("coverage returned no ring handle")

    def teardown(self):
        lib = getattr(self, "_lib", None)
        sys = getattr(self, "_sys", None)
        if lib is not None and sys:
            lib.seams_system_destroy(sys)
            self._sys = None


BccCoverage.peakmem_coverage.repeat = 1
BccCoverage.peakmem_coverage.number = 1
BccCoverage.peakmem_coverage.warmup_time = 0
