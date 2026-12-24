"""Serial periodic Voronoi tessellation.

Times seams_voronoi_find alone with a density seed (radius 0) on one
thread.
Result handles are freed in teardown, outside the timed call.
Ice is input/traj/ice1h.lammpstrj.
The nanotube is input/traj/exampleTraj.lammpstrj.
mW is input/traj/mW_cubic.lammpstrj when that file is present.
Nucleation is input/traj/nucleation_f1.lammpstrj when present.
Body-centered cubic is input/traj/dump-bcc.lammpstrj when present.
The liquid frame is input/traj/dump-l.lammpstrj when present.
Water of 9000 atoms is input/traj/dump-320.lammpstrj when present.
The monolayer is input/traj/dump-6-320-310.lammpstrj when present.
A missing file is skipped.
"""

import os
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_DYNAMIC", "FALSE")
os.environ.setdefault("RAYON_NUM_THREADS", "1")

ROOT = Path(__file__).resolve().parents[1]


def _library():
    for directory in (ROOT / "bbdir-release" / "src", ROOT / "build" / "src"):
        library = directory / "libseams.so"
        companion = directory / "libyodaLib.so"
        if library.is_file() and companion.is_file():
            return library, companion
    raise NotImplementedError("libseams.so is not built")


class Voronoi:
    """One Voronoi call on a shipped frame."""

    param_names = ["fixture"]
    params = [
        "traj/ice1h.lammpstrj",
        "traj/exampleTraj.lammpstrj",
        "traj/mW_cubic.lammpstrj",
        "traj/nucleation_f1.lammpstrj",
        "traj/dump-bcc.lammpstrj",
        "traj/dump-l.lammpstrj",
        "traj/dump-320.lammpstrj",
        "traj/dump-6-320-310.lammpstrj",
    ]

    def setup(self, fixture):
        import ctypes

        try:
            os.sched_setaffinity(0, {0})
        except (AttributeError, OSError):
            pass
        path = ROOT / "input" / fixture
        if not path.is_file():
            raise NotImplementedError(f"{fixture} is not in the tree")
        library, companion = _library()
        ctypes.CDLL(str(companion), mode=ctypes.RTLD_GLOBAL)
        lib = ctypes.CDLL(str(library))
        lib.seams_system_create.restype = ctypes.c_void_p
        lib.seams_system_destroy.argtypes = [ctypes.c_void_p]
        lib.seams_system_read.argtypes = [
            ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_int,
        ]
        lib.seams_system_read.restype = ctypes.c_int
        class View(ctypes.Structure):
            _fields_ = [
                ("n_sites", ctypes.c_size_t),
                ("n_faces", ctypes.c_size_t),
                ("n_vertices", ctypes.c_size_t),
                ("volumes", ctypes.c_void_p),
                ("surface_areas", ctypes.c_void_p),
                ("site_offsets", ctypes.c_void_p),
                ("face_areas", ctypes.c_void_p),
                ("neighbours", ctypes.c_void_p),
                ("shifts", ctypes.c_void_p),
                ("face_offsets", ctypes.c_void_p),
                ("vertex_offsets", ctypes.c_void_p),
            ]

        lib.seams_voronoi_find.argtypes = [
            ctypes.c_void_p, ctypes.c_double, ctypes.POINTER(ctypes.c_void_p),
        ]
        lib.seams_voronoi_find.restype = ctypes.c_int
        lib.seams_voronoi_get_view.argtypes = [
            ctypes.c_void_p, ctypes.POINTER(View),
        ]
        lib.seams_voronoi_get_view.restype = ctypes.c_int
        lib.seams_voronoi_destroy.argtypes = [ctypes.c_void_p]
        self._view_type = View
        lib.seams_last_error.restype = ctypes.c_char_p
        sys = lib.seams_system_create()
        if not sys:
            raise RuntimeError("seams_system_create failed")
        rc = lib.seams_system_read(sys, str(path).encode(), 1, -1)
        if rc != 0:
            err = lib.seams_last_error()
            text = err.decode() if err else str(rc)
            lib.seams_system_destroy(sys)
            raise RuntimeError(text)
        self._lib = lib
        self._sys = sys
        self._cells = []
        cells = ctypes.c_void_p()
        rc = lib.seams_voronoi_find(sys, 0.0, ctypes.byref(cells))
        if rc != 0:
            err = lib.seams_last_error()
            text = err.decode() if err else str(rc)
            raise RuntimeError(text)
        view = View()
        rc = lib.seams_voronoi_get_view(cells, ctypes.byref(view))
        if rc != 0 or view.n_sites == 0:
            raise RuntimeError("seams_voronoi_get_view failed")
        lib.seams_voronoi_destroy(cells)

    def time_find(self, fixture):
        import ctypes

        cells = ctypes.c_void_p()
        rc = self._lib.seams_voronoi_find(self._sys, 0.0, ctypes.byref(cells))
        if cells:
            self._cells.append(cells)
        if rc != 0:
            err = self._lib.seams_last_error()
            text = err.decode() if err else str(rc)
            raise RuntimeError(text)

    def teardown(self, fixture):
        lib = getattr(self, "_lib", None)
        for cells in getattr(self, "_cells", []):
            lib.seams_voronoi_destroy(cells)
        self._cells = []
        sys = getattr(self, "_sys", None)
        if lib is not None and sys:
            lib.seams_system_destroy(sys)
            self._sys = None


Voronoi.time_find.repeat = 8
Voronoi.time_find.number = 1
Voronoi.time_find.warmup_time = 0
