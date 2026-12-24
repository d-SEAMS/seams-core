"""Serial periodic Voronoi tessellation against freud.

The Open Visualization Tool (OVITO) is the other comparison.
Times seams_voronoi_find alone with a density seed (radius 0).
The call runs on one thread.
Result handles are freed in teardown, outside the timed call.
FIXTURES names the ice, nanotube, mW, nucleation, body-centered cubic,
liquid, water, monolayer and square-nanotube dumps.
A missing file is skipped.
The fixtures come from SEAMS_TRAJ_DIR, or from input/traj.
FreudVoronoi times freud.locality.Voronoi.compute.
It reads back the volumes and the neighbour weights.
OvitoVoronoi times the first Pipeline.compute of a fresh
VoronoiAnalysisModifier pipeline.
The pipelines are built in setup.
FacetWeights tracks the median voronoiFacetWeights call at 3.5.
The bench driver bench/seams_voronoi_frames supplies that call.
SEAMS_BUILD_DIR selects the build.
The default is bbdir-release, then build.
SEAMS_BENCH_CORE selects the pinned CPU.
The default is 0.
"""

import os
import subprocess
import sys
from pathlib import Path
from typing import ClassVar

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_DYNAMIC", "FALSE")
os.environ.setdefault("RAYON_NUM_THREADS", "1")
os.environ.setdefault("OVITO_THREAD_COUNT", "1")

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = [
    "traj/ice1h.lammpstrj",
    "traj/exampleTraj.lammpstrj",
    "traj/mW_cubic.lammpstrj",
    "traj/dump-bcc.lammpstrj",
    "traj/dump-l.lammpstrj",
    "traj/nucleation_f1.lammpstrj",
    "traj/nucleation.lammpstrj",
    "traj/dump-240-square.lammpstrj",
    "traj/dump-320.lammpstrj",
    "traj/dump-6-320-310.lammpstrj",
]
SAMPLES = 8


def _builds():
    chosen = os.environ.get("SEAMS_BUILD_DIR")
    if chosen:
        return [Path(chosen)]
    return [ROOT / "bbdir-release", ROOT / "build"]


def _library():
    for build in _builds():
        library = build / "src" / "libseams.so"
        companion = build / "src" / "libyodaLib.so"
        if library.is_file() and companion.is_file():
            return library, companion
    raise NotImplementedError("libseams.so is not built")


def _fixture(fixture):
    name = Path(fixture).name
    candidates = [ROOT / "input" / fixture]
    if os.environ.get("SEAMS_TRAJ_DIR"):
        candidates.insert(0, Path(os.environ["SEAMS_TRAJ_DIR"]) / name)
    for path in candidates:
        if path.is_file():
            return path
    raise NotImplementedError(f"{fixture} is not in the tree")


def _pin():
    try:
        os.sched_setaffinity(0, {int(os.environ.get("SEAMS_BENCH_CORE", "0"))})
    except (AttributeError, OSError):
        pass


def _first_frame(fixture):
    sys.path.insert(0, str(ROOT / "bench"))
    from voronoi_h2h import read_dump

    frames = read_dump(_fixture(fixture), 1, 1)
    return frames["lows"][0], frames["highs"][0], frames["positions"][0]


class Voronoi:
    """One Voronoi call on a shipped frame."""

    param_names: ClassVar[list[str]] = ["fixture"]
    params = FIXTURES

    def setup(self, fixture):
        import ctypes

        _pin()
        path = _fixture(fixture)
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


Voronoi.time_find.repeat = SAMPLES
Voronoi.time_find.number = 1
Voronoi.time_find.warmup_time = 0


class FacetWeights:
    """voronoiFacetWeights at 3.5 on the same frames, from the bench driver."""

    param_names: ClassVar[list[str]] = ["fixture"]
    params = FIXTURES
    unit = "seconds"

    def setup(self, fixture):
        _pin()
        self._path = _fixture(fixture)
        for build in _builds():
            driver = build / "bench" / "seams_voronoi_frames"
            if driver.is_file():
                self._driver = driver
                return
        raise NotImplementedError("bench/seams_voronoi_frames is not built")

    def track_weights(self, fixture):
        import statistics
        import tempfile

        with tempfile.NamedTemporaryFile("r", suffix=".txt") as raw:
            command = [str(self._driver), str(self._path), "--frames", "1"]
            command += ["--reps", str(SAMPLES), "--weights", "3.5", "--raw", raw.name]
            subprocess.run(command, check=True, capture_output=True)
            rows = [line.split() for line in raw.read().splitlines()[1:]]
        return statistics.median(float(row[5]) for row in rows)


FacetWeights.track_weights.unit = "seconds"


class FreudVoronoi:
    """freud.locality.Voronoi on the same frames."""

    param_names: ClassVar[list[str]] = ["fixture"]
    params = FIXTURES

    def setup(self, fixture):
        _pin()
        try:
            import freud
        except ImportError as error:
            raise NotImplementedError("freud is not installed") from error
        freud.parallel.set_num_threads(1)
        low, high, xyz = _first_frame(fixture)
        box = freud.box.Box(*(high - low))
        self._system = (box, box.wrap(xyz - low - 0.5 * (high - low)))
        self._diagram = freud.locality.Voronoi()
        self._diagram.compute(self._system)

    def time_compute(self, fixture):
        self._diagram.compute(self._system)
        _ = self._diagram.volumes
        _ = self._diagram.nlist.weights


FreudVoronoi.time_compute.repeat = SAMPLES
FreudVoronoi.time_compute.number = 1
FreudVoronoi.time_compute.warmup_time = 0


class OvitoVoronoi:
    """The first OVITO VoronoiAnalysisModifier compute on the same frames."""

    param_names: ClassVar[list[str]] = ["fixture"]
    params = FIXTURES

    def setup(self, fixture):
        import ctypes
        import warnings

        _pin()
        egl = Path(sys.prefix) / "lib" / "libEGL.so.1"
        if egl.is_file():
            ctypes.CDLL(str(egl), mode=ctypes.RTLD_GLOBAL)
        warnings.filterwarnings("ignore", message=".*OVITO.*PyPI")
        try:
            from ovito.data import DataCollection
            from ovito.modifiers import VoronoiAnalysisModifier
            from ovito.pipeline import Pipeline, StaticSource
        except ImportError as error:
            raise NotImplementedError("ovito is not installed") from error
        import numpy as np

        low, high, xyz = _first_frame(fixture)
        matrix = np.zeros((3, 4))
        matrix[:, :3] = np.diag(high - low)
        matrix[:, 3] = low

        def build():
            data = DataCollection()
            data.create_cell(matrix, pbc=(True, True, True))
            data.create_particles(count=len(xyz)).create_property("Position", data=xyz)
            pipeline = Pipeline(source=StaticSource(data=data))
            pipeline.modifiers.append(VoronoiAnalysisModifier())
            return pipeline

        build().compute()
        self._pipelines = [build() for _ in range(SAMPLES + 2)]

    def time_compute(self, fixture):
        self._pipelines.pop().compute()


OvitoVoronoi.time_compute.repeat = SAMPLES
OvitoVoronoi.time_compute.number = 1
OvitoVoronoi.time_compute.warmup_time = 0
