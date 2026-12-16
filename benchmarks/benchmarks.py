"""Airspeed Velocity benchmarks for the timed arms of the engine.

Imports and frame setup run outside the timed region. Each timed method
is one serial call of the arm on one core.
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CORE = ["taskset", "-c", "0"]
ENV = os.environ.copy()
ENV.update({
    "OMP_NUM_THREADS": "1",
    "OMP_DYNAMIC": "FALSE",
    "OVITO_THREAD_COUNT": "1",
    "OPENBLAS_NUM_THREADS": "1",
})


def _run(cmd):
    subprocess.run(
        cmd,
        cwd=ROOT,
        env=ENV,
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


def _serial_threads():
    """One OpenMP and one Rayon thread, set before the first library loads.

    libgomp reads these once, when the first OpenMP library loads. Left
    unset, the team is as wide as the machine. Under a one-cpu affinity mask
    the timed call then measures thread hand-offs on one core, about a
    hundred times the serial cost on a thousand molecules.
    """
    for name, value in (
        ("OMP_NUM_THREADS", "1"),
        ("OMP_DYNAMIC", "FALSE"),
        ("RAYON_NUM_THREADS", "1"),
    ):
        os.environ[name] = value


def _prewarm():
    """True unless SEAMS_BENCH_PREWARM=0, which drops the setup warm-up calls."""
    return os.environ.get("SEAMS_BENCH_PREWARM", "1") != "0"


def _release_binary(*parts):
    """A binary of the release build. A missing one skips the arm."""
    path = ROOT / "bbdir-release" / Path(*parts)
    if not path.is_file():
        raise NotImplementedError(f"{path.relative_to(ROOT)} is not built")
    return str(path)


class NeighbourArm:
    """Skipped. No source or meson target builds bench_neigh_only."""

    def setup(self):
        raise NotImplementedError("bench_neigh_only has no source in this tree")

    def time_mutual_neighbours(self):
        pass


def _write_ideal_ic(path, repetitions, bond=2.75):
    """Ideal ice Ic oxygens, 8 m^3 sites for m cubic cells per edge, as a dump."""
    lattice = 4.0 * bond / 3.0 ** 0.5
    fcc = ((0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5))
    basis = fcc + tuple((x + 0.25, y + 0.25, z + 0.25) for x, y, z in fcc)
    side = repetitions * lattice
    points = [
        (((i + x) * lattice) % side, ((j + y) * lattice) % side, ((k + z) * lattice) % side)
        for i in range(repetitions)
        for j in range(repetitions)
        for k in range(repetitions)
        for x, y, z in basis
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as handle:
        handle.write("ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n")
        handle.write(f"{len(points)}\nITEM: BOX BOUNDS pp pp pp\n")
        for _ in range(3):
            handle.write(f"0.0 {side:.12f}\n")
        handle.write("ITEM: ATOMS id type x y z\n")
        for index, (x, y, z) in enumerate(points, 1):
            handle.write(f"{index} 1 {x:.12f} {y:.12f} {z:.12f}\n")


class DdcArm:
    """findDDC on 1,000-molecule ideal ice Ic. One warm-up, one timed call.

    One process is one sample. SEAMS_BENCH_PREWARM=0 drops the warm-up call.
    """

    def setup(self):
        binary = _release_binary("tests", "bench_ddc_ladder")
        frame = ROOT / "bbdir-release" / "ddc-regression" / "frames" / "ic-1000.lammpstrj"
        if not frame.is_file():
            _write_ideal_ic(frame, 5)
        self.cmd = CORE + [binary, str(frame), str(int(_prewarm())), "1"]

    def time_find_ddc(self):
        _run(self.cmd)


class RingArm:
    """One bench_stages process on the sH hydrate: read, lists, rings, cages."""

    def setup(self):
        self.cmd = CORE + [
            _release_binary("tests", "bench_stages"),
            "input/traj/genice_sH.lammpstrj",
            "1",
            "1",
            "1",
        ]

    def time_primitive_rings(self):
        _run(self.cmd)


class CampaignArms:
    """Skipped. No source or meson target builds bench_paper."""

    def setup(self):
        raise NotImplementedError("bench_paper has no source in this tree")

    def time_chill(self):
        pass

    def time_q6(self):
        pass

    def time_seeded_cages(self):
        pass

    def time_rings(self):
        pass


class ChillPlusIce:
    """Cutoff CHILL+ on 1000-molecule ideal ice. One thread, one call.

    The neighbour rows come from the linked-cell list. q3 is still the
    published left-to-right sum, so the labels do not move.
    """

    def setup(self):
        import ctypes
        import math
        lib_path = os.environ.get("SEAMS_LANG_LIB")
        if not lib_path:
            raise NotImplementedError("SEAMS_LANG_LIB is not set")
        _serial_threads()
        lib = ctypes.CDLL(lib_path)
        lib.seams_frame_from_arrays.restype = ctypes.c_void_p
        lib.seams_frame_from_arrays.argtypes = [
            ctypes.POINTER(ctypes.c_double), ctypes.c_int,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int)]
        lib.seams_frame_free.argtypes = [ctypes.c_void_p]
        lib.seams_frame_chill_plus.argtypes = [
            ctypes.c_void_p, ctypes.c_double, ctypes.c_int, ctypes.c_char_p,
            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int)]
        bond = 2.75
        lattice = 4.0 * bond / math.sqrt(3.0)
        side = 5 * lattice
        fcc = ((0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5))
        xyz = []
        for i in range(5):
            for j in range(5):
                for k in range(5):
                    for b in range(8):
                        f = b % 4
                        shift = 0.0 if b < 4 else 0.25
                        xyz.append(((i + fcc[f][0] + shift) * lattice) % side)
                        xyz.append(((j + fcc[f][1] + shift) * lattice) % side)
                        xyz.append(((k + fcc[f][2] + shift) * lattice) % side)
        n = len(xyz) // 3
        arr = (ctypes.c_double * len(xyz))(*xyz)
        box = (ctypes.c_double * 9)(0, 0, 0, side, side, side, 0, 0, 0)
        types = (ctypes.c_int * n)(*([1] * n))
        ids = (ctypes.c_int * n)(*range(1, n + 1))
        frame = lib.seams_frame_from_arrays(arr, n, box, types, ids)
        if not frame:
            raise RuntimeError("could not build the ice frame")
        labels = (ctypes.c_int * n)()
        counts = (ctypes.c_int * 9)()
        self._lib = lib
        self._frame = frame
        self._labels = labels
        self._counts = counts

    def time_published_chill_plus(self):
        status = self._lib.seams_frame_chill_plus(
            self._frame, 3.5, 1, b"cutoff", self._labels, self._counts)
        if status != 0:
            raise RuntimeError("chill+ failed")

    def teardown(self):
        if getattr(self, "_frame", None):
            self._lib.seams_frame_free(self._frame)


class LocalQl:
    """Local q4 and q6 on 110592 molecules of ideal ice Ic.

    Eight threads, cutoff 3.5 angstrom. The neighbour list is inside the
    call. The averaged buffer is null, so the Lechner-Dellago pass is not
    in the sample. Setup builds the frame and warms the scratch once;
    SEAMS_BENCH_PREWARM=0 drops that warm-up call.
    """

    def setup(self):
        import ctypes
        import math
        os.environ["OMP_NUM_THREADS"] = "8"
        os.environ["OMP_DYNAMIC"] = "FALSE"
        os.environ["OMP_PROC_BIND"] = "false"
        os.environ["OMP_WAIT_POLICY"] = "active"
        try:
            os.sched_setaffinity(0, set(range(8)))
        except (AttributeError, OSError):
            pass
        import sys
        sys.path.insert(0, str(ROOT / "scripts"))
        import release_build
        lib_path, self.build = release_build.ensure_release(
            os.environ.get("SEAMS_LANG_LIB"))
        lib = ctypes.CDLL(lib_path)
        lib.seams_frame_from_arrays.restype = ctypes.c_void_p
        lib.seams_frame_from_arrays.argtypes = [
            ctypes.POINTER(ctypes.c_double), ctypes.c_int,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int)]
        lib.seams_frame_free.argtypes = [ctypes.c_void_p]
        lib.seams_frame_steinhardt.restype = ctypes.c_int
        lib.seams_frame_steinhardt.argtypes = [
            ctypes.c_void_p, ctypes.c_double, ctypes.c_int, ctypes.c_int,
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
        bond = 2.75
        lattice = 4.0 * bond / math.sqrt(3.0)
        cells = 24
        side = cells * lattice
        fcc = ((0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5))
        xyz = []
        for i in range(cells):
            for j in range(cells):
                for k in range(cells):
                    for b in range(8):
                        f = b % 4
                        shift = 0.0 if b < 4 else 0.25
                        xyz.append(((i + fcc[f][0] + shift) * lattice) % side)
                        xyz.append(((j + fcc[f][1] + shift) * lattice) % side)
                        xyz.append(((k + fcc[f][2] + shift) * lattice) % side)
        n = len(xyz) // 3
        arr = (ctypes.c_double * len(xyz))(*xyz)
        box = (ctypes.c_double * 9)(0, 0, 0, side, side, side, 0, 0, 0)
        types = (ctypes.c_int * n)(*([1] * n))
        ids = (ctypes.c_int * n)(*range(1, n + 1))
        frame = lib.seams_frame_from_arrays(arr, n, box, types, ids)
        if not frame:
            raise RuntimeError("could not build the ice frame")
        ql = (ctypes.c_double * n)()
        if _prewarm() and lib.seams_frame_steinhardt(frame, 3.5, 1, 4, ql, None) != 0:
            raise RuntimeError("warmup failed")
        self._lib = lib
        self._frame = frame
        self._ql = ql
        self._n = n

    def time_q4(self):
        if self._lib.seams_frame_steinhardt(
                self._frame, 3.5, 1, 4, self._ql, None) != 0:
            raise RuntimeError("q4 failed")

    def time_q6(self):
        if self._lib.seams_frame_steinhardt(
                self._frame, 3.5, 1, 6, self._ql, None) != 0:
            raise RuntimeError("q6 failed")

    def teardown(self):
        if getattr(self, "_frame", None):
            self._lib.seams_frame_free(self._frame)
            self._frame = None


class UnboundIce:
    """Neighbours and q6 at 8 threads with placement variables unset.

    OMP_NUM_THREADS is 8. OMP_PROC_BIND, OMP_PLACES, OMP_WAIT_POLICY and
    GOMP_SPINCOUNT are removed before the library is loaded. The cell is
    110592 molecules of ideal ice Ic and the cutoff is 3.5 angstrom.
    """

    def setup(self):
        import ctypes
        import math
        for key in ("OMP_PROC_BIND", "OMP_PLACES", "OMP_WAIT_POLICY", "GOMP_SPINCOUNT"):
            os.environ.pop(key, None)
        os.environ["OMP_NUM_THREADS"] = "8"
        import sys
        sys.path.insert(0, str(ROOT / "scripts"))
        import release_build
        lib_path, self.build = release_build.ensure_release(
            os.environ.get("SEAMS_LANG_LIB"))
        # The flat calls live next to the language library.
        flat = str(Path(lib_path).resolve().parent.parent / "src" / "libyodaLib.so")
        lib = ctypes.CDLL(flat)
        dp = ctypes.POINTER(ctypes.c_double)
        ip = ctypes.POINTER(ctypes.c_int)
        lib.seams_cutoff_csr.argtypes = [
            dp, ctypes.c_int, dp, ctypes.c_double, ip, ip, ctypes.c_int, ip]
        lib.seams_ql_cutoff.argtypes = [
            dp, ctypes.c_int, dp, ctypes.c_double, ctypes.c_int, dp]
        bond = 2.75
        lattice = 4.0 * bond / math.sqrt(3.0)
        cells = 24
        side = cells * lattice
        fcc = ((0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5))
        xyz = []
        for i in range(cells):
            for j in range(cells):
                for k in range(cells):
                    for b in range(8):
                        f = b % 4
                        shift = 0.0 if b < 4 else 0.25
                        xyz.append(((i + fcc[f][0] + shift) * lattice) % side)
                        xyz.append(((j + fcc[f][1] + shift) * lattice) % side)
                        xyz.append(((k + fcc[f][2] + shift) * lattice) % side)
        n = len(xyz) // 3
        arr = (ctypes.c_double * len(xyz))(*xyz)
        box = (ctypes.c_double * 9)(0, 0, 0, side, side, side, 0, 0, 0)
        self._lib = lib
        self._xyz = arr
        self._box = box
        self._n = n
        self._dp = dp
        self._ip = ip
        self._offsets = (ctypes.c_int * (n + 1))()
        self._cols = (ctypes.c_int * (16 * n))()
        self._count = ctypes.c_int(0)
        self._ql = (ctypes.c_double * n)()
        if lib.seams_cutoff_csr(
                arr, n, box, 3.5, self._offsets, self._cols, 16 * n,
                ctypes.byref(self._count)) != 0:
            raise RuntimeError("warmup failed")

    def time_neighbours(self):
        rc = self._lib.seams_cutoff_csr(
            self._xyz, self._n, self._box, 3.5, self._offsets, self._cols,
            16 * self._n, ctypes.byref(self._count))
        if rc != 0:
            raise RuntimeError("neighbours failed")

    def time_q6(self):
        rc = self._lib.seams_ql_cutoff(
            self._xyz, self._n, self._box, 3.5, 6, self._ql)
        if rc != 0:
            raise RuntimeError("q6 failed")


def _scale_plan():
    """The twelve-call campaign script is not part of this tree."""
    import importlib.util
    path = ROOT / "scripts" / "scale_campaign.py"
    if not path.is_file():
        return None
    spec = importlib.util.spec_from_file_location("scale_campaign", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_SCALE = _scale_plan()


class CutoffIce:
    """Published CHILL+, q6, primitive rings and the cutoff neighbour list.

    Sizes are 1000, 10648 and 110592 molecules of ideal ice Ic. One
    thread. The library must be a meson release -O3 build; a debug
    library is refused before any timed call.
    """

    params = [1000, 10648, 110592]
    param_names = ["molecules"]

    def setup(self, molecules):
        import ctypes
        import math
        import sys
        sys.path.insert(0, str(ROOT / "scripts"))
        import release_build
        lib_path, self.build = release_build.ensure_release(
            os.environ.get("SEAMS_LANG_LIB"))
        cells = {1000: 5, 10648: 11, 110592: 24}
        if molecules not in cells:
            raise ValueError(molecules)
        m = cells[molecules]
        _serial_threads()
        lib = ctypes.CDLL(lib_path)
        lib.seams_frame_from_arrays.restype = ctypes.c_void_p
        lib.seams_frame_from_arrays.argtypes = [
            ctypes.POINTER(ctypes.c_double), ctypes.c_int,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int)]
        lib.seams_frame_free.argtypes = [ctypes.c_void_p]
        lib.seams_frame_chill_plus.argtypes = [
            ctypes.c_void_p, ctypes.c_double, ctypes.c_int, ctypes.c_char_p,
            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int)]
        lib.seams_frame_steinhardt.argtypes = [
            ctypes.c_void_p, ctypes.c_double, ctypes.c_int, ctypes.c_int,
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
        lib.seams_frame_rings.argtypes = [
            ctypes.c_void_p, ctypes.c_double, ctypes.c_int, ctypes.c_char_p,
            ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.c_int]
        lib.seams_frame_neighbours.argtypes = [
            ctypes.c_void_p, ctypes.c_double, ctypes.c_int, ctypes.c_char_p]
        bond = 2.75
        lattice = 4.0 * bond / math.sqrt(3.0)
        side = m * lattice
        fcc = ((0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5))
        xyz = []
        for i in range(m):
            for j in range(m):
                for k in range(m):
                    for b in range(8):
                        f = b % 4
                        shift = 0.0 if b < 4 else 0.25
                        xyz.append(((i + fcc[f][0] + shift) * lattice) % side)
                        xyz.append(((j + fcc[f][1] + shift) * lattice) % side)
                        xyz.append(((k + fcc[f][2] + shift) * lattice) % side)
        n = len(xyz) // 3
        arr = (ctypes.c_double * len(xyz))(*xyz)
        box = (ctypes.c_double * 9)(0, 0, 0, side, side, side, 0, 0, 0)
        types = (ctypes.c_int * n)(*([1] * n))
        ids = (ctypes.c_int * n)(*range(1, n + 1))
        frame = lib.seams_frame_from_arrays(arr, n, box, types, ids)
        if not frame:
            raise RuntimeError("could not build the ice frame")
        self._lib = lib
        self._frame = frame
        self._n = n
        self._labels = (ctypes.c_int * n)()
        self._counts9 = (ctypes.c_int * 9)()
        self._ql = (ctypes.c_double * n)()
        self._qlbar = (ctypes.c_double * n)()
        self._rings = (ctypes.c_int * 7)()

    def time_published_chill_plus(self, molecules):
        status = self._lib.seams_frame_chill_plus(
            self._frame, 3.5, 1, b"cutoff", self._labels, self._counts9)
        if status != 0:
            raise RuntimeError("chill+ failed")

    def time_q6(self, molecules):
        status = self._lib.seams_frame_steinhardt(
            self._frame, 3.5, 1, 6, self._ql, self._qlbar)
        if status != 0:
            raise RuntimeError("q6 failed")

    def time_rings(self, molecules):
        status = self._lib.seams_frame_rings(
            self._frame, 3.5, 1, b"cutoff", 6, self._rings, 7)
        if status != 0:
            raise RuntimeError("rings failed")

    def time_neighbours(self, molecules):
        status = self._lib.seams_frame_neighbours(
            self._frame, 3.5, 1, b"cutoff")
        if status != 0:
            raise RuntimeError("neighbours failed")

    def teardown(self, molecules):
        if getattr(self, "_frame", None):
            self._lib.seams_frame_free(self._frame)
            self._frame = None


if _SCALE is not None:
  class ScaleProtocol:
    """Twelve-call strong and weak points. Airspeed Velocity runs each once."""

    # One axis. A list of points is not a Cartesian product of those points.
    params = [[
        (point["kind"], point["model"], point["analysis"], point["threads"],
         point["reps"][0], point["reps"][1], point["reps"][2])
        for point in _SCALE.points()
    ]]
    param_names = ["point"]

    def setup(self, point):
        kind, model, analysis, threads, nx, ny, nz = point
        spec = _SCALE.MODELS[model]
        frame = _SCALE.dump_path(model, (nx, ny, nz))
        if not frame.is_file():
            _SCALE.prepare_dump(spec, model, (nx, ny, nz))
        cpus = "0" if threads == 1 else f"0-{threads - 1}"
        self.cmd = [
            "taskset", "-c", cpus, str(_SCALE.BENCH), "run",
            "--traj", str(frame), "--type", spec["type"],
            "--analysis", analysis, "--threads", str(threads),
            "--reps", str(_SCALE.REPS), "--out-dir", "bbdir/scale/asv-tmp",
        ]
        self.log_name = (
            f"{kind}-{model}-{analysis}-t{threads}-{nx}x{ny}x{nz}.log"
        )
        self.env = os.environ.copy()
        self.env.update({
            "OMP_NUM_THREADS": str(threads),
            "OMP_DYNAMIC": "FALSE",
            "OMP_PROC_BIND": "close",
            "RAYON_NUM_THREADS": str(threads),
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
        })

    def time_twelve_calls(self, point):
        head = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
        tree = subprocess.check_output(
            ["git", "rev-parse", f"{head}^{{tree}}"], cwd=ROOT, text=True).strip()
        shown = " ".join(self.cmd)
        done = subprocess.run(
            self.cmd, cwd=ROOT, env=self.env, check=False,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        log_dir = ROOT / "bbdir" / "scale" / "asv-logs"
        log_dir.mkdir(parents=True, exist_ok=True)
        text = "\n".join([
            f"HEAD {head}",
            f"TREE {tree}",
            f"COMMAND {shown}",
            done.stdout.rstrip("\n"),
            f"EXIT {done.returncode}",
            "",
        ])
        (log_dir / self.log_name).write_text(text, encoding="utf-8")
        if done.returncode != 0:
            raise subprocess.CalledProcessError(done.returncode, self.cmd, done.stdout)

  ScaleProtocol.time_twelve_calls.repeat = 1
  ScaleProtocol.time_twelve_calls.number = 1
  ScaleProtocol.time_twelve_calls.warmup_time = 0


class LinkcellPartition:
    """One rank of the linkcell bisection, neighbours on the 24-cell ice."""

    params = [1, 2, 4, 8]
    param_names = ["threads"]

    def setup(self, threads):
        bench = ROOT / "build-mpi" / "tests" / "rank_bench"
        if not bench.is_file():
            raise NotImplementedError("build-mpi/tests/rank_bench is not built")
        self.bench = bench
        self.threads = threads

    def time_neighbours(self, threads):
        env = os.environ.copy()
        env.update({
            "OMP_NUM_THREADS": str(threads),
            "OMP_DYNAMIC": "FALSE",
            "OMP_PROC_BIND": "close",
            "RAYON_NUM_THREADS": "1",
            "SEAMS_SCALE": "1",
        })
        subprocess.run(
            ["mpirun", "--bind-to", "core", "--map-by", f"node:PE={threads}",
             "-n", "1", str(self.bench), "24", "2", "neigh"],
            cwd=ROOT, env=env, check=True,
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )


class RingsOneThread:
    """ringNetwork against OVITO FindRings. The cutoff graph is built in setup.

    One thread. A missing bench binary or an interpreter without OVITO skips
    the pair. Samples are one search each; the published medians are the
    eight-call session in markdown/rings-one-thread.json.
    """

    params = ["tri-136", "orth-4k", "orth-1e5"]
    param_names = ["frame"]

    def setup(self, frame):
        import importlib.util
        import tempfile

        bench = os.environ.get(
            "SEAMS_RING_BENCH",
            str(ROOT / "bbdir-release" / "tests" / "bench_rings_h2h"),
        )
        if not Path(bench).is_file():
            raise NotImplementedError("bench_rings_h2h is not built")
        os.environ["OVITO_THREAD_COUNT"] = "1"
        try:
            import ovito  # noqa: F401
        except Exception as exc:
            raise NotImplementedError("OVITO is not importable") from exc
        spec = importlib.util.spec_from_file_location(
            "rings_one_thread", ROOT / "scripts" / "rings_one_thread.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        self._work = tempfile.TemporaryDirectory(prefix="rings-h2h-")
        frames = {
            name: traj
            for name, traj, _count in module.prepare_frames(
                module.load_h2h(), Path(self._work.name))
        }
        self._dseams = module.DseamsRepl(bench, frames[frame], 1)
        self._ovito = module.OvitoRepl(sys.executable, frames[frame], 1)
        if self._dseams.hist != self._ovito.hist:
            raise RuntimeError(
                f"{frame} census d-SEAMS {self._dseams.hist} "
                f"OVITO {self._ovito.hist}")

    def time_dseams(self, frame):
        self._dseams.sample()

    def time_ovito_findrings(self, frame):
        self._ovito.sample()

    def teardown(self, frame):
        for arm in ("_dseams", "_ovito"):
            worker = getattr(self, arm, None)
            if worker is not None:
                worker.close()
        work = getattr(self, "_work", None)
        if work is not None:
            work.cleanup()


class ClassifyIce:
    """Ideal ice Ic structure labels against the release library.

    110592 molecules, one and eight threads. The OVITO polyhedral
    template match of the same frame, with cubic and hexagonal diamond
    enabled, is the sitting in benchmarks/classify-carry-sitting.txt.
    """

    params = [1, 8]
    param_names = ["threads"]

    def setup(self, threads):
        bench = ROOT / "bbdir-release" / "tests" / "bench_shell_scale"
        if not bench.is_file():
            raise NotImplementedError("release bench_shell_scale is not built")
        cpus = "0" if threads == 1 else "0-7"
        self.cmd = [
            "taskset", "-c", cpus,
            str(bench), str(threads),
        ]
        self.env = os.environ.copy()
        self.env["OMP_NUM_THREADS"] = str(threads)
        self.env["OMP_DYNAMIC"] = "FALSE"

    def time_classify(self, threads):
        subprocess.run(self.cmd, env=self.env, check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


class HopStride:
    """One carried ring update on a production-stride frame.

    model mw is the 4096-site growth window. Its strides are 10, 100 and
    1000 steps of 10 fs, which is 0.1, 1 and 10 ps. The dumps are written
    by input/hop/regenerate.py.

    model tip4p is the 4096-molecule TIP4P/2005 ice/water slab. Its
    strides are 5, 50 and 500 steps of 2 fs, which is 0.01, 0.1 and 1 ps.
    The dumps are written by input/hop/regenerate_tip4p.py. A stride that
    does not belong to the model is skipped.

    The dumps are not stored in git. The timed command is the same driver
    as the Snakemake rule, limited to the opening transition. The
    trajectory medians live in benchmarks/hop-stride-*.txt.
    """

    params = (["mw", "tip4p"], [5, 10, 50, 100, 500, 1000], ["cutoff", "seeded"])
    param_names = ["model", "stride", "graph"]
    _steps = {"mw": {10, 100, 1000}, "tip4p": {5, 50, 500}}

    def setup(self, model, stride, graph):
        if stride not in self._steps.get(model, set()):
            raise NotImplementedError(f"{model} has no {stride}-step stride")
        if model == "mw":
            dump = ROOT / "data" / "hop" / f"stride-{stride}.lammpstrj"
            missing = "production-stride dump is produced by input/hop/regenerate.py"
        else:
            dump = ROOT / "data" / "hop" / f"tip4p-stride-{stride}.lammpstrj"
            missing = "TIP4P dump is produced by input/hop/regenerate_tip4p.py"
        bench = ROOT / "build" / "tests" / "bench_hop_stride"
        if not dump.is_file() or not bench.is_file():
            raise NotImplementedError(missing)
        self.cmd = CORE + [
            str(bench), "time", str(dump),
            "--graph", graph,
            "--reps", "1",
            "--warmup", "0",
            "--last", "2",
            "--stride", str(stride),
            "--type", "1",
        ]

    def time_carry(self, model, stride, graph):
        _run(self.cmd)


class OmpScaling:
    """Every d-SEAMS kernel at 1, 2, 4 and 8 threads.

    Ideal ice Ic, 110592 molecules, with the neighbour list built inside
    every call: neighbours, q4, q6 and rings through the flat C API, CHILL,
    CHILL+, the shell match, the four-nearest graph, rings with symmetry
    codes, cages, prisms and the monolayer census through the libseams frame
    handle, and the 2D RDF
    through libseams_lang. setup narrows the process to cpus 0 .. threads-1
    and sets the OpenMP width; a width above the allowed cpus is skipped.
    setup also calls the operation once; SEAMS_BENCH_PREWARM=0 drops that call.
    The one-process-per-row sitting with the 884736-molecule cell, the
    unbound rows, mdapy, pyscal3, freud, OVITO and the contended rows is
    scripts/omp_scaling.py (Snakemake rule omp_scaling).
    """

    params = (["neighbours", "q4", "q6", "rings", "chill", "chill_ovito", "chill_plus",
               "chill_plus_ovito", "symmetry", "knn", "rings_find", "cages", "prisms",
               "monolayer", "rdf2d"], [1, 2, 4, 8])
    param_names = ["operation", "threads"]

    def setup(self, operation, threads):
        import ctypes
        if threads > len(os.sched_getaffinity(0)) and threads > 1:
            raise NotImplementedError(f"{threads} threads need {threads} cpus")
        lib_path = os.environ.get(
            "SEAMS_CORE_LIB", str(ROOT / "bbdir-release" / "src" / "libyodaLib.so"))
        if not Path(lib_path).is_file():
            raise NotImplementedError("libyodaLib.so is not built")
        os.environ.setdefault("OMP_DYNAMIC", "FALSE")
        os.environ["RAYON_NUM_THREADS"] = str(threads)
        sys.path.insert(0, str(ROOT / "scripts"))
        import omp_scaling
        for sibling in omp_scaling.sibling_libs(lib_path):
            if not sibling.is_file():
                raise NotImplementedError(f"{sibling.name} is not built")
        self._saved = os.sched_getaffinity(0)
        os.sched_setaffinity(0, set(range(threads)))
        self._call = omp_scaling.dseams_call(lib_path, operation)
        ctypes.CDLL("libgomp.so.1").omp_set_num_threads(threads)
        if _prewarm():
            self._call()

    def time_call(self, operation, threads):
        self._call()

    def teardown(self, operation, threads):
        saved = getattr(self, "_saved", None)
        if saved:
            os.sched_setaffinity(0, saved)


OmpScaling.time_call.number = 1
OmpScaling.time_call.repeat = (8, 10, 30.0)
class OmpScale:
    """C API knn, q6, CHILL and a dump read at one and eight threads.

    The timed body is eight samples of each operation in this process (32
    timed calls). SEAMS_BENCH_PREWARM=0 drops the per-operation warm-up call.
    The Snakemake rule writes the same session and records the core count, not
    the host name.
    """

    params = [1, 8]
    param_names = ["threads"]

    def setup(self, threads):
        import importlib.util

        script = ROOT / "scripts" / "omp_scale_time.py"
        lib_path = ROOT / "bbdir-release" / "src" / "libseams.so"
        if not lib_path.is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        spec = importlib.util.spec_from_file_location("omp_scale_time", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        self._lib = module.load_library(lib_path)

    def time_session(self, threads):
        self._module.session(self._lib, threads, samples=8, warmup=int(_prewarm()))


OmpScale.time_session.repeat = 1
OmpScale.time_session.number = 1


class H2HSession:
    """d-SEAMS, freud, and OVITO in one process.

    Eight samples of knn, q6, and read at 4096, 32768, and 110592
    molecules. The Snakemake rule writes the raw log and the core count.
    """

    def setup(self):
        import importlib.util

        script = ROOT / "scripts" / "h2h_session.py"
        lib_path = ROOT / "bbdir-release" / "src" / "libseams.so"
        if not lib_path.is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        spec = importlib.util.spec_from_file_location("h2h_session", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        os.environ.setdefault("OVITO_THREAD_COUNT", "8")
        os.environ.setdefault("SEAMS_LIB", str(lib_path))
        try:
            import freud  # noqa: F401
            import ovito  # noqa: F401
        except Exception as exc:
            raise NotImplementedError("freud and ovito are not importable") from exc

    def time_session(self):
        self._module.run_session()


H2HSession.time_session.repeat = 1
H2HSession.time_session.number = 1


class _CageCell:
    """GenIce sI unit cell, the frame every cage arm times."""

    params = [1, 8]
    param_names = ["threads"]

    def setup(self, threads):
        import importlib.util

        script = ROOT / "scripts" / "cage_h2h_v8.py"
        spec = importlib.util.spec_from_file_location("cage_h2h_v8", script)
        if spec is None or spec.loader is None:
            raise NotImplementedError("cage head-to-head script is missing")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        try:
            pos, cell = module.generate("sI", (1, 1, 1))
        except Exception as exc:
            raise NotImplementedError("genice2 is required") from exc
        dump = ROOT / "benchmarks" / "genice-frames" / "asv-sI.lammpstrj"
        module.write_dump(dump, pos, cell)
        os.environ["OMP_NUM_THREADS"] = str(threads)
        os.environ["OMP_DYNAMIC"] = "FALSE"
        os.environ["RAYON_NUM_THREADS"] = str(threads)
        try:
            self.bundle = module.prepare(dump)
        except Exception as exc:
            raise NotImplementedError("the release language library is required") from exc
        self.mod = module
        self.dump = dump

    def teardown(self, threads):
        bundle = getattr(self, "bundle", None)
        if bundle is not None:
            bundle["dseams"].close()


class CageHeadToHead(_CageCell):
    """d-SEAMS cages on the GenIce sI unit cell: seams_frame_cages, then cmdCages.

    The scaled sitting, including sII, sH and the cells past 110592
    molecules, is benchmarks/cage-h2h-v8.txt. Below 2048 molecules the
    library keeps a single thread. The cycless and ClavisCage arms of the
    same cell are CageHeadToHeadCycless and CageHeadToHeadClavis, so that a
    tool that is not installed skips its own arm.
    """

    def time_dseams_cages(self, threads):
        self.bundle["dseams"].seeded()

    def time_dseams_cmd(self, threads):
        self.mod.cmd_signature(self.dump)


class CageHeadToHeadCycless(_CageCell):
    """cycless rings and polyhedra on the same cell. cycless drops spanning cycles."""

    def setup(self, threads):
        import importlib.util

        if importlib.util.find_spec("cycless") is None:
            raise NotImplementedError("cycless is not installed")
        super().setup(threads)

    def time_cycless(self, threads):
        from cycless.cycles import cycles_iter
        from cycless.polyhed import polyhedra_iter

        rings = [
            [int(node) for node in ring]
            for ring in cycles_iter(self.bundle["graph"], 8, pos=self.bundle["frac"])
        ]
        list(polyhedra_iter(rings, 22, quick=True))


class CageHeadToHeadClavis(_CageCell):
    """ClavisCage TRACE at 0.35 nm on the same cell."""

    def setup(self, threads):
        import importlib.util

        if importlib.util.find_spec("clavis_engine") is None:
            raise NotImplementedError("clavis_engine is not installed")
        super().setup(threads)

    def time_clavis(self, threads):
        import clavis_engine

        clavis_engine.analyze_waters(
            self.bundle["waters"], "[]", self.bundle["box"], "trace", 0.35, 35.0
        )


class H2HMdapyPyscal3Vesin:
    """d-SEAMS, mdapy, pyscal3, vesin, and OVITO in one process.

    Eight samples of a 3.5 A neighbour list, k=4 neighbours, q6 and q6bar,
    and both CHILL+ definitions at 4096, 32768, and 110592 molecules.
    paper averages q_lm over the four closest neighbours. ovito averages
    q_lm over every neighbour inside the cutoff and is checked atom for
    atom against mdapy and the OVITO modifier. The Snakemake rule writes
    the raw log and the core count.
    """

    def setup(self):
        import importlib.util

        script = ROOT / "scripts" / "h2h_mdapy_pyscal3_vesin.py"
        lib_path = ROOT / "bbdir-release" / "src" / "libseams.so"
        if not lib_path.is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        spec = importlib.util.spec_from_file_location("h2h_mdapy_pyscal3_vesin", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        os.environ.setdefault("SEAMS_LIB", str(lib_path))
        try:
            import mdapy  # noqa: F401
            import pyscal3  # noqa: F401
            import vesin  # noqa: F401
            import ovito  # noqa: F401
        except Exception as exc:
            raise NotImplementedError("mdapy, pyscal3, vesin, and ovito are not importable") from exc

    def time_session(self):
        self._module.run_session()


H2HMdapyPyscal3Vesin.time_session.repeat = 1
H2HMdapyPyscal3Vesin.time_session.number = 1


class H2HFreudOvito:
    """d-SEAMS, freud, and OVITO in one process.

    Eight samples of a 3.5 A neighbour list, k=4 neighbours, q3 and q6,
    ovito-mode CHILL+, and the diamond shell at 4096, 32768, and 110592
    molecules, plus the mixed frames. The Snakemake rule writes the raw
    log and the core count.
    """

    def setup(self):
        import importlib.util

        script = ROOT / "scripts" / "h2h_freud_ovito.py"
        lib_path = ROOT / "bbdir-release" / "src" / "libseams.so"
        if not lib_path.is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        spec = importlib.util.spec_from_file_location("h2h_freud_ovito", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        os.environ.setdefault("SEAMS_LIB", str(lib_path))
        try:
            import freud  # noqa: F401
            import ovito  # noqa: F401
        except Exception as exc:
            raise NotImplementedError("freud and ovito are not importable") from exc

    def time_session(self):
        self._module.run_session()


H2HFreudOvito.time_session.repeat = 1
H2HFreudOvito.time_session.number = 1


class H2HRings:
    """Primitive rings against rings-statistics-matter, cycless, and OVITO.

    Eight samples at one thread and eight threads. The Snakemake rule
    writes the raw log.
    """

    def setup(self):
        import importlib.util

        script = ROOT / "scripts" / "h2h_rings.py"
        lib_path = ROOT / "bbdir-release" / "src" / "libseams.so"
        if not lib_path.is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        spec = importlib.util.spec_from_file_location("h2h_rings", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        os.environ.setdefault("SEAMS_LIB", str(lib_path))
        try:
            import cycless  # noqa: F401
            import ovito  # noqa: F401
            import rings_statistics_matter  # noqa: F401
        except Exception as exc:
            raise NotImplementedError("ring libraries are not importable") from exc

    def time_session(self):
        self._module.run_session()


H2HRings.time_session.repeat = 1
H2HRings.time_session.number = 1


class H2HTriclinic:
    """Tilted ice Ih and sH against freud, OVITO and mdapy.

    The Snakemake rule writes the pinned ABAB log. This entry runs the
    agreement check on the small cells.
    """

    def setup(self):
        import importlib.util

        script = ROOT / "scripts" / "h2h_triclinic.py"
        lib_path = ROOT / "bbdir-release" / "src" / "libseams.so"
        if not lib_path.is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        spec = importlib.util.spec_from_file_location("h2h_triclinic", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        os.environ.setdefault("SEAMS_LIB", str(lib_path))

    def time_check(self):
        self._module.main_check = None
        # The module's main reads argv. Call the check directly.
        import freud  # noqa: F401
        import mdapy  # noqa: F401
        import ovito  # noqa: F401

        lib = self._module.load_seams(self._module.library_path())
        self._module.bind_rings(lib)
        pos, box = self._module.tilted_ice(2, 2, 2)
        if not self._module.check_frame(lib, "ice64", pos, box):
            raise RuntimeError("tilted ice disagrees")


H2HTriclinic.time_check.repeat = 1
H2HTriclinic.time_check.number = 1


class H2HScale:
    """442368-molecule tilted ice, cutoff, CHILL+ and rings.

    The Snakemake rule writes the serial and eight-thread log.
    """

    def setup(self):
        import importlib.util

        script = ROOT / "scripts" / "h2h_triclinic.py"
        lib_path = ROOT / "bbdir-release" / "src" / "libseams.so"
        if not lib_path.is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        spec = importlib.util.spec_from_file_location("h2h_triclinic_scale", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        os.environ.setdefault("SEAMS_LIB", str(lib_path))

    def time_scale(self):
        lib = self._module.load_seams(self._module.library_path())
        self._module.bind_rings(lib)
        pos, box = self._module.tilted_ice(24, 24, 96)
        keep = {"cutoff", "chill_paper", "chill_plus", "rings"}
        if not self._module.time_frame(lib, "ice442368", pos, box, 1, 1, only=keep):
            raise RuntimeError("scale sample lost")


H2HScale.time_scale.repeat = 1
H2HScale.time_scale.number = 1


class H2HPlumed:
    """PLUMED 2.10 coordination and Q6 against d-SEAMS.

    The Snakemake rule writes the pinned ABAB log. This entry checks the
    64-molecule ice cell.
    """

    def setup(self):
        import importlib.util

        script = ROOT / "scripts" / "h2h_plumed.py"
        lib_path = ROOT / "bbdir-release" / "src" / "libseams.so"
        if not lib_path.is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        os.environ.setdefault(
            "PLUMED_KERNEL",
            "/cvmfs/software.eessi.io/versions/2026.06/software/linux/x86_64/intel/"
            "sapphirerapids/software/PLUMED/2.10.0-foss-2026.1/lib/libplumedKernel.so",
        )
        spec = importlib.util.spec_from_file_location("h2h_plumed", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        try:
            import plumed  # noqa: F401
        except Exception as exc:
            raise NotImplementedError("plumed is not importable") from exc

    def time_check(self):
        lib = self._module.load_seams(self._module.library_path())
        pos, lengths = self._module.ice_positions(2)
        sys = self._module.frame_system(lib, pos, lengths)
        degree = self._module.degree(lib, sys)
        q6 = self._module.local_q6(lib, sys, len(pos))
        if degree.shape[0] != len(pos) or q6.shape[0] != len(pos):
            raise RuntimeError("q6 shape")


H2HPlumed.time_check.repeat = 1
H2HPlumed.time_check.number = 1


class H2HPlumedPlugin:
    """In-tree SEAMS colvar against the C API on 64-molecule ice."""

    def setup(self):
        import importlib.util

        so = ROOT / "bbdir-release" / "libSeamsPlumed.so"
        if not so.is_file():
            raise NotImplementedError("bbdir-release/libSeamsPlumed.so is not built")
        script = ROOT / "scripts" / "h2h_plumed_plugin.py"
        spec = importlib.util.spec_from_file_location("h2h_plumed_plugin", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        os.environ.setdefault("PLUMED_KERNEL", module.KERNEL)
        self._module = module
        self._so = so

    def time_check(self):
        lib = self._module.load_seams(self._module.library_path())
        self._module.require(lib, lib.seams_set_num_threads(1), "threads")
        pos, lengths = self._module.ice_positions(2)
        ref = self._module.reference(lib, pos, lengths)
        got = self._module.Plugin(self._so, len(pos), lengths).values(pos)
        if abs(got["q6"] - ref["q6"]) > 1e-8 or abs(got["ring"] - ref["ring"]) > 1e-8:
            raise RuntimeError(f"plugin q6 {got['q6']} api {ref['q6']}")


H2HPlumedPlugin.time_check.repeat = 1
H2HPlumedPlugin.time_check.number = 1


class H2HPtm:
    """OVITO PTM against d-SEAMS symmetry. The Snakemake rule writes the log."""

    def setup(self):
        import importlib.util

        script = ROOT / "scripts" / "h2h_ptm.py"
        if not (ROOT / "bbdir-release" / "src" / "libseams.so").is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        spec = importlib.util.spec_from_file_location("h2h_ptm", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        try:
            import ovito  # noqa: F401
        except Exception as exc:
            raise NotImplementedError("ovito is not importable") from exc

    def time_check(self):
        # Importing the script is the check that the harness is present.
        if not hasattr(self._module, "dseams_sym"):
            raise RuntimeError("ptm harness")


H2HPtm.time_check.repeat = 1
H2HPtm.time_check.number = 1


class H2HCages:
    """cmdCages against SQQ. The Snakemake rule writes the log."""

    def setup(self):
        import importlib.util

        script = ROOT / "scripts" / "h2h_cages.py"
        if not (ROOT / "bbdir-release" / "seams").is_file():
            raise NotImplementedError("bbdir-release/seams is not built")
        spec = importlib.util.spec_from_file_location("h2h_cages", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        try:
            import sqq  # noqa: F401
        except Exception as exc:
            raise NotImplementedError("sqq is not importable") from exc

    def time_check(self):
        path = ROOT / "input" / "traj" / "genice_sI.lammpstrj"
        found = self._module.seams_cages(path, 1)
        if found.get("5:12") != 2:
            raise RuntimeError(f"sI 5^12 count {found}")


H2HCages.time_check.repeat = 1
H2HCages.time_check.number = 1


class H2HPaperReview:
    """One serial ring census. asv repeats it eight times."""

    def setup(self):
        import importlib.util

        so = ROOT / "bbdir-release" / "src" / "libseams.so"
        if not so.is_file():
            raise NotImplementedError("bbdir-release/src/libseams.so is not built")
        script = ROOT / "scripts" / "h2h_paper_review.py"
        spec = importlib.util.spec_from_file_location("h2h_paper_review", script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._module = module
        self._lib = module.load_seams(module.library_path())
        module.bind_rings(self._lib)
        self._lib.seams_set_num_threads(1)

    def time_check(self):
        import ctypes

        pos, lengths = self._module.ice_positions(2)
        held = self._module.frame_system(self._lib, pos, lengths)
        rings = ctypes.c_void_p()
        self._module.require(
            self._lib,
            self._lib.seams_rings_find(held, 3.5, 1, 0, 6, ctypes.byref(rings)),
            "rings",
        )
        hist = (ctypes.c_int * 7)()
        self._module.require(
            self._lib,
            self._lib.seams_rings_histogram(rings, hist, 7),
            "histogram",
        )
        if int(hist[6]) <= 0:
            raise RuntimeError("ice hexagon count")
        self._lib.seams_rings_destroy(rings)
        self._lib.seams_system_destroy(held)


H2HPaperReview.time_check.repeat = 1
H2HPaperReview.time_check.number = 8


class H2HFollowup:
    """Carried-ring update on a small cell. asv repeats it eight times."""

    def setup(self):
        import subprocess

        self._bin = ROOT / "bbdir-release" / "tests" / "bench_ring_carry"
        if not self._bin.is_file():
            raise NotImplementedError("bench_ring_carry is not built")
        self._run = subprocess.run

    def time_check(self):
        done = self._run(
            [str(self._bin), "256", "2"],
            cwd=ROOT,
            check=True,
            capture_output=True,
            text=True,
        )
        if "identical yes" not in done.stdout:
            raise RuntimeError(done.stdout)


H2HFollowup.time_check.repeat = 1
H2HFollowup.time_check.number = 8


class H2HSqqBox:
    """SQQ rejects the tilted sH dump. asv repeats the check eight times."""

    def setup(self):
        try:
            import sqq  # noqa: F401
        except ImportError as exc:
            raise NotImplementedError("sqq is not installed") from exc

    def time_check(self):
        import runpy

        runpy.run_path(str(ROOT / "scripts" / "h2h_sqq_box.py"), run_name="__main__")


H2HSqqBox.time_check.repeat = 1
H2HSqqBox.time_check.number = 8


class Eq9Cover:
    """König cover of one 24 by 24 grid, new path only.

    `bench_eq9_cover 4 4 6` still times both paths on a Petersen chain.
    That process is shorter than startup. A 24 by 24 grid is one bipartite
    component on the König path. One solve is a few hundredths of a
    millisecond, so two thousand repeats keep that solve ahead of process start.
    """

    def setup(self):
        self.cmd = CORE + [
            _release_binary("tests", "bench_eq9_cover"),
            "new",
            "grid",
            "24",
            "24",
            "2000",
        ]

    def time_bounded(self):
        _run(self.cmd)
