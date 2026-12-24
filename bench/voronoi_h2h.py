#!/usr/bin/env python3
"""Serial Voronoi head to head against freud.

The Open Visualization Tool (OVITO) is the other comparison.

One round runs every arm once on the same frames.
Each arm has its own process, pinned to one core, with one thread.
The arm order reverses on odd rounds.
A seams arm runs bench/seams_voronoi_frames from a build directory.
That driver clocks seams_voronoi_find for volumes.
It also clocks voronoiFacetWeights for facet weights.
The freud arm clocks freud.locality.Voronoi.compute.
It reads back the volumes and the neighbour weights.
The OVITO arm clocks the first Pipeline.compute of a
VoronoiAnalysisModifier.
Every process warms on the first frame before its timed pass.
It repeats the pass --reps times.
Its value is the median pass.
Each row of --record is one arm in one round.
Raw stdout, stderr and per-frame times go under --raw.
With --resume, a round already in the record is skipped.
The asv subcommand runs benchmarks/voronoi.py once per seams build.
It records each run under that build's revision.
It ends with asv compare of the first two revisions.

usage:
  voronoi_h2h.py run --frame NAME --dump PATH --arm base=BUILD --arm freud ...
  voronoi_h2h.py asv --arm REV=BUILD --arm REV=BUILD --traj DIR ...
  voronoi_h2h.py summary --record FILE [--tip LABEL] [--base LABEL]
"""

from __future__ import annotations

import argparse
import datetime
import json
import os
import platform
import re
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DRIVER = Path("bench") / "seams_voronoi_frames"
PASS_LINE = re.compile(r"rep (\d+) frames (\d+) volumes_s (\S+) weights_s (\S+) volume_sum (\S+)")
THREAD_ENV = {
    "OMP_NUM_THREADS": "1",
    "OMP_DYNAMIC": "FALSE",
    "RAYON_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "OVITO_THREAD_COUNT": "1",
}
# OVITO 3.18 includes the libraries Qt asks for.
# It skips a bundled copy when the same file exists on the host.
# The European Environment for Scientific Software Installations
# interpreter does not search that directory.
# The load then stops on libGL, libglib or libsystemd.
# The GL family has to come from one side.
# A host libGL beside a bundled libEGL mixes libGLdispatch.
# The import fails.
_OVITO_GL = {
    "libGLdispatch.so.0",
    "libGLX.so.0",
    "libGL.so.1",
    "libEGL.so.1",
    "libOpenGL.so.0",
}
_OVITO_LIBC = {
    "libc.so.6",
    "libm.so.6",
    "libdl.so.2",
    "libpthread.so.0",
    "librt.so.1",
    "libresolv.so.2",
    "ld-linux-x86-64.so.2",
}


def _ovito_soname(error: OSError) -> str:
    head = str(error).split(":", 1)[0].strip()
    if head.startswith("lib") and ".so" in head:
        return head
    return ""


def _ovito_lib_dirs() -> list[Path]:
    """Prefix libraries first, then the host directories the linker skips."""
    roots = [sys.prefix, os.environ.get("CONDA_PREFIX", "")]
    roots.append(str(ROOT / ".pixi" / "envs" / "default"))
    dirs: list[Path] = []
    for root in roots:
        if not root:
            continue
        lib = Path(root) / "lib"
        if lib.is_dir() and lib not in dirs:
            dirs.append(lib)
    machine = os.uname().machine
    for raw in (f"/usr/lib/{machine}-linux-gnu", f"/lib/{machine}-linux-gnu"):
        path = Path(raw)
        if path.is_dir() and path not in dirs:
            dirs.append(path)
    return dirs


def _ovito_bundle() -> Path | None:
    """The bundled system libraries, without importing OVITO."""
    for entry in sys.path:
        bundle = Path(entry) / "ovito" / "plugins" / "syslibs"
        if (bundle / "libGL.so.1").is_file():
            return bundle
    return None


def _linker_has(soname: str) -> bool:
    """Whether this interpreter can open soname. The probe is a child."""
    script = "import ctypes, sys\nctypes.CDLL(sys.argv[1], mode=ctypes.RTLD_LOCAL)\n"
    done = subprocess.run(
        [sys.executable, "-c", script, soname],
        capture_output=True,
        check=False,
    )
    return done.returncode == 0


def _map_library(path: Path, bundle: Path, dirs: list[Path], depth: int = 0) -> bool:
    """Open path. A missing dependency is opened by absolute path first."""
    import ctypes

    try:
        ctypes.CDLL(os.fspath(path), mode=ctypes.RTLD_LOCAL)
        return True
    except OSError as error:
        if depth >= 8:
            return False
        soname = _ovito_soname(error)
        if not soname or soname in _OVITO_LIBC:
            return False
        dep = bundle / soname
        if soname not in _OVITO_GL and not dep.exists():
            dep = next((item / soname for item in dirs if (item / soname).exists()), None)
        if dep is None or not dep.exists() or dep.resolve() == path.resolve():
            return False
        if not _map_library(dep, bundle, dirs, depth + 1):
            return False
        return _map_library(path, bundle, dirs, depth + 1)


def prepare_ovito() -> None:
    """Open the libraries Qt needs. LD_LIBRARY_PATH stays unset."""
    import ctypes

    bundle = _ovito_bundle()
    # A linker that already opens libGL can use OVITO's own choice.
    # Forcing the bundle on top of that loads a second libGLdispatch.
    if bundle is not None and not _linker_has("libGL.so.1"):
        dirs = _ovito_lib_dirs()
        pending = [path for path in bundle.iterdir() if path.is_file() or path.is_symlink()]
        for _ in range(len(pending) + 1):
            failed: list[Path] = []
            moved = False
            for path in pending:
                if _map_library(path, bundle, dirs):
                    moved = True
                else:
                    failed.append(path)
            pending = failed
            if not pending or not moved:
                break
        return
    egl = Path(sys.prefix) / "lib" / "libEGL.so.1"
    if egl.is_file():
        ctypes.CDLL(os.fspath(egl), mode=ctypes.RTLD_GLOBAL)


def read_dump(path: Path, stride: int, limit: int) -> dict[str, np.ndarray]:
    """Orthorhombic LAMMPS frames with atoms sorted by id."""
    steps, lows, highs, positions = [], [], [], []
    index = 0
    with path.open() as stream:
        while limit < 0 or len(steps) < limit:
            line = stream.readline()
            if not line:
                break
            if not line.startswith("ITEM: TIMESTEP"):
                continue
            step = int(stream.readline())
            stream.readline()
            count = int(stream.readline())
            bounds_header = stream.readline()
            if "xy" in bounds_header:
                raise ValueError(f"{path}: triclinic frames are not supported")
            bounds = np.array([stream.readline().split()[:2] for _ in range(3)], dtype=float)
            columns = stream.readline().split()[2:]
            rows = [stream.readline() for _ in range(count)]
            if index % stride == 0:
                table = np.array(" ".join(rows).split(), dtype=float).reshape(count, -1)
                order = np.argsort(table[:, columns.index("id")], kind="stable")
                xyz = table[order][:, [columns.index(c) for c in ("x", "y", "z")]]
                steps.append(step)
                lows.append(bounds[:, 0])
                highs.append(bounds[:, 1])
                positions.append(xyz)
            index += 1
    return {
        "steps": np.array(steps),
        "lows": np.array(lows),
        "highs": np.array(highs),
        "positions": np.array(positions),
    }


def load_frames(args: argparse.Namespace) -> dict[str, np.ndarray]:
    cache = Path(args.cache)
    if cache.is_file():
        with np.load(cache) as data:
            return {key: data[key] for key in data.files}
    frames = read_dump(Path(args.dump), args.stride, args.frames)
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez(cache, **frames)
    return frames


def freud_pass(frames: dict[str, np.ndarray], raw) -> tuple[float, float]:
    import freud

    freud.parallel.set_num_threads(1)
    inputs = []
    for low, high, xyz in zip(frames["lows"], frames["highs"], frames["positions"]):
        box = freud.box.Box(*(high - low))
        inputs.append((box, box.wrap(xyz - low - 0.5 * (high - low))))
    diagram = freud.locality.Voronoi()
    diagram.compute(inputs[0])
    total, volume_sum = 0.0, 0.0
    for k, system in enumerate(inputs):
        t0 = time.perf_counter()
        diagram.compute(system)
        volumes = diagram.volumes
        _ = diagram.nlist.weights
        elapsed = time.perf_counter() - t0
        total += elapsed
        volume_sum += float(np.sum(volumes))
        raw.write(f"{k} {frames['steps'][k]} {len(volumes)} {elapsed:.9e}\n")
    return total, volume_sum


def ovito_pass(frames: dict[str, np.ndarray], raw) -> tuple[float, float]:
    import warnings

    prepare_ovito()
    warnings.filterwarnings("ignore", message=".*OVITO.*PyPI")
    from ovito.data import DataCollection
    from ovito.modifiers import VoronoiAnalysisModifier
    from ovito.pipeline import Pipeline, StaticSource

    def pipeline(k: int) -> Pipeline:
        low, high = frames["lows"][k], frames["highs"][k]
        data = DataCollection()
        matrix = np.zeros((3, 4))
        matrix[:, :3] = np.diag(high - low)
        matrix[:, 3] = low
        data.create_cell(matrix, pbc=(True, True, True))
        particles = data.create_particles(count=len(frames["positions"][k]))
        particles.create_property("Position", data=frames["positions"][k])
        built = Pipeline(source=StaticSource(data=data))
        built.modifiers.append(VoronoiAnalysisModifier())
        return built

    pipeline(0).compute()
    total, volume_sum = 0.0, 0.0
    for k in range(len(frames["steps"])):
        built = pipeline(k)
        t0 = time.perf_counter()
        output = built.compute()
        elapsed = time.perf_counter() - t0
        volumes = np.asarray(output.particles["Atomic Volume"])
        total += elapsed
        volume_sum += float(np.sum(volumes))
        raw.write(f"{k} {frames['steps'][k]} {len(volumes)} {elapsed:.9e}\n")
    return total, volume_sum


def arm_main(args: argparse.Namespace) -> int:
    frames = load_frames(args)
    runner = freud_pass if args.tool == "freud" else ovito_pass
    with open(args.raw, "w") as raw:
        raw.write("rep frame step sites seconds\n")
        for rep in range(args.reps):
            raw.write(f"# rep {rep}\n")
            total, volume_sum = runner(frames, raw)
            print(
                f"rep {rep} frames {len(frames['steps'])} volumes_s {total:.9f} "
                f"weights_s {total:.9f} volume_sum {volume_sum:.9e}",
                flush=True,
            )
    return 0


def box_sum(args: argparse.Namespace) -> float:
    frames = load_frames(args)
    return float(np.sum(np.prod(frames["highs"] - frames["lows"], axis=1)))


def arm_command(arm: str, args: argparse.Namespace, raw: Path) -> list[str]:
    label, _, build = arm.partition("=")
    if build:
        command = [
            str(Path(build) / DRIVER),
            args.dump,
            "--reps",
            str(args.reps),
            "--stride",
            str(args.stride),
            "--raw",
            str(raw),
        ]
        if args.frames > 0:
            command += ["--frames", str(args.frames)]
        if args.weights > 0:
            command += ["--weights", str(args.weights)]
        return command
    if label not in ("freud", "ovito"):
        raise ValueError(f"unknown arm {arm}")
    return [
        sys.executable,
        str(Path(__file__).resolve()),
        "arm",
        label,
        "--dump",
        args.dump,
        "--cache",
        args.cache,
        "--stride",
        str(args.stride),
        "--frames",
        str(args.frames),
        "--reps",
        str(args.reps),
        "--raw",
        str(raw),
    ]


def run_main(args: argparse.Namespace) -> int:
    raw_dir = Path(args.raw) / args.frame
    raw_dir.mkdir(parents=True, exist_ok=True)
    record = Path(args.record)
    record.parent.mkdir(parents=True, exist_ok=True)
    args.cache = str(Path(args.work) / f"{args.frame}-s{args.stride}-n{args.frames}.npz")
    boxes = box_sum(args)
    env = {key: value for key, value in os.environ.items() if key != "LD_LIBRARY_PATH"}
    env.update(THREAD_ENV)
    host = platform.node()
    recorded = set()
    if args.resume and record.is_file():
        for line in record.read_text().splitlines():
            row = json.loads(line) if line.strip() else {}
            if row.get("frame") == args.frame and row.get("status") == "ok":
                recorded.add((row["arm"], row["round"]))
    for rnd in range(args.rounds):
        order = list(args.arm) if rnd % 2 == 0 else list(reversed(args.arm))
        for position, arm in enumerate(order):
            label = arm.partition("=")[0]
            if (label, rnd) in recorded:
                continue
            frames_log = raw_dir / f"{label}-r{rnd}-frames.txt"
            command = ["taskset", "-c", str(args.core)] + arm_command(arm, args, frames_log)
            utc = datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
            done = subprocess.run(command, env=env, capture_output=True, text=True, check=False)
            (raw_dir / f"{label}-r{rnd}.log").write_text(
                " ".join(command) + "\n" + done.stdout + done.stderr
            )
            passes = [m.groups() for m in PASS_LINE.finditer(done.stdout)]
            row = {
                "frame": args.frame,
                "arm": label,
                "round": rnd,
                "position": position,
                "utc": utc,
                "host": host,
                "returncode": done.returncode,
                "stride": args.stride,
                "reps": args.reps,
                "box_sum": boxes,
            }
            if done.returncode == 0 and passes:
                row.update(
                    {
                        "status": "ok",
                        "frames": int(passes[0][1]),
                        "volumes_s": statistics.median(float(p[2]) for p in passes),
                        "weights_s": statistics.median(float(p[3]) for p in passes),
                        "volume_sum": float(passes[0][4]),
                    }
                )
            else:
                row.update({"status": "failed", "detail": done.stderr[-400:]})
            with record.open("a") as stream:
                stream.write(json.dumps(row) + "\n")
            if args.verbose:
                print(json.dumps(row), flush=True)
    return 0


def asv_main(args: argparse.Namespace) -> int:
    work = Path(args.work).resolve()
    raw = Path(args.raw).resolve()
    home, results = work / "home", work / "results"
    for directory in (raw, home, results):
        directory.mkdir(parents=True, exist_ok=True)
    host = platform.node()
    cpu = next(
        (
            line.split(":", 1)[1].strip()
            for line in Path("/proc/cpuinfo").read_text().splitlines()
            if line.startswith("model name")
        ),
        "unknown",
    )
    (home / ".asv-machine.json").write_text(
        json.dumps(
            {
                host: {
                    "arch": platform.machine(),
                    "cpu": cpu,
                    "machine": host,
                    "num_cpu": str(os.cpu_count()),
                    "os": f"{platform.system()} {platform.release()}",
                    "ram": "",
                },
                "version": 1,
            },
            indent=2,
        )
    )
    conf = work / "asv.conf.json"
    conf.write_text(
        json.dumps(
            {
                "version": 1,
                "project": "d-seams",
                "repo": str(ROOT),
                "branches": ["main"],
                "environment_type": "existing",
                "env_dir": str(work / "env"),
                "results_dir": str(results),
                "html_dir": str(work / "html"),
                "benchmark_dir": str(ROOT / "benchmarks"),
                "build_command": [],
                "install_command": [],
                "uninstall_command": [],
            },
            indent=2,
        )
    )
    env = {key: value for key, value in os.environ.items() if key != "LD_LIBRARY_PATH"}
    env.update(THREAD_ENV)
    env.update(
        {
            "HOME": str(home),
            "SEAMS_TRAJ_DIR": str(Path(args.traj).resolve()),
            "SEAMS_BENCH_CORE": str(args.core),
        }
    )
    asv = [sys.executable, "-m", "asv", "--config", str(conf)]
    revisions = []
    for position, arm in enumerate(args.arm):
        rev, _, build = arm.partition("=")
        sha = subprocess.run(
            ["git", "-C", str(ROOT), "rev-parse", "--verify", f"{rev}^{{commit}}"],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        revisions.append(sha)
        # freud and OVITO do not depend on the build, so only the first arm runs them.
        bench = args.bench if position == 0 else args.seams_bench
        command = asv + [
            "run",
            "--machine",
            host,
            "--python=same",
            "--set-commit-hash",
            sha,
            "--record-samples",
            "--show-stderr",
            "--cpu-affinity",
            str(args.core),
            "-a",
            f"rounds={args.rounds}",
            "-b",
            bench,
        ]
        done = subprocess.run(
            command,
            env={**env, "SEAMS_BUILD_DIR": str(Path(build).resolve())},
            capture_output=True,
            text=True,
            check=False,
        )
        (raw / f"run-{position}-{sha[:12]}.log").write_text(
            " ".join(command) + "\n" + done.stdout + done.stderr
        )
        print(f"asv run {rev} {sha[:12]} {build} returncode {done.returncode}", flush=True)
        if done.returncode != 0:
            return done.returncode
    for path in sorted((results / host).glob("*.json")):
        (raw / path.name).write_bytes(path.read_bytes())
    if len(revisions) < 2:
        return 0
    command = asv + ["compare", "--machine", host, "--factor", "1.0", revisions[0], revisions[1]]
    done = subprocess.run(command, env=env, capture_output=True, text=True, check=False)
    (raw / "compare.txt").write_text(" ".join(command) + "\n" + done.stdout + done.stderr)
    print(done.stdout, end="", flush=True)
    return done.returncode


def ratio(a: float | None, b: float | None) -> str:
    return f"{a / b:.2f}" if a and b else "-"


def summary_main(args: argparse.Namespace) -> int:
    rows = [
        json.loads(line)
        for path in args.record
        for line in Path(path).read_text().splitlines()
        if line.strip()
    ]
    rows = [row for row in rows if row.get("status") == "ok"]
    frames = list(dict.fromkeys(row["frame"] for row in rows))
    arms = list(dict.fromkeys(row["arm"] for row in rows))

    def median(frame: str, arm: str, key: str) -> float | None:
        values = [row[key] for row in rows if row["frame"] == frame and row["arm"] == arm]
        return statistics.median(values) if values else None

    def count(frame: str, arm: str) -> int:
        return sum(1 for row in rows if row["frame"] == frame and row["arm"] == arm)

    print(
        "Median seconds per pass over all kept frames. Volumes clock seams_voronoi_find; "
        "weights clock voronoiFacetWeights. freud and OVITO have one value per pass.\n"
    )
    header = ["frame", "frames", "rounds"]
    header += [f"{arm} vol" for arm in arms] + [
        f"{arm} w" for arm in arms if arm not in ("freud", "ovito")
    ]
    header += [
        f"{args.tip}/{args.base} vol",
        f"{args.tip}/{args.base} w",
        f"{args.tip}/freud vol",
        f"{args.tip}/freud w",
        f"{args.tip}/OVITO vol",
    ]
    print("| " + " | ".join(header) + " |")
    print("| " + " | ".join("---" for _ in header) + " |")
    for frame in frames:
        n_frames = next(row["frames"] for row in rows if row["frame"] == frame)
        rounds = min(count(frame, arm) for arm in arms)
        cells = [frame, str(n_frames), str(rounds)]
        cells += [
            f"{median(frame, arm, 'volumes_s'):.6g}" if count(frame, arm) else "-" for arm in arms
        ]
        cells += [
            f"{median(frame, arm, 'weights_s'):.6g}" if count(frame, arm) else "-"
            for arm in arms
            if arm not in ("freud", "ovito")
        ]
        tip_v, tip_w = median(frame, args.tip, "volumes_s"), median(frame, args.tip, "weights_s")
        cells += [
            ratio(tip_v, median(frame, args.base, "volumes_s")),
            ratio(tip_w, median(frame, args.base, "weights_s")),
            ratio(tip_v, median(frame, "freud", "volumes_s")),
            ratio(tip_w, median(frame, "freud", "weights_s")),
            ratio(tip_v, median(frame, "ovito", "volumes_s")),
        ]
        print("| " + " | ".join(cells) + " |")
    print("\nVolume sum over the pass divided by the summed box volume, per arm:\n")
    for frame in frames:
        sums = []
        for arm in arms:
            hit = [row for row in rows if row["frame"] == frame and row["arm"] == arm]
            if hit:
                sums.append(f"{arm} {hit[0]['volume_sum'] / hit[0]['box_sum']:.9f}")
        print(f"- {frame}: " + ", ".join(sums))
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run")
    run.add_argument("--frame", required=True)
    run.add_argument("--dump", required=True)
    run.add_argument(
        "--arm",
        action="append",
        required=True,
        help="LABEL=BUILD_DIR for a seams build, or freud, or ovito",
    )
    run.add_argument("--rounds", type=int, default=6)
    run.add_argument("--reps", type=int, default=1)
    run.add_argument("--stride", type=int, default=1)
    run.add_argument("--frames", type=int, default=-1)
    run.add_argument("--weights", type=float, default=3.5)
    run.add_argument("--core", default="0")
    run.add_argument("--raw", required=True)
    run.add_argument("--work", required=True)
    run.add_argument("--record", required=True)
    run.add_argument("--resume", action="store_true")
    run.add_argument("--verbose", action="store_true")
    asv = sub.add_parser("asv")
    asv.add_argument(
        "--arm",
        action="append",
        required=True,
        help="REV=BUILD_DIR, a git revision and the seams build made from it",
    )
    asv.add_argument("--traj", required=True, help="directory of the figshare trajectories")
    asv.add_argument("--rounds", type=int, default=6)
    asv.add_argument("--core", default="0")
    asv.add_argument(
        "--bench", default=r"^voronoi\.(Voronoi|FacetWeights|FreudVoronoi|OvitoVoronoi)\."
    )
    asv.add_argument("--seams-bench", default=r"^voronoi\.(Voronoi|FacetWeights)\.")
    asv.add_argument("--raw", required=True)
    asv.add_argument("--work", required=True)
    arm = sub.add_parser("arm")
    arm.add_argument("tool", choices=("freud", "ovito"))
    arm.add_argument("--dump", required=True)
    arm.add_argument("--cache", required=True)
    arm.add_argument("--stride", type=int, default=1)
    arm.add_argument("--frames", type=int, default=-1)
    arm.add_argument("--reps", type=int, default=1)
    arm.add_argument("--raw", required=True)
    summary = sub.add_parser("summary")
    summary.add_argument("--record", nargs="+", required=True)
    summary.add_argument("--tip", default="tip")
    summary.add_argument("--base", default="base")
    args = parser.parse_args()
    if args.command == "run":
        return run_main(args)
    if args.command == "arm":
        return arm_main(args)
    if args.command == "asv":
        return asv_main(args)
    return summary_main(args)


if __name__ == "__main__":
    raise SystemExit(main())
