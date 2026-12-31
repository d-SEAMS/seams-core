#!/usr/bin/env python3
"""Placement respects the host and does not stack concurrent processes.

One fresh interpreter per check. OMP_PROC_BIND, OMP_PLACES,
OMP_WAIT_POLICY and GOMP_SPINCOUNT stay unset unless the check sets
them. Masks are read from this process while a call is in progress,
and again after it returns.
"""

from __future__ import annotations

import inspect
import os
import shutil
import subprocess
import sys
import tempfile
import textwrap
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIB = Path(os.environ.get("SEAMS_LIB", ROOT / "bbdir-release/src/libyodaLib.so"))
sys.path.insert(0, str(ROOT / "scripts"))


def pin_need(mask_n: int, nprocs: int) -> int:
    """Singleton cpus a sample must show before that slice counts.

    Several processes share the mask in slices of mask // processes,
    and a one-cpu slice still has to register. A lone process keeps the
    whole mask, so the count stays at two and one sample has to hold a
    real team.
    """
    parts = nprocs if nprocs > 0 else 1
    if mask_n > 0 and parts > mask_n:
        parts = mask_n
    if parts < 1:
        parts = 1
    share = mask_n // parts if mask_n > 0 else 1
    if share < 1:
        share = 1
    return 2 if share > 2 else share


def pin_from_samples(seen, need: int):
    """Return counted cpus, the largest team in one sample, and every singleton."""
    singles: set[int] = set()
    every: set[int] = set()
    team = 0
    for item in seen:
        if not isinstance(item, tuple):
            continue
        ones: set[int] = set()
        for part in item:
            if isinstance(part, str) and part.isdigit():
                ones.add(int(part))
        if len(ones) > team:
            team = len(ones)
        every.update(ones)
        if len(ones) >= need:
            singles.update(ones)
    return singles, team, every


def mask_cpus() -> list[int]:
    return sorted(os.sched_getaffinity(0))


def cpu_spec(cpus: list[int]) -> str:
    return ",".join(str(cpu) for cpu in cpus)


def narrow_cpus(cpus: list[int]) -> list[int]:
    """A subset of the current mask, still wide enough for a team of two."""
    if len(cpus) <= 2:
        return list(cpus)
    width = len(cpus) // 2
    if width < 2:
        width = 2
    if width >= len(cpus):
        width = len(cpus) - 1
    return cpus[:width]


def place_pair(cpus: list[int], odd: bool) -> list[int]:
    """Two cpus from the current mask. The odd pair is the other stride."""
    if len(cpus) < 2:
        return list(cpus)
    picked = cpus[1::2] if odd else cpus[0::2]
    if len(picked) < 2:
        picked = cpus[:2]
    return [picked[0], picked[1]]


def masks() -> list[str]:
    found = []
    task = Path("/proc/self/task")
    for tid in task.iterdir():
        try:
            text = (tid / "status").read_text()
        except OSError:
            continue
        for line in text.splitlines():
            if line.startswith("Cpus_allowed_list:"):
                found.append(line.split(":", 1)[1].strip())
                break
    return found


def child_env(**extra: str) -> dict[str, str]:
    env = dict(os.environ)
    for key in ("OMP_PROC_BIND", "OMP_PLACES", "OMP_WAIT_POLICY", "GOMP_SPINCOUNT",
                "OMP_DISPLAY_ENV", "SEAMS_PIN", "SEAMS_FAIR_WIDTH", "SEAMS_PIN_COMM",
                "GOMP_CPU_AFFINITY", "KMP_AFFINITY"):
        env.pop(key, None)
    # Placement pins a lone team only when it fills the mask.
    env["OMP_NUM_THREADS"] = str(max(8, len(os.sched_getaffinity(0))))
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    lib_dir = str(LIB.resolve().parent)
    env["LD_LIBRARY_PATH"] = lib_dir + (os.pathsep + env["LD_LIBRARY_PATH"]
                                        if env.get("LD_LIBRARY_PATH") else "")
    env["SEAMS_LIB"] = str(LIB)
    env.update(extra)
    return env


_PRIVATE_PROC: list[str] | None = None


def private_proc() -> list[str]:
    """Prefix for a worker whose process list omits other processes.

    Placement counts other runnable threads.
    A private process list keeps unrelated load out of that count.
    """
    global _PRIVATE_PROC
    if _PRIVATE_PROC is None:
        unshare = shutil.which("unshare")
        prefix: list[str] = []
        if unshare:
            candidate = [unshare, "--user", "--map-root-user", "--pid",
                         "--fork", "--mount-proc", "--"]
            probe = subprocess.run(
                candidate + ["true"], capture_output=True, check=False)
            if probe.returncode == 0:
                prefix = candidate
        _PRIVATE_PROC = prefix
    return list(_PRIVATE_PROC)


def cpu_busy() -> dict[int, int]:
    """Busy ticks of each cpu, from the per-cpu lines of /proc/stat."""
    busy: dict[int, int] = {}
    try:
        lines = Path("/proc/stat").read_text().splitlines()
    except OSError:
        return busy
    for line in lines:
        if not line.startswith("cpu"):
            break
        name, _, rest = line.partition(" ")
        if not name[3:].isdigit():
            continue
        ticks = [int(part) for part in rest.split()[:8]]
        if len(ticks) < 8:
            continue
        busy[int(name[3:])] = (
            ticks[0] + ticks[1] + ticks[2] + ticks[5] + ticks[6] + ticks[7])
    return busy


def quiet_cpus(cpus: list[int], width: int) -> list[int]:
    """The quietest cpus in the list, up to width, over a short interval."""
    before = cpu_busy()
    time.sleep(0.05)
    after = cpu_busy()
    ranked = sorted(
        cpus, key=lambda cpu: (after.get(cpu, 0) - before.get(cpu, 0), cpu))
    return sorted(ranked[:width])


def other_runnable() -> int:
    """Other runnable threads on the machine, the lowest of five looks.

    /proc/stat also counts the threads a private process list hides.
    """
    counts = []
    for _ in range(5):
        time.sleep(0.02)
        for line in Path("/proc/stat").read_text().splitlines():
            if line.startswith("procs_running "):
                counts.append(int(line.split()[1]) - 1)
    return max(0, min(counts, default=0))


def run_worker(code: str, env: dict[str, str], prefix: list[str] | None = None) -> str:
    cmd = (prefix or []) + [sys.executable, "-c", code]
    done = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise RuntimeError(done.stderr[-2000:] or done.stdout[-2000:])
    lines = [line for line in done.stdout.splitlines() if line.startswith("PIN ")]
    if not lines:
        raise RuntimeError(f"no PIN line\n{done.stderr[-1000:]}")
    return lines[-1]


_WORKER_HEAD = r"""
import os, sys, threading, time
# Placement counts each running process with this command name as a copy.
# Each copy gets a slice of the mask.
# A private name keeps other python processes off this worker's mask.
_pin_comm = os.environ.get("SEAMS_PIN_COMM")
if _pin_comm:
    import ctypes as _pin_ctypes
    _pin_libc = _pin_ctypes.CDLL(None)
    if _pin_libc.prctl(15, _pin_comm.encode("ascii")[:15], 0, 0, 0) != 0:
        raise SystemExit("could not set the placement comm")
sys.path.insert(0, os.environ["SEAMS_ROOT"] + "/scripts")
import h2h_protocol as proto
import numpy as np, ctypes
xyz, side = proto.ice_ic(24)
xyz = np.ascontiguousarray(xyz, np.float64)
box = np.array([0,0,0,side,side,side,0,0,0], np.float64)
n = len(xyz)
lib = ctypes.CDLL(os.environ["SEAMS_LIB"])
# When libomp starts, it ties the calling thread to every cpu of its mask in
# turn to read the topology. A sample taken then shows cpus that no call chose,
# so the runtime starts before the first sample.
try:
    lib.omp_get_max_threads()
except AttributeError:
    pass
dp = ctypes.POINTER(ctypes.c_double)
ip = ctypes.POINTER(ctypes.c_int)
off = np.empty(n+1, np.int32)
cols = np.empty(16*n, np.int32)
count = ctypes.c_int()
lib.seams_cutoff_csr.argtypes = [dp, ctypes.c_int, dp, ctypes.c_double, ip, ip, ctypes.c_int, ip]
seen = []
stop = False
# The cpus that each thread may run on, by thread number.
def allowed():
    cpus = {}
    for tid in os.listdir("/proc/self/task"):
        try:
            text=open(f"/proc/self/task/{tid}/status").read()
        except OSError:
            continue
        for line in text.splitlines():
            if line.startswith("Cpus_allowed_list:"):
                cpus[int(tid)] = line.split(":",1)[1].strip()
    return cpus
def sample():
    while not stop:
        seen.append(tuple(sorted(set(allowed().values()))))
        time.sleep(0.00005)
def call():
    rc = lib.seams_cutoff_csr(xyz.ctypes.data_as(dp), n, box.ctypes.data_as(dp), 3.5,
        off.ctypes.data_as(ip), cols.ctypes.data_as(ip), len(cols), ctypes.byref(count))
    if rc != 0:
        raise SystemExit(f"rc {rc}")
gate = os.environ.get("SEAMS_WAIT_DIR")
if gate:
    os.makedirs(gate, exist_ok=True)
    open(os.path.join(gate, str(os.getpid())), "w").close()
    need = int(os.environ.get("SEAMS_WAIT_N", "1"))
    deadline = time.time() + 30
    while time.time() < deadline and len(os.listdir(gate)) < need:
        time.sleep(0.01)
sampler = threading.Thread(target=sample, daemon=True)
sampler.start()
time.sleep(0.02)
seen.clear()
end = time.time() + float(os.environ.get("SEAMS_RUN_S", "0.3"))
while time.time() < end:
    call()
# The search for nearest neighbours runs on the pool of linkcell, whose workers
# stay afterwards. Each of them may run on every cpu of the places, where a thread
# of OpenMP has one place of one cpu.
if os.environ.get("SEAMS_TEST_POOL"):
    lib.seams_chill_plus_graph.argtypes = [
        dp, ctypes.c_int, dp, ctypes.c_double, ctypes.c_char_p, ip]
    labels = np.empty(n, np.int32)
    rc = lib.seams_chill_plus_graph(xyz.ctypes.data_as(dp), n, box.ctypes.data_as(dp), 3.5,
        b"mutual", labels.ctypes.data_as(ip))
    if rc != 0:
        raise SystemExit(f"rc {rc}")
    workers = [cpus for tid, cpus in allowed().items()
               if tid not in (os.getpid(), sampler.native_id) and ("," in cpus or "-" in cpus)]
    if len(workers) < 2:
        raise SystemExit(f"the pool of linkcell did not start: {allowed()}")
stop = True
time.sleep(0.02)
after = set(allowed().values())
"""

_WORKER_TAIL = r"""
mask_n = len(os.sched_getaffinity(0))
nwait = int(os.environ.get("SEAMS_WAIT_N", "1"))
need = pin_need(mask_n, nwait)
singles, team, every = pin_from_samples(seen, need)
def join_nums(nums):
    return ",".join(str(c) for c in sorted(nums))
print("PIN pid=%d singles=%s team=%d cpus=%s after=%s" % (
    os.getpid(), join_nums(singles), team, join_nums(every), ";".join(sorted(after))), flush=True)
"""

WORKER = (
    _WORKER_HEAD
    + inspect.getsource(pin_need)
    + "\n"
    + inspect.getsource(pin_from_samples)
    + "\n"
    + _WORKER_TAIL
)


def parse_pin(line: str) -> tuple[set[int], set[str], int, set[int]]:
    singles: set[int] = set()
    after: set[str] = set()
    cpus: set[int] = set()
    team = 0
    for part in line.split():
        if part.startswith("singles="):
            body = part.split("=", 1)[1]
            if body:
                singles = {int(x) for x in body.split(",") if x}
        elif part.startswith("team="):
            team = int(part.split("=", 1)[1])
        elif part.startswith("cpus="):
            body = part.split("=", 1)[1]
            if body:
                cpus = {int(x) for x in body.split(",") if x}
        elif part.startswith("after="):
            body = part.split("=", 1)[1]
            if body:
                after = set(body.split(";"))
    return singles, after, team, cpus


_SPINNER_RUN = r"""
import os, subprocess, sys, time
worker_spec = os.environ.pop("SEAMS_TEST_WORKER_CPUS")
spinner_cpus = [c for c in os.environ.pop("SEAMS_TEST_SPINNER_CPUS").split(",") if c]
retries = int(os.environ.pop("SEAMS_TEST_RETRIES", "1"))
worker_code = sys.stdin.read()
busy = []
try:
    for cpu in spinner_cpus:
        proc = subprocess.Popen(
            ["taskset", "-c", cpu, sys.executable, "-c", "while True:\n    pass"],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        busy.append((proc, cpu))
    deadline = time.time() + 2.0
    while time.time() < deadline:
        ready = 0
        for proc, cpu in busy:
            try:
                with open(f"/proc/{proc.pid}/stat", encoding="utf-8") as handle:
                    stat = handle.read()
                pos = stat.rfind(")")
                if pos != -1:
                    fields = stat[pos + 2:].split()
                    if len(fields) > 36 and fields[0] == "R" and fields[36] == cpu:
                        ready += 1
            except OSError:
                pass
        if ready == len(busy):
            break
        time.sleep(0.01)
    time.sleep(0.05)
    last_line = ""
    for _ in range(retries):
        done = subprocess.run(
            ["taskset", "-c", worker_spec, sys.executable, "-c", worker_code],
            env=os.environ, capture_output=True, text=True, check=False)
        if done.returncode != 0:
            sys.stderr.write(done.stderr[-2000:] or done.stdout[-2000:])
            raise SystemExit(done.returncode)
        lines = [ln for ln in done.stdout.splitlines() if ln.startswith("PIN ")]
        if not lines:
            sys.stderr.write(f"no PIN line\n{done.stderr[-1000:]}")
            raise SystemExit(1)
        last_line = lines[-1]
        team = 0
        for part in last_line.split():
            if part.startswith("team="):
                team = int(part.split("=", 1)[1])
        if team >= 2 or retries <= 1:
            break
        time.sleep(0.5)
    print(last_line, flush=True)
finally:
    for proc, _cpu in busy:
        proc.kill()
    for proc, _cpu in busy:
        proc.wait()
"""


def one_with_spinners(
    env: dict[str, str],
    worker_cpus: list[int],
    spinner_cpus: list[int],
    retries: int = 1,
) -> tuple[set[int], set[str], int, set[int]]:
    """Run one worker beside busy processes in the same process list."""
    child = dict(env)
    child["SEAMS_ROOT"] = str(ROOT)
    child["SEAMS_TEST_WORKER_CPUS"] = cpu_spec(worker_cpus)
    child["SEAMS_TEST_SPINNER_CPUS"] = cpu_spec(spinner_cpus)
    child["SEAMS_TEST_RETRIES"] = str(retries)
    cmd = private_proc() + [sys.executable, "-c", _SPINNER_RUN]
    done = subprocess.run(
        cmd, input=WORKER, env=child, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise RuntimeError(done.stderr[-2000:] or done.stdout[-2000:])
    lines = [line for line in done.stdout.splitlines() if line.startswith("PIN ")]
    if not lines:
        raise RuntimeError(f"no PIN line\n{done.stderr[-1000:]}")
    return parse_pin(lines[-1])


def one(env: dict[str, str], prefix: list[str] | None = None) -> tuple[set[int], set[str], int, set[int]]:
    env = dict(env)
    env["SEAMS_ROOT"] = str(ROOT)
    return parse_pin(run_worker(WORKER, env, prefix))


def one_placed(env: dict[str, str], prefix: list[str] | None = None) -> tuple[set[int], set[str], int, set[int]]:
    # A lone process beside other runnable threads is left unplaced on
    # purpose. Look again before failing.
    singles: set[int] = set()
    after: set[str] = set()
    team = 0
    cpus: set[int] = set()
    for _ in range(8):
        singles, after, team, cpus = one(env, prefix)
        if team >= 2:
            break
        time.sleep(0.5)
    return singles, after, team, cpus


def concurrent(n: int, seconds: list[str] | None = None) -> list[set[int]]:
    env = child_env()
    env["SEAMS_ROOT"] = str(ROOT)
    env["SEAMS_WAIT_N"] = str(n)
    procs = []
    sets = []
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as gate:
        env["SEAMS_WAIT_DIR"] = gate
        for k in range(n):
            child = dict(env)
            if seconds is not None:
                child["SEAMS_RUN_S"] = seconds[k]
            procs.append(subprocess.Popen(
                [sys.executable, "-c", WORKER], env=child,
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True))
        for proc in procs:
            out, err = proc.communicate(timeout=120)
            if proc.returncode != 0:
                raise RuntimeError(err[-2000:] or out[-2000:])
            line = [ln for ln in out.splitlines() if ln.startswith("PIN ")][-1]
            singles, _after, _team, _cpus = parse_pin(line)
            sets.append(singles)
            print(line, flush=True)
    return sets


PART_TIME = r"""
import time
end = time.time() + 120
while time.time() < end:
    start = time.time()
    while time.time() - start < 0.004:
        pass
    time.sleep(0.004)
"""


def part_time_copy() -> int:
    """Start the interpreter outside this process's children, half busy.

    sh starts it in the background and exits, so its parent is not the
    test and the workers do not see it as a sibling.
    """
    done = subprocess.run(
        ["sh", "-c", '"$0" -c "$1" >/dev/null 2>&1 & echo $!', sys.executable, PART_TIME],
        capture_output=True, text=True, check=True)
    pid = int(done.stdout.strip())
    time.sleep(0.2)
    return pid


def stop_copy(pid: int) -> None:
    try:
        os.kill(pid, 15)
    except ProcessLookupError:
        pass


def assert_disjoint(sets: list[set[int]], label: str) -> None:
    if not sets or not any(sets):
        raise SystemExit(f"{label}: no pinning at all {sets}")
    for i in range(len(sets)):
        if not sets[i]:
            raise SystemExit(f"{label}: process {i} pinned no cpus {sets}")
        for j in range(i + 1, len(sets)):
            both = sets[i] & sets[j]
            if both:
                raise SystemExit(f"{label}: cpus {both} shared by {sets}")


def _must_fail(fn, needle: str) -> None:
    try:
        fn()
    except SystemExit as exc:
        if needle not in str(exc):
            raise SystemExit(f"self-test wanted {needle} in {exc}") from exc
        return
    raise SystemExit(f"self-test: {needle} did not fail")


def self_test() -> None:
    """The checker fails for an empty pin, an overlap, and no pinning."""
    host = mask_cpus()
    if len(host) < 2:
        raise SystemExit("self-test needs two cpus in the mask")
    if pin_need(4, 4) != 1 or pin_need(8, 4) != 2 or pin_need(2, 2) != 1:
        raise SystemExit(
            f"self-test: slice need is wrong {pin_need(4, 4)} {pin_need(8, 4)} {pin_need(2, 2)}")
    if pin_need(len(host), 1) < 2:
        raise SystemExit("self-test: a lone process must require a team")
    first, last = host[0], host[-1]
    wide = f"{first}-{last}"
    one_slice, one_team, _one_every = pin_from_samples([(str(first), wide)], pin_need(4, 4))
    if one_slice != {first} or one_team < 1:
        raise SystemExit(f"self-test: a one-cpu slice did not register {one_slice} {one_team}")
    split_cpus, split_team, _split_every = pin_from_samples(
        [(str(first), wide), (str(last), wide)], pin_need(len(host), 1))
    if split_cpus or split_team >= 2:
        raise SystemExit(f"self-test: split samples counted as a team {split_cpus} {split_team}")
    joined, joined_team, _joined_every = pin_from_samples(
        [(str(first), str(last), wide)], pin_need(len(host), 1))
    if joined_team < 2 or first not in joined or last not in joined:
        raise SystemExit(f"self-test: a real team was missed {joined} {joined_team}")
    unbound, unbound_team, unbound_every = pin_from_samples(
        [(wide, wide)], pin_need(len(host), 1))
    if unbound or unbound_team or unbound_every:
        raise SystemExit("self-test: an unbound sample registered cpus")
    _must_fail(lambda: assert_disjoint([{first}, set(), {last}], "gap"), "pinned no cpus")
    _must_fail(lambda: assert_disjoint([{first, last}, {last}], "over"), "shared")
    _must_fail(lambda: assert_disjoint([unbound, unbound], "none"), "no pinning")
    base = host[-1] + 1
    assert_disjoint([{base + i} for i in range(4)], "four slices")
    print("pin host self-test passed", flush=True)


def links_openmp() -> bool:
    """True when this build linked a runtime that can form a team."""
    done = subprocess.run(
        ["ldd", str(LIB)], capture_output=True, text=True, check=False)
    text = done.stdout + done.stderr
    return any(name in text for name in ("libgomp", "libomp", "libiomp5"))


def listed_cpus(lists: set[str]) -> set[int]:
    found: set[int] = set()
    for item in lists:
        for part in item.split(","):
            part = part.strip()
            if not part:
                continue
            if "-" in part:
                left, right = part.split("-", 1)
                found.update(range(int(left), int(right) + 1))
            else:
                found.add(int(part))
    return found


def serial_contract() -> int:
    """No OpenMP runtime: do not invent a team, and stay inside the caller mask."""
    _singles, after, team, seen = one(child_env())
    print(f"serial singles team={team} cpus={sorted(seen)} after={sorted(after)}", flush=True)
    if team >= 2:
        raise SystemExit(f"serial run invented a team: {seen}")
    mask = set(mask_cpus())
    if listed_cpus(after) - mask:
        raise SystemExit(f"serial run left the caller mask: {after}")

    env = child_env()
    env["SEAMS_ROOT"] = str(ROOT)
    env["SEAMS_WAIT_N"] = "2"
    procs = []
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as gate:
        env["SEAMS_WAIT_DIR"] = gate
        for _k in range(2):
            procs.append(subprocess.Popen(
                [sys.executable, "-c", WORKER], env=dict(env),
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True))
        for proc in procs:
            out, err = proc.communicate(timeout=120)
            if proc.returncode != 0:
                raise SystemExit(err[-2000:] or out[-2000:] or "concurrent serial worker failed")
            line = [ln for ln in out.splitlines() if ln.startswith("PIN ")][-1]
            _singles, _after, child_team, _cpus = parse_pin(line)
            print(line, flush=True)
            if child_team >= 2:
                raise SystemExit(f"concurrent serial run invented a team: {line}")

    narrow = narrow_cpus(mask_cpus())
    narrow_env = child_env()
    narrow_env["SEAMS_ROOT"] = str(ROOT)
    _singles, after, team, seen = one(
        narrow_env, ["taskset", "-c", cpu_spec(narrow)])
    print(f"serial taskset {cpu_spec(narrow)} cpus={sorted(seen)} team={team}", flush=True)
    if team >= 2 or not seen <= set(narrow) or not listed_cpus(after) <= set(narrow):
        raise SystemExit(f"serial run left the taskset mask: {seen} {after}")

    bound = child_env()
    bound["SEAMS_ROOT"] = str(ROOT)
    host_cpu = mask_cpus()[-1]
    code = "import os\nos.sched_setaffinity(0, {" + str(host_cpu) + "})\n" + WORKER
    _singles, after, _team, seen = parse_pin(run_worker(code, bound))
    print(f"serial prebound cpus={sorted(seen)} after={sorted(after)}", flush=True)
    if seen - {host_cpu} or listed_cpus(after) - {host_cpu}:
        raise SystemExit(f"serial run spread off the host cpu: {seen} {after}")
    print("pin host checks passed", flush=True)
    return 0


def main() -> int:
    self_test()
    if sys.argv[1:] == ["--self-test"]:
        return 0
    if not LIB.is_file():
        raise SystemExit(f"library missing: {LIB}")
    ncpu = len(mask_cpus())
    if not links_openmp():
        return serial_contract()
    base = child_env()
    # A mask that spans the machine counts load from other pid namespaces.
    # The solo check uses a quiet narrower mask, so that load stays out.
    solo = mask_cpus()
    solo_prefix = private_proc()
    solo_env = dict(base)
    online = os.cpu_count() or 0
    if len(solo) >= online and len(solo) > 2:
        solo = quiet_cpus(solo, len(narrow_cpus(solo)))
        solo_prefix = solo_prefix + ["taskset", "-c", cpu_spec(solo)]
        solo_env["SEAMS_PIN_COMM"] = "seams-pin-lone"
        solo_env["OMP_NUM_THREADS"] = str(len(solo))
    singles, after, team, _cpus = one_placed(solo_env, solo_prefix)
    print(f"solo singles={sorted(singles)} team={team} after={sorted(after)}", flush=True)
    if team < 2:
        raise SystemExit(f"solo run did not pin a team: {singles}")
    if not any("-" in item or "," in item for item in after):
        raise SystemExit(f"affinity was not restored: {after}")

    # The default mask spans the machine.
    # A lone team must fill it when nothing else runs.
    # Load that is there before or after the call may leave it unplaced.
    if len(mask_cpus()) >= online:
        others = other_runnable()
        singles, after, team, _cpus = (one if others else one_placed)(base, private_proc())
        others = max(others, other_runnable())
        print(
            f"solo on every cpu beside {others} other threads "
            f"singles={sorted(singles)} team={team} after={sorted(after)}",
            flush=True)
        if team < 2 and not others:
            raise SystemExit(f"solo run did not pin a team on every cpu: {singles}")
        if any(listed_cpus({item}) != set(mask_cpus()) for item in after):
            raise SystemExit(f"affinity was not restored: {sorted(after)}")

    # Busy processes outside this pid namespace.
    # A mask that spans the machine still counts them.
    online = os.cpu_count() or 0
    if private_proc() and len(mask_cpus()) >= online:
        hidden = []
        try:
            for cpu in mask_cpus()[: (len(mask_cpus()) + 1) // 2]:
                hidden.append(subprocess.Popen(
                    ["taskset", "-c", str(cpu), sys.executable, "-c",
                     "while True:\n    pass"],
                    stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL))
            time.sleep(0.2)
            singles, after, team, _cpus = one(base, private_proc())
            print(
                f"solo beside hidden load singles={sorted(singles)} "
                f"team={team} after={sorted(after)}",
                flush=True)
            if team >= 2:
                raise SystemExit(
                    f"pinned lone team beside hidden machine load: {singles}")
        finally:
            for proc in hidden:
                proc.kill()
            for proc in hidden:
                proc.wait()

    # Two threads on a mask of more cpus stay unpinned. On two cpus they fill the
    # mask, and a team that fills its mask is placed.
    # The command name seams-pin-lone keeps other python processes out. Foreign
    # load leaves a team unplaced too, so the private process list hides it from
    # this check and from the others that expect no placement.
    controlled = mask_cpus()[:8]
    spec = cpu_spec(controlled)
    lone = child_env(OMP_NUM_THREADS="2", SEAMS_PIN_COMM="seams-pin-lone")
    singles, after, team, _cpus = one(lone, private_proc() + ["taskset", "-c", spec])
    print(
        f"2 threads mask={spec} singles={sorted(singles)} team={team} "
        f"after={sorted(after)}",
        flush=True)
    if team >= 2 and len(controlled) > 2:
        raise SystemExit(f"pinned a team narrower than the mask: {singles}")
    want = set(controlled)
    if not after or any(listed_cpus({item}) != want for item in after):
        raise SystemExit(f"lone team kept a slice of the mask: {sorted(after)}")

    two = concurrent(2)
    assert_disjoint(two, "2 processes")
    # Four processes on four cpus take one cpu each. A smaller mask cannot give
    # four processes disjoint cpus, so the same check uses one process per cpu
    # there.
    group = min(4, ncpu)
    pinned = concurrent(group)
    print(f"{group} processes on {ncpu} cpus", flush=True)
    assert_disjoint(pinned, f"{group} processes")

    # The same group beside a copy of the interpreter that is not their sibling
    # and runs about half the time. Its comings and goings must not shift the
    # siblings' slices onto each other.
    flapper = part_time_copy()
    try:
        beside = concurrent(group)
    finally:
        stop_copy(flapper)
    print(f"{group} processes beside a part-time copy", flush=True)
    assert_disjoint(beside, f"{group} processes beside a part-time copy")

    # One process of the group finishes first while the others still run. The
    # others keep the slices they were given; a finished sibling's cpu is not
    # handed to one of them while another still uses its own.
    staggered = concurrent(group, ["0.1"] + ["0.6"] * (group - 1))
    print(f"{group} processes, one finishing first", flush=True)
    assert_disjoint(staggered, f"{group} processes, one finishing first")

    # Narrower process mask. The requested threads must stay inside it.
    # The same private command name keeps other python processes out.
    host = mask_cpus()
    narrow = quiet_cpus(host, len(narrow_cpus(host)))
    narrow_env = child_env(SEAMS_PIN_COMM="seams-pin-lone")
    narrow_env["SEAMS_ROOT"] = str(ROOT)
    _singles, after, team, seen = one_placed(
        narrow_env, private_proc() + ["taskset", "-c", cpu_spec(narrow)])
    print(f"taskset {cpu_spec(narrow)} cpus={sorted(seen)} team={team} after={sorted(after)}", flush=True)
    if team < 2 or not seen or not seen <= set(narrow):
        raise SystemExit(f"left the taskset mask: {seen}")

    # A private process list hides the busy processes beside the check. A mask
    # that spans the machine counts them all the same, so on a machine of two
    # cpus none are started. Without a private list the library counts those that
    # run on the cpus of the mask, so each of them needs a cpu beside the mask.
    load = 3 if private_proc() else min(3, len(host) - len(narrow))
    busy = []
    try:
        for _k in range(load if len(narrow) < online else 0):
            busy.append(subprocess.Popen(
                [sys.executable, "-c", "while True:\n    pass"],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL))
        time.sleep(0.2)
        # The mask chosen before this load can now hold those processes.
        # Choose the quietest cpus again after the load starts.
        narrow = quiet_cpus(host, len(narrow))
        _singles, after, team, seen = one_placed(
            narrow_env, private_proc() + ["taskset", "-c", cpu_spec(narrow)])
        for _k in range(7):
            if team >= 2 and seen and seen <= set(narrow):
                break
            time.sleep(0.5)
            narrow = quiet_cpus(host, len(narrow))
            _singles, after, team, seen = one(
                narrow_env, private_proc() + ["taskset", "-c", cpu_spec(narrow)])
        print(
            f"taskset beside load {cpu_spec(narrow)} cpus={sorted(seen)} "
            f"team={team} after={sorted(after)}",
            flush=True)
        if team < 2 or not seen or not seen <= set(narrow):
            raise SystemExit(f"left the taskset mask beside load: {seen}")
    finally:
        for proc in busy:
            proc.kill()
        for proc in busy:
            proc.wait()

    # Load off a mask of at most four cpus leaves the team placed.
    probe_width = min(len(narrow), 4)
    probe_narrow = quiet_cpus(host, probe_width)
    other_half = [cpu for cpu in host if cpu not in probe_narrow]
    if other_half and probe_width >= 2:
        _singles, after, team, seen = one_with_spinners(
            narrow_env, probe_narrow, other_half[:3], retries=8)
        print(
            f"taskset beside off-mask load {cpu_spec(probe_narrow)} "
            f"cpus={sorted(seen)} team={team} after={sorted(after)}",
            flush=True)
        if team < 2 or not seen or not seen <= set(probe_narrow):
            raise SystemExit(f"off-mask load unplaced the taskset team: {seen}")

        # When half of the allowed cpus are busy, the lone team stays unpinned.
        half_load = (len(probe_narrow) + 1) // 2
        _singles, after, team, seen = one_with_spinners(
            narrow_env, probe_narrow, probe_narrow[:half_load], retries=1)
        print(
            f"taskset beside half-mask load {cpu_spec(probe_narrow)} "
            f"cpus={sorted(seen)} team={team} after={sorted(after)}",
            flush=True)
        if team >= 2:
            raise SystemExit(f"pinned lone team beside half-mask load: {seen}")
        if not after or any(listed_cpus({item}) != set(probe_narrow) for item in after):
            raise SystemExit(f"half-mask load left wrong affinity: {sorted(after)}")

        # A child pid namespace that keeps its parent /proc sees a /proc/self
        # pid that differs from getpid.
        # The lone team must not count itself as a second copy.
        priv = private_proc()
        unshare = shutil.which("unshare")
        if priv and unshare:
            nested = priv + [unshare, "--pid", "--fork", "--",
                             "taskset", "-c", cpu_spec(probe_narrow)]
            _singles, after, team, seen = one_placed(narrow_env, nested)
            print(
                f"taskset nested pidns {cpu_spec(probe_narrow)} "
                f"cpus={sorted(seen)} team={team} after={sorted(after)}",
                flush=True)
            if team < 2 or seen != set(probe_narrow):
                raise SystemExit(
                    f"nested pidns sliced lone team: team={team} seen={sorted(seen)}")
            if not after or any(listed_cpus({item}) != set(probe_narrow) for item in after):
                raise SystemExit(f"nested pidns left wrong affinity: {sorted(after)}")

    # Host already bound the caller to one cpu. Do not spread.
    bound = child_env()
    bound["SEAMS_ROOT"] = str(ROOT)
    host_cpu = mask_cpus()[-1]
    code = "import os\nos.sched_setaffinity(0, {" + str(host_cpu) + "})\n" + WORKER
    _singles, _after, _team, seen = parse_pin(run_worker(code, bound))
    print(f"prebound cpus={sorted(seen)}", flush=True)
    if seen - {host_cpu}:
        raise SystemExit(f"spread off the host cpu: {seen}")

    # Runtime placement is the host's.
    # libomp binds its workers when KMP_AFFINITY=scatter.
    # libgomp leaves those masks wide.
    # SEAMS_PIN=0 records the placement of that runtime alone.
    runtime = child_env(KMP_AFFINITY="scatter", SEAMS_PIN="0")
    runtime["SEAMS_ROOT"] = str(ROOT)
    runtime_singles, runtime_after, runtime_team, _runtime_cpus = one(runtime, private_proc())
    print(
        f"KMP_AFFINITY runtime team={runtime_team} after={sorted(runtime_after)}",
        flush=True)
    kmp = child_env(KMP_AFFINITY="scatter")
    kmp["SEAMS_ROOT"] = str(ROOT)
    _singles, after, team, _cpus = one(kmp, private_proc())
    print(f"KMP_AFFINITY team={team} after={sorted(after)}", flush=True)
    if team > runtime_team or after != runtime_after:
        raise SystemExit(
            f"pinned despite KMP_AFFINITY: {_singles} runtime={runtime_singles}")

    # The runtime has started before the first sample, so a single-cpu mask in
    # any sample is where that thread was put. All of them stay in the places,
    # and so do the workers of linkcell's pool. Beside foreign load a search runs on
    # fewer threads, down to the calling one; SEAMS_FAIR_WIDTH=0 keeps the pool.
    pool = {"SEAMS_TEST_POOL": "1", "SEAMS_FAIR_WIDTH": "0"}
    pair = place_pair(mask_cpus(), False)
    places = child_env(OMP_PROC_BIND="close", OMP_PLACES=cpu_spec(pair), **pool)
    places["SEAMS_ROOT"] = str(ROOT)
    _singles, after, _team, seen = one(places)
    print(
        f"OMP_PLACES {cpu_spec(pair)} cpus={sorted(seen)} "
        f"after={sorted(after)}",
        flush=True)
    if seen - set(pair) or any(listed_cpus({item}) - set(pair) for item in after):
        raise SystemExit(
            f"left OMP_PLACES: cpus={sorted(seen)} after={sorted(after)}")

    odd = place_pair(mask_cpus(), True)
    gomp = child_env(GOMP_CPU_AFFINITY=cpu_spec(odd), **pool)
    gomp["SEAMS_ROOT"] = str(ROOT)
    _singles, after, _team, seen = one(gomp)
    print(
        f"GOMP_CPU_AFFINITY {cpu_spec(odd)} cpus={sorted(seen)} "
        f"after={sorted(after)}",
        flush=True)
    if seen - set(odd) or any(listed_cpus({item}) - set(odd) for item in after):
        raise SystemExit(
            f"left GOMP_CPU_AFFINITY: cpus={sorted(seen)} after={sorted(after)}")

    off = child_env(SEAMS_PIN="0")
    off["SEAMS_ROOT"] = str(ROOT)
    _singles, after, team, _cpus = one(off, private_proc())
    print(f"SEAMS_PIN=0 team={team} after={sorted(after)}", flush=True)
    if team >= 2:
        raise SystemExit(f"SEAMS_PIN=0 still pinned: {_singles}")

    if shutil.which("mpicc") and shutil.which("mpirun"):
        mpi_check()
    else:
        print("mpi skipped", flush=True)
    print("pin host checks passed", flush=True)
    return 0


def mpi_check() -> None:
    src = textwrap.dedent(r"""
        #define _GNU_SOURCE
        #include <mpi.h>
        #include <sched.h>
        #include <stdio.h>
        #include <stdlib.h>
        #include <dlfcn.h>
        typedef int (*csr_fn)(const double *, int, const double *, double,
                              int *, int *, int, int *);
        int main(int argc, char **argv) {
          MPI_Init(&argc, &argv);
          int rank = 0;
          MPI_Comm_rank(MPI_COMM_WORLD, &rank);
          void *lib = dlopen(argv[1], RTLD_NOW);
          if (!lib) { fprintf(stderr, "%s\n", dlerror()); return 1; }
          csr_fn fn = (csr_fn)dlsym(lib, "seams_cutoff_csr");
          if (!fn) { fprintf(stderr, "no seams_cutoff_csr\n"); return 1; }
          const int n = 24;
          double xyz[72];
          for (int i = 0; i < n; ++i) {
            xyz[3*i] = (i % 4) * 1.1;
            xyz[3*i+1] = ((i / 4) % 3) * 1.1;
            xyz[3*i+2] = (i / 12) * 1.1;
          }
          double box[9] = {0,0,0, 8,8,8, 0,0,0};
          int off[25], cols[256], count = 0;
          cpu_set_t start;
          CPU_ZERO(&start);
          sched_getaffinity(0, sizeof(start), &start);
          for (int k = 0; k < 4; ++k) fn(xyz, n, box, 3.5, off, cols, 256, &count);
          cpu_set_t set;
          CPU_ZERO(&set);
          sched_getaffinity(0, sizeof(set), &set);
          printf("MPI rank=%d start=%d restored=%d same=%d\n", rank, CPU_COUNT(&start),
                 CPU_COUNT(&set), CPU_EQUAL(&start, &set) ? 1 : 0);
          fflush(stdout);
          MPI_Finalize();
          return 0;
        }
    """)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path / "pin_mpi.c").write_text(src)
        exe = path / "pin_mpi"
        # mpicc calls gcc by its real path, so a cc wrapper on PATH never
        # sees it. mpirun and mpicc stay unmapped. The helper itself is not
        # linked with the sanitizer; its runtime is exported to the ranks
        # alone.
        compile_env = os.environ.copy()
        compile_env.pop("LD_PRELOAD", None)
        cmd = ["mpicc", "-O2", str(path / "pin_mpi.c"), "-o", str(exe), "-ldl"]
        build = subprocess.run(
            cmd, env=compile_env, capture_output=True, text=True, check=False)
        if build.returncode != 0:
            print(build.stderr[-1500:])
            raise SystemExit("mpicc failed")
        env = child_env()
        env.pop("LD_PRELOAD", None)
        env["SEAMS_ROOT"] = str(ROOT)
        # Both ranks run on this host. Inside a Slurm job mpirun counts one slot
        # for each task of the job and refuses two ranks in a job of one task.
        for key in [key for key in env if key.startswith("SLURM_")]:
            del env[key]
        forward: list[str] = []
        preload = os.environ.get("ASAN_TEST_PRELOAD", "")
        if preload:
            # In the sanitizer's runtime mmap, munmap and mprotect are jumps
            # of five bytes that stand side by side. The memory hooks of Open
            # MPI and of libfabric write thirteen bytes over the start of
            # mmap. That destroys the two after it, and the next mprotect of
            # the rank is an illegal instruction. Whether libfabric sets its
            # hooks depends on the network adapter of the host, so the ranks
            # would end on some hosts and run on others. Both ranks are on
            # this host and shared memory is all they need, so no network
            # library starts.
            env["OMPI_MCA_memory"] = "^patcher"
            env["OMPI_MCA_pml"] = "ob1"
            env["OMPI_MCA_btl"] = "self,sm"
            # Leak checks stay off for these two ranks: Open MPI and PMIx hold
            # allocations until the process exits, and those frames are not
            # added to the suite suppression list. Every other test still
            # runs LeakSanitizer.
            forward = [
                "-x", "LD_PRELOAD=" + preload,
                "-x", "LSAN_OPTIONS=detect_leaks=0",
            ]
        def ranks(bind: str) -> list[tuple[int, int, bool]]:
            done = subprocess.run(
                ["mpirun", *forward, "--bind-to", bind, "-n", "2", str(exe), str(LIB)],
                env=env, capture_output=True, text=True, check=False)
            print(bind, done.stdout, flush=True)
            if done.returncode != 0:
                raise SystemExit(done.stderr[-1500:] or f"mpirun {bind} failed")
            rows = [line for line in done.stdout.splitlines() if line.startswith("MPI ")]
            if len(rows) != 2:
                raise SystemExit(f"expected 2 ranks, got {rows}")
            fields = [dict(p.split("=", 1) for p in line.split()[1:]) for line in rows]
            return [(int(f["start"]), int(f["restored"]), f["same"] == "1") for f in fields]
        wide = ranks("none")
        if any(restored < 2 or not same for _start, restored, same in wide):
            raise SystemExit(f"bind-to none did not restore a wide mask: {wide}")
        # mpirun --bind-to core gives a rank one core. On an SMT host that
        # core is more than one cpu, so the check compares the mask the
        # rank started with, not a fixed cpu count.
        tight = ranks("core")
        if any(not same for _start, _restored, same in tight):
            raise SystemExit(f"bind-to core changed the mask the rank started with: {tight}")


if __name__ == "__main__":
    sys.exit(main())
