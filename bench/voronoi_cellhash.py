#!/usr/bin/env python3
"""Time seams_voronoi_find and hash the cells it returns.

The timer covers only that call.
Loading a frame stays outside it.
One untimed call warms the path.
Every later round is kept.
The median and the interquartile range use Hyndman-Fan type 7.

The volume hash mixes each site volume as little-endian bits.
The cell hash sorts each site's faces by neighbour and lattice shift.
It then mixes those faces and their outward vertices.
The column hash mixes the arrays in the order the view stores them.
The volume sum adds the site volumes in that same order.
A round whose volume hash differs from the first round is a failure.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import sys
import time


FNV_OFFSET = 1469598103934665603
FNV_PRIME = 0x100000001B3
U64_MASK = (1 << 64) - 1


class View(ctypes.Structure):
    _fields_ = [
        ("n_sites", ctypes.c_size_t),
        ("n_faces", ctypes.c_size_t),
        ("n_vertices", ctypes.c_size_t),
        ("volumes", ctypes.POINTER(ctypes.c_double)),
        ("surface_areas", ctypes.POINTER(ctypes.c_double)),
        ("site_offsets", ctypes.POINTER(ctypes.c_size_t)),
        ("face_areas", ctypes.POINTER(ctypes.c_double)),
        ("neighbours", ctypes.POINTER(ctypes.c_int)),
        ("shifts", ctypes.POINTER(ctypes.c_int)),
        ("face_offsets", ctypes.POINTER(ctypes.c_size_t)),
        ("vertex_offsets", ctypes.POINTER(ctypes.c_double)),
    ]


def fnv_update(state: int, blob: bytes) -> int:
    """Mix blob into a 64-bit Fowler-Noll-Vo hash, one byte at a time."""
    prime = FNV_PRIME
    mask = U64_MASK
    for byte in blob:
        state = ((state ^ byte) * prime) & mask
    return state


def fnv_bytes(blob: bytes) -> int:
    return fnv_update(FNV_OFFSET, blob)


def raw(pointer, count, ctype) -> bytes:
    if count == 0:
        return b""
    return ctypes.string_at(pointer, count * ctypes.sizeof(ctype))


def quantile7(samples: list[float], probability: float) -> float:
    """Hyndman-Fan type 7 quantile. One sample returns that sample."""
    ordered = sorted(samples)
    count = len(ordered)
    if count == 1:
        return ordered[0]
    position = 1.0 + (count - 1) * probability
    low = int(math.floor(position))
    high = int(math.ceil(position))
    weight = position - low
    return ordered[low - 1] * (1.0 - weight) + ordered[high - 1] * weight


def load(libdir: str):
    ctypes.CDLL(os.path.join(libdir, "libyodaLib.so"), mode=ctypes.RTLD_GLOBAL)
    lib = ctypes.CDLL(os.path.join(libdir, "libseams.so"))
    lib.seams_system_create.restype = ctypes.c_void_p
    lib.seams_system_read.argtypes = [
        ctypes.c_void_p,
        ctypes.c_char_p,
        ctypes.c_int,
        ctypes.c_int,
    ]
    lib.seams_voronoi_find.argtypes = [
        ctypes.c_void_p,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_void_p),
    ]
    lib.seams_voronoi_find.restype = ctypes.c_int
    lib.seams_voronoi_get_view.argtypes = [ctypes.c_void_p, ctypes.POINTER(View)]
    lib.seams_voronoi_destroy.argtypes = [ctypes.c_void_p]
    lib.seams_system_destroy.argtypes = [ctypes.c_void_p]
    lib.seams_last_error.restype = ctypes.c_char_p
    return lib


def fail(lib, what: str) -> None:
    err = lib.seams_last_error()
    text = err.decode() if err else what
    raise SystemExit(text)


def digest(view: View) -> dict:
    sites = view.n_sites
    faces = view.n_faces
    vertices = view.n_vertices
    volumes = raw(view.volumes, sites, ctypes.c_double)
    columns = fnv_bytes(volumes)
    for blob in (
        raw(view.surface_areas, sites, ctypes.c_double),
        raw(view.site_offsets, sites + 1, ctypes.c_size_t),
        raw(view.face_areas, faces, ctypes.c_double),
        raw(view.neighbours, faces, ctypes.c_int),
        raw(view.shifts, 3 * faces, ctypes.c_int),
        raw(view.face_offsets, faces + 1, ctypes.c_size_t),
        raw(view.vertex_offsets, 3 * vertices, ctypes.c_double),
    ):
        columns = fnv_update(columns, blob)
    cell = FNV_OFFSET
    volume_sum = 0.0
    vert_bytes = raw(view.vertex_offsets, 3 * vertices, ctypes.c_double)
    for site in range(sites):
        volume_sum += view.volumes[site]
        row = []
        begin = view.site_offsets[site]
        end = view.site_offsets[site + 1]
        for face in range(begin, end):
            key = (
                view.neighbours[face],
                view.shifts[3 * face],
                view.shifts[3 * face + 1],
                view.shifts[3 * face + 2],
            )
            v0 = view.face_offsets[face]
            v1 = view.face_offsets[face + 1]
            row.append((key, vert_bytes[24 * v0 : 24 * v1]))
        row.sort(key=lambda item: item[0])
        cell = fnv_update(cell, len(row).to_bytes(8, "little"))
        for key, ring in row:
            cell = fnv_update(cell, len(ring).to_bytes(8, "little"))
            packed = b"".join(
                int(part).to_bytes(4, "little", signed=True) for part in key
            )
            cell = fnv_update(cell, packed)
            cell = fnv_update(cell, ring)
    return {
        "sites": sites,
        "faces": faces,
        "vertices": vertices,
        "volume": f"{fnv_bytes(volumes):016x}",
        "cell": f"{cell:016x}",
        "columns": f"{columns:016x}",
        "volume_sum": repr(volume_sum),
    }


def measure(lib, system, rounds: int) -> dict:
    warm = ctypes.c_void_p()
    if lib.seams_voronoi_find(system, 0.0, ctypes.byref(warm)) != 0:
        fail(lib, "warm")
    lib.seams_voronoi_destroy(warm)
    times = []
    first = None
    last = None
    for index in range(rounds):
        cells = ctypes.c_void_p()
        started = time.perf_counter_ns()
        rc = lib.seams_voronoi_find(system, 0.0, ctypes.byref(cells))
        elapsed = (time.perf_counter_ns() - started) / 1e9
        if rc != 0:
            fail(lib, "find")
        times.append(elapsed)
        view = View()
        if lib.seams_voronoi_get_view(cells, ctypes.byref(view)) != 0:
            fail(lib, "view")
        # The volume mix is cheap. The full cell mix is the first and last round.
        if index == 0 or index == rounds - 1:
            got = digest(view)
            if first is None:
                first = got
            last = got
        else:
            volumes = raw(view.volumes, view.n_sites, ctypes.c_double)
            volume = f"{fnv_bytes(volumes):016x}"
            if volume != first["volume"]:
                raise SystemExit("a later round changed the volume hash")
        lib.seams_voronoi_destroy(cells)
    if last["volume"] != first["volume"] or last["cell"] != first["cell"]:
        raise SystemExit("the last round does not repeat the first cell hash")
    if last["columns"] != first["columns"] or last["volume_sum"] != first["volume_sum"]:
        raise SystemExit("the last round does not repeat the first columns")
    last["rounds"] = rounds
    last["seconds"] = times
    last["median_s"] = quantile7(times, 0.5)
    last["q25_s"] = quantile7(times, 0.25)
    last["q75_s"] = quantile7(times, 0.75)
    last["iqr_s"] = last["q75_s"] - last["q25_s"]
    return last


def main() -> None:
    if len(sys.argv) < 4:
        raise SystemExit("usage: voronoi_cellhash.py LIBDIR ROUNDS FRAME [FRAME ...]")
    libdir = sys.argv[1]
    rounds = int(sys.argv[2])
    if rounds < 1:
        raise SystemExit("rounds must be positive")
    frames = sys.argv[3:]
    lib = load(libdir)
    for frame in frames:
        system = lib.seams_system_create()
        if lib.seams_system_read(system, frame.encode(), 1, -1) != 0:
            fail(lib, "read")
        result = measure(lib, system, rounds)
        result["frame"] = frame
        result["threads"] = os.environ.get("OMP_NUM_THREADS", "")
        print(json.dumps(result), flush=True)
        lib.seams_system_destroy(system)


if __name__ == "__main__":
    main()
