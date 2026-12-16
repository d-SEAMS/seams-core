#!/usr/bin/env python3
"""Compare d-SEAMS facet weights with freud 3.6.1 under freud's own rules.

d-SEAMS builds the periodic Voronoi diagram in double precision and
normalizes each face area by the cell surface. freud 3.6.1 casts the
coordinates and the box to float32 before the diagram, stores face areas
as float32, and omits a face from a cell's neighbour list when voro++
returns a zero normal for that face. The face still belongs to the cell
volume, and the opposite cell may still list it.

The matched comparison rounds both inputs to float32, drops every
directed neighbour that freud records in only one direction, renormalizes
the affected cells, and applies the original tolerances. A missing
neighbour counts as weight 0. Relative error ignores a weight at or below
1e-6. An unmatched weight must be at most 1e-4. Absolute and relative
errors must be at most 1e-4. Those bounds are the benchmark bounds.
"""

import argparse
import ctypes
import sys
from ctypes import (
    POINTER,
    Structure,
    c_double,
    c_int,
    c_size_t,
    c_void_p,
)
from pathlib import Path

import numpy as np

ABS_TOL = 1e-4
REL_TOL = 1e-4
REL_FLOOR = 1e-6
UNMATCHED_TOL = 1e-4

SYSTEMS = (
    ("ice1h", ("ice1h.lammpstrj",)),
    ("confined_water_40", ("confined_water_40.xtc",)),
    ("nanotube", ("dump-240-square.lammpstrj", "nanotube.lammpstrj")),
    ("mW_cubic", ("mW_cubic.lammpstrj",)),
    ("dump_l", ("dump-l.lammpstrj",)),
    ("dump_bcc", ("dump-bcc.lammpstrj",)),
    ("nucleation", ("nucleation.lammpstrj",)),
    ("water_320", ("dump-320.lammpstrj", "water_320.lammpstrj")),
    ("monolayer", ("dump-6-320-310.lammpstrj", "monolayer.lammpstrj")),
)


class View(Structure):
    _fields_ = [
        ("n_sites", c_size_t),
        ("n_faces", c_size_t),
        ("n_vertices", c_size_t),
        ("volumes", POINTER(c_double)),
        ("surface_areas", POINTER(c_double)),
        ("site_offsets", POINTER(c_size_t)),
        ("face_areas", POINTER(c_double)),
        ("neighbours", POINTER(c_int)),
        ("shifts", POINTER(c_int)),
        ("face_offsets", POINTER(c_size_t)),
        ("vertex_offsets", POINTER(c_double)),
    ]


def load_library(path):
    lib = ctypes.CDLL(str(path))
    lib.seams_system_create.restype = c_void_p
    lib.seams_system_destroy.argtypes = [c_void_p]
    lib.seams_system_read.argtypes = [c_void_p, ctypes.c_char_p, c_int, c_int]
    lib.seams_system_read.restype = c_int
    lib.seams_system_natoms.argtypes = [c_void_p, POINTER(c_size_t)]
    lib.seams_system_natoms.restype = c_int
    lib.seams_system_positions.argtypes = [c_void_p, POINTER(c_double), c_size_t]
    lib.seams_system_positions.restype = c_int
    lib.seams_system_box.argtypes = [c_void_p, POINTER(c_double), c_size_t]
    lib.seams_system_box.restype = c_int
    lib.seams_system_set_atoms.argtypes = [
        c_void_p,
        POINTER(c_double),
        c_size_t,
        POINTER(c_double),
        c_size_t,
        c_void_p,
        c_void_p,
    ]
    lib.seams_system_set_atoms.restype = c_int
    lib.seams_voronoi_find.argtypes = [c_void_p, c_double, POINTER(c_void_p)]
    lib.seams_voronoi_find.restype = c_int
    lib.seams_voronoi_get_view.argtypes = [c_void_p, POINTER(View)]
    lib.seams_voronoi_get_view.restype = c_int
    lib.seams_voronoi_destroy.argtypes = [c_void_p]
    lib.seams_last_error.restype = ctypes.c_char_p
    return lib


def check(lib, status, what):
    if status == 0:
        return
    err = lib.seams_last_error()
    detail = err.decode() if err else ""
    raise RuntimeError(f"{what} failed with status {status}: {detail}")


def locate(traj_dir, names):
    for name in names:
        path = traj_dir / name
        if path.is_file():
            return path
    raise FileNotFoundError(
        f"none of {', '.join(names)} is in {traj_dir}"
    )


def read_frame(lib, sys, path):
    check(lib, lib.seams_system_read(sys, str(path).encode(), 1, -1), f"read {path}")
    n = c_size_t()
    check(lib, lib.seams_system_natoms(sys, ctypes.byref(n)), "natoms")
    xyz = np.empty(int(n.value) * 3, dtype=np.float64)
    box = np.empty(9, dtype=np.float64)
    check(
        lib,
        lib.seams_system_positions(sys, xyz.ctypes.data_as(POINTER(c_double)), xyz.size),
        "positions",
    )
    check(lib, lib.seams_system_box(sys, box.ctypes.data_as(POINTER(c_double)), 9), "box")
    return xyz.reshape(-1, 3), box


def box_matrix(box):
    lx, ly, lz, xy, xz, yz = (float(v) for v in box[3:9])
    return np.array([[lx, xy, xz], [0.0, ly, yz], [0.0, 0.0, lz]], dtype=np.float64)


def float32_inputs(xyz, box):
    shifted = np.ascontiguousarray((xyz - box[:3]).astype(np.float32).astype(np.float64))
    rounded = np.zeros(9, dtype=np.float64)
    rounded[3:] = np.asarray(box[3:], dtype=np.float64).astype(np.float32).astype(np.float64)
    return shifted, np.ascontiguousarray(rounded)


def tessellate(lib, sys, xyz, box):
    pts = np.ascontiguousarray(xyz.reshape(-1), dtype=np.float64)
    cell = np.ascontiguousarray(box, dtype=np.float64)
    check(
        lib,
        lib.seams_system_set_atoms(
            sys,
            pts.ctypes.data_as(POINTER(c_double)),
            xyz.shape[0],
            cell.ctypes.data_as(POINTER(c_double)),
            9,
            None,
            None,
        ),
        "set_atoms",
    )
    return voronoi(lib, sys)


def voronoi(lib, sys):
    out = c_void_p()
    check(lib, lib.seams_voronoi_find(sys, 0.0, ctypes.byref(out)), "voronoi")
    view = View()
    check(lib, lib.seams_voronoi_get_view(out, ctypes.byref(view)), "voronoi view")
    if view.n_sites == 0:
        lib.seams_voronoi_destroy(out)
        raise RuntimeError("tessellation has no sites")
    volumes = np.empty(view.n_sites, dtype=np.float64)
    maps = []
    for site in range(view.n_sites):
        volumes[site] = view.volumes[site]
        begin = view.site_offsets[site]
        end = view.site_offsets[site + 1]
        weights = {}
        for face in range(begin, end):
            neighbour = int(view.neighbours[face])
            weights[neighbour] = weights.get(neighbour, 0.0) + float(view.face_areas[face])
        total = sum(weights.values())
        if total > 0.0:
            weights = {neighbour: area / total for neighbour, area in weights.items()}
        maps.append(weights)
    lib.seams_voronoi_destroy(out)
    return volumes, maps


def freud_weights(xyz, box):
    import freud

    diagram = freud.locality.Voronoi()
    diagram.compute((freud.box.Box.from_matrix(box_matrix(box)), xyz - box[:3]))
    neighbours = diagram.nlist
    segments = np.asarray(neighbours.segments)
    ends = np.append(segments[1:], len(neighbours))
    areas = np.asarray(neighbours.weights, dtype=np.float64)
    points = np.asarray(neighbours.point_indices)
    maps = []
    for site in range(xyz.shape[0]):
        weights = {}
        block = areas[segments[site] : ends[site]]
        ids = points[segments[site] : ends[site]]
        total = float(np.sum(block))
        if total > 0.0:
            for neighbour, area in zip(ids, block):
                key = int(neighbour)
                weights[key] = weights.get(key, 0.0) + float(area) / total
        maps.append(weights)
    return np.asarray(diagram.volumes, dtype=np.float64), maps


def one_sided(maps):
    """Directions freud does not list, whose opposite direction it does list."""
    present = {(site, neighbour) for site, weights in enumerate(maps) for neighbour in weights}
    return {(neighbour, site) for site, neighbour in present if (neighbour, site) not in present}


def drop_directions(maps, omitted):
    adjusted = []
    for site, weights in enumerate(maps):
        kept = {neighbour: weight for neighbour, weight in weights.items() if (site, neighbour) not in omitted}
        total = sum(kept.values())
        if total > 0.0:
            kept = {neighbour: weight / total for neighbour, weight in kept.items()}
        adjusted.append(kept)
    return adjusted


def facet_errors(left, right):
    absolute = []
    relative = []
    mismatches = 0
    unmatched = 0.0
    for site, weights in enumerate(left):
        other = right[site]
        if set(weights) != set(other):
            mismatches += 1
        for neighbour in set(weights) | set(other):
            a = weights.get(neighbour, 0.0)
            b = other.get(neighbour, 0.0)
            diff = abs(a - b)
            absolute.append(diff)
            if neighbour not in weights or neighbour not in other:
                unmatched = max(unmatched, max(a, b))
            scale = max(abs(a), abs(b))
            if scale > REL_FLOOR:
                relative.append(diff / scale)
    return (
        max(absolute) if absolute else 0.0,
        max(relative) if relative else 0.0,
        unmatched,
        mismatches,
    )


def volume_errors(left, right):
    diff = np.abs(np.asarray(left, dtype=np.float64) - np.asarray(right, dtype=np.float64))
    scale = np.maximum(np.abs(np.asarray(right, dtype=np.float64)), 1e-12)
    return float(np.max(diff)), float(np.max(diff / scale))


def omitted_weight(maps, omitted):
    worst = 0.0
    for site, neighbour in omitted:
        worst = max(worst, maps[site].get(neighbour, 0.0))
    return worst


def require_filled(volumes, box, label):
    cell = abs(float(box[3]) * float(box[4]) * float(box[5]))
    total = float(np.sum(volumes))
    if cell <= 0.0 or abs(total - cell) > 1e-8 * cell:
        raise RuntimeError(f"{label} volumes sum to {total}, box volume is {cell}")


def compare_system(lib, sys, name, path):
    xyz, box = read_frame(lib, sys, path)
    seams_vol, seams_w = voronoi(lib, sys)
    freud_vol, freud_w = freud_weights(xyz, box)
    if seams_vol.shape[0] != xyz.shape[0] or freud_vol.shape[0] != xyz.shape[0]:
        raise RuntimeError(f"{name} site count does not match the frame")
    require_filled(seams_vol, box, f"{name} double")
    raw_abs, raw_rel, raw_un, raw_mis = facet_errors(seams_w, freud_w)
    raw_v_abs, raw_v_rel = volume_errors(seams_vol, freud_vol)
    raw_ok = raw_abs <= ABS_TOL and raw_rel <= REL_TOL and raw_un <= UNMATCHED_TOL

    shifted, rounded = float32_inputs(xyz, box)
    match_vol, match_w = tessellate(lib, sys, shifted, rounded)
    freud_match_vol, freud_match_w = freud_weights(shifted, rounded)
    require_filled(match_vol, rounded, f"{name} float32")
    omitted = one_sided(freud_match_w)
    dropped = omitted_weight(match_w, omitted)
    matched_seams = drop_directions(match_w, omitted)
    matched_freud = drop_directions(freud_match_w, omitted)
    abs_d, rel_d, unmatched, mismatches = facet_errors(matched_seams, matched_freud)
    vol_abs, vol_rel = volume_errors(match_vol, freud_match_vol)
    facet_ok = abs_d <= ABS_TOL and rel_d <= REL_TOL and unmatched <= UNMATCHED_TOL
    volume_ok = vol_abs <= ABS_TOL and vol_rel <= REL_TOL
    print(
        f"{name} facet_raw {'pass' if raw_ok else 'fail'} "
        f"abs={raw_abs:.6e} rel={raw_rel:.6e} unmatched={raw_un:.6e} n_mis={raw_mis}",
        flush=True,
    )
    print(
        f"{name} volume_raw {'pass' if raw_v_abs <= ABS_TOL and raw_v_rel <= REL_TOL else 'fail'} "
        f"abs={raw_v_abs:.6e} rel={raw_v_rel:.6e}",
        flush=True,
    )
    print(
        f"{name} facet_matched {'pass' if facet_ok else 'fail'} "
        f"abs={abs_d:.6e} rel={rel_d:.6e} unmatched={unmatched:.6e} "
        f"n_mis={mismatches} dropped={len(omitted)} dropped_weight={dropped:.6e}",
        flush=True,
    )
    print(
        f"{name} volume_matched {'pass' if volume_ok else 'fail'} "
        f"abs={vol_abs:.6e} rel={vol_rel:.6e}",
        flush=True,
    )
    return facet_ok and volume_ok


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True, help="path to libseams.so")
    parser.add_argument("--traj", type=Path, required=True, help="directory of the frame-0 trajectories")
    parser.add_argument(
        "--systems",
        default="",
        help="comma separated subset of system names; every system is compared when empty",
    )
    args = parser.parse_args()
    known = [name for name, _ in SYSTEMS]
    wanted = [name for name in args.systems.split(",") if name]
    unknown = [name for name in wanted if name not in known]
    if unknown:
        raise SystemExit(f"unknown systems {', '.join(unknown)}; known: {', '.join(known)}")
    import freud

    if freud.__version__ != "3.6.1":
        raise SystemExit(f"freud {freud.__version__} is loaded; this comparison is for 3.6.1")
    lib = load_library(args.lib)
    sys_handle = lib.seams_system_create()
    if not sys_handle:
        raise SystemExit("seams_system_create returned null")
    failed = 0
    try:
        for name, candidates in SYSTEMS:
            if wanted and name not in wanted:
                continue
            path = locate(args.traj, candidates)
            if not compare_system(lib, sys_handle, name, path):
                failed += 1
    finally:
        lib.seams_system_destroy(sys_handle)
    print(f"matched_fail={failed}", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
