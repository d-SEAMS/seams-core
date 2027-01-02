#!/usr/bin/env python3
"""Compare two seams_voronoi_frames --out files from different builds.

Every frame must hold the same sites, and every site the same faces, keyed by
neighbour and lattice shift. A volume may differ by at most 1e-12 relative, a
face area by 1e-10 absolute and a face vertex by 1e-9 absolute, the bounds
tests/test_voronoi.cpp applies. Facet weights keep the same neighbours and
differ by at most 1e-12.

usage: voronoi_compare.py BASE TIP [--json FILE]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

VOLUME_REL = 1e-12
AREA_ABS = 1e-10
VERTEX_ABS = 1e-9
WEIGHT_ABS = 1e-12


class Reader:
    def __init__(self, path: Path) -> None:
        self.data = path.read_bytes()
        self.at = 0

    def done(self) -> bool:
        return self.at >= len(self.data)

    def take(self, dtype: str, count: int) -> np.ndarray:
        size = np.dtype(dtype).itemsize * count
        out = np.frombuffer(self.data, dtype=dtype, count=count, offset=self.at)
        self.at += size
        return out

    def count(self) -> int:
        return int(self.take("<u8", 1)[0])


def read_frames(path: Path) -> dict[int, dict[str, np.ndarray]]:
    reader = Reader(path)
    frames = {}
    while not reader.done():
        index = reader.count()
        n_sites, n_faces, n_vertices = reader.count(), reader.count(), reader.count()
        frame = {
            "volumes": reader.take("<f8", n_sites),
            "surface": reader.take("<f8", n_sites),
            "sites": reader.take("<u8", n_sites + 1).astype(np.int64),
            "areas": reader.take("<f8", n_faces),
            "neighbours": reader.take("<i4", n_faces),
            "shifts": reader.take("<i4", 3 * n_faces).reshape(-1, 3),
            "faces": reader.take("<u8", n_faces + 1).astype(np.int64),
            "vertices": reader.take("<f8", 3 * n_vertices).reshape(-1, 3),
        }
        n_cells, n_weights = reader.count(), reader.count()
        frame["w_offsets"] = np.concatenate(([0], reader.take("<u8", n_cells).astype(np.int64)))
        frame["w_certified"] = reader.take("<u1", n_cells)
        frame["w_neighbours"] = reader.take("<i4", n_weights)
        frame["w_weights"] = reader.take("<f8", n_weights)
        frames[index] = frame
    return frames


def face_order(frame: dict[str, np.ndarray]) -> np.ndarray:
    site = np.repeat(np.arange(len(frame["volumes"])), np.diff(frame["sites"]))
    s = frame["shifts"]
    return np.lexsort((s[:, 2], s[:, 1], s[:, 0], frame["neighbours"], site))


def sorted_vertices(frame: dict[str, np.ndarray], order: np.ndarray) -> np.ndarray:
    counts = np.diff(frame["faces"])[order]
    starts = frame["faces"][:-1][order]
    face = np.repeat(np.arange(len(order)), counts)
    packed = np.concatenate(([0], np.cumsum(counts)[:-1])) if len(order) else counts
    rows = np.repeat(starts - packed, counts) + np.arange(int(counts.sum()))
    v = frame["vertices"][rows]
    rounded = np.round(v, 6)
    within = np.lexsort((rounded[:, 2], rounded[:, 1], rounded[:, 0], face))
    return v[within]


def compare_frame(a: dict[str, np.ndarray], b: dict[str, np.ndarray]) -> dict[str, float]:
    if len(a["volumes"]) != len(b["volumes"]):
        raise ValueError("site counts differ")
    rel = np.abs(a["volumes"] - b["volumes"]) / np.abs(a["volumes"])
    oa, ob = face_order(a), face_order(b)
    same_rows = np.array_equal(np.diff(a["sites"]), np.diff(b["sites"]))
    keys_equal = (
        same_rows
        and np.array_equal(a["neighbours"][oa], b["neighbours"][ob])
        and np.array_equal(a["shifts"][oa], b["shifts"][ob])
    )
    result = {
        "sites": len(a["volumes"]),
        "faces": len(a["areas"]),
        "max_volume_rel": float(rel.max()),
        "face_keys_equal": bool(keys_equal),
    }
    if keys_equal:
        result["max_area_abs"] = float(np.abs(a["areas"][oa] - b["areas"][ob]).max())
        counts_equal = np.array_equal(np.diff(a["faces"])[oa], np.diff(b["faces"])[ob])
        result["vertex_counts_equal"] = bool(counts_equal)
        if counts_equal:
            va, vb = sorted_vertices(a, oa), sorted_vertices(b, ob)
            result["max_vertex_abs"] = float(np.abs(va - vb).max()) if len(va) else 0.0
    if len(a["w_neighbours"]) or len(b["w_neighbours"]):
        w_equal = np.array_equal(a["w_offsets"], b["w_offsets"]) and np.array_equal(
            a["w_neighbours"], b["w_neighbours"]
        )
        result["weight_neighbours_equal"] = bool(w_equal)
        result["weights_certified"] = bool(a["w_certified"].all() and b["w_certified"].all())
        if w_equal:
            result["max_weight_abs"] = float(np.abs(a["w_weights"] - b["w_weights"]).max())
    return result


def passes(row: dict[str, float]) -> bool:
    ok = row["max_volume_rel"] <= VOLUME_REL and row["face_keys_equal"]
    ok = ok and row.get("max_area_abs", 0.0) <= AREA_ABS
    ok = ok and row.get("vertex_counts_equal", True)
    ok = ok and row.get("max_vertex_abs", 0.0) <= VERTEX_ABS
    if "weight_neighbours_equal" in row:
        ok = ok and row["weight_neighbours_equal"] and row["weights_certified"]
        ok = ok and row.get("max_weight_abs", 0.0) <= WEIGHT_ABS
    return ok


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("base", type=Path)
    parser.add_argument("tip", type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    base, tip = read_frames(args.base), read_frames(args.tip)
    if base.keys() != tip.keys():
        print("frame sets differ", file=sys.stderr)
        return 1
    rows = {k: compare_frame(base[k], tip[k]) for k in sorted(base)}
    failed = [k for k, row in rows.items() if not passes(row)]
    worst = {
        key: max(row.get(key, 0.0) for row in rows.values())
        for key in ("max_volume_rel", "max_area_abs", "max_vertex_abs", "max_weight_abs")
    }
    summary = {"frames": len(rows), "failed": failed, "worst": worst}
    print(json.dumps(summary))
    if args.json:
        args.json.write_text(json.dumps({"summary": summary, "frames": rows}, indent=1) + "\n")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
