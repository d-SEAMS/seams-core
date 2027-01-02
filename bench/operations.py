#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Compare two builds of seams_operations, run in turn on one core.

Even rounds start with the old build and odd rounds with the new one, so a
slow drift of the host does not land on one side. Each line gives the median
time and the type 7 interquartile range of an operation in both builds, the
relative change of the median, and the largest relative difference between the
values that the two builds return. The raw lines go to --raw.
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path


def quantile(values: list[float], p: float) -> float:
    """The type 7 quantile of Hyndman and Fan."""
    ordered = sorted(values)
    at = (len(ordered) - 1) * p
    low = math.floor(at)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (at - low) * (ordered[high] - ordered[low])


def run(binary: Path, args: argparse.Namespace) -> list[tuple[str, float, float]]:
    env = os.environ | {"OMP_NUM_THREADS": "1", "OMP_DYNAMIC": "FALSE"}
    pin = ["taskset", "-c", args.cpu] if args.cpu and shutil.which("taskset") else []
    command = [*pin, str(binary), "--millis", str(args.millis)]
    if args.case:
        command += ["--case", args.case]
    text = subprocess.run(command, env=env, check=True, capture_output=True, text=True).stdout
    rows = [line.split("\t") for line in text.splitlines()]
    return [(name, float(micros), float(value)) for name, micros, value in rows]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old", required=True, type=Path)
    parser.add_argument("--new", required=True, type=Path)
    parser.add_argument("--rounds", type=int, default=8)
    parser.add_argument("--millis", type=float, default=40.0)
    parser.add_argument("--case", default="")
    parser.add_argument("--cpu", default="2")
    parser.add_argument("--raw", type=Path)
    args = parser.parse_args()
    if args.rounds < 6:
        parser.error("an interquartile range needs six rounds")

    builds = {"old": args.old, "new": args.new}
    times: dict[str, dict[str, list[float]]] = {}
    spread: dict[str, list[float]] = {}
    raw = args.raw.open("w") if args.raw else None
    for turn in range(args.rounds):
        order = ["old", "new"] if turn % 2 == 0 else ["new", "old"]
        for build in order:
            for name, micros, value in run(builds[build], args):
                times.setdefault(name, {"old": [], "new": []})[build].append(micros)
                spread.setdefault(name, []).append(value)
                if raw:
                    print(turn, build, name, f"{micros:.6g}", f"{value:.17g}", sep="\t", file=raw)
        print(f"round {turn + 1} of {args.rounds}", file=sys.stderr)
    if raw:
        raw.close()

    print("| operation | cell | old (us) | IQR | new (us) | IQR | change | values differ by |")
    print("|---|---|---|---|---|---|---|---|")
    slower = 0
    for name, sides in times.items():
        old, new = (quantile(sides[side], 0.5) for side in ("old", "new"))
        wide = [quantile(sides[s], 0.75) - quantile(sides[s], 0.25) for s in ("old", "new")]
        low, high = min(spread[name]), max(spread[name])
        size = max(abs(low), abs(high))
        differ = (high - low) / size if size > 0 else 0.0
        change = 100.0 * (new / old - 1.0)
        slower += change > 0
        operation, _, cell = name.rpartition("/")
        print(
            f"| {operation} | {cell} | {old:.4g} | {wide[0]:.2g} | {new:.4g} | {wide[1]:.2g} "
            f"| {change:+.1f} % | {differ:.1g} |"
        )
    print(f"{slower} of {len(times)} operations have a slower median", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
