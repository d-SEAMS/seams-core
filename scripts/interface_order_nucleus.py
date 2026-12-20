#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "numpy>=1.26",
#     "ovito==3.17.2",
#     "pydseamslib==2.19.0",
#     "rgsafemath==0.9.0",
# ]
# ///
"""Measure the nucleus in input/traj/nucleation_f1.lammpstrj.

Run with `uv run scripts/interface_order_nucleus.py`. The Python binding
computes CHILL+, the cutoff graph, primitive rings and q6. OVITO supplies
adaptive common-neighbour analysis and the diamond counts. A separate
fit of the four unit bond vectors checks the engine's tetrahedron test.
The CSV and Org section use the same measurements.
"""

from __future__ import annotations

import argparse
import csv
import difflib
import io
from pathlib import Path

import numpy as np
import rgsafemath as safe
from pydseams import Frame, _native

ROOT = Path(__file__).resolve().parents[1]
FRAME = ROOT / "input" / "traj" / "nucleation_f1.lammpstrj"
ICE = ROOT / "input" / "traj" / "ice1h.lammpstrj"
CSV_PATH = ROOT / "docs" / "data" / "interface-order-nucleus.csv"
ORG = ROOT / "docs" / "orgmode" / "explanation" / "interface-order.org"
CUTOFF = 3.5
XI = 2.4
N_RAYS = 288
TETRA_CUTOFF = 0.1
SEAMS_RING_HC_PRISMATIC = 3

NAMES = (
    "cubic",
    "hexagonal",
    "water",
    "interfacial",
    "clathrate",
    "interfacial clathrate",
)


def read_dump(path):
    lines = path.read_text().splitlines()
    box = []
    xyz = []
    i = 0
    while i < len(lines):
        if lines[i].startswith("ITEM: BOX BOUNDS"):
            for _ in range(3):
                i += 1
                lo, hi = lines[i].split()[:2]
                box.append((float(lo), float(hi)))
        elif lines[i].startswith("ITEM: ATOMS"):
            i += 1
            while i < len(lines) and not lines[i].startswith("ITEM:"):
                parts = lines[i].split()
                xyz.append((float(parts[2]), float(parts[3]), float(parts[4])))
                i += 1
            continue
        i += 1
    pos = np.asarray(xyz, dtype=float)
    bounds = np.asarray(box, dtype=float)
    lengths = bounds[:, 1] - bounds[:, 0]
    return pos, lengths, bounds[:, 0]


def mic(delta, lengths):
    return delta - lengths * np.round(delta / lengths)


def com_of(pos, mask, lengths):
    picked = np.flatnonzero(mask)
    seed = pos[picked[0]]
    delta = mic(pos[picked] - seed, lengths)
    return seed + np.array([mean(axis) for axis in delta.T])


def radii_from(pos, origin, lengths):
    return safe.blue_norm2_rows(mic(pos - origin, lengths))


def shell_fraction(radius, mask, width=0.5):
    edges = np.arange(0.0, float(radius.max()) + width, width)
    index = np.searchsorted(edges, radius, side="right") - 1
    # Shells are half open. A particle on the uppermost edge is outside.
    inside = (index >= 0) & (index < len(edges) - 1)
    total = np.bincount(index[inside], minlength=len(edges) - 1)
    hits = np.bincount(index[inside & mask], minlength=len(total))
    keep = total > 0
    mid = 0.5 * (edges[:-1] + edges[1:])
    return mid[keep], hits[keep] / total[keep]


def outward_level(mid, frac, level, start):
    """First intersection at or beyond start, including an exact endpoint."""
    begin = max(0, int(np.searchsorted(mid, start, side="right")) - 1)
    for i in range(begin, len(mid) - 1):
        left, right = float(frac[i]), float(frac[i + 1])
        if left == right:
            if left == level and mid[i + 1] >= start:
                return max(float(mid[i]), start)
            continue
        if left <= level <= right or right <= level <= left:
            weight = (level - left) / (right - left)
            cross = float(mid[i] + weight * (mid[i + 1] - mid[i]))
            if cross >= start:
                return cross
    return None


def level_separation(mid, frac, start=0.0, *, high_first=False):
    high = outward_level(mid, frac, 0.9, start)
    if high is None:
        return None
    low = outward_level(mid, frac, 0.1, high if high_first else start)
    return None if low is None else abs(low - high)


def front(radius, mask):
    mid, frac = shell_fraction(radius, mask)
    peak = float(mid[int(np.argmax(frac))])
    half = outward_level(mid, frac, 0.5, peak)
    return half, level_separation(mid, frac, peak, high_first=True)


def fibonacci(n):
    points = np.empty((n, 3))
    golden = np.pi * (3.0 - np.sqrt(5.0))
    for i in range(n):
        z = 1.0 - (2.0 * i + 1.0) / n
        radius = np.sqrt(max(0.0, 1.0 - z * z))
        theta = golden * i
        points[i] = (radius * np.cos(theta), radius * np.sin(theta), z)
    return points


def ray_density(delta, lengths, direction, samples, scale, ones):
    """Sum the periodic Gaussian weights at each point along one ray."""
    # Both the ray and the wrapped coordinates lie within half a box of
    # the origin. One comparison per axis selects the nearest image.
    steps = samples[:, None] * direction
    rho = np.empty_like(samples)
    block = 8
    distance2 = np.empty((block, len(delta)))
    gap = np.empty_like(distance2)
    wrapped = np.empty_like(distance2)
    for i in range(0, len(steps), block):
        segment = steps[i : i + block]
        weights = distance2[: len(segment)]
        dx = gap[: len(segment)]
        image = wrapped[: len(segment)]
        for axis in range(3):
            np.subtract(delta[:, axis], segment[:, axis, None], out=dx)
            np.abs(dx, out=dx)
            np.subtract(lengths[axis], dx, out=image)
            np.minimum(dx, image, out=dx)
            if axis == 0:
                np.square(dx, out=weights)
            else:
                np.square(dx, out=dx)
                weights += dx
        weights /= -scale
        np.exp(weights, out=weights)
        rho[i : i + block] = safe.gemv_dot2(weights, ones)
    return rho


def mean(values):
    return safe.repro_sum(values) / len(values) if len(values) else float("nan")


def willard(pos, origin, lengths, xi, solid, ovito_solid):
    directions = fibonacci(N_RAYS)
    reach = float(np.min(lengths)) * 0.5
    samples = np.linspace(0.0, reach, 64)
    scale = 2.0 * xi * xi
    delta = mic(pos - origin, lengths)
    distance = safe.blue_norm2_rows(delta)
    direction_of = delta / np.maximum(distance[:, None], 1e-12)
    surface = []
    rising = 0
    width_rho = []
    width_pub = []
    width_ovi = []
    ones = np.ones(len(pos))
    for direction in directions:
        rho = ray_density(delta, lengths, direction, samples, scale, ones)
        core = float(rho[0])
        outer = float(np.median(rho[-8:]))
        level = 0.5 * (core + outer)
        cross = outward_level(samples, rho, level, 0.0)
        if cross is None:
            continue
        surface.append(cross)
        rising += int(core < level)
        width = level_separation(samples, rho / max(core, 1e-12), high_first=True)
        if width is not None:
            width_rho.append(width)
        cone = np.abs(safe.gemv_dot2(direction_of, direction)) > 0.95
        if int(cone.sum()) < 8:
            continue
        mid, frac = shell_fraction(distance[cone], solid[cone])
        _, ovi = shell_fraction(distance[cone], ovito_solid[cone])
        for profile, widths in ((frac, width_pub), (ovi, width_ovi)):
            width = level_separation(mid, profile)
            if width is not None:
                widths.append(width)
    rms = None
    if surface:
        _, _, _, variance, _ = safe.welford_stats(surface)
        rms = float(np.sqrt(variance))
    return {
        "rays_cross": len(surface),
        "rays": N_RAYS,
        "rays_rising": rising,
        "surface_mean": mean(surface) if surface else None,
        "surface_rms": rms,
        "density_width": mean(width_rho) if width_rho else None,
        "density_width_rays": len(width_rho),
        "density_width_2015": mean(width_pub) if width_pub else None,
        "density_width_rays_2015": len(width_pub),
        "density_width_ovito": mean(width_ovi) if width_ovi else None,
        "density_width_rays_ovito": len(width_ovi),
    }


def solid_widths(radius, solid, ovito_solid):
    mid, frac = shell_fraction(radius, solid)
    _, ovito = shell_fraction(radius, ovito_solid)
    return level_separation(mid, frac), level_separation(mid, ovito)


def tetrahedron(pos, columns, offsets, lengths):
    """Test the four nearest bond directions against a regular tetrahedron."""
    n = len(pos)
    passed = np.zeros(n, dtype=bool)
    center = np.repeat(np.arange(n), np.diff(offsets))
    other = columns != center
    delta = mic(pos[columns[other]] - pos[center[other]], lengths)
    center = center[other]
    distance = safe.blue_norm2_rows(delta)
    count = np.bincount(center, minlength=n)
    sites = np.flatnonzero(count >= 4)
    if not sites.size:
        return passed

    # Sorting by center and radius keeps the four nearest bonds in each row.
    order = np.lexsort((distance, center))
    first = (np.cumsum(count) - count)[sites]
    nearest = order[first[:, None] + np.arange(4)]
    valid = distance[nearest[:, 0]] > 1.0e-8
    if not valid.any():
        return passed
    nearest = nearest[valid]
    cloud = delta[nearest] / distance[nearest, None]
    cloud -= cloud.mean(axis=1, keepdims=True)

    ideal = np.array(
        [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float
    ) / np.sqrt(3.0)
    # Rows multiply the fit on the right. Odd vertex permutations account
    # for reflections, so the orthogonal minimum covers all 24 assignments.
    u, _, vt = np.linalg.svd(cloud.swapaxes(1, 2) @ ideal)
    residual = cloud @ (u @ vt) - ideal
    rmsd = 0.5 * safe.blue_norm2_rows(residual.reshape(-1, 12))
    passed[sites[valid]] = rmsd < TETRA_CUTOFF
    return passed


def ovito_counts(path):
    from ovito.io import import_file
    from ovito.modifiers import CommonNeighborAnalysisModifier, IdentifyDiamondModifier

    pipeline = import_file(str(path))
    diamond = IdentifyDiamondModifier()
    pipeline.modifiers.append(diamond)
    data = pipeline.compute()
    structure = np.asarray(data.particles["Structure Type"])
    cubic = int(np.count_nonzero(structure == IdentifyDiamondModifier.Type.CUBIC_DIAMOND))
    hexagonal = int(np.count_nonzero(structure == IdentifyDiamondModifier.Type.HEX_DIAMOND))
    pipeline.modifiers.clear()
    cna = CommonNeighborAnalysisModifier(mode=CommonNeighborAnalysisModifier.Mode.AdaptiveCutoff)
    pipeline.modifiers.append(cna)
    data = pipeline.compute()
    kind = np.asarray(data.particles["Structure Type"])
    other = int(np.count_nonzero(kind == CommonNeighborAnalysisModifier.Type.OTHER))
    return cubic, hexagonal, other, int(kind.shape[0])


def ring_members(frame, n):
    on = {size: np.zeros(n, dtype=bool) for size in (4, 5, 6)}
    for cycle in frame.rings:
        if len(cycle) in on:
            on[len(cycle)][cycle] = True
    return on


def q6_mean(values):
    return mean(values[np.isfinite(values)])


def measure():
    pos, lengths, low = read_dump(FRAME)
    system = Frame.from_arrays(pos, lengths, box_low=low, cutoff=CUTOFF)
    system.chill_plus(rule="published")
    pub = system.ice_labels
    system.chill_plus(rule="ovito")
    ovi = system.ice_labels
    disagree = pub != ovi
    members = ring_members(system, len(pos))
    # The array adapter takes box lengths and assumes zero lower bounds.
    offsets, columns = _native.neighbours(pos - low, lengths, cutoff=CUTOFF)
    _, symmetry, _, _ = _native.rings(pos - low, lengths, cutoff=CUTOFF, max_depth=6)
    prism = int(np.count_nonzero(symmetry == SEAMS_RING_HC_PRISMATIC))
    q6 = np.asarray(system.steinhardt(6)["ql"])
    q_dis = q6_mean(q6[disagree])
    q_rest = q6_mean(q6[~disagree])
    ice = Frame.from_file(str(ICE), frame=1, cutoff=CUTOFF, bonded="cutoff")
    q_ice = q6_mean(np.asarray(ice.steinhardt(6)["ql"]))
    crystal = np.isin(pub, (0, 1))
    solid = np.isin(pub, (0, 1, 3))
    solid_ovi = np.isin(ovi, (0, 1, 3))
    origin = com_of(pos, crystal, lengths)
    radius = radii_from(pos, origin, lengths)
    crystal_radius, crystal_width = front(radius, crystal)
    solid_radius, _solid_width = front(radius, solid)
    ovito_radius, _ovito_width = front(radius, solid_ovi)
    com_pub, com_ovi = solid_widths(radius, solid, solid_ovi)
    surface = willard(pos, origin, lengths, XI, solid, solid_ovi)
    passed = tetrahedron(pos, columns, offsets, lengths)
    cubic, hexagonal, other, n_cna = ovito_counts(FRAME)
    coord = np.diff(offsets)
    agree = ~disagree
    row = {
        "n": int(pos.shape[0]),
        "disagree": int(disagree.sum()),
        "coord_disagree_4": int(np.count_nonzero((coord == 4) & disagree)),
        "coord_agree_3": int(np.count_nonzero((coord == 3) & agree)),
        "coord_agree_4": int(np.count_nonzero((coord == 4) & agree)),
        "coord_agree_5": int(np.count_nonzero((coord == 5) & agree)),
        "coord_agree_6": int(np.count_nonzero((coord == 6) & agree)),
        "coord_agree_7plus": int(np.count_nonzero((coord >= 7) & agree)),
        "ring6_disagree": int(np.count_nonzero(members[6] & disagree)),
        "ring5_disagree": int(np.count_nonzero(members[5] & disagree)),
        "ring4_disagree": int(np.count_nonzero(members[4] & disagree)),
        "ring6_agree": int(np.count_nonzero(members[6] & agree)),
        "ring5_agree": int(np.count_nonzero(members[5] & agree)),
        "ring4_agree": int(np.count_nonzero(members[4] & agree)),
        "prism_rings": prism,
        "crystal_radius": crystal_radius,
        "crystal_width": crystal_width,
        "solid_radius_2015": solid_radius,
        "solid_radius_ovito": ovito_radius,
        "solid_width_2015": com_pub,
        "solid_width_ovito": com_ovi,
        "xi": XI,
        **surface,
        "acna_other": other,
        "acna_n": n_cna,
        "diamond_cubic": cubic,
        "diamond_hex": hexagonal,
        "tetrahedron": int(passed.sum()),
        "tetrahedron_disagree": int(np.count_nonzero(passed & disagree)),
        "q6_disagree": q_dis,
        "q6_rest": q_rest,
        "q6_ice": q_ice,
    }
    for index, name in enumerate(NAMES):
        row[f"pub_{name}"] = int(np.count_nonzero(pub == index))
        row[f"ovi_{name}"] = int(np.count_nonzero(ovi == index))
    return row


def render_csv(row):
    handle = io.StringIO(newline="")
    writer = csv.writer(handle, lineterminator="\n")
    writer.writerow(("key", "value"))
    for key, value in row.items():
        writer.writerow((key, f"{value:.6f}" if isinstance(value, float) else value))
    return handle.getvalue()


def angstrom(value):
    return "undefined" if value is None else f"{value:.2f} Å"


def paragraph(row):
    disagree = row["disagree"]
    lines = [
        "Frame 1 of ~input/traj/nucleation_f1.lammpstrj~ (timestep 15677000,",
        f"{row['n']} mW molecules).",
        f"The two rules disagree on {disagree} molecules.",
        "The table shows the net change per label. Two molecules that exchange",
        "labels contribute two disagreements and leave both populations unchanged.",
        "",
        "| label | 2015 | OVITO |",
        "|-------+------|-------|",
    ]
    for name in NAMES:
        lines.append(f"| {name} | {row[f'pub_{name}']} | {row[f'ovi_{name}']} |")
    lines.extend(
        [
            "",
            f"All {disagree} molecules are in the four-neighbour shell."
            if row["coord_disagree_4"] == disagree
            else f"{row['coord_disagree_4']} of the {disagree} molecules are in the four-neighbour shell.",
            "Of the molecules that do not change label, "
            f"{row['coord_agree_4']} also have four",
            f"neighbours, {row['coord_agree_5']} have five, {row['coord_agree_6']} have six and "
            f"{row['coord_agree_7plus']} have seven or more.",
            f"{row['coord_agree_3']} have three.",
            "The extra neighbours sit on the agreeing population.",
            r"They change a neighbour's \(q_3\), and that is the shell lever.",
            "",
            f"Ring membership does not separate the {disagree}.",
            f"{row['ring6_disagree']} of them lie on a primitive 6-ring, "
            f"{row['ring5_disagree']} on a 5-ring and {row['ring4_disagree']} on a",
            "4-ring, on the 3.5 Å graph.",
            f"The agreeing population is {row['ring6_agree']}, {row['ring5_agree']} and "
            f"{row['ring4_agree']} on those same rings.",
            f"The ring labels identify {row['prism_rings']} prismatic faces of hexagonal",
            "cages with the code ~SEAMS_RING_HC_PRISMATIC~.",
            "",
            "The crystal radius, read outward from the shell of highest crystal",
            f"fraction to the 0.5 crossing, is {angstrom(row['crystal_radius'])}.",
            f"The 10-90 width of that crystal front is {angstrom(row['crystal_width'])}.",
            f"The solid radius is {angstrom(row['solid_radius_2015'])} (2015) and "
            f"{angstrom(row['solid_radius_ovito'])} (OVITO).",
            "The 10-90 width of the solid front, measured from the center of mass,",
            f"is {angstrom(row['solid_width_2015'])} under the 2015 rule and "
            f"{angstrom(row['solid_width_ovito'])} under OVITO.",
            "",
            "The same frame has an instantaneous surface in the sense of Willard",
            "and Chandler, J. Phys. Chem. B 114, 1954 (2010).",
            f"The coarse-graining Gaussian has their width, ξ = {angstrom(row['xi'])}.",
            "The Python report samples 64 radii in each direction on a Fibonacci",
            "sphere around the center of mass of the 2015 crystal. All atoms",
            "contribute periodic Gaussian weights. Each ray has its own midpoint",
            "between the central density and the median of its last eight samples.",
            f"On {row['rays_cross']} of {row['rays']} rays the density crosses that level.",
            f"The first crossing is upward on {row['rays_rising']} rays.",
            f"The mean radius is {angstrom(row['surface_mean'])} and the "
            "root-mean-square deviation of the",
            f"surface about that mean is {angstrom(row['surface_rms'])}.",
            "",
            "The density width requires crossings at 90% and then 10% of the",
            f"central density. The mean is {angstrom(row['density_width'])} "
            f"({row['density_width_rays']} rays with both levels).",
            "An empty width field in the CSV means no ray reached both levels.",
            "For the solid fraction, take both cones with absolute direction",
            "cosine above 0.95 and measure the separation of the first 10% and",
            "90% crossings in either order. The means over directions with both",
            f"crossings are {angstrom(row['density_width_2015'])} "
            f"({row['density_width_rays_2015']} directions, 2015) and",
            f"{angstrom(row['density_width_ovito'])} "
            f"({row['density_width_rays_ovito']} directions, OVITO).",
            "",
            "Adaptive common-neighbour analysis calls "
            f"{row['acna_other']} of {row['acna_n']} molecules other.",
            f"OVITO's diamond modifier calls {row['diamond_cubic']} cubic and "
            f"{row['diamond_hex']} hexagonal.",
            "The tetrahedron test fits four unit bond vectors over all assignments.",
            f"At RMSD below 0.1 it accepts {row['tetrahedron']} molecules, including",
            f"{row['tetrahedron_disagree']} in the disagreeing set.",
            f"Mean ~q6~ is {row['q6_disagree']:.3f} on the disagreeing set and "
            f"{row['q6_rest']:.3f} on the rest.",
            f"Bulk ice Ih in the test set has mean ~q6~ {row['q6_ice']:.3f}.",
            "",
            "The measurements are in ~docs/data/interface-order-nucleus.csv~.",
            "From the repository root, run",
            "~uv run --python 3.12 scripts/interface_order_nucleus.py --check~",
            "to compare both the CSV and this section with a new measurement.",
            "The command prints the disagreement and tetrahedron counts on success.",
            "Omit ~--check~ to write the results.",
            "",
            "",
        ]
    )
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="compare both files without writing them"
    )
    args = parser.parse_args()
    row = measure()
    text = ORG.read_text(encoding="utf-8")
    start = text.index("* Nucleus\n")
    end = text.index("* Slab\n", start)
    rendered = text[:start] + "* Nucleus\n\n" + paragraph(row) + text[end:]
    files = {CSV_PATH: render_csv(row), ORG: rendered}
    if args.check:
        changed = False
        for path, expected in files.items():
            actual = path.read_text(encoding="utf-8") if path.is_file() else ""
            if actual != expected:
                changed = True
                diff = difflib.unified_diff(
                    actual.splitlines(keepends=True),
                    expected.splitlines(keepends=True),
                    fromfile=str(path.relative_to(ROOT)),
                    tofile="measured",
                )
                print("".join(diff), end="")
        if changed:
            return 1
    else:
        CSV_PATH.parent.mkdir(parents=True, exist_ok=True)
        for path, content in files.items():
            path.write_text(content, encoding="utf-8", newline="\n")
            print(f"wrote {path}")
    print(f"disagree {row['disagree']} tetrahedron {row['tetrahedron']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
