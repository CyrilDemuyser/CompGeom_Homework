"""Generate a graded PFEM bath and drop at rest, in metres.

Geometry from Falla et al., section 4.4, at release (t=0)
https://orbi.uliege.be/bitstream/2268/302810/1/PFEM_article.pdf

The default compact case uses --compact-drop in 4_1_complete_project.
Use --full to recover the original 14226 nodes. Use --bath-nodes
to switch to a fixed budget instead (independent of the drop spacing).
The .sizes file contains L* = sqrt(target triangle area) in mesh node order.
"""
import argparse
import math
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay

from generate_dambreak import write_geometry


WIDTH, DEPTH, GAP, RADIUS = 0.300, 0.070, 0.070, 0.025
CENTER = np.array([WIDTH / 2, DEPTH + GAP + RADIUS])
WALL_HEIGHT = 0.210
EDGE_FACTOR = math.sqrt(4 / math.sqrt(3))
OUTPUT = Path(__file__).resolve().parents[1] / "cases" / "fallingDrop"
SURFACE_FACTOR = 0.55
SURFACE_BAND = 0.004  # Decay length in metres before compressing the rows.


def layers(count, *, circular, surface_factor=SURFACE_FACTOR):
    """Fit rows or concentric rings to an exact node budget, finest first."""
    length = RADIUS if circular else DEPTH
    # Keep the original drop's centre/surface ratio. Limit growth for small meshes.
    ratio = (0.00018 + 0.065 * RADIUS) / 0.00018 if circular else 4.0
    # One centre point for the drop, one extra endpoint per open bath row.
    budget = count - int(circular)
    minimum = 3 if circular else 1

    def layout(n):
        # Equal steps in the integral of 1/spacing give a linear size field.
        growth = min(math.log(ratio) / n, math.log(1.5))
        scale = np.expm1(growth * np.arange(n + 1))
        depth = length * (scale / scale[-1])
        edge = (2 / math.sqrt(3)) * length * growth * (1 + scale) / scale[-1]
        if circular:
            ideal = 2 * math.pi * (RADIUS - depth[:-1]) / edge[:-1]
        else:
            # Compress the top rows, keeping the surface and bottom fixed.
            # Apply the derivative of the depth mapping to horizontal spacing.
            z = depth / SURFACE_BAND
            compression = (1 - surface_factor) * np.exp(-z)
            normalization = 1 - compression[-1]
            depth *= (1 - compression) / normalization
            edge *= (1 - compression * (1 - z)) / normalization
            ideal = WIDTH / edge
        return depth, edge, ideal

    # Find the layer count giving triangles closest to equilateral.
    n = 1
    while True:
        depth, edge, ideal = layout(n)
        total = ideal.sum() + (0 if circular else n + 1)
        if total >= budget:
            if n > 1 and total - budget > budget - previous:
                depth, edge, ideal = layout(n - 1)
            break
        previous = total
        n += 1

    # Apportion segments by largest remainder. Each ring needs at least 3.
    segments = budget if circular else budget - len(ideal)
    quotas = ideal * (segments / ideal.sum())
    counts = np.floor(quotas).astype(int)
    counts[np.argsort(counts - quotas)[:segments - counts.sum()]] += 1
    for i in np.flatnonzero(counts < minimum):
        while counts[i] < minimum:
            counts[counts.argmax()] -= 1
            counts[i] += 1
    return depth, edge / EDGE_FACTOR, counts


def graded_bath(count, surface_factor=SURFACE_FACTOR):
    depth, sizes, segments = layers(count, circular=False, surface_factor=surface_factor)
    # No lateral grading. Horizontal spacing is constant across each row.
    rows = []
    for d, n in zip(depth, segments):
        rows.append(np.column_stack((np.linspace(0, WIDTH, n + 1),
                                     np.full(n + 1, DEPTH - d))))
    return np.vstack(rows), np.repeat(sizes, segments + 1)


def matched_bath(disk, disk_sizes):
    """Match the first ring's chord and radial step, then grade towards the bed."""
    chord = np.linalg.norm(disk[2] - disk[1])
    segments = round(WIDTH / chord)
    surface_edge = WIDTH / segments
    radii = np.linalg.norm(disk - CENTER, axis=1)
    first_step = RADIUS - radii[radii < RADIUS - 1e-12].max()
    if first_step >= RADIUS:
        first_step = math.sqrt(3) / 2 * surface_edge

    def spacing(d):
        # Grow quickly near the surface, then recover the original bulk grading.
        bulk = 0.0016 * (1 + 3 * d / DEPTH)
        return min(surface_edge + 0.18 * d, max(surface_edge, bulk))

    # Keep the first gap exact. Spread the bottom-row rounding error over
    # all remaining gaps, avoiding a thin final row against the tank floor.
    depths = [0.0, first_step]
    while depths[-1] < DEPTH:
        depths.append(depths[-1] + math.sqrt(3) / 2 * spacing(depths[-1]))
    if len(depths) > 3 and depths[-1] - DEPTH > DEPTH - depths[-2]:
        depths.pop()
    depths = np.array(depths)
    depths[1:] = first_step + (depths[1:] - first_step) * (
        (DEPTH - first_step) / (depths[-1] - first_step))
    depths[-1] = DEPTH
    rows, sizes = [], []
    for d in depths:
        n = round(WIDTH / spacing(d))
        rows.append(np.column_stack((np.linspace(0, WIDTH, n + 1),
                                     np.full(n + 1, DEPTH - d))))
        sizes.append(np.full(n + 1, disk_sizes[1] * segments / n))
    return np.vstack(rows), np.concatenate(sizes)


def drop(count):
    depth, sizes, counts = layers(count, circular=True)
    rings = [CENTER]
    for i, n in enumerate(counts):
        # Stagger successive rings and place the lowest point exactly at the gap.
        angles = 2 * math.pi * (np.arange(n) + (i % 2) / 2) / n
        directions = np.column_stack((np.sin(angles), -np.cos(angles)))
        rings.append(CENTER + (RADIUS - depth[i]) * directions)
    return np.vstack(rings), np.r_[sizes[-1], np.repeat(sizes[:-1], counts)]


def compact_case():
    """Keep the original two contours and first normal spacing at lower cost."""
    original_depth, _, counts = layers(5509, circular=True)
    chord = 2 * RADIUS * math.sin(math.pi / counts[0])
    first = original_depth[1]

    def profile(length):
        # Grow the edge length with depth, capped for the 4.5 mm bulk target.
        depths = [0.0, first]
        while depths[-1] < length:
            depths.append(depths[-1] + 0.86 * min(0.0058, chord + depths[-1]))
        if depths[-1] - length > length - depths[-2]:
            depths.pop()
        d = np.array(depths)
        d[1:] = first + (d[1:] - first) * (length - first) / (d[-1] - first)
        d[-1] = length
        return d, np.minimum(0.0058, chord + d)

    depth, edge = profile(DEPTH)
    rows = []
    for d, h in zip(depth, edge):
        x = np.linspace(0, WIDTH, round(WIDTH / h) + 1)
        rows.append(np.column_stack((x, np.full_like(x, DEPTH - d))))
    bath = np.vstack(rows)
    depth, edge = profile(RADIUS)
    rings = [CENTER]
    for i, (d, h) in enumerate(zip(depth[:-1], edge[:-1])):
        radius = RADIUS - d
        n = round(2 * math.pi * radius / h)
        angles = 2 * math.pi * (np.arange(n) + (i % 2) / 2) / n
        rings.append(CENTER + radius * np.column_stack((np.sin(angles), -np.cos(angles))))
    disk = np.vstack(rings)

    def target(d):
        return 0.00018 + 0.00432 * np.clip(d / 0.004, 0, 1)

    return bath, target(DEPTH - bath[:, 1]), disk, target(RADIUS - np.linalg.norm(disk - CENTER, axis=1))


def generate(directory, bath_nodes=None, drop_nodes=None, surface_factor=None):
    if bath_nodes is None and drop_nodes is None and surface_factor is None:
        bath, bath_sizes, disk, disk_sizes = compact_case()
        print("Compact case: run 4_1_complete_project with --compact-drop")
    else:
        disk, disk_sizes = drop(drop_nodes or 5509)
        if bath_nodes is None and surface_factor is None:
            bath, bath_sizes = matched_bath(disk, disk_sizes)
        else:
            bath, bath_sizes = graded_bath(bath_nodes or 2518, surface_factor or SURFACE_FACTOR)
    print(f"Bath: {len(bath)} nodes, drop: {len(disk)} nodes. "
          f"Surface spacing (mm): bath {1000 * bath[1, 0]:.6f}, "
          f"drop {1000 * np.linalg.norm(disk[2] - disk[1]):.6f}")
    # Separate triangulations prevent any triangle from spanning the air gap.
    triangles = np.vstack((Delaunay(bath).simplices, Delaunay(disk).simplices + len(bath)))
    points = np.vstack((bath, disk))
    write_geometry(directory / "nonuniform.mesh", points, triangles)
    np.savetxt(directory / "nonuniform.sizes", np.r_[bath_sizes, disk_sizes], fmt="%.15g")
    walls = [(0, WALL_HEIGHT), (0, 0), (WIDTH, 0), (WIDTH, WALL_HEIGHT)]
    write_geometry(directory / "tank.boundary", walls, [(0, 1), (1, 2), (2, 3)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bath-nodes", type=int,
                        help="Use fixed bath count instead of matching the drop")
    parser.add_argument("--drop-nodes", type=int, help="Override the drop node budget")
    parser.add_argument("--full", action="store_true", help="Restore the original dense mesh")
    parser.add_argument("--surface-factor", type=float,
                        help="Use fixed-budget grading (0.4 to 1, default 0.55, "
                             "2518 bath nodes unless --bath-nodes is specified)")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    if args.full:
        if any(v is not None for v in (args.bath_nodes, args.drop_nodes, args.surface_factor)):
            parser.error("--full cannot be combined with custom mesh settings")
        args.drop_nodes = 5509
    if (args.bath_nodes is not None and args.bath_nodes < 5) or (args.drop_nodes is not None and args.drop_nodes < 4):
        parser.error("Use at least 5 bath nodes and 4 drop nodes.")
    if args.surface_factor is not None and not 0.4 <= args.surface_factor <= 1:
        parser.error("--surface-factor must be between 0.4 and 1.")
    args.output.mkdir(parents=True, exist_ok=True)
    generate(args.output, args.bath_nodes, args.drop_nodes, args.surface_factor)


if __name__ == "__main__":
    main()
