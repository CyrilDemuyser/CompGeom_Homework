"""Generate a drop falling from rest into an open semicircular tank (SI units).

python python/generate_curved_drop.py --points 1000 --edges 32 256 2048
Add --base-edges 32 to subdivide a fixed polygon instead of refining the arc.
All boundaries share the same fluid file. The tank is initially empty.
"""
import argparse
import math
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay

from generate_dambreak import write_geometry
from generate_falling_drop import CENTER, RADIUS, drop


TANK_RADIUS = 0.150
GAP = 0.070
OUTPUT = Path(__file__).resolve().parents[1] / "cases" / "curvedDrop"


def curved_wall(edges, base_edges=None):
    """Trace the lower semicircle left to right with the fluid on the left."""
    base = edges if base_edges is None else base_edges
    if base < 2 or edges < base or edges % base:
        raise ValueError("Each edge count must be a multiple of the base count (at least 2).")
    angle = np.linspace(0, math.pi, base + 1)
    wall = TANK_RADIUS * np.column_stack((1 - np.cos(angle), 1 - np.sin(angle)))
    # Pin the endpoints and lowest vertex to avoid tiny trigonometric offsets.
    wall[0] = (0, TANK_RADIUS)
    wall[-1] = (2 * TANK_RADIUS, TANK_RADIUS)
    if base % 2 == 0:
        wall[base // 2] = (TANK_RADIUS, 0)
    if edges != base:
        subdivisions = edges // base
        fraction = np.arange(subdivisions) / subdivisions
        parts = wall[:-1, None, :] + fraction[None, :, None] * np.diff(wall, axis=0)[:, None, :]
        wall = np.vstack((parts.reshape(-1, 2), wall[-1]))
    indices = np.arange(edges)
    return wall, np.column_stack((indices, indices + 1))


def fluid_mesh(count):
    """Use the same fine outer ring and coarser concentric layers as fallingDrop."""
    if count < 4:
        raise ValueError("The drop needs at least four nodes.")
    points, _ = drop(count)
    points += np.array([TANK_RADIUS, GAP + RADIUS]) - CENTER
    triangles = Delaunay(points).simplices
    return points, triangles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-n", "--points", "--nodes", type=int, default=1000,
                        help="Total number of fluid nodes (default 1000)")
    parser.add_argument("-e", "--edges", type=int, nargs="+", default=[256],
                        help="One or more exact wall edge counts (default 256)")
    parser.add_argument("--base-edges", type=int,
                        help="Keep this polygon fixed and subdivide each edge equally")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    if args.points < 4 or min(args.edges) < 2:
        parser.error("Use at least 4 fluid nodes and 2 wall edges.")
    base = args.base_edges
    if base is not None and (base < 2 or any(n % base for n in args.edges)):
        parser.error("--base-edges must be at least 2 and divide every requested edge count.")

    points, triangles = fluid_mesh(args.points)
    args.output.mkdir(parents=True, exist_ok=True)
    write_geometry(args.output / f"drop_{args.points}.mesh", points, triangles)
    for count in dict.fromkeys(args.edges):
        wall, segments = curved_wall(count, base)
        suffix = "" if base is None else f"_base{base}"
        write_geometry(args.output / f"tank_{count}{suffix}.boundary", wall, segments)
        # Maximum distance between the circular arc and a polygon chord.
        error = 2 * TANK_RADIUS * math.sin(math.pi / (4 * (base or count))) ** 2
        print(f"  Maximum arc error: {error * 1000:.6g} mm")


if __name__ == "__main__":
    main()
