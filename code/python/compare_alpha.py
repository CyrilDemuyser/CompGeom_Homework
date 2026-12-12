import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from scipy.spatial import Delaunay


def snapshot(path):
    tokens = path.read_text().split()
    time = float(tokens[tokens.index("TIME") + 4])
    start = tokens.index("POINTS")
    count = int(tokens[start + 1])
    coords = np.array(tokens[start + 3:start + 3 + 3 * count], float).reshape(count, 3)
    start = tokens.index("size_field") + 5
    sizes = np.array(tokens[start:start + count], float)
    return time, coords[:, :2], sizes


def compare(path, thresholds, axes):
    time, points, sizes = snapshot(path)
    indices = Delaunay(points).simplices
    triangles = points[indices]
    first, second, third = triangles.transpose(1, 0, 2)
    edges = np.linalg.norm(triangles - np.roll(triangles, 1, axis=1), axis=2)
    twice_area = np.abs(np.linalg.det(np.stack([second - first, third - first], axis=1)))
    radii = np.prod(edges, axis=1) / (2 * twice_area)
    limits = [*thresholds, sizes[indices].mean(axis=1)]
    for axis, limit in zip(axes, limits):
        keep = radii <= limit
        area = twice_area[keep].sum() / 2
        unused = len(points) - np.unique(indices[keep]).size
        axis.add_collection(PolyCollection(triangles[keep], facecolors="#167691", edgecolors="face"))
        axis.scatter(*points.T, s=0.25, color="#132c40")
        axis.set_aspect("equal")
        axis.set_axis_off()
        axis.set_title(f"A = {area:.5f}   ·   {unused} isolés", fontsize=9)
        axis.autoscale_view()
    axes[0].text(-0.04, 0.5, f"{time:.2f} s", transform=axes[0].transAxes,
                 ha="right", va="center", weight="bold")


def vtk_path(value):
    path = Path(value)
    if path.is_file():
        return path
    if not path.is_absolute():
        candidate = Path(__file__).resolve().parents[1] / path
        if candidate.is_file():
            return candidate
        raise argparse.ArgumentTypeError(f"VTK introuvable : {path.resolve()} ou {candidate}")
    raise argparse.ArgumentTypeError(f"VTK introuvable : {path}")


def main():
    parser = argparse.ArgumentParser(description="Compare alpha-shapes on PFEM VTK snapshots")
    parser.add_argument("files", nargs="+", type=vtk_path)
    parser.add_argument("--alpha", nargs="+", type=float, default=[0.015, 0.025, 0.05])
    parser.add_argument("--output", type=Path, default=Path("alpha_comparison.png"))
    args = parser.parse_args()
    columns = len(args.alpha) + 1
    rows = len(args.files)
    figure, grid = plt.subplots(rows, columns, squeeze=False, sharex="row", sharey="row",
                                figsize=(3.7 * columns, 2.2 * rows + 0.8))
    for path, axes in zip(args.files, grid):
        compare(path, args.alpha, axes)
    figure.subplots_adjust(left=0.065, right=0.99, top=1 - 0.8 / figure.get_figheight(),
                           bottom=0.025, hspace=0.35, wspace=0.1)
    labels = [f"α = {value:g}" for value in args.alpha] + ["Moyenne du size_field"]
    for axis, label in zip(grid[0], labels):
        box = axis.get_position()
        figure.text((box.x0 + box.x1) / 2, 1 - 0.34 / figure.get_figheight(), label,
                    ha="center", weight="bold", fontsize=12)
    figure.savefig(args.output, dpi=145)
    print(args.output.resolve())


if __name__ == "__main__":
    main()
