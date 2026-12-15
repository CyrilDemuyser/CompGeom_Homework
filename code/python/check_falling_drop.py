"""Plot the first connected PFEM snapshot and the relative area change."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def snapshot(path):
    with path.open() as stream:
        def header(key):
            return next(line for line in stream if line.startswith(key)).split()

        header("TIME ")
        time_ms = float(stream.readline()) * 1000
        n = int(header("POINTS ")[1])
        points = np.loadtxt(stream, max_rows=n)[:, :2] * 1000
        count = int(header("CELLS ")[1])
        cells = np.loadtxt(stream, max_rows=count, dtype=int)[:, 1:]
    a, b, c = points[cells].transpose(1, 0, 2)
    areas = np.linalg.det(np.stack([b - a, c - a], axis=1)) / 2
    if np.any(areas <= 0):
        raise ValueError(f"{path} contains inverted or degenerate elements")
    # Require a shared edge, not just a single common vertex.
    u, v = cells.ravel(), np.roll(cells, -1, axis=1).ravel()
    ids = np.minimum(u, v) * n + np.maximum(u, v)
    order = np.argsort(ids)
    pairs = np.flatnonzero(np.diff(ids[order]) == 0)
    graph = coo_matrix((np.ones(len(pairs)), (order[pairs] // 3, order[pairs + 1] // 3)),
                       shape=(count, count))
    components = connected_components(graph, directed=False, return_labels=False)
    return time_ms, points, cells, areas.sum(), components


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Directory of VTK files from 4_1")
    parser.add_argument("--output", type=Path, default=Path("merging.png"))
    args = parser.parse_args()
    times, areas, regions = [], [], []
    files = sorted(args.run.glob("*.vtk"))
    for path in files:
        time, points, cells, area, count = snapshot(path)
        times.append(time)
        areas.append(area)
        regions.append(count)
    if not regions or regions[0] != 2 or 1 not in regions:
        parser.error("Expected two separate regions followed by a connected mesh")
    contact = regions.index(1)
    change = (np.array(areas) / areas[0] - 1) * 100
    print(f"First connected frame between {times[contact-1]:.5f} and {times[contact]:.5f} ms")
    print(f"Components from contact: {regions[contact:]}, peak absolute area variation: {max(abs(change)):.5f}%")
    fig = plt.figure(figsize=(12, 5), layout="constrained")
    grid = fig.add_gridspec(2, 3, height_ratios=[2, 1])
    for col, index in enumerate([contact - 1, contact, -1]):
        time, points, cells, _, count = snapshot(files[index])
        ax = fig.add_subplot(grid[0, col])
        ax.triplot(*points.T, triangles=cells, color="#14618b", lw=0.65)
        ax.set(xlim=(141, 159), ylim=(65, 75), aspect="equal", xlabel="x (mm)",
               title=f"{time:.2f} ms   ·   {count} région{'s' if count > 1 else ''}")
        if col == 0:
            ax.set_ylabel("y (mm)")
    ax = fig.add_subplot(grid[1, :])
    ax.plot(times, change, marker="o", ms=4, color="#14618b")
    ax.axvspan(times[contact - 1], times[contact], color="#edaf57", alpha=.28,
               label="Intervalle du premier contact observé")
    ax.set(xlim=(times[max(0, contact - 5)], times[-1] + .1),
           ylabel="Variation d’aire (%)", xlabel="Temps (ms)")
    ax.grid(axis="y", alpha=.25)
    ax.legend(loc="upper left")
    fig.savefig(args.output, dpi=160)


if __name__ == "__main__":
    main()
