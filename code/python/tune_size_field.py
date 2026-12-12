import argparse
from itertools import product
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay

from compare_alpha import snapshot


def evaluate(path, settings):
    time, points, sizes = snapshot(path)
    if sizes.min() < 0.05 - 1e-10 or sizes.max() > 0.3 + 1e-10:
        raise ValueError(f"{path}: expected size_field in [0.05, 0.3]")
    # Invert the original linear ramp up to its saturation distance of 0.1.
    distance = np.clip((sizes - 0.05) / 0.25, 0, 1) * 0.1
    indices = Delaunay(points).simplices
    triangles = points[indices]
    area = np.abs(np.linalg.det(triangles[:, 1:] - triangles[:, :1])) / 2
    edges = np.linalg.norm(triangles - np.roll(triangles, 1, axis=1), axis=2)
    radii = np.prod(edges, axis=1) / (4 * area)
    ratios = {width: np.minimum(distance / width, 1)[indices].mean(axis=1)
              for width in np.unique(settings[:, 2])}
    results = []
    for lower, upper, width in settings:
        keep = radii <= lower + (upper - lower) * ratios[width]
        used = np.bincount(indices[keep].ravel(), minlength=len(points))
        results.append((area[keep].sum(), np.mean(used == 0)))
    return time, results


def main():
    parser = argparse.ArgumentParser(description="Screen size fields on snapshots saved with 0.05, 0.3, 0.1")
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    files = sorted(args.folder.glob("*.vtk"))
    if not files:
        parser.error("No VTK files found")
    settings = np.array([(0.05, 0.3, 0.1), *product(
        [0.008, 0.012, 0.014, 0.016, 0.018, 0.020, 0.025, 0.030],
        [0.032, 0.035, 0.040, 0.05, 0.075, 0.1], [0.025, 0.05, 0.075, 0.1])])
    times, results = zip(*(evaluate(path, settings) for path in files))
    areas, isolated = np.moveaxis(np.asarray(results), -1, 0)
    errors = np.abs(areas / (np.pi * 0.2**2) - 1)
    for label, mask in [('Early', np.asarray(times) <= 1.001), ('Full', np.ones(len(files), bool))]:
        if not mask.any():
            continue
        mean_error = errors[mask].mean(axis=0)
        mean_isolated = isolated[mask].mean(axis=0)
        print(f"{label}: {mask.sum()} snapshots")
        print(" h_min  h_max      L    area error   isolated")
        ranking = np.argsort(mean_error)
        shortlist = [0, *ranking[:3]]
        for limit in [0.01, 0.03, 0.05]:
            candidates = ranking[mean_isolated[ranking] <= limit]
            if candidates.size:
                shortlist.append(candidates[0])
        for index in dict.fromkeys(shortlist):
            lower, upper, width = settings[index]
            print(f"{lower:6.3f} {upper:6.3f} {width:6.3f} {mean_error[index]:12.2%} {mean_isolated[index]:10.2%}")


if __name__ == "__main__":
    main()
