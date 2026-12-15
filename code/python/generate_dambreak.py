import argparse
import math
from pathlib import Path


WIDTH, HEIGHT = 0.1461, 0.292


def water_column(count):
    width, height = WIDTH, HEIGHT
    rows = min(count // 2, round(math.sqrt(count * height / width)))
    points = []
    triangles = []
    for row in range(rows):
        start = len(points)
        columns = (row + 1) * count // rows - start
        for column in range(columns):
            points.append((width * column / (columns - 1), height * row / (rows - 1)))
        if row:
            lower, upper = previous, start
            while lower < start - 1 or upper < len(points) - 1:
                if upper == len(points) - 1 or (
                    lower < start - 1 and points[lower + 1][0] <= points[upper + 1][0]
                ):
                    triangles.append((lower, lower + 1, upper))
                    lower += 1
                else:
                    triangles.append((lower, upper + 1, upper))
                    upper += 1
        previous = start
    return points, triangles


def graded_water_column(count, ratio, length):
    """Match the relative spacing in update_size_field at fixed point count."""
    import numpy as np
    from scipy.spatial import Delaunay, cKDTree

    width, height = WIDTH, HEIGHT
    corners = np.array([[0., 0.], [width, 0.], [width, height], [0., height], [0., 0.]])

    slope = float(f"{ratio - 1:.15g}")

    def spacing(points):
        # The bottom and left edges touch the tank. Only the top and right are free.
        distance = np.minimum(width - points[:, 0], height - points[:, 1])
        return 1 + slope * np.minimum(distance / length, 1.)

    # Equal steps in the integral of 1/h give shorter edges near the surface.
    sides = []
    for a, b in zip(corners, corners[1:]):
        line = np.linspace(a, b, 5001)
        midpoints = (line[1:] + line[:-1]) / 2
        steps = np.linalg.norm(np.diff(line, axis=0), axis=1) / spacing(midpoints)
        sides.append((a, b, np.r_[0., np.cumsum(steps)]))

    def perimeter(scale):
        edges = []
        for a, b, arc in sides:
            segments = max(1, round(arc[-1] / scale))
            targets = np.linspace(0, arc[-1], segments, endpoint=False)
            t = np.interp(targets, arc, np.linspace(0, 1, len(arc)))
            edges.append(a + (b - a) * t[:, None])
        return np.vstack(edges)

    # Estimate the scale from triangular packing, counting boundary cells by half.
    rng = np.random.default_rng(42)
    samples = rng.random((max(100000, 22 * count), 2)) * [width, height]
    weighted_area = width * height * np.mean(spacing(samples[:100000]) ** -2)
    scale = math.sqrt(weighted_area / (0.8660254 * count))
    for _ in range(6):
        boundary_count = min(len(perimeter(scale)), count)
        scale = math.sqrt(weighted_area / (0.8660254 * (count - boundary_count / 2)))
    border = perimeter(scale)
    while len(border) > count:
        scale *= 1.05
        border = perimeter(scale)

    # Fill the largest remaining gaps relative to the local target spacing.
    fixed = len(border)
    points = np.empty((count, 2))
    points[:fixed] = border
    candidates = samples[:22 * count]
    weights = spacing(candidates)
    gaps = cKDTree(border).query(candidates)[0] / weights
    for i in range(fixed, count):
        points[i] = candidates[gaps.argmax()]
        gaps = np.minimum(gaps, np.hypot(*(candidates - points[i]).T) / weights)

    # Relax close pairs while keeping the perimeter fixed.
    for _ in range(320):
        pairs = cKDTree(points).query_pairs(scale * ratio * 1.1, output_type="ndarray")
        i, j = pairs.T
        offsets = points[i] - points[j]
        distances = np.linalg.norm(offsets, axis=1)
        target = scale * spacing((points[i] + points[j]) / 2)
        forces = offsets * np.maximum(1.09 * target / distances - 1, 0)[:, None]
        delta = np.zeros_like(points)
        np.add.at(delta, i, forces)
        np.add.at(delta, j, -forces)
        moved = points[fixed:] + 0.22 * delta[fixed:]
        inside = ((moved > 0) & (moved < [width, height])).all(axis=1)
        points[fixed:] = np.where(inside[:, None], moved, points[fixed:])

    # Triangulate the exact coordinates that will be written to disk.
    points = points[np.lexsort((points[:, 0], points[:, 1]))]
    points = np.array([[float(f"{v:.15g}") for v in row] for row in points])
    triangles = Delaunay(points).simplices
    if len(triangles) != 2 * count - 2 - fixed:
        raise ValueError("Degenerate mesh. Try a smaller spacing ratio or a longer transition.")
    return points, triangles


def write_geometry(path, points, elements):
    with path.open("w", encoding="ascii") as output:
        print(len(points), len(elements), file=output)
        for horizontal, vertical in points:
            print(f"{horizontal:.15g} {vertical:.15g}", file=output)
        for element in elements:
            print(*element, file=output)
    print(f"{path} ({len(points)} nodes, {len(elements)} elements)")


def main():
    parser = argparse.ArgumentParser(description="Generate the 2D PFEM damBreak case in metres")
    parser.add_argument("-n", "--points", type=int, default=1000)
    parser.add_argument("--coarsening", nargs="?", const=1.6, type=float, metavar="RATIO",
                        help="Grade the mesh from the free surface to the bulk (h_max/h_min, "
                             "default 1.6 when enabled). Requires NumPy and SciPy.")
    parser.add_argument("--transition-length", type=float, metavar="L",
                        help="Distance in metres to reach bulk spacing (default 0.1).")
    args = parser.parse_args()
    if args.points < 4:
        parser.error("The rectangular water column requires at least four points")
    directory = Path(__file__).resolve().parents[1] / "cases" / "damBreak"
    directory.mkdir(parents=True, exist_ok=True)
    if args.coarsening is None:
        if args.transition_length is not None:
            parser.error("--transition-length requires --coarsening")
        mesh = water_column(args.points)
        suffix = ""
    else:
        ratio = args.coarsening
        length = 0.1 if args.transition_length is None else args.transition_length
        if not math.isfinite(ratio) or ratio < 1:
            parser.error("--coarsening must be finite and at least 1")
        if not math.isfinite(length) or length <= 0:
            parser.error("--transition-length must be finite and positive")
        try:
            mesh = graded_water_column(args.points, ratio, length)
        except ImportError:
            parser.error("Install the graded mesh dependencies with python -m pip install numpy scipy")
        except ValueError as error:
            parser.error(str(error))
        suffix = "_free_surface"
        if (ratio, length) != (1.6, 0.1):
            suffix += f"_r{ratio}_L{length}"
    write_geometry(directory / f"water_{args.points}{suffix}.mesh", *mesh)
    walls = [(0, 0.584), (0, 0), (0.292, 0), (0.292, 0.048),
             (0.316, 0.048), (0.316, 0), (0.584, 0), (0.584, 0.584)]
    #walls = [(0, 0.584), (0, 0), (0.584, 0), (0.584, 0.584)]
    write_geometry(directory / "tank.boundary", walls,
                   [(index, index + 1) for index in range(len(walls) - 1)])


if __name__ == "__main__":
    main()
