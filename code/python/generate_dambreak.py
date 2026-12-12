import argparse
import math
from pathlib import Path


def water_column(count):
    width, height = 0.1461, 0.292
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
    args = parser.parse_args()
    if args.points < 4:
        parser.error("The rectangular water column requires at least four points")
    directory = Path(__file__).resolve().parents[1] / "cases" / "damBreak"
    directory.mkdir(parents=True, exist_ok=True)
    write_geometry(directory / f"water_{args.points}.mesh", *water_column(args.points))
    walls = [(0, 0.584), (0, 0), (0.292, 0), (0.292, 0.048),
             (0.316, 0.048), (0.316, 0), (0.584, 0), (0.584, 0.584)]
    write_geometry(directory / "tank.boundary", walls,
                   [(index, index + 1) for index in range(len(walls) - 1)])


if __name__ == "__main__":
    main()
