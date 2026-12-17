"""Convert PFEM .boundary segments to static ParaView PolyData in the XY plane."""
import argparse
from pathlib import Path
import xml.etree.ElementTree as ET


def convert(path):
    if path.suffix.lower() != ".boundary":
        raise ValueError(f"{path}: expected a .boundary file")
    with path.open(encoding="utf-8-sig") as source:
        n, m = map(int, source.readline().split())
        points = [tuple(map(float, source.readline().split())) for _ in range(n)]
        lines = [tuple(map(int, source.readline().split())) for _ in range(m)]
        if n < 2 or m < 1 or source.read().strip() or any(len(p) != 2 for p in points):
            raise ValueError(f"{path}: invalid point or segment count")
        for a, b in lines:
            if not (0 <= a < n and 0 <= b < n and a != b):
                raise ValueError(f"{path}: invalid edge {a} {b}")

    root = ET.Element("VTKFile", type="PolyData", version="0.1", byte_order="LittleEndian")
    piece = ET.SubElement(ET.SubElement(root, "PolyData"), "Piece",
                          NumberOfPoints=str(n), NumberOfLines=str(m), NumberOfVerts="0",
                          NumberOfStrips="0", NumberOfPolys="0")
    xyz = ET.SubElement(piece, "Points")
    ET.SubElement(xyz, "DataArray", type="Float64", NumberOfComponents="3",
                  format="ascii").text = "\n".join(f"{x} {y} 0" for x, y in points)
    edges = ET.SubElement(piece, "Lines")
    for name, values in (("connectivity", (v for edge in lines for v in edge)),
                         ("offsets", range(2, 2 * m + 1, 2))):
        ET.SubElement(edges, "DataArray", type="Int64", Name=name,
                      format="ascii").text = " ".join(map(str, values))
    output = path.with_suffix(".vtp")
    ET.ElementTree(root).write(output, encoding="utf-8", xml_declaration=True)
    print(f"{output} ({n} points, {m} lines)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path)
    for file in parser.parse_args().files:
        convert(file)
