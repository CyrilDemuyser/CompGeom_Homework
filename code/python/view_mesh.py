"""Display a .mesh, a .boundary, or both in the same coordinate system."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection


def read_geometry(path):
    arity = {".mesh": 3, ".boundary": 2}.get(path.suffix.lower())
    if arity is None:
        raise ValueError(f"{path}: extension attendue .mesh ou .boundary")

    with path.open(encoding="utf-8-sig") as file:
        n, m = map(int, file.readline().split())
        if n < 1 or m < 0:
            raise ValueError(f"{path}: nombre de points ou d'éléments invalide")
        xy = np.loadtxt(file, max_rows=n, ndmin=2)
        elements = np.loadtxt(file, dtype=int, ndmin=2) if m else np.empty((0, arity), int)

    if xy.shape != (n, 2) or elements.shape != (m, arity):
        raise ValueError(f"{path}: dimensions incompatibles avec l'en-tête")
    if not np.isfinite(xy).all() or np.any((elements < 0) | (elements >= n)):
        raise ValueError(f"{path}: coordonnées ou indices invalides")
    return xy, elements


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path, help="Fichiers à superposer")
    parser.add_argument("--save", type=Path, help="Enregistrer la figure au lieu de l'afficher")
    args = parser.parse_args()
    fig, ax = plt.subplots(figsize=(8, 7), layout="constrained")

    for path in args.files:
        try:
            xy, elements = read_geometry(path)
        except (OSError, ValueError) as error:
            parser.error(str(error))

        if elements.shape[1] == 3:
            label = f"{path.name} · {len(xy)} nœuds, {len(elements)} triangles"
            if len(elements):
                ax.triplot(*xy.T, triangles=elements, color="#3789b2", lw=0.65)
            ax.scatter(*xy.T, s=5, color="#10466b", label=label, zorder=2)
        else:
            label = f"{path.name} · {len(elements)} arêtes"
            ax.add_collection(LineCollection(xy[elements], colors="#cc481f", linewidths=2.5,
                                             label=label, zorder=3))
            ax.scatter(*xy.T, s=18, color="#cc481f", zorder=4)

    ax.set_aspect("equal", adjustable="box")
    ax.set(xlabel="x (m)", ylabel="y (m)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), frameon=False)
    if args.save:
        fig.savefig(args.save, dpi=180)
    else:
        plt.show()


if __name__ == "__main__":
    main()
