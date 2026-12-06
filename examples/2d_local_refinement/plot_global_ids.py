#!/usr/bin/env python3
"""Plot the unified Tecplot mesh and annotate every cell with its global ID.

The input is the BLOCK-packed FEQUADRILATERAL file produced by WriteTecplot
with metadata enabled (defaults to the compact documentation mesh).
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection


def read_tecplot_mesh(filename: Path):
    lines = filename.read_text(encoding="utf-8").splitlines()
    zone_index = next((i for i, line in enumerate(lines) if line.lstrip().startswith("ZONE")), None)
    if zone_index is None:
        raise ValueError("No ZONE declaration found in the Tecplot file.")

    zone = lines[zone_index]
    n_match = re.search(r"\bN\s*=\s*(\d+)", zone, re.IGNORECASE)
    e_match = re.search(r"\bE\s*=\s*(\d+)", zone, re.IGNORECASE)
    if not n_match or not e_match:
        raise ValueError("Could not read N and E from the Tecplot ZONE declaration.")
    nnode, nelement = int(n_match.group(1)), int(e_match.group(1))

    values = []
    for line in lines[zone_index + 1:]:
        values.extend(float(token) for token in line.split())
    expected = 2 * nnode + 3 * nelement + 4 * nelement
    if len(values) != expected:
        raise ValueError(
            f"Unexpected data length: expected {expected} values, found {len(values)}. "
            "Use the metadata-enabled mesh.plt file."
        )

    data = np.asarray(values, dtype=float)
    cursor = 0
    x = data[cursor:cursor + nnode]; cursor += nnode
    y = data[cursor:cursor + nnode]; cursor += nnode
    cursor += 2 * nelement  # block IDs and refinement levels
    global_ids = data[cursor:cursor + nelement].astype(int); cursor += nelement
    connectivity = data[cursor:cursor + 4 * nelement].astype(int).reshape(nelement, 4)

    nodes = np.column_stack((x, y))
    polygons = nodes[connectivity - 1]
    centers = polygons.mean(axis=1)
    return polygons, centers, global_ids


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, default=Path("results/visualization_mesh.plt"))
    parser.add_argument("output", nargs="?", type=Path, default=Path("results/compact_mesh_global_cell_ids.png"))
    parser.add_argument("--font-size", type=float, default=9.0,
                        help="Cell-ID label size in points (default: 9.0).")
    args = parser.parse_args()

    polygons, centers, global_ids = read_tecplot_mesh(args.input)
    args.output.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(14, 7), constrained_layout=True)
    mesh = PolyCollection(
        polygons, facecolors="white", edgecolors="black",
        linewidths=0.8, antialiased=True
    )
    ax.add_collection(mesh)

    for (cx, cy), gid in zip(centers, global_ids):
        ax.text(cx, cy, str(gid), ha="center", va="center",
                fontsize=args.font_size, color="darkred")

    all_nodes = polygons.reshape(-1, 2)
    xmin, ymin = all_nodes.min(axis=0)
    xmax, ymax = all_nodes.max(axis=0)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"2D locally refined Cartesian mesh: global cell IDs ({len(global_ids)} cells)")
    ax.grid(False)

    fig.savefig(args.output, dpi=500, bbox_inches="tight")
    plt.close(fig)
    print(f"Plotted {len(global_ids)} cell IDs.")
    print(f"Image written to: {args.output}")


if __name__ == "__main__":
    main()
