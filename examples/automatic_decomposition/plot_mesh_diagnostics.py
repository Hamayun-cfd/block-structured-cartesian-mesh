#!/usr/bin/env python3
"""Visualize an automatically generated 2D block mesh and report diagnostics.

Input: metadata-enabled Tecplot FEQUADRILATERAL output from WriteTecplot.
Outputs: a refinement-level plot and a plain-text block/mesh diagnostic report.
"""
from __future__ import annotations

import argparse
import re
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import numpy as np


def read_tecplot_mesh(filename: Path):
    lines = filename.read_text(encoding="utf-8").splitlines()
    zone_index = next(
        (i for i, line in enumerate(lines) if line.lstrip().upper().startswith("ZONE")),
        None,
    )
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
            "The input must contain X, Y, Block_ID, Refinement_Level, Global_Cell_ID "
            "and quadrilateral connectivity."
        )

    data = np.asarray(values, dtype=float)
    cursor = 0
    x = data[cursor:cursor + nnode]; cursor += nnode
    y = data[cursor:cursor + nnode]; cursor += nnode
    block_ids = data[cursor:cursor + nelement].astype(int); cursor += nelement
    levels = data[cursor:cursor + nelement].astype(int); cursor += nelement
    global_ids = data[cursor:cursor + nelement].astype(int); cursor += nelement
    connectivity = data[cursor:cursor + 4 * nelement].astype(int).reshape(nelement, 4)

    nodes = np.column_stack((x, y))
    polygons = nodes[connectivity - 1]
    centers = polygons.mean(axis=1)
    signed_areas = 0.5 * np.sum(
        polygons[:, :, 0] * np.roll(polygons[:, :, 1], -1, axis=1)
        - np.roll(polygons[:, :, 0], -1, axis=1) * polygons[:, :, 1],
        axis=1,
    )
    areas = np.abs(signed_areas)
    return nodes, polygons, centers, areas, block_ids, levels, global_ids


def build_diagnostics(nodes, polygons, areas, block_ids, levels, global_ids):
    lines = []
    xmin, ymin = nodes.min(axis=0)
    xmax, ymax = nodes.max(axis=0)
    domain_area = (xmax - xmin) * (ymax - ymin)
    mesh_area = float(areas.sum())
    scale = max(1.0, abs(xmin), abs(xmax), abs(ymin), abs(ymax))
    tol = 1.0e-10 * scale

    lines.append("AUTOMATIC BLOCK-DECOMPOSITION DIAGNOSTICS")
    lines.append("=" * 48)
    lines.append(f"Domain bounds: x=[{xmin:.12g}, {xmax:.12g}], y=[{ymin:.12g}, {ymax:.12g}]")
    lines.append(f"Unique mesh nodes: {len(nodes)}")
    lines.append(f"Active leaf cells: {len(polygons)}")
    lines.append(f"Blocks: {len(np.unique(block_ids))}")
    lines.append(f"Refinement levels: {', '.join(map(str, sorted(np.unique(levels))))}")
    lines.append(f"Domain area: {domain_area:.12g}")
    lines.append(f"Sum of cell areas: {mesh_area:.12g}")
    lines.append(f"Area difference: {abs(domain_area - mesh_area):.6e}")
    lines.append(f"Area coverage check: {'PASS' if abs(domain_area - mesh_area) <= tol * max(1.0, domain_area) else 'CHECK'}")
    lines.append("")
    lines.append("CELL COUNTS BY REFINEMENT LEVEL")
    lines.append("-" * 48)
    for level in sorted(np.unique(levels)):
        mask = levels == level
        lines.append(
            f"Level {level}: {int(mask.sum())} cells, "
            f"area={float(areas[mask].sum()):.12g}, "
            f"cell-area range=[{areas[mask].min():.12g}, {areas[mask].max():.12g}]"
        )

    lines.append("")
    lines.append("BLOCK-BY-BLOCK SUMMARY")
    lines.append("-" * 100)
    lines.append(
        "Block  Level  Cells  x-min       x-max       y-min       y-max       "
        "dx          dy          Global-ID range"
    )
    lines.append("-" * 100)
    for bid in sorted(np.unique(block_ids)):
        mask = block_ids == bid
        block_polys = polygons[mask]
        coords = block_polys.reshape(-1, 2)
        bxmin, bymin = coords.min(axis=0)
        bxmax, bymax = coords.max(axis=0)
        cell_areas = areas[mask]
        dx_values = np.unique(np.round(block_polys[:, :, 0].max(axis=1) -
                                        block_polys[:, :, 0].min(axis=1), 12))
        dy_values = np.unique(np.round(block_polys[:, :, 1].max(axis=1) -
                                        block_polys[:, :, 1].min(axis=1), 12))
        ids = global_ids[mask]
        level_values = np.unique(levels[mask])
        if len(level_values) != 1:
            raise ValueError(f"Block {bid} contains cells from multiple refinement levels.")
        lines.append(
            f"{bid:5d}  {level_values[0]:5d}  {int(mask.sum()):5d}  "
            f"{bxmin:10.5f}  {bxmax:10.5f}  {bymin:10.5f}  {bymax:10.5f}  "
            f"{dx_values.min():10.5f}  {dy_values.min():10.5f}  "
            f"{ids.min()}-{ids.max()}"
        )

    lines.append("")
    lines.append("CELL-GEOMETRY CHECKS")
    lines.append("-" * 48)
    lines.append(f"Minimum cell area: {areas.min():.12g}")
    lines.append(f"Maximum cell area: {areas.max():.12g}")
    lines.append(f"Non-positive cell areas: {int(np.count_nonzero(areas <= 0.0))}")
    lines.append(f"Unique global cell IDs: {len(np.unique(global_ids))}")
    lines.append(
        "Global-ID uniqueness check: "
        + ("PASS" if len(np.unique(global_ids)) == len(global_ids) else "FAIL")
    )
    return "\n".join(lines) + "\n"


def plot_mesh(nodes, polygons, centers, block_ids, levels, output: Path, show_block_ids: bool, show_embedded_buffer_reference: bool = False):
    output.parent.mkdir(parents=True, exist_ok=True)
    unique_levels = sorted(np.unique(levels))
    cmap = plt.get_cmap("viridis", max(unique_levels) + 1)
    norm = matplotlib.colors.BoundaryNorm(
        np.arange(-0.5, max(unique_levels) + 1.5, 1.0), cmap.N
    )

    fig, ax = plt.subplots(figsize=(13, 7.5), constrained_layout=True)
    collection = PolyCollection(
        polygons,
        array=levels.astype(float),
        cmap=cmap,
        norm=norm,
        edgecolors="none",
        linewidths=0.0,
        antialiased=True,
        zorder=1,
    )
    ax.add_collection(collection)

    # Draw refined-level grid lines first, then level-0 lines in red.
    # Drawing level 0 last keeps its grid visible at coarse/fine interfaces.
    refined_segments = [
        np.stack((polygon, np.roll(polygon, -1, axis=0)), axis=1)
        for polygon, level in zip(polygons, levels)
        if level != 0
    ]
    level_zero_segments = [
        np.stack((polygon, np.roll(polygon, -1, axis=0)), axis=1)
        for polygon, level in zip(polygons, levels)
        if level == 0
    ]
    if refined_segments:
        ax.add_collection(
            LineCollection(
                np.concatenate(refined_segments, axis=0),
                colors="0.25",
                linewidths=0.28,
                zorder=2,
            )
        )
    if level_zero_segments:
        ax.add_collection(
            LineCollection(
                np.concatenate(level_zero_segments, axis=0),
                colors="red",
                linewidths=0.65,
                zorder=3,
            )
        )

    # Each generated block is rectangular; draw its perimeter independently
    # so coarse/fine block boundaries remain visible over cell edges.
    for bid in sorted(np.unique(block_ids)):
        mask = block_ids == bid
        coords = polygons[mask].reshape(-1, 2)
        bxmin, bymin = coords.min(axis=0)
        bxmax, bymax = coords.max(axis=0)
        ax.add_patch(
            Rectangle(
                (bxmin, bymin), bxmax - bxmin, bymax - bymin,
                fill=False, edgecolor="black", linewidth=1.8, zorder=4
            )
        )
        if show_block_ids:
            ax.text(
                0.5 * (bxmin + bxmax), 0.5 * (bymin + bymax), f"B{bid}",
                ha="center", va="center", fontsize=9, weight="bold",
                color="black", bbox={"facecolor": "white", "alpha": 0.72, "edgecolor": "none"},
                zorder=5,
            )

    if show_embedded_buffer_reference:
        # Reference geometry for the embedded-coarse-patch regression case.
        # Orange outlines mark the four expected one-base-cell buffer strips.
        buffer_rectangles = [
            (1.0, 2.0, 2.0, 4.0),
            (6.0, 2.0, 1.0, 4.0),
            (2.0, 1.0, 4.0, 1.0),
            (2.0, 6.0, 4.0, 1.0),
        ]
        for x0, y0, width, height in buffer_rectangles:
            ax.add_patch(
                Rectangle(
                    (x0, y0), width, height, fill=False,
                    edgecolor="darkorange", linewidth=2.0,
                    linestyle="--", zorder=7,
                )
            )
        # Black dashed: prescribed level-2 patch. Black dotted: embedded
        # level-1 patch. The four orange rectangles exclude diagonal corners.
        ax.add_patch(
            Rectangle(
                (2.0, 2.0), 4.0, 4.0, fill=False,
                edgecolor="black", linewidth=1.8,
                linestyle="--", zorder=7,
            )
        )
        ax.add_patch(
            Rectangle(
                (3.0, 3.0), 2.0, 2.0, fill=False,
                edgecolor="black", linewidth=1.8,
                linestyle=":", zorder=7,
            )
        )
        ax.legend(
            handles=[
                Line2D([0], [0], color="darkorange", linewidth=2.0,
                       linestyle="--", label="Expected one-cell buffer"),
                Line2D([0], [0], color="black", linewidth=1.8,
                       linestyle="--", label="Prescribed level-2 region"),
                Line2D([0], [0], color="black", linewidth=1.8,
                       linestyle=":", label="Embedded level-1 region"),
            ],
            loc="upper right", framealpha=0.95,
        )

    colorbar = fig.colorbar(collection, ax=ax, ticks=unique_levels, shrink=0.88)
    colorbar.set_label("Refinement level")
    xmin, ymin = nodes.min(axis=0)
    xmax, ymax = nodes.max(axis=0)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(
        f"Automatically generated block-structured mesh "
        f"({len(polygons)} active cells, {len(np.unique(block_ids))} blocks)"
    )
    ax.grid(False)
    fig.savefig(output, dpi=350, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, default=Path("results/automatic_mesh.plt"))
    parser.add_argument(
        "output", nargs="?", type=Path,
        default=Path("results/automatic_mesh_refinement.png")
    )
    parser.add_argument(
        "--report", type=Path, default=Path("results/automatic_mesh_diagnostics.txt")
    )
    parser.add_argument(
        "--no-block-ids", action="store_true",
        help="Do not annotate the centre of each block with its block ID."
    )
    parser.add_argument(
        "--show-embedded-buffer-reference", action="store_true",
        help="Overlay expected buffer strips and prescribed patch boundaries "
             "for the embedded-coarse-patch regression case."
    )
    args = parser.parse_args()

    nodes, polygons, centers, areas, block_ids, levels, global_ids = read_tecplot_mesh(args.input)
    plot_mesh(nodes, polygons, centers, block_ids, levels, args.output, not args.no_block_ids, args.show_embedded_buffer_reference)

    report = build_diagnostics(nodes, polygons, areas, block_ids, levels, global_ids)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(report, encoding="utf-8")
    print(report, end="")
    print(f"\nMesh visualization written to: {args.output}")
    print(f"Diagnostics written to: {args.report}")


if __name__ == "__main__":
    main()
