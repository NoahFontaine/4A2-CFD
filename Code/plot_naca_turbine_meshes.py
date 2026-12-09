#!/usr/bin/env python3
"""Plot full-domain and near-body mesh views for the NACA and turbine C cases.

Run from any directory:
    python Code/plot_naca_turbine_meshes.py

The four plots are saved beside their coordinate files. Use --naca and
--turbine-c to select different coordinate files.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np

from routines import read_case_naca


BLOCK_COLORS = ("#176b87", "#d27a28", "#36836d", "#8b5a9f", "#be5961")


def load_mesh(coordinate_file: Path) -> dict:
    if not coordinate_file.is_file():
        raise FileNotFoundError(f"Mesh coordinate file not found: {coordinate_file}")

    mesh = read_case_naca(str(coordinate_file))
    if not mesh["x"] or len(mesh["x"]) != len(mesh["y"]):
        raise ValueError(f"Mesh file contains no usable blocks: {coordinate_file}")
    if len(mesh["x"]) > len(BLOCK_COLORS):
        raise ValueError(
            f"{coordinate_file} has {len(mesh['x'])} blocks, but only "
            f"{len(BLOCK_COLORS)} block colors are defined"
        )
    if not np.any(mesh["wall"][0]):
        raise ValueError(f"No airfoil/blade wall is marked in {coordinate_file}")

    return mesh


def add_mesh_lines(axis, mesh: dict, linewidth: float) -> None:
    for block_index, (x, y) in enumerate(zip(mesh["x"], mesh["y"])):
        segments = [
            np.column_stack((x[:, j], y[:, j]))
            for j in range(x.shape[1])
        ]
        segments.extend(
            np.column_stack((x[i, :], y[i, :]))
            for i in range(x.shape[0])
        )
        axis.add_collection(
            LineCollection(
                segments,
                colors=BLOCK_COLORS[block_index],
                linewidths=linewidth,
                alpha=0.82,
                zorder=2,
            )
        )

    first_x = mesh["x"][0]
    first_y = mesh["y"][0]
    wall = mesh["wall"][0]
    axis.plot(
        first_x[wall],
        first_y[wall],
        color="#161616",
        linewidth=1.35,
        zorder=4,
    )


def set_mesh_limits(axis, mesh: dict, detail: bool) -> None:
    if detail:
        x = mesh["x"][0]
        y = mesh["y"][0]
    else:
        x = np.concatenate([block.ravel() for block in mesh["x"]])
        y = np.concatenate([block.ravel() for block in mesh["y"]])

    x_min, x_max = float(np.nanmin(x)), float(np.nanmax(x))
    y_min, y_max = float(np.nanmin(y)), float(np.nanmax(y))
    x_padding = 0.05 * (x_max - x_min)
    y_padding = 0.05 * (y_max - y_min)
    axis.set_xlim(x_min - x_padding, x_max + x_padding)
    axis.set_ylim(y_min - y_padding, y_max + y_padding)


def plot_case(case_name: str, title: str, coordinate_file: Path) -> tuple[Path, Path]:
    mesh = load_mesh(coordinate_file)
    wall_label = "Airfoil" if case_name == "naca" else "Turbine blade"
    output_files = []
    legend_handles = [
        Line2D([0], [0], color=color, linewidth=1.8, label=f"Block {index + 1}")
        for index, color in enumerate(BLOCK_COLORS[: len(mesh["x"])])
    ]
    legend_handles.append(
        Line2D(
            [0],
            [0],
            color="#161616",
            linewidth=1.5,
            label=wall_label,
        )
    )

    for detail, panel_title, suffix in (
        (False, "Full computational domain", "full"),
        (True, "Near-body detail", "detail"),
    ):
        figure, axis = plt.subplots(figsize=(6, 5.4))
        figure.patch.set_facecolor("white")
        axis.set_facecolor("white")
        add_mesh_lines(axis, mesh, linewidth=0.42 if not detail else 0.58)
        set_mesh_limits(axis, mesh, detail)
        axis.set_aspect("equal", adjustable="box")
        axis.set_title(panel_title, fontsize=12)
        axis.set_xlabel("x / m")
        axis.set_ylabel("y / m")
        axis.grid(True, color="#d9e0e6", linewidth=0.55, alpha=0.7)
        axis.set_axisbelow(True)
        axis.tick_params(direction="in", colors="#334155")
        for spine in axis.spines.values():
            spine.set_color("#94a3b8")

        figure.suptitle(title, fontsize=16, y=0.98)
        figure.legend(
            handles=legend_handles,
            loc="lower center",
            ncol=len(legend_handles),
            frameon=False,
            bbox_to_anchor=(0.5, 0.01),
        )
        figure.tight_layout(rect=(0, 0.08, 1, 0.93))

        output_file = coordinate_file.parent / f"mesh_plot_{case_name}_{suffix}.png"
        figure.savefig(
            output_file,
            dpi=300,
            bbox_inches="tight",
            facecolor="white",
        )
        plt.close(figure)
        output_files.append(output_file)

    return output_files[0], output_files[1]


def main() -> None:
    repository_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--naca",
        type=Path,
        default=repository_root / "Cases/Extension C/out_coord_naca.bin",
        help="NACA coordinate file",
    )
    parser.add_argument(
        "--turbine-c",
        type=Path,
        default=(
            repository_root
            / "Cases/Extension C/turbine/out_coord_turbine_c.bin"
        ),
        help="turbine C coordinate file",
    )
    args = parser.parse_args()

    for case_name, title, coordinate_file in (
        ("naca", "NACA airfoil mesh", args.naca),
        ("turbine_c", "Turbine C mesh", args.turbine_c),
    ):
        for output_file in plot_case(case_name, title, coordinate_file):
            print(f"Saved mesh plot to {output_file}")


if __name__ == "__main__":
    main()
