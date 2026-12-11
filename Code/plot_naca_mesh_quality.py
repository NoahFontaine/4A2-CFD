#!/usr/bin/env python3
"""Compare NACA mesh quality at different elliptic-smoothing sweep counts.

Run from the repository root:
    python Code/plot_naca_mesh_quality.py

The script saves three per-cell CDF plots, a leading-edge mesh quality view,
and a CSV of quality percentiles in Cases/naca_mesh_quality.
"""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm, PowerNorm
import numpy as np

from generate_case import gen_naca


DEFAULT_SWEEPS = (0, 10, 50, 200)
METRICS = ("skewness", "aspect_ratio", "growth_ratio")
METRIC_LABELS = {
    "skewness": "Skewness",
    "aspect_ratio": "Aspect ratio",
    "growth_ratio": "Cell growth ratio",
}


def _quad_metrics(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, ...]:
    """Return equiangular skewness, edge aspect ratio, and area for each quad."""
    vertices = (
        np.stack((x[:-1, :-1], y[:-1, :-1]), axis=-1),
        np.stack((x[1:, :-1], y[1:, :-1]), axis=-1),
        np.stack((x[1:, 1:], y[1:, 1:]), axis=-1),
        np.stack((x[:-1, 1:], y[:-1, 1:]), axis=-1),
    )
    edge_lengths = []
    angle_values = []
    for index, vertex in enumerate(vertices):
        following = vertices[(index + 1) % 4]
        previous = vertices[(index - 1) % 4]
        edge_lengths.append(np.hypot(*(following - vertex).transpose(2, 0, 1)))
        first = previous - vertex
        second = following - vertex
        denominator = np.linalg.norm(first, axis=-1) * np.linalg.norm(
            second, axis=-1
        )
        if np.any(denominator <= 0):
            raise ValueError("Mesh contains a cell with a zero-length edge")
        cosine = np.sum(first * second, axis=-1) / denominator
        angle_values.append(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))

    lengths = np.stack(edge_lengths)
    if np.any(~np.isfinite(lengths)) or np.any(lengths <= 0):
        raise ValueError("Mesh contains non-finite or zero-length cell edges")
    skewness = np.max(np.abs(np.stack(angle_values) - 90.0), axis=0) / 90.0
    aspect_ratio = np.max(lengths, axis=0) / np.min(lengths, axis=0)

    p0, p1, p2, p3 = vertices
    signed_area = 0.5 * (
        p0[..., 0] * p1[..., 1] - p1[..., 0] * p0[..., 1]
        + p1[..., 0] * p2[..., 1] - p2[..., 0] * p1[..., 1]
        + p2[..., 0] * p3[..., 1] - p3[..., 0] * p2[..., 1]
        + p3[..., 0] * p0[..., 1] - p0[..., 0] * p3[..., 1]
    )
    area = np.abs(signed_area)
    if np.any(~np.isfinite(area)) or np.any(area <= 0):
        raise ValueError("Mesh contains non-finite or zero-area cells")
    return skewness, aspect_ratio, area


def _cell_at_boundary_segment(
    block: int,
    i_a: int,
    j_a: int,
    i_b: int,
    j_b: int,
    cell_ids: list[np.ndarray],
) -> int:
    """Map two consecutive boundary nodes to their adjacent cell."""
    ni, nj = cell_ids[block].shape
    if j_a == j_b and abs(i_a - i_b) == 1:
        i_cell = min(i_a, i_b)
        j_cell = 0 if j_a == 0 else nj - 1
    elif i_a == i_b and abs(j_a - j_b) == 1:
        i_cell = 0 if i_a == 0 else ni - 1
        j_cell = min(j_a, j_b)
    else:
        raise ValueError("Mesh match contains a non-boundary or non-consecutive edge")
    return int(cell_ids[block][i_cell, j_cell])


def _cell_metrics(mesh: dict) -> dict[str, np.ndarray]:
    """Calculate cell metrics and adjacency-aware growth ratio for all blocks."""
    cell_ids = []
    cell_size = []
    metric_parts = {name: [] for name in METRICS}
    polygons = []

    for block, (x, y) in enumerate(zip(mesh["x"], mesh["y"])):
        skewness, aspect_ratio, area = _quad_metrics(x, y)
        shape = skewness.shape
        cell_ids.append(np.arange(skewness.size).reshape(shape) + sum(
            part.size for part in metric_parts["skewness"]
        ))
        cell_size.append(np.sqrt(area).ravel())
        metric_parts["skewness"].append(skewness.ravel())
        metric_parts["aspect_ratio"].append(aspect_ratio.ravel())
        polygons.extend(
            np.stack(
                (
                    np.stack((x[:-1, :-1], y[:-1, :-1]), axis=-1),
                    np.stack((x[1:, :-1], y[1:, :-1]), axis=-1),
                    np.stack((x[1:, 1:], y[1:, 1:]), axis=-1),
                    np.stack((x[:-1, 1:], y[:-1, 1:]), axis=-1),
                ),
                axis=-2,
            ).reshape(-1, 4, 2)
        )

    sizes = np.concatenate(cell_size)
    growth = np.ones(sizes.size, dtype=float)
    adjacent_pairs = []

    for ids in cell_ids:
        adjacent_pairs.extend(
            zip(ids[:-1, :].ravel(), ids[1:, :].ravel())
        )
        adjacent_pairs.extend(
            zip(ids[:, :-1].ravel(), ids[:, 1:].ravel())
        )

    for patch in mesh["match"]:
        block_a, block_b = int(patch["n_1"]) - 1, int(patch["n_2"]) - 1
        indices = [
            np.asarray(patch[key], dtype=int) - 1
            for key in ("i_1", "j_1", "i_2", "j_2")
        ]
        i_a, j_a, i_b, j_b = indices
        for k in range(len(i_a) - 1):
            cell_a = _cell_at_boundary_segment(
                block_a, i_a[k], j_a[k], i_a[k + 1], j_a[k + 1], cell_ids
            )
            cell_b = _cell_at_boundary_segment(
                block_b, i_b[k], j_b[k], i_b[k + 1], j_b[k + 1], cell_ids
            )
            adjacent_pairs.append((cell_a, cell_b))

    for cell_a, cell_b in adjacent_pairs:
        ratio = max(sizes[cell_a] / sizes[cell_b], sizes[cell_b] / sizes[cell_a])
        growth[cell_a] = max(growth[cell_a], ratio)
        growth[cell_b] = max(growth[cell_b], ratio)

    metric_parts["growth_ratio"] = [growth]
    return {
        **{name: np.concatenate(parts) for name, parts in metric_parts.items()},
        "polygons": np.asarray(polygons),
        "x": np.concatenate([block.ravel() for block in mesh["x"]]),
        "y": np.concatenate([block.ravel() for block in mesh["y"]]),
        "wall_x": mesh["x"][0][np.asarray(mesh["wall"][0], dtype=bool)],
        "wall_y": mesh["y"][0][np.asarray(mesh["wall"][0], dtype=bool)],
    }


def _make_cdf_plots(results: dict[int, dict], output_dir: Path) -> None:
    for metric in METRICS:
        figure, axis = plt.subplots(figsize=(7.2, 5.2))
        for sweeps, data in results.items():
            values = np.sort(data[metric])
            cdf = np.arange(1, values.size + 1) / values.size
            axis.plot(values, cdf, linewidth=1.8, label=f"{sweeps} sweeps")
        if metric == "aspect_ratio":
            axis.set_xscale("log")
        axis.set_ylim(0, 1)
        axis.set_xlabel(METRIC_LABELS[metric])
        axis.set_ylabel("Fraction of cells")
        axis.grid(True, which="both", alpha=0.3)
        axis.legend()
        figure.tight_layout()
        output_file = output_dir / f"naca_{metric}_cdf.png"
        figure.savefig(output_file, dpi=220)
        plt.close(figure)
        print(f"Saved {output_file}")


def _make_mesh_plots(
    results: dict[int, dict], output_dir: Path, metric: str
) -> None:
    values = np.concatenate([data[metric] for data in results.values()])
    if metric == "skewness":
        norm = PowerNorm(gamma=0.6, vmin=0.0, vmax=1.0)
    else:
        minimum = float(np.min(values))
        maximum = float(np.max(values))
        if maximum <= minimum:
            maximum = minimum * 1.01
        norm = LogNorm(vmin=minimum, vmax=maximum)

    columns = len(results)
    rows = (len(results) + columns - 1) // columns
    figure, axes = plt.subplots(
        rows, columns, figsize=(4.8 * columns, 4.5 * rows),
        squeeze=False
    )
    figure.subplots_adjust(
        left=0.08,
        right=0.88,
        bottom=0.22 if rows == 1 else 0.10,
        top=0.98,
        wspace=0.08,
        hspace=0.38,
    )
    for axis, (sweeps, data) in zip(axes.flat, results.items()):
        collection = PolyCollection(
            data["polygons"],
            array=data[metric],
            cmap="turbo",
            norm=norm,
            edgecolors="#263746",
            linewidths=0.18,
        )
        axis.add_collection(collection)
        axis.plot(data["wall_x"], data["wall_y"], color="#17212b", linewidth=0.7)
        chord = float(np.ptp(data["wall_x"]))
        leading_edge = int(np.argmin(data["wall_x"]))
        leading_x = float(data["wall_x"][leading_edge])
        leading_y = float(data["wall_y"][leading_edge])
        axis.set_xlim(leading_x - 0.32 * chord, leading_x + 0.12 * chord)
        axis.set_ylim(leading_y - 0.28 * chord, leading_y + 0.28 * chord)
        axis.set_aspect("equal", adjustable="box")
        axis.set_xlabel(f"x / m\nnsmooth = {sweeps}")
        axis.set_ylabel("y / m")

    for axis in list(axes.flat)[len(results):]:
        axis.set_visible(False)
    figure.colorbar(
        collection,
        ax=list(axes.flat)[:len(results)],
        label=METRIC_LABELS[metric],
        fraction=0.035,
        pad=0.02,
    )
    output_file = output_dir / f"naca_mesh_quality_{metric}_detail.png"
    figure.savefig(output_file, dpi=220)
    plt.close(figure)
    print(f"Saved {output_file}")


def _write_summary(results: dict[int, dict], output_file: Path) -> None:
    with output_file.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("nsmooth", "metric", "cell_count", "p50", "p95", "maximum"))
        for sweeps, data in results.items():
            for metric in METRICS:
                values = data[metric]
                writer.writerow(
                    (
                        sweeps,
                        metric,
                        values.size,
                        f"{np.percentile(values, 50):.8g}",
                        f"{np.percentile(values, 95):.8g}",
                        f"{np.max(values):.8g}",
                    )
                )


def main() -> None:
    repository_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--nsmooth",
        nargs="+",
        type=int,
        default=DEFAULT_SWEEPS,
        help="Elliptic smoothing sweeps to compare (default: 0 10 50 200)",
    )
    parser.add_argument(
        "--alpha",
        type=float,
        default=0.0,
        help="NACA angle of attack in degrees",
    )
    parser.add_argument(
        "--mesh-metric",
        choices=METRICS,
        default="skewness",
        help="Quality metric used to color mesh cells",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=repository_root / "Cases/naca_mesh_quality",
        help="Directory for plots and CSV summary",
    )
    args = parser.parse_args()
    if any(value < 0 for value in args.nsmooth):
        parser.error("--nsmooth values must be non-negative")
    if len(set(args.nsmooth)) != len(args.nsmooth):
        parser.error("--nsmooth values must be unique")
    if not np.isfinite(args.alpha):
        parser.error("--alpha must be finite")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    results = {}
    for sweeps in args.nsmooth:
        print(f"Generating NACA mesh with {sweeps} smoothing sweeps")
        _, _, mesh = gen_naca("naca", args.alpha, nsmooth=sweeps)
        results[sweeps] = _cell_metrics(mesh)

    _make_cdf_plots(results, args.output_dir)
    _make_mesh_plots(results, args.output_dir, args.mesh_metric)
    summary_file = args.output_dir / "naca_mesh_quality_summary.csv"
    _write_summary(results, summary_file)
    print(f"Saved {summary_file}")
    for sweeps, data in results.items():
        print(
            f"{sweeps:>3} sweeps: 95% skewness <= "
            f"{np.percentile(data['skewness'], 95):.4f}; "
            f"maximum skewness = {np.max(data['skewness']):.4f}"
        )


if __name__ == "__main__":
    main()
