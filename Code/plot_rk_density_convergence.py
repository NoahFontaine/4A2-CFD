#!/usr/bin/env python3
"""Plot average and maximum density residuals for the RK1-RK4 solver runs."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from routines import gen_cols


RK_ORDERS = ("global", "varying")


def read_density_residuals(filename):
    """Read iteration, average density residual, and maximum density residual."""
    data = np.loadtxt(filename, ndmin=2)
    if data.shape[1] < 6:
        raise ValueError(f"{filename} must contain at least six columns")

    iterations = data[:, 0]
    average_residual = data[:, 1]
    maximum_residual = data[:, 5]
    if not (
        np.all(np.isfinite(iterations))
        and np.all(np.isfinite(average_residual))
        and np.all(np.isfinite(maximum_residual))
    ):
        raise ValueError(f"{filename} contains non-finite density data")
    if np.any(average_residual <= 0) or np.any(maximum_residual <= 0):
        raise ValueError(f"{filename} density residuals must be positive")
    if np.any(np.diff(iterations) <= 0):
        raise ValueError(f"{filename} iteration values must be strictly increasing")

    return iterations, average_residual, maximum_residual


def main():
    results_dir = Path(__file__).resolve().parent.parent / "Cases" / "spacially_varying_timestamp"
    figure, axis = plt.subplots(figsize=[9.6, 7.2])
    colors = gen_cols()

    for index, order in enumerate(RK_ORDERS):
        filename = results_dir / order / "conv_bump.csv"
        if not filename.is_file():
            raise FileNotFoundError(f"Missing convergence results: {filename}")

        iterations, average_residual, maximum_residual = read_density_residuals(
            filename
        )
        axis.plot(
            iterations,
            average_residual,
            color=colors[index, :],
            label=f"{order}",
        )
        axis.plot(
            iterations,
            maximum_residual,
            color=colors[index, :],
            linestyle="--",
        )

    axis.set_xlabel("Iteration")
    axis.set_ylabel("Density residual")
    axis.set_yscale("log")
    axis.tick_params(direction="in", which="both")
    axis.grid(linestyle="-", color=[0.6, 0.6, 0.6], linewidth=0.5)
    axis.grid(
        linestyle="-",
        color=[0.8, 0.8, 0.8],
        linewidth=0.5,
        which="minor",
        axis="y",
    )
    axis.legend()
    output_file = results_dir / "convergence_plot_density_RK1-RK4.png"
    figure.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(figure)
    print(f"Saved plot to {output_file}")


if __name__ == "__main__":
    main()
