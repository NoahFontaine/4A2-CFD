#!/usr/bin/env python3
"""Run an sfac_res sweep and plot the density convergence histories.

By default, uses Cases/input_bump.txt and saves results under
Cases/sfac_res_sweep. Choose values with --values, for example:
    python Code/run_sfac_res_sweep.py --values 0 0.1 0.25 0.5 0.75 1
"""

import argparse
from pathlib import Path
import shutil
import subprocess
import tempfile

import matplotlib.pyplot as plt
import numpy as np

from routines import gen_cols


DEFAULT_VALUES = (0.0, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0)
RESIDUAL_COLUMN_COUNT = 9


def read_input(input_file):
    """Read solver input and find its geometry or mesh file."""
    lines = input_file.read_text().splitlines()
    if len(lines) < 7:
        raise ValueError(f"{input_file} must contain at least seven lines")

    parameter_fields = lines[2].split()
    if len(parameter_fields) < 4:
        raise ValueError(
            f"The third line of {input_file} must include sfac_res "
            "as its fourth value"
        )

    case_name = lines[0].strip()
    mesh_fields = lines[4].split()
    if not mesh_fields:
        raise ValueError(f"The fifth line of {input_file} has no mesh size")
    try:
        ni = int(mesh_fields[0])
    except ValueError as error:
        raise ValueError(f"Invalid mesh size in {input_file}") from error

    geometry_file = (
        input_file.parent / f"geom_{case_name}.txt"
        if ni != -1
        else input_file.parent / f"mesh_{case_name}.bin"
    )
    if not geometry_file.is_file():
        raise FileNotFoundError(f"Solver geometry or mesh not found: {geometry_file}")
    return lines, case_name, geometry_file


def set_sfac_res(lines, value):
    """Return solver input text with the fourth control value replaced."""
    updated_lines = list(lines)
    parameter_fields = updated_lines[2].split()
    parameter_fields[3] = f"{value:.8g}"
    updated_lines[2] = " ".join(parameter_fields)
    return "\n".join(updated_lines) + "\n"


def read_density_residuals(filename):
    """Validate a solver convergence history and return its density residuals."""
    data = np.loadtxt(filename, ndmin=2)
    if data.shape[0] == 0 or data.shape[1] != RESIDUAL_COLUMN_COUNT:
        raise ValueError(
            f"{filename} must contain nine convergence columns and at least one row"
        )

    iterations = data[:, 0]
    average_residual = data[:, 1]
    maximum_residual = data[:, 5]
    if not (
        np.all(np.isfinite(iterations))
        and np.all(np.isfinite(average_residual))
        and np.all(np.isfinite(maximum_residual))
    ):
        raise ValueError(f"{filename} contains non-finite density data")
    if (
        np.any(average_residual <= 0)
        or np.any(maximum_residual <= 0)
        or np.any(np.diff(iterations) <= 0)
    ):
        raise ValueError(f"{filename} has invalid iteration or density values")

    return iterations, average_residual, maximum_residual


def run_sweep(input_file, output_dir, values, solver):
    lines, case_name, geometry_file = read_input(input_file)
    results = []

    for value in values:
        value_text = f"{value:.8g}"
        filename_value = f"{value:g}"
        input_text = set_sfac_res(lines, value)
        residual_name = f"conv_{case_name}.csv"
        residual_destination = (
            output_dir / f"conv_{case_name}_sfac_res_{filename_value}.csv"
        )
        log_file = output_dir / f"output_{case_name}_sfac_res_{filename_value}.log"

        print(f"Running {case_name} with sfac_res={value_text}")
        with tempfile.TemporaryDirectory(
            prefix=f".sfac_res_{filename_value}_", dir=output_dir
        ) as working_directory:
            working_dir = Path(working_directory)
            shutil.copy2(geometry_file, working_dir / geometry_file.name)
            with log_file.open("w") as log:
                subprocess.run(
                    [str(solver)],
                    input=input_text,
                    text=True,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    cwd=working_dir,
                    check=True,
                )

            residual_file = working_dir / residual_name
            if not residual_file.is_file():
                raise FileNotFoundError(
                    f"Solver did not create convergence history: {residual_file}"
                )
            residuals = read_density_residuals(residual_file)
            shutil.copy2(residual_file, residual_destination)
            results.append((value, residuals))
        print(f"Saved residual history to {residual_destination}")

    return results


def plot_results(results, output_file):
    figure, axis = plt.subplots(figsize=[9.6, 7.2])
    colors = gen_cols()

    for index, (value, residuals) in enumerate(results):
        iterations, average_residual, maximum_residual = residuals
        color = colors[index % len(colors), :]
        axis.plot(
            iterations,
            average_residual,
            color=color,
            label=f"sfac_res={value:g}",
        )
        axis.plot(
            iterations,
            maximum_residual,
            color=color,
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
    figure.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(figure)
    print(f"Saved convergence plot to {output_file}")


def main():
    repository_dir = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-file",
        type=Path,
        default=repository_dir / "Cases" / "input_bump.txt",
        help="solver input file (default: Cases/input_bump.txt)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="directory for convergence histories, logs, and plot",
    )
    parser.add_argument(
        "--values",
        nargs="+",
        type=float,
        default=DEFAULT_VALUES,
        metavar="SFAC_RES",
        help="distinct sfac_res values from 0 to 1",
    )
    args = parser.parse_args()

    values = args.values
    if not values or len(set(values)) != len(values):
        raise ValueError("Provide at least one distinct sfac_res value")
    if any(not np.isfinite(value) or value < 0 or value > 1 for value in values):
        raise ValueError("sfac_res values must be finite and between 0 and 1")

    input_file = args.input_file.resolve()
    if not input_file.is_file():
        raise FileNotFoundError(f"Solver input file not found: {input_file}")
    output_dir = (
        args.output_dir.resolve()
        if args.output_dir
        else input_file.parent / "sfac_res_sweep"
    )
    output_dir.mkdir(parents=True, exist_ok=True)

    solver = repository_dir / "Code" / "solver.x"
    if not solver.is_file():
        raise FileNotFoundError(f"Solver executable not found: {solver}")

    results = run_sweep(input_file, output_dir, values, solver)
    plot_results(
        results,
        output_dir / "convergence_plot_density_sfac_res.png",
    )


if __name__ == "__main__":
    main()
