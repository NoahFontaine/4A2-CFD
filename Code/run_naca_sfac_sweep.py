#!/usr/bin/env python3
"""Run a NACA case at different smoothing factors and plot its lift and entropy rise.

Run from the repository root:
    python Code/run_naca_sfac_sweep.py \
        --input-file "Cases/Extension C/sfac/input_naca.txt" \
        --output-dir "Cases/Extension C/sfac"

Choose the smoothing-factor values with:
    python Code/run_naca_sfac_sweep.py \
        --input-file "Cases/Extension C/sfac/input_naca.txt" \
        --output-dir "Cases/Extension C/sfac" \
        --sfac-values 0 0.2 0.4 0.6 0.8 1
"""

import argparse
import csv
from pathlib import Path
import shutil
import subprocess
import tempfile

import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np

from run_naca_alpha_sweep import calculate_case_lift
from analyze_extension_c_results import analyze_case
from routines import read_settings


DEFAULT_SFAC_VALUES = (0.1, 0.4, 0.7, 0.9)


def read_naca_input(input_file):
    if not input_file.is_file():
        raise FileNotFoundError(f"NACA input file not found: {input_file}")

    input_lines = input_file.read_text().splitlines()
    if len(input_lines) < 7 or input_lines[0].strip() != "naca":
        raise ValueError(f"{input_file} is not a valid NACA input file")

    control_fields = input_lines[2].split()
    if len(control_fields) < 4:
        raise ValueError(
            f"The third line of {input_file} must contain CFL, sfac, "
            "convergence limit, and sfac_res"
        )

    mesh_fields = input_lines[4].split()
    if not mesh_fields:
        raise ValueError(f"The fifth line of {input_file} has no mesh size")
    try:
        ni = int(mesh_fields[0])
    except ValueError as error:
        raise ValueError(f"Invalid mesh size in {input_file}") from error

    mesh_file = (
        input_file.parent / "mesh_naca.bin"
        if ni == -1
        else input_file.parent / "geom_naca.txt"
    )
    if not mesh_file.is_file():
        raise FileNotFoundError(f"NACA mesh or geometry not found: {mesh_file}")

    return input_lines, mesh_file


def set_sfac(input_lines, sfac):
    """Return solver input text with only the sfac value changed."""
    updated_lines = list(input_lines)
    control_fields = updated_lines[2].split()
    control_fields[1] = f"{sfac:.8g}"
    updated_lines[2] = " ".join(control_fields)
    return "\n".join(updated_lines) + "\n"


def run_sweep(sfac_values, input_file, output_dir, solver):
    input_lines, mesh_file = read_naca_input(input_file)
    settings = read_settings(input_file)
    results = []

    for sfac in sfac_values:
        sfac_text = f"{sfac:.8g}"
        sfac_tag = f"{sfac:g}".replace(".", "p")
        input_text = set_sfac(input_lines, sfac)
        log_file = output_dir / f"output_naca_sfac_{sfac_tag}.log"

        print(f"Running NACA case with sfac={sfac_text}")
        with tempfile.TemporaryDirectory(
            prefix=f".naca_sfac_{sfac_tag}_",
            dir=output_dir,
        ) as working_directory:
            working_dir = Path(working_directory)
            shutil.copy2(mesh_file, working_dir / mesh_file.name)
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

            if "Solver stopped prematurely" in log_file.read_text():
                raise RuntimeError(
                    f"NACA solver stopped prematurely at sfac={sfac_text}; "
                    f"see {log_file}"
                )

            solution_file = working_dir / "out_final_naca.bin"
            if not solution_file.is_file():
                raise FileNotFoundError(
                    f"Solver did not create its final solution: {solution_file}"
                )
            lift_coefficient = calculate_case_lift(solution_file, settings)
            if not np.isfinite(lift_coefficient):
                raise ValueError(
                    f"Calculated lift coefficient is not finite for sfac={sfac_text}"
                )
            entropy_rise = analyze_case(
                f"NACA sfac={sfac_text}", input_file, solution_file
            )["entropy_rise_over_R"]

            saved_solution = output_dir / f"out_final_naca_sfac_{sfac_tag}.bin"
            shutil.copy2(solution_file, saved_solution)
            results.append((sfac, lift_coefficient, entropy_rise))
            print(
                f"  CL={lift_coefficient:.6f}; "
                f"entropy rise/R={entropy_rise:.8g}; solution saved to "
                f"{saved_solution.name}; log saved to {log_file.name}"
            )

    return results


def save_results(results, output_dir):
    csv_file = output_dir / "naca_cl_vs_sfac.csv"
    with csv_file.open("w", newline="") as result_file:
        writer = csv.writer(result_file)
        writer.writerow(("sfac", "cl"))
        writer.writerows(
            (f"{sfac:.8g}", f"{lift_coefficient:.8g}")
            for sfac, lift_coefficient, _ in results
        )

    sfac_values = [result[0] for result in results]
    lift_coefficients = [result[1] for result in results]
    figure, axis = plt.subplots(figsize=(7, 5))
    axis.plot(sfac_values, lift_coefficients, marker="o")
    axis.set_xlabel("Smoothing factor, sfac")
    axis.set_ylabel("Lift coefficient, $C_L$")
    axis.set_title("NACA lift coefficient versus sfac")
    axis.grid(True, linestyle="-", linewidth=0.5, alpha=0.6)
    figure.tight_layout()
    plot_file = output_dir / "naca_cl_vs_sfac.png"
    figure.savefig(plot_file, dpi=300, bbox_inches="tight")
    plt.close(figure)
    return csv_file, plot_file


def save_entropy_results(results, output_dir):
    csv_file = output_dir / "naca_entropy_rise_vs_sfac.csv"
    with csv_file.open("w", newline="") as result_file:
        writer = csv.writer(result_file)
        writer.writerow(("sfac", "entropy_rise_over_R"))
        writer.writerows(
            (f"{sfac:.8g}", f"{entropy_rise:.8g}")
            for sfac, _, entropy_rise in results
        )

    sfac_values = [result[0] for result in results]
    entropy_rises = [result[2] for result in results]
    figure, axis = plt.subplots(figsize=(7, 5))
    axis.plot(sfac_values, entropy_rises, marker="o")
    axis.set_xlabel("Smoothing factor, sfac")
    axis.set_ylabel("Non-dimensional entropy rise, $\\Delta s/R$")
    axis.yaxis.set_major_formatter(FormatStrFormatter("%.1e"))
    axis.grid(True, linestyle="-", linewidth=0.5, alpha=0.6)
    figure.tight_layout()
    plot_file = output_dir / "naca_entropy_rise_vs_sfac.png"
    figure.savefig(plot_file, dpi=300, bbox_inches="tight")
    plt.close(figure)
    return csv_file, plot_file


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-file",
        type=Path,
        default=Path("input_naca.txt"),
        help="NACA solver input file (default: input_naca.txt in the current directory)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="directory for CSV results, plot, logs, and solution files "
        "(default: the input file's directory)",
    )
    parser.add_argument(
        "--sfac-values",
        nargs="+",
        type=float,
        default=DEFAULT_SFAC_VALUES,
        metavar="SFAC",
        help="distinct finite smoothing-factor values",
    )
    args = parser.parse_args()

    sfac_values = args.sfac_values
    if len(sfac_values) < 2:
        raise ValueError("At least two sfac values are required")
    if len(set(sfac_values)) != len(sfac_values):
        raise ValueError("sfac values must be distinct")
    if any(not np.isfinite(sfac) for sfac in sfac_values):
        raise ValueError("sfac values must be finite")
    sfac_values = sorted(sfac_values)

    input_file = args.input_file.resolve()
    output_dir = (
        args.output_dir.resolve()
        if args.output_dir
        else input_file.parent
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    solver = Path(__file__).resolve().with_name("solver.x")
    if not solver.is_file():
        raise FileNotFoundError(f"Solver executable not found: {solver}")

    results = run_sweep(sfac_values, input_file, output_dir, solver)
    csv_file, plot_file = save_results(results, output_dir)
    entropy_csv_file, entropy_plot_file = save_entropy_results(
        results, output_dir
    )
    print(f"Saved lift coefficients to {csv_file}")
    print(f"Saved plot to {plot_file}")
    print(f"Saved entropy rises to {entropy_csv_file}")
    print(f"Saved plot to {entropy_plot_file}")


if __name__ == "__main__":
    main()
