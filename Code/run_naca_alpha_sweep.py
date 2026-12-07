#!/usr/bin/env python3
"""Run the NACA solver at multiple angles of attack and plot lift.

Run from a case directory containing input_naca.txt with inlet alpha set to 0:
    python ../Code/run_naca_alpha_sweep.py

Specify a custom sweep with:
    python ../Code/run_naca_alpha_sweep.py --alphas -2 0 2 4 6 8 10
"""

import argparse
import csv
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

from plot_naca_results import calculate_lift_coefficient, get_airfoil_surface
from routines import (
    area_av,
    calc_secondary,
    cut_block,
    cut_i,
    read_case_naca,
    read_settings,
)


DEFAULT_ALPHAS = (-4, -2, 0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20)


def validate_alphas(alphas):
    if len(alphas) < 2:
        raise ValueError("At least two angle-of-attack values are required")
    if len(set(alphas)) != len(alphas):
        raise ValueError("Angle-of-attack values must be distinct")
    if any(not np.isfinite(alpha) for alpha in alphas):
        raise ValueError("Angle-of-attack values must be finite")


def read_naca_input(input_file):
    if not input_file.is_file():
        raise FileNotFoundError(f"NACA input file not found: {input_file}")

    input_lines = input_file.read_text().splitlines()
    if len(input_lines) < 6 or input_lines[0].strip() != "naca":
        raise ValueError(f"{input_file} is not a valid NACA input file")

    alpha_fields = input_lines[5].split()
    if len(alpha_fields) != 4:
        raise ValueError(
            f"The sixth row of {input_file} must contain pstag, tstag, "
            "alpha, and rfin"
        )
    try:
        inlet_settings = [float(field) for field in alpha_fields]
    except ValueError as error:
        raise ValueError(f"Invalid inlet settings in {input_file}") from error
    if inlet_settings[2] != 0:
        raise ValueError(
            f"The inlet angle in {input_file} must be 0 for a geometry-angle sweep"
        )

    mesh_fields = input_lines[4].split()
    if not mesh_fields:
        raise ValueError(f"The fifth row of {input_file} has no mesh size")
    try:
        int(mesh_fields[0])
    except ValueError as error:
        raise ValueError(f"Invalid mesh size in {input_file}") from error

    return input_lines


def calculate_case_lift(solution_file, settings):
    solution: dict[str, Any] = read_case_naca(str(solution_file))
    block_count = int(solution["nn"])
    inlet_block = int(solution["n_in"]) - 1
    if not 0 <= inlet_block < block_count:
        raise ValueError("NACA solution contains an invalid inlet block index")

    blocks = [
        calc_secondary(settings, cut_block(solution, block_index))
        for block_index in range(block_count)
    ]
    inlet = cut_i(blocks[inlet_block], 0)
    p_ref, _ = area_av(inlet, "p")
    rho_ref, _ = area_av(inlet, "ro")
    velocity_ref, _ = area_av(inlet, "v")
    q_ref = 0.5 * rho_ref * velocity_ref**2
    if not np.isfinite(q_ref) or q_ref <= 0:
        raise ValueError("Could not calculate a positive inlet dynamic pressure")

    x, y, pressure, _ = get_airfoil_surface(blocks[0])
    lift_coefficient = calculate_lift_coefficient(
        x, y, pressure, p_ref, q_ref, settings["alpha"]
    )
    if not np.isfinite(lift_coefficient):
        raise ValueError("Calculated lift coefficient is not finite")
    return lift_coefficient


def run_sweep(alphas, case_dir, solver):
    input_file = case_dir / "input_naca.txt"
    input_lines = read_naca_input(input_file)
    input_text = "\n".join(input_lines) + "\n"
    settings = read_settings(input_file)
    case_generator = Path(__file__).resolve().with_name("generate_case.py")
    if not case_generator.is_file():
        raise FileNotFoundError(f"NACA case generator not found: {case_generator}")
    results = []

    for run_index, alpha_deg in enumerate(alphas, start=1):
        with tempfile.TemporaryDirectory(
            prefix=".naca_alpha_", dir=case_dir
        ) as working_directory:
            working_dir = Path(working_directory)
            subprocess.run(
                [
                    sys.executable,
                    str(case_generator),
                    "naca",
                    "--alpha",
                    f"{alpha_deg:.16g}",
                ],
                cwd=working_dir,
                check=True,
            )
            generated_settings = read_settings(working_dir / "input_naca.txt")
            if generated_settings["alpha"] != 0:
                raise ValueError(
                    "Generated NACA input must keep the inlet angle at 0"
                )

            log_file = (
                case_dir
                / f"output_naca_alpha_{run_index:02d}_{alpha_deg:g}.log"
            )
            print(f"Running NACA case with alpha={alpha_deg:g} deg")
            with log_file.open("w") as log_stream:
                subprocess.run(
                    [str(solver)],
                    input=input_text,
                    text=True,
                    stdout=log_stream,
                    stderr=subprocess.STDOUT,
                    cwd=working_dir,
                    check=True,
                )

            if "Solver stopped prematurely" in log_file.read_text():
                raise RuntimeError(
                    f"NACA solver stopped prematurely at alpha={alpha_deg:g} "
                    f"deg; see {log_file}"
                )

            solution_file = working_dir / "out_final_naca.bin"
            if not solution_file.is_file():
                raise FileNotFoundError(
                    f"Solver did not create its final solution: {solution_file}"
                )
            saved_solution = (
                case_dir
                / f"out_final_naca_alpha_{run_index:02d}_{alpha_deg:g}.bin"
            )
            shutil.copy2(solution_file, saved_solution)
            lift_coefficient = calculate_case_lift(solution_file, settings)
            results.append((alpha_deg, lift_coefficient))
            print(
                f"  CL={lift_coefficient:.6f}; solution saved to "
                f"{saved_solution.name}; log saved to {log_file.name}"
            )

    return results


def save_results(results, case_dir):
    csv_file = case_dir / "naca_cl_vs_alpha.csv"
    with csv_file.open("w", newline="") as result_stream:
        writer = csv.writer(result_stream)
        writer.writerow(("alpha_deg", "cl"))
        writer.writerows(
            (f"{alpha_deg:.8g}", f"{lift_coefficient:.8g}")
            for alpha_deg, lift_coefficient in results
        )

    alphas, lift_coefficients = zip(*results)
    figure, axis = plt.subplots(figsize=(7, 5))
    axis.plot(alphas, lift_coefficients, marker="o")
    axis.set_xlabel("Angle of attack, alpha (deg)")
    axis.set_ylabel("Lift coefficient, CL")
    axis.set_title("NACA lift coefficient versus angle of attack")
    axis.grid(True, linestyle="-", linewidth=0.5, alpha=0.6)
    figure.tight_layout()
    plot_file = case_dir / "naca_cl_vs_alpha.png"
    figure.savefig(plot_file, dpi=300, bbox_inches="tight")
    plt.close(figure)
    return csv_file, plot_file


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--alphas",
        nargs="+",
        type=float,
        default=DEFAULT_ALPHAS,
        metavar="DEG",
        help="angles of attack in degrees (default: -4 -2 0 2 4 6 8 10)",
    )
    args = parser.parse_args()
    validate_alphas(args.alphas)

    case_dir = Path.cwd()
    solver = Path(__file__).resolve().with_name("solver.x")
    if not solver.is_file():
        raise FileNotFoundError(f"Solver executable not found: {solver}")

    results = run_sweep(args.alphas, case_dir, solver)
    csv_file, plot_file = save_results(results, case_dir)
    print(f"Saved lift coefficients to {csv_file}")
    print(f"Saved plot to {plot_file}")


if __name__ == "__main__":
    main()
