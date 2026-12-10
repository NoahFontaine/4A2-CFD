#!/usr/bin/env python3
"""Find the highest non-diverging CFL for the NACA case at sfac=0.25.

Run from the repository root:
    python Code/run_naca_cfl_sweep.py \
        --input-file "Cases/Extension C/input_naca.txt"

The search starts at CFL=0.8, grows the CFL until the solver reports premature
divergence, then bisects that bracket. Each run uses the input file's settings
except for CFL, sfac=0.25, and a 12000-iteration limit.
"""

import argparse
import csv
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import numpy as np

from analyze_extension_c_results import analyze_case


SFAC = 0.25
MAX_ITERATIONS = 12000
CONVERGED_PATTERN = re.compile(r"Calculation converged in\s+(\d+)\s+iterations")
COMPLETED_PATTERN = re.compile(r"Calculation completed after\s+(\d+)\s+iterations")
RESULT_FIELDS = (
    "cfl",
    "sfac",
    "max_iterations",
    "status",
    "iterations",
    "cpu_seconds",
    "is_highest_stable",
    "entropy_rise_over_R",
    "mass_flow_ratio_out_in",
)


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
    try:
        float(control_fields[0])
        float(control_fields[1])
    except ValueError as error:
        raise ValueError(f"Invalid CFL or sfac in {input_file}") from error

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


def make_solver_input(input_lines, cfl):
    updated_lines = list(input_lines)
    control_fields = updated_lines[2].split()
    control_fields[0] = f"{cfl:.12g}"
    control_fields[1] = f"{SFAC:.8g}"
    updated_lines[2] = " ".join(control_fields)
    updated_lines[3] = str(MAX_ITERATIONS)
    return "\n".join(updated_lines) + "\n"


def read_cpu_time(time_output):
    time_lines = time_output.read_text().splitlines()
    user_lines = [line.split() for line in time_lines if line.startswith("user ")]
    if len(user_lines) != 1 or len(user_lines[0]) != 2:
        raise ValueError(f"Expected user CPU time in {time_output}")
    try:
        cpu_seconds = float(user_lines[0][1])
    except ValueError as error:
        raise ValueError(f"Invalid CPU time in {time_output}") from error
    if not np.isfinite(cpu_seconds) or cpu_seconds < 0:
        raise ValueError(
            f"CPU time in {time_output} must be finite and non-negative"
        )
    return cpu_seconds


def run_trial(cfl, input_lines, mesh_file, output_dir, solver, time_command):
    cfl_text = f"{cfl:.12g}"
    cfl_tag = cfl_text.replace("-", "m").replace(".", "p")
    log_file = output_dir / f"output_naca_cfl_{cfl_tag}.log"
    print(f"Running NACA case with CFL={cfl_text}, sfac={SFAC:g}")

    with tempfile.TemporaryDirectory(
        prefix=f".naca_cfl_{cfl_tag}_",
        dir=output_dir,
    ) as working_directory:
        working_dir = Path(working_directory)
        shutil.copy2(mesh_file, working_dir / mesh_file.name)
        time_output = working_dir / "time.txt"
        with log_file.open("w") as log:
            process = subprocess.run(
                [
                    time_command,
                    "-p",
                    "-o",
                    str(time_output),
                    str(solver),
                ],
                input=make_solver_input(input_lines, cfl),
                text=True,
                stdout=log,
                stderr=subprocess.STDOUT,
                cwd=working_dir,
                check=False,
            )

        cpu_seconds = read_cpu_time(time_output)
        log_text = log_file.read_text()
        converged_match = CONVERGED_PATTERN.search(log_text)
        completed_match = COMPLETED_PATTERN.search(log_text)
        if "Solver stopped prematurely" in log_text:
            status = "diverged"
            iterations = None
        elif converged_match:
            status = "converged"
            iterations = int(converged_match.group(1))
        elif completed_match:
            status = "completed"
            iterations = int(completed_match.group(1))
        else:
            raise RuntimeError(
                f"Solver did not report convergence or completion; see {log_file}"
            )

        if process.returncode != 0 and status != "diverged":
            raise subprocess.CalledProcessError(
                process.returncode, process.args, output=log_text
            )

        if status != "diverged":
            solution_file = working_dir / "out_final_naca.bin"
            if not solution_file.is_file():
                raise FileNotFoundError(
                    f"Non-diverging solver did not create its final solution: "
                    f"{solution_file}"
                )
            shutil.copy2(
                solution_file, output_dir / "out_final_naca_cfl_best.bin"
            )

    print(
        f"  {status}; iterations={iterations}; "
        f"user CPU time={cpu_seconds:.6g} s; log={log_file.name}"
    )
    return {
        "cfl": cfl,
        "status": status,
        "iterations": iterations,
        "cpu_seconds": cpu_seconds,
    }


def find_highest_stable_cfl(
    initial_cfl,
    cfl_max,
    growth_factor,
    tolerance,
    input_file,
    input_lines,
    mesh_file,
    output_dir,
    solver,
    time_command,
):
    trials = []

    def run(cfl):
        trial = run_trial(
            cfl, input_lines, mesh_file, output_dir, solver, time_command
        )
        trials.append(trial)
        return trial

    stable_trial = run(initial_cfl)
    if stable_trial["status"] == "diverged":
        raise RuntimeError(
            f"Initial CFL {initial_cfl:g} diverged, though it was expected "
            "to be safe."
        )

    stable_cfl = initial_cfl
    upper_cfl = min(initial_cfl * growth_factor, cfl_max)
    while True:
        upper_trial = run(upper_cfl)
        if upper_trial["status"] == "diverged":
            break
        stable_cfl = upper_cfl
        stable_trial = upper_trial
        if upper_cfl >= cfl_max:
            raise RuntimeError(
                f"CFL {cfl_max:g} did not diverge. Raise --max-cfl to "
                "bracket the highest stable CFL."
            )
        next_cfl = min(upper_cfl * growth_factor, cfl_max)
        if next_cfl <= upper_cfl:
            raise RuntimeError(
                "CFL growth factor no longer increases the trial value; "
                "choose a larger --growth-factor."
            )
        upper_cfl = next_cfl

    while upper_cfl - stable_cfl > tolerance:
        midpoint = 0.5 * (stable_cfl + upper_cfl)
        trial = run(midpoint)
        if trial["status"] == "diverged":
            upper_cfl = midpoint
        else:
            stable_cfl = midpoint
            stable_trial = trial

    solution_file = output_dir / "out_final_naca_cfl_best.bin"
    metrics = analyze_case(
        f"NACA CFL={stable_cfl:.8g}, sfac={SFAC:g}",
        input_file,
        solution_file,
    )
    return trials, stable_trial, metrics, upper_cfl


def save_results(trials, best_trial, metrics, output_dir):
    csv_file = output_dir / "naca_cfl_stability.csv"
    with csv_file.open("w", newline="", encoding="utf-8") as result_file:
        writer = csv.DictWriter(result_file, fieldnames=RESULT_FIELDS)
        writer.writeheader()
        for trial in trials:
            is_best = trial is best_trial
            writer.writerow(
                {
                    "cfl": f"{trial['cfl']:.12g}",
                    "sfac": f"{SFAC:.8g}",
                    "max_iterations": MAX_ITERATIONS,
                    "status": trial["status"],
                    "iterations": (
                        "" if trial["iterations"] is None else trial["iterations"]
                    ),
                    "cpu_seconds": f"{trial['cpu_seconds']:.8g}",
                    "is_highest_stable": is_best,
                    "entropy_rise_over_R": (
                        f"{float(metrics['entropy_rise_over_R']):.8g}"
                        if is_best
                        else ""
                    ),
                    "mass_flow_ratio_out_in": (
                        f"{float(metrics['mass_flow_ratio_out_in']):.8g}"
                        if is_best
                        else ""
                    ),
                }
            )
    return csv_file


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
        help="directory for the report, solver logs, and best solution "
        "(default: the input file's directory)",
    )
    parser.add_argument(
        "--initial-cfl",
        type=float,
        default=0.8,
        help="first CFL to test; expected to be stable (default: 0.8)",
    )
    parser.add_argument(
        "--cfl-max",
        type=float,
        default=10.0,
        help="largest CFL to try while bracketing divergence (default: 10)",
    )
    parser.add_argument(
        "--growth-factor",
        type=float,
        default=1.5,
        help="multiply stable CFL by this factor during bracketing (default: 1.5)",
    )
    parser.add_argument(
        "--cfl-tolerance",
        type=float,
        default=0.01,
        help="stop when the CFL bracket is this wide (default: 0.01)",
    )
    args = parser.parse_args()

    if not np.isfinite(args.initial_cfl) or args.initial_cfl <= 0:
        raise ValueError("Initial CFL must be finite and positive")
    if (
        not np.isfinite(args.cfl_max)
        or args.cfl_max <= args.initial_cfl
    ):
        raise ValueError("Maximum CFL must be finite and above the initial CFL")
    if (
        not np.isfinite(args.growth_factor)
        or args.growth_factor <= 1
    ):
        raise ValueError("CFL growth factor must be finite and greater than 1")
    if not np.isfinite(args.cfl_tolerance) or args.cfl_tolerance <= 0:
        raise ValueError("CFL tolerance must be finite and positive")

    input_file = args.input_file.resolve()
    output_dir = (
        args.output_dir.resolve() if args.output_dir else input_file.parent
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    input_lines, mesh_file = read_naca_input(input_file)
    solver = Path(__file__).resolve().with_name("solver.x")
    if not solver.is_file():
        raise FileNotFoundError(f"Solver executable not found: {solver}")
    time_command = shutil.which("time")
    if time_command is None:
        raise FileNotFoundError("The 'time' executable was not found")

    trials, best_trial, metrics, bracket_max = find_highest_stable_cfl(
        args.initial_cfl,
        args.cfl_max,
        args.growth_factor,
        args.cfl_tolerance,
        input_file,
        input_lines,
        mesh_file,
        output_dir,
        solver,
        time_command,
    )
    csv_file = save_results(trials, best_trial, metrics, output_dir)

    print(f"\nHighest non-diverging CFL: {best_trial['cfl']:.8g}")
    print(f"sfac: {SFAC:g}")
    print(
        "Non-dimensional outlet entropy rise (Delta s/R): "
        f"{metrics['entropy_rise_over_R']:.8g}"
    )
    print(
        "Outlet/inlet mass-flow ratio: "
        f"{metrics['mass_flow_ratio_out_in']:.8g}"
    )
    print(f"User CPU time: {best_trial['cpu_seconds']:.6g} s")
    print(f"Iterations run: {best_trial['iterations']}")
    print(f"Final bracket: [{best_trial['cfl']:.8g}, {bracket_max:.8g}]")
    print(f"Saved results to {csv_file}")
    print(
        "Saved best converged solution to "
        f"{output_dir / 'out_final_naca_cfl_best.bin'}"
    )


if __name__ == "__main__":
    main()
