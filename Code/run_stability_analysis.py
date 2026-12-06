#!/usr/bin/env python3
"""Sweep CFL and smoothing factor, then measure a baseline solver run.

Run from the Cases directory:
    python ../Code/run_stability_analysis.py

The stability sweeps vary one parameter at a time around CFL=0.4 and
sfac=0.4. A run is stable if it converges or reaches the solver's stabilization
criterion and its residual history is finite.
"""

import argparse
import csv
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import matplotlib.pyplot as plt
import numpy as np

from routines import calc_secondary, cut_i, face_av, mass_av, read_case, read_settings


BASELINE_CFL = 0.4
BASELINE_SFAC = 0.4
SWEEP_SAMPLES = 20
RESIDUAL_COLUMN_COUNT = 9


def solver_input_text(input_lines, cfl, sfac):
    if len(input_lines) < 5:
        raise ValueError("The case input must contain at least five rows")

    setting_fields = input_lines[2].split()
    if len(setting_fields) < 3:
        raise ValueError(
            "The third input row must contain CFL, smoothing factor, "
            "and convergence tolerance"
        )
    setting_fields[0] = f"{cfl:.8g}"
    setting_fields[1] = f"{sfac:.8g}"
    input_lines[2] = " ".join(setting_fields)
    return "\n".join(input_lines) + "\n"


def read_cpu_time(time_output):
    values = {}
    for line in time_output.read_text().splitlines():
        fields = line.split()
        if len(fields) == 2 and fields[0] in ("user", "sys"):
            try:
                values[fields[0]] = float(fields[1])
            except ValueError as error:
                raise ValueError(f"Invalid CPU time in {time_output}") from error

    if set(values) != {"user", "sys"}:
        raise ValueError(f"Missing user or system CPU time in {time_output}")
    cpu_seconds = values["user"] + values["sys"]
    if not np.isfinite(cpu_seconds) or cpu_seconds < 0:
        raise ValueError(f"CPU time in {time_output} must be finite and non-negative")
    return cpu_seconds


def read_iterations(log_text, residual_data):
    for pattern in (
        r"Calculation converged in\s+(\d+)\s+iterations",
        r"Calculation stabilized in\s+(\d+)\s+iterations",
        r"Calculation completed after\s+(\d+)\s+iterations",
    ):
        match = re.search(pattern, log_text)
        if match:
            return int(match.group(1))

    if residual_data is None or residual_data.size == 0:
        return None
    last_iteration = residual_data[-1, 0]
    if not np.isfinite(last_iteration) or last_iteration < 0:
        return None
    return int(last_iteration)


def flow_metrics(final_file, settings):
    flowfield = calc_secondary(settings, read_case(str(final_file)))
    if (
        np.any(~np.isfinite(flowfield["ro"]))
        or np.any(~np.isfinite(flowfield["p"]))
        or np.any(flowfield["ro"] <= 0)
        or np.any(flowfield["p"] <= 0)
    ):
        raise ValueError(f"Final flowfield in {final_file} has invalid pressure or density")

    flowfield["entropy_plot"] = flowfield["entropy"]
    flowfield["entropy"] = (
        settings["cv"] * np.log(flowfield["p"])
        - settings["cp"] * np.log(flowfield["ro"])
    )

    section_data = []
    for i_index in (0, flowfield["ni"] - 1):
        cut = cut_i(flowfield, i_index)
        face_mass_flow = (
            face_av(cut["rovx"]) * cut["lx"]
            + face_av(cut["rovy"]) * cut["ly"]
        )
        total_mass_flow = np.sum(face_mass_flow)
        if not np.isfinite(total_mass_flow) or total_mass_flow == 0:
            raise ValueError(
                f"Mass flow at i-index {i_index} must be finite and nonzero"
            )
        mean_entropy, _ = mass_av(cut, "entropy")
        if not np.isfinite(mean_entropy):
            raise ValueError(
                f"Mass-averaged entropy at i-index {i_index} is not finite"
            )
        mean_entropy_plot, _ = mass_av(cut, "entropy_plot")
        if not np.isfinite(mean_entropy_plot):
            raise ValueError(
                f"Plot entropy reference at i-index {i_index} is not finite"
            )
        section_data.append((total_mass_flow, mean_entropy, mean_entropy_plot))

    inlet_mass_flow, inlet_entropy, inlet_entropy_plot = section_data[0]
    outlet_mass_flow, outlet_entropy, outlet_entropy_plot = section_data[1]
    if inlet_entropy_plot == 0:
        raise ValueError("Inlet plot entropy reference must be nonzero")
    return {
        "mass_flow_inlet": inlet_mass_flow,
        "mass_flow_outlet": outlet_mass_flow,
        "mass_flow_ratio": outlet_mass_flow / inlet_mass_flow,
        "entropy_inlet": inlet_entropy,
        "entropy_outlet": outlet_entropy,
        "entropy_rise": outlet_entropy - inlet_entropy,
        "entropy_rise_nondimensional": (
            outlet_entropy_plot / inlet_entropy_plot - 1.0
        ),
    }


def run_solver(
    case_name,
    case_dir,
    geometry_file,
    solver,
    time_command,
    input_text,
    max_iterations,
    cfl,
    sfac,
    settings,
    measure_flow=False,
):
    with tempfile.TemporaryDirectory(
        prefix=f".{case_name}_stability_", dir=case_dir
    ) as working_directory:
        working_dir = Path(working_directory)
        shutil.copy2(geometry_file, working_dir / geometry_file.name)
        time_output = working_dir / "time.txt"
        log_file = working_dir / "solver.log"
        with log_file.open("w") as log_stream:
            completed = subprocess.run(
                [
                    time_command,
                    "-p",
                    "-o",
                    str(time_output),
                    str(solver),
                ],
                input=input_text,
                text=True,
                stdout=log_stream,
                stderr=subprocess.STDOUT,
                cwd=working_dir,
                check=False,
            )

        cpu_seconds = read_cpu_time(time_output)
        log_text = log_file.read_text()
        residual_file = working_dir / f"conv_{case_name}.csv"
        residual_data = None
        if residual_file.is_file() and residual_file.stat().st_size:
            residual_data = np.loadtxt(residual_file, ndmin=2)
            if residual_data.shape[1] != RESIDUAL_COLUMN_COUNT:
                raise ValueError(
                    f"{residual_file} must contain "
                    f"{RESIDUAL_COLUMN_COUNT} convergence columns"
                )

        iterations = read_iterations(log_text, residual_data)
        finite_residuals = (
            residual_data is not None
            and residual_data.shape[0] > 0
            and np.all(np.isfinite(residual_data))
        )
        converged = re.search(
            r"Calculation converged in\s+\d+\s+iterations", log_text
        ) is not None
        stabilized = re.search(
            r"Calculation stabilized in\s+\d+\s+iterations", log_text
        ) is not None

        if completed.returncode != 0:
            status = "solver_error"
            detail = " | ".join(
                line.strip() for line in log_text.splitlines()[-4:]
            )
        elif not finite_residuals:
            if residual_data is None or residual_data.shape[0] == 0:
                status = "missing_residuals"
                detail = "Solver did not write a non-empty residual history"
            else:
                status = "non_finite_residuals"
                detail = "Residual history contains non-finite values"
        elif converged:
            status = "converged"
            detail = ""
        elif stabilized:
            status = "stabilized"
            detail = ""
        elif iterations is not None and iterations >= max_iterations:
            status = "iteration_limit"
            detail = "Reached the configured iteration limit without convergence"
        else:
            status = "not_converged"
            detail = "Solver completed without reporting convergence"

        is_converged = status == "converged"
        is_stable = status in ("converged", "stabilized")
        result = {
            "cfl": cfl,
            "sfac": sfac,
            "converged": is_converged,
            "stable": is_stable,
            "status": status,
            "detail": detail,
            "iterations": iterations,
            "cpu_seconds": cpu_seconds,
        }

        if measure_flow:
            final_file = working_dir / f"out_final_{case_name}.bin"
            if not final_file.is_file():
                raise FileNotFoundError(
                    f"Solver did not create final flowfield {final_file}; "
                    f"status={status}; {detail}"
                )
            result.update(flow_metrics(final_file, settings))

        return result


def plot_stability_domain(results, output_file):
    figure, axes = plt.subplots(1, 2, figsize=[10, 4.5])
    sweeps = (
        ("CFL", "cfl", "sfac"),
        ("Smoothing factor", "sfac", "cfl"),
    )
    colors = {True: "tab:green", False: "tab:red"}

    for axis, (label, varied, fixed) in zip(axes, sweeps):
        values = [result for result in results if result["varied"] == varied]
        for stable in (True, False):
            matching = [result for result in values if result["stable"] is stable]
            if matching:
                axis.scatter(
                    [result[varied] for result in matching],
                    [1 if stable else 0] * len(matching),
                    color=colors[stable],
                    marker="o",
                    label="Stable" if stable else "Not stable",
                )
        axis.set_xlabel(label)
        axis.set_yticks([0, 1], ["Not stable", "Stable"])
        axis.set_ylim(-0.3, 1.3)
        axis.set_title(f"{label} (other parameter fixed at 0.4)")
        axis.grid(True, axis="x", linestyle=":", alpha=0.6)
        axis.legend(fontsize="small")

    figure.tight_layout()
    figure.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(figure)


def write_baseline_metrics(output_file, result):
    fieldnames = (
        "cfl",
        "sfac",
        "converged",
        "status",
        "iterations",
        "cpu_seconds",
        "mass_flow_inlet",
        "mass_flow_outlet",
        "mass_flow_ratio",
        "entropy_inlet",
        "entropy_outlet",
        "entropy_rise",
        "entropy_rise_nondimensional",
    )
    with output_file.open("w", newline="") as output_stream:
        writer = csv.DictWriter(output_stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerow({name: result[name] for name in fieldnames})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_name", nargs="?", default="bump")
    args = parser.parse_args()

    case_name = args.case_name
    case_dir = Path.cwd()
    input_file = case_dir / f"input_{case_name}.txt"
    if not input_file.is_file():
        raise FileNotFoundError(f"Case input file not found: {input_file}")

    input_lines = input_file.read_text().splitlines()
    if len(input_lines) < 5:
        raise ValueError(f"{input_file} must contain at least five input rows")
    mesh_fields = input_lines[4].split()
    if not mesh_fields:
        raise ValueError(f"The fifth row of {input_file} has no mesh size")
    geometry_name = (
        f"mesh_{case_name}.bin"
        if int(mesh_fields[0]) == -1
        else f"geom_{case_name}.txt"
    )
    geometry_file = case_dir / geometry_name
    if not geometry_file.is_file():
        raise FileNotFoundError(f"Solver geometry file not found: {geometry_file}")

    solver = Path(__file__).resolve().with_name("solver.x")
    if not solver.is_file():
        raise FileNotFoundError(f"Solver executable not found: {solver}")
    time_command = shutil.which("time")
    if time_command is None:
        raise FileNotFoundError("The 'time' executable was not found")

    settings = read_settings(str(input_file))
    max_iterations = int(input_lines[3].split()[0])
    stability_file = case_dir / f"stability_domain_{case_name}.csv"
    plot_file = case_dir / f"stability_domain_{case_name}.png"
    metrics_file = case_dir / f"solver_metrics_{case_name}.csv"
    # cfl_values = np.linspace(0.01, 1, SWEEP_SAMPLES)
    cfl_values = np.linspace(0.01, 1, 2)
    sfac_values = np.linspace(0.0, 0.2, SWEEP_SAMPLES)
    results = []

    with stability_file.open("w", newline="") as output_stream:
        fieldnames = (
            "varied",
            "value",
            "cfl",
            "sfac",
            "stable",
            "status",
            "detail",
            "iterations",
            "cpu_seconds",
        )
        writer = csv.DictWriter(output_stream, fieldnames=fieldnames)
        writer.writeheader()

        sweeps = (
            ("cfl", cfl_values, lambda value: (value, BASELINE_SFAC)),
            ("sfac", sfac_values, lambda value: (BASELINE_CFL, value)),
        )
        for varied, values, parameter_pair in sweeps:
            for value in values:
                cfl, sfac = parameter_pair(float(value))
                print(f"Running {case_name}: CFL={cfl:.6g}, sfac={sfac:.6g}")
                result = run_solver(
                    case_name,
                    case_dir,
                    geometry_file,
                    solver,
                    time_command,
                    solver_input_text(input_lines.copy(), cfl, sfac),
                    max_iterations,
                    cfl,
                    sfac,
                    settings,
                )
                result["varied"] = varied
                result["value"] = float(value)
                results.append(result)
                writer.writerow({name: result[name] for name in fieldnames})
                output_stream.flush()
                print(
                    f"  {result['status']}; iterations={result['iterations']}; "
                    f"CPU (user + sys)={result['cpu_seconds']:.4g} s"
                )
                if result["detail"]:
                    print(f"  {result['detail']}")

    print(f"Saved stability results to {stability_file.name}")

    baseline = run_solver(
        case_name,
        case_dir,
        geometry_file,
        solver,
        time_command,
        solver_input_text(input_lines.copy(), BASELINE_CFL, BASELINE_SFAC),
        max_iterations,
        BASELINE_CFL,
        BASELINE_SFAC,
        settings,
        measure_flow=True,
    )
    write_baseline_metrics(metrics_file, baseline)
    print(f"Baseline run at CFL={BASELINE_CFL:g}, sfac={BASELINE_SFAC:g}:")
    print(f"  Status: {baseline['status']}")
    if baseline["detail"]:
        print(f"  {baseline['detail']}")
    print(f"  Iterations: {baseline['iterations']}")
    print(f"  CPU time: {baseline['cpu_seconds']:.6g} s (user + system)")
    print(f"  Inlet/outlet mass-flow ratio: {baseline['mass_flow_ratio']:.8g}")
    print(f"  Mass-averaged entropy rise: {baseline['entropy_rise']:.8g} J/(kg K)")
    print(
        "  Non-dimensionalized entropy rise: "
        f"{baseline['entropy_rise_nondimensional']:.8g}"
    )
    print(f"Saved baseline metrics to {metrics_file.name}")

    plot_stability_domain(results, plot_file)
    print(f"Saved stability plot to {plot_file.name}")


if __name__ == "__main__":
    main()
