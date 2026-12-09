#!/usr/bin/env python3
"""Calculate mass-flow and nondimensional performance metrics for Extension C.

Run from the repository root:
    python Code/analyze_extension_c_results.py

The script reads the NACA and turbine C final solutions and writes a CSV
summary beside the Extension C case directories.
"""

import argparse
import csv
from pathlib import Path
from typing import Dict, Union

import numpy as np

from routines import calc_secondary, cut_block, cut_i, face_av, mass_av
from routines import read_case_naca, read_settings


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
EXTENSION_C_ROOT = REPOSITORY_ROOT / "Cases/Extension C"
METRIC_FIELDS = (
    "mass_flow_in_kg_s_per_m",
    "mass_flow_out_kg_s_per_m",
    "mass_flow_ratio_out_in",
    "entropy_rise_over_R",
    "stagnation_pressure_ratio_out_in",
    "stagnation_pressure_loss_fraction",
    "stagnation_temperature_ratio_out_in",
    "static_pressure_ratio_out_in",
    "static_temperature_ratio_out_in",
    "density_ratio_out_in",
    "inlet_mach_mass_avg",
    "outlet_mach_mass_avg",
    "outlet_pressure_coefficient",
    "inlet_flow_angle_deg",
    "outlet_flow_angle_deg",
    "flow_turning_angle_deg",
)


def _mass_average(block: dict, i_index: int, property_name: str) -> float:
    cut = cut_i(block, i_index)
    mass_flow = np.sum(
        face_av(cut["rovx"]) * cut["lx"]
        + face_av(cut["rovy"]) * cut["ly"]
    )
    if not np.isfinite(mass_flow) or mass_flow <= 0:
        raise ValueError(
            f"Mass flow on i-index {i_index} must be finite and positive"
        )

    average, _ = mass_av(cut, property_name)
    if not np.isfinite(average):
        raise ValueError(
            f"Mass-weighted {property_name} on i-index {i_index} "
            "must be finite"
        )
    return float(average)


def _mass_flow_rate(block: dict, i_index: int, boundary_name: str) -> float:
    cut = cut_i(block, i_index)
    mass_flow = float(
        np.sum(
            face_av(cut["rovx"]) * cut["lx"]
            + face_av(cut["rovy"]) * cut["ly"]
        )
    )
    if not np.isfinite(mass_flow) or mass_flow <= 0:
        raise ValueError(
            f"{boundary_name} mass flow must be finite and positive; "
            f"got {mass_flow}"
        )
    return mass_flow


def _mass_average_state(block: dict, i_index: int) -> dict[str, float]:
    return {
        property_name: _mass_average(block, i_index, property_name)
        for property_name in (
            "ro",
            "p",
            "t",
            "v",
            "mach",
            "tstag",
            "pstag",
            "vx",
            "vy",
        )
    }


def _ratio(numerator: float, denominator: float, name: str) -> float:
    if not np.isfinite(denominator) or denominator == 0:
        raise ValueError(f"{name} denominator must be finite and nonzero")
    result = numerator / denominator
    if not np.isfinite(result):
        raise ValueError(f"{name} must be finite")
    return float(result)


def analyze_case(
    case_name: str,
    input_file: Path,
    solution_file: Path,
) -> Dict[str, Union[float, str]]:
    if not input_file.is_file():
        raise FileNotFoundError(f"Case input file not found: {input_file}")
    if not solution_file.is_file():
        raise FileNotFoundError(f"Final solution file not found: {solution_file}")

    settings = read_settings(str(input_file))
    solution = read_case_naca(str(solution_file))
    if not all(name in solution for name in ("ro", "roe", "rovx", "rovy")):
        raise ValueError(
            f"Solution file contains no flow solution: {solution_file}"
        )

    inlet_block_index = int(solution["n_in"]) - 1
    outlet_block_index = int(solution["n_out"]) - 1
    if not 0 <= inlet_block_index < solution["nn"]:
        raise ValueError(f"Invalid inlet block in {solution_file}")
    if not 0 <= outlet_block_index < solution["nn"]:
        raise ValueError(f"Invalid outlet block in {solution_file}")

    blocks = []
    for block_index in range(solution["nn"]):
        block = calc_secondary(settings, cut_block(solution, block_index))
        if (
            not np.all(np.isfinite(block["ro"]))
            or np.any(block["ro"] <= 0)
            or not np.all(np.isfinite(block["p"]))
            or np.any(block["p"] <= 0)
            or not np.all(np.isfinite(block["t"]))
            or np.any(block["t"] <= 0)
        ):
            raise ValueError(
                f"Solution has nonphysical density, pressure, or "
                f"temperature in block {block_index + 1}: {solution_file}"
            )

        stagnation_factor = (
            1 + 0.5 * (settings["gam"] - 1) * block["mach"] ** 2
        )
        block["tstag"] = block["t"] * stagnation_factor
        block["pstag"] = block["p"] * stagnation_factor ** (
            settings["gam"] / (settings["gam"] - 1)
        )
        block["vx"] = block["rovx"] / block["ro"]
        block["vy"] = block["rovy"] / block["ro"]
        blocks.append(block)

    inlet_block = blocks[inlet_block_index]
    outlet_block = blocks[outlet_block_index]
    inlet_i = 0
    outlet_i = int(outlet_block["ni"]) - 1
    mass_flow_in = _mass_flow_rate(inlet_block, inlet_i, "Inlet")
    mass_flow_out = _mass_flow_rate(outlet_block, outlet_i, "Outlet")
    inlet = _mass_average_state(inlet_block, inlet_i)
    outlet = _mass_average_state(outlet_block, outlet_i)

    for block in blocks:
        block["entropy_rise_over_R"] = (
            settings["gam"]
            / (settings["gam"] - 1)
            * np.log(block["t"] / inlet["t"])
            - np.log(block["p"] / inlet["p"])
        )
    entropy_in = _mass_average(
        inlet_block, inlet_i, "entropy_rise_over_R"
    )
    entropy_out = _mass_average(
        outlet_block, outlet_i, "entropy_rise_over_R"
    )

    dynamic_pressure_in = 0.5 * inlet["ro"] * inlet["v"] ** 2
    if not np.isfinite(dynamic_pressure_in) or dynamic_pressure_in <= 0:
        raise ValueError("Inlet dynamic pressure must be finite and positive")

    inlet_angle = float(np.degrees(np.arctan2(inlet["vy"], inlet["vx"])))
    outlet_angle = float(np.degrees(np.arctan2(outlet["vy"], outlet["vx"])))
    turning_angle = (outlet_angle - inlet_angle + 180.0) % 360.0 - 180.0
    values: Dict[str, float] = {
        "mass_flow_in_kg_s_per_m": mass_flow_in,
        "mass_flow_out_kg_s_per_m": mass_flow_out,
        "mass_flow_ratio_out_in": _ratio(
            mass_flow_out, mass_flow_in, "Mass-flow ratio"
        ),
        "entropy_rise_over_R": entropy_out - entropy_in,
        "stagnation_pressure_ratio_out_in": _ratio(
            outlet["pstag"],
            inlet["pstag"],
            "Stagnation-pressure ratio",
        ),
        "stagnation_pressure_loss_fraction": 1.0
        - _ratio(
            outlet["pstag"],
            inlet["pstag"],
            "Stagnation-pressure ratio",
        ),
        "stagnation_temperature_ratio_out_in": _ratio(
            outlet["tstag"],
            inlet["tstag"],
            "Stagnation-temperature ratio",
        ),
        "static_pressure_ratio_out_in": _ratio(
            outlet["p"], inlet["p"], "Static-pressure ratio"
        ),
        "static_temperature_ratio_out_in": _ratio(
            outlet["t"], inlet["t"], "Static-temperature ratio"
        ),
        "density_ratio_out_in": _ratio(
            outlet["ro"], inlet["ro"], "Density ratio"
        ),
        "inlet_mach_mass_avg": inlet["mach"],
        "outlet_mach_mass_avg": outlet["mach"],
        "outlet_pressure_coefficient": (
            outlet["p"] - inlet["p"]
        ) / dynamic_pressure_in,
        "inlet_flow_angle_deg": inlet_angle,
        "outlet_flow_angle_deg": outlet_angle,
        "flow_turning_angle_deg": turning_angle,
    }
    if not all(np.isfinite(value) for value in values.values()):
        raise ValueError(f"Calculated metrics are non-finite for {case_name}")
    return {"case": case_name, **values}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case",
        choices=("both", "naca", "turbine_c"),
        default="both",
        help="case to analyze (default: both)",
    )
    parser.add_argument(
        "--naca-input",
        type=Path,
        default=EXTENSION_C_ROOT / "input_naca.txt",
        help="NACA case settings file",
    )
    parser.add_argument(
        "--naca-solution",
        type=Path,
        default=EXTENSION_C_ROOT / "out_final_naca.bin",
        help="NACA final solver solution",
    )
    parser.add_argument(
        "--turbine-c-input",
        type=Path,
        default=EXTENSION_C_ROOT / "turbine/input_turbine_c.txt",
        help="turbine C case settings file",
    )
    parser.add_argument(
        "--turbine-c-solution",
        type=Path,
        default=EXTENSION_C_ROOT / "turbine/out_final_turbine_c.bin",
        help="turbine C final solver solution",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=EXTENSION_C_ROOT / "extension_c_metrics.csv",
        help="CSV output path",
    )
    args = parser.parse_args()

    case_files = {
        "naca": (args.naca_input, args.naca_solution),
        "turbine_c": (args.turbine_c_input, args.turbine_c_solution),
    }
    selected_cases = (
        ("naca", "turbine_c") if args.case == "both" else (args.case,)
    )
    results = [
        analyze_case(case_name, *case_files[case_name])
        for case_name in selected_cases
    ]

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as output_file:
        writer = csv.DictWriter(
            output_file,
            fieldnames=("case", *METRIC_FIELDS),
        )
        writer.writeheader()
        writer.writerows(results)

    for result in results:
        print(f"\n{result['case']}:")
        for metric in METRIC_FIELDS:
            print(f"  {metric}: {float(result[metric]):.6g}")
    print(f"\nSaved metrics to {args.output}")


if __name__ == "__main__":
    main()
