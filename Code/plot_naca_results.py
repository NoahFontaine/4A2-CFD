#!/usr/bin/env python3
"""Plot NACA airfoil pressure and lift results against published references.

Run from a case directory containing input_<case>.txt, out_final_<case>.bin,
output.log, and optionally conv_<case>.csv:
    python ../Code/plot_naca_results.py naca
"""

import argparse
from pathlib import Path
import re
from typing import Any

from routines import *


NACA_2412_LITERATURE_CL_ALPHA_ZERO = 0.20
NACA_2412_LITERATURE_CP_XC = 0.30
NACA_2412_LITERATURE_CP_UPPER = 1.0 - 1.712
NACA_2412_LITERATURE_CP_LOWER = 1.0 - 1.032
NACA_REPORT_URL = (
    "https://ntrs.nasa.gov/citations/19930090976"
)


def read_iteration_count(log_file, residual_file):
    if log_file.is_file():
        iteration_count = None
        pattern = re.compile(
            r"Calculation (?:completed after|converged in|stabilized in)"
            r"\s+(\d+)\s+iterations"
        )
        for line in log_file.read_text().splitlines():
            match = pattern.search(line)
            if match:
                iteration_count = int(match.group(1))
        if iteration_count is not None:
            return iteration_count

    if not residual_file.is_file():
        raise FileNotFoundError(
            f"Cannot determine iteration count: neither a recognized "
            f"iteration summary in {log_file} nor residual history "
            f"{residual_file} is available"
        )

    residual_data = np.loadtxt(residual_file, ndmin=2)
    if residual_data.shape[0] == 0 or residual_data.shape[1] == 0:
        raise ValueError(f"Residual history {residual_file} is empty")
    last_iteration = residual_data[-1, 0]
    if (
        not np.isfinite(last_iteration)
        or last_iteration < 0
        or not float(last_iteration).is_integer()
    ):
        raise ValueError(
            f"Could not determine a valid iteration count from {residual_file}"
        )
    return int(last_iteration)


def get_airfoil_surface(block):
    wall_edges = np.flatnonzero(np.all(block["wall"], axis=0))
    if wall_edges.size == 0:
        raise ValueError("No complete wall edge found on the first mesh block")

    j_wall = int(wall_edges[0])
    x = block["x"][:, j_wall]
    y = block["y"][:, j_wall]
    pressure = block["p"][:, j_wall]
    chord = float(np.max(x) - np.min(x))
    if not np.isfinite(chord) or chord <= 0:
        raise ValueError("Airfoil wall has an invalid chord length")

    return x, y, pressure, chord


def calculate_lift_coefficient(x, y, pressure, p_ref, q_ref, alpha_deg):
    chord = float(np.max(x) - np.min(x))
    signed_area = 0.5 * np.sum(
        x * np.roll(y, -1) - np.roll(x, -1) * y
    )
    if not np.isfinite(signed_area) or signed_area == 0:
        raise ValueError("Airfoil wall points do not form a closed contour")

    dx = np.diff(x)
    dy = np.diff(y)
    pressure_difference = 0.5 * (
        pressure[:-1] + pressure[1:]
    ) - p_ref
    orientation = np.sign(signed_area)
    force_x = -orientation * np.sum(pressure_difference * dy)
    force_y = orientation * np.sum(pressure_difference * dx)
    alpha = np.deg2rad(alpha_deg)
    lift_direction = np.array([-np.sin(alpha), np.cos(alpha)])
    lift_force = np.dot([force_x, force_y], lift_direction)
    return float(lift_force / (q_ref * chord))


def plot_pressure_comparison(case_name, x, y, pressure, p_ref, q_ref):
    chord = float(np.max(x) - np.min(x))
    x_chord = (x - np.min(x)) / chord
    cp = (pressure - p_ref) / q_ref
    upper = y >= 0
    lower = y <= 0
    if np.count_nonzero(upper) < 2 or np.count_nonzero(lower) < 2:
        raise ValueError("Could not separate the wall into upper and lower surfaces")

    upper_order = np.argsort(x_chord[upper])
    lower_order = np.argsort(x_chord[lower])
    upper_x = x_chord[upper][upper_order]
    upper_cp = cp[upper][upper_order]
    lower_x = x_chord[lower][lower_order]
    lower_cp = cp[lower][lower_order]
    common_x = np.unique(np.concatenate((upper_x, lower_x)))
    common_x = common_x[
        (common_x >= max(upper_x[0], lower_x[0]))
        & (common_x <= min(upper_x[-1], lower_x[-1]))
    ]

    fig, ax = plt.subplots(figsize=(9.6, 6.4))
    ax.fill_between(
        common_x,
        np.interp(common_x, upper_x, upper_cp),
        np.interp(common_x, lower_x, lower_cp),
        alpha=0.2,
    )
    ax.plot(
        upper_x,
        upper_cp,
        color="blue",
        label="Upper surface",
    )
    ax.plot(
        lower_x,
        lower_cp,
        color="purple",
        label="Lower surface",
    )
    ax.axhline(
        0.0,
        color="black",
        linestyle="--",
        linewidth=0.8,
    )
    # ax.scatter(
    #     [NACA_2412_LITERATURE_CP_XC],
    #     [NACA_2412_LITERATURE_CP_UPPER],
    #     marker="o",
    #     zorder=3,
    #     label="NACA TR-824 upper at $C_L=0.5$",
    # )
    # ax.scatter(
    #     [NACA_2412_LITERATURE_CP_XC],
    #     [NACA_2412_LITERATURE_CP_LOWER],
    #     marker="s",
    #     zorder=3,
    #     label="NACA TR-824 lower at $C_L=0.5$",
    # )
    ax.set_xlabel("Chordwise position, $x/c$")
    ax.set_ylabel("Pressure coefficient, $C_p$")
    ax.set_title(f"NACA 2412 pressure coefficient at $\\alpha=0\\degree$")
    ax.set_xlim(0.0, 1.0)
    ax.invert_yaxis()
    ax.grid(True, linestyle="-", linewidth=0.5, alpha=0.6)
    ax.legend()
    fig.tight_layout()
    output_file = Path(f"cp_comparison_{case_name}.png")
    fig.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return output_file


def plot_lift_comparison(case_name, solver_cl, alpha_deg):
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    values = [solver_cl, NACA_2412_LITERATURE_CL_ALPHA_ZERO]
    bars = ax.bar(
        ["Solver", "NACA TR-824\n(digitized, 0 deg)"],
        values,
    )
    ax.bar_label(bars, fmt="%.3f", padding=3)
    ax.set_ylabel("Lift coefficient, CL")
    ax.set_title(f"Lift coefficient at {alpha_deg:g} deg ({case_name})")
    ax.set_ylim(0, max(values) * 1.18)
    ax.grid(True, axis="y", linestyle="-", linewidth=0.5, alpha=0.6)
    ax.set_axisbelow(True)
    fig.tight_layout()
    output_file = Path(f"lift_comparison_{case_name}.png")
    fig.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return output_file


def main():
    parser = argparse.ArgumentParser(
        description="Plot NACA solver results and compare with NACA 2412 data."
    )
    parser.add_argument("case_name", help="case name, e.g. naca")
    case_name = parser.parse_args().case_name

    input_file = Path(f"input_{case_name}.txt")
    solution_file = Path(f"out_final_{case_name}.bin")
    log_file = Path("output.log")
    residual_file = Path(f"conv_{case_name}.csv")

    av = read_settings(input_file)
    # if not np.isclose(av["alpha"], 0.0, atol=1e-6):
    #     raise ValueError(
    #         "The included NACA 2412 literature lift reference is for 0 deg "
    #         f"angle of attack, but {input_file} specifies {av['alpha']:g} deg"
    #     )

    g: dict[str, Any] = read_case_naca(str(solution_file))
    block_count = int(g["nn"])
    inlet_block = int(g["n_in"]) - 1
    blocks = [
        calc_secondary(av, cut_block(g, n))
        for n in range(block_count)
    ]

    inlet = cut_i(blocks[inlet_block], 0)
    p_ref, _ = area_av(inlet, "p")
    rho_ref, _ = area_av(inlet, "ro")
    velocity_ref, _ = area_av(inlet, "v")
    q_ref = 0.5 * rho_ref * velocity_ref**2
    if not np.isfinite(q_ref) or q_ref <= 0:
        raise ValueError("Could not calculate a positive inlet dynamic pressure")

    x, y, pressure, _ = get_airfoil_surface(blocks[0])
    solver_cl = calculate_lift_coefficient(
        x, y, pressure, p_ref, q_ref, av["alpha"]
    )
    iterations = read_iteration_count(log_file, residual_file)

    cp_plot = plot_pressure_comparison(
        case_name, x, y, pressure, p_ref, q_ref
    )
    lift_plot = plot_lift_comparison(case_name, solver_cl, av["alpha"])
    results_file = Path(f"naca_results_{case_name}.txt")
    results_file.write_text(
        "\n".join(
            [
                f"Case: {case_name}",
                f"Angle of attack: {av['alpha']:.6g} deg",
                f"Solver iterations: {iterations}",
                f"Solver lift coefficient: {solver_cl:.6f}",
                "NACA 2412 literature lift coefficient "
                f"(digitized at 0 deg): "
                f"{NACA_2412_LITERATURE_CL_ALPHA_ZERO:.3f}",
                "Lift coefficient difference (solver - literature): "
                f"{solver_cl - NACA_2412_LITERATURE_CL_ALPHA_ZERO:.6f}",
                "Literature source: Abbott, von Doenhoff, and Stivers, "
                "NACA Report 824 (1945), NACA 2412 aerodynamic "
                f"characteristics figure and pressure example; {NACA_REPORT_URL}",
                "Literature Cp markers: theoretical values at x/c=0.30, "
                "CL=0.5; Cp=1-(V/Vinf)^2.",
                f"Plots: {cp_plot.name}, {lift_plot.name}",
            ]
        )
        + "\n"
    )

    print(f"Saved {results_file}")
    print(f"Saved {cp_plot} and {lift_plot}")


if __name__ == "__main__":
    main()
