#!/usr/bin/env python3
"""Compare saved NACA CFD lift coefficients with Reynolds-number polars.

Run from the case directory:
    python ../Code/plot_naca_cl_comparison.py

All experimental_data_Re_*.txt files beside the CFD results are plotted by
default. Repeat --reference to choose specific reference polar files instead.
"""

import argparse
import csv
from pathlib import Path
import re

import matplotlib.pyplot as plt
import numpy as np


def read_cfd_results(csv_file: Path) -> tuple[np.ndarray, np.ndarray]:
    if not csv_file.is_file():
        raise FileNotFoundError(f"CFD results file not found: {csv_file}")

    alpha = []
    lift = []
    with csv_file.open(newline="") as result_file:
        reader = csv.DictReader(result_file)
        required_columns = {"alpha_deg", "cl"}
        if reader.fieldnames is None or not required_columns.issubset(
            reader.fieldnames
        ):
            raise ValueError(
                f"{csv_file} must contain columns: alpha_deg, cl"
            )
        for row_number, row in enumerate(reader, start=2):
            try:
                alpha.append(float(row["alpha_deg"]))
                lift.append(float(row["cl"]))
            except (TypeError, ValueError) as error:
                raise ValueError(
                    f"Invalid angle or lift coefficient in "
                    f"{csv_file}, row {row_number}"
                ) from error

    if len(alpha) < 2:
        raise ValueError(f"{csv_file} must contain at least two CFD data rows")
    if not np.all(np.isfinite(alpha)) or not np.all(np.isfinite(lift)):
        raise ValueError(f"{csv_file} contains non-finite CFD data")

    order = np.argsort(alpha)
    return np.asarray(alpha)[order], np.asarray(lift)[order]


def read_xfoil_polar(
    reference_file: Path,
) -> tuple[np.ndarray, np.ndarray, float]:
    if not reference_file.is_file():
        raise FileNotFoundError(f"Reference polar not found: {reference_file}")

    lines = reference_file.read_text().splitlines()
    header_index = next(
        (
            index
            for index, line in enumerate(lines)
            if [field.lower() for field in line.split()[:2]] == ["alpha", "cl"]
        ),
        None,
    )
    if header_index is None:
        raise ValueError(
            f"Could not find the XFOIL alpha/CL table in {reference_file}"
        )

    reynolds_match = re.search(
        r"\bRe\s*=\s*([0-9.]+)\s*e\s*([+-]?\d+)",
        "\n".join(lines),
        flags=re.IGNORECASE,
    )
    if reynolds_match is None:
        raise ValueError(f"Could not read the Reynolds number from {reference_file}")
    reynolds = float(reynolds_match.group(1)) * 10 ** int(
        reynolds_match.group(2)
    )

    alpha = []
    lift = []
    for line in lines[header_index + 2 :]:
        fields = line.split()
        if not fields:
            continue
        try:
            alpha_value = float(fields[0])
            lift_value = float(fields[1])
        except (IndexError, ValueError):
            if alpha:
                break
        else:
            alpha.append(alpha_value)
            lift.append(lift_value)

    if len(alpha) < 2:
        raise ValueError(f"No usable alpha/CL rows found in {reference_file}")
    if not np.all(np.isfinite(alpha)) or not np.all(np.isfinite(lift)):
        raise ValueError(f"{reference_file} contains non-finite polar data")

    order = np.argsort(alpha)
    return np.asarray(alpha)[order], np.asarray(lift)[order], reynolds


def plot_comparison(
    cfd_alpha: np.ndarray,
    cfd_cl: np.ndarray,
    reference_data: list[tuple[np.ndarray, np.ndarray, float]],
    output_file: Path,
) -> None:
    fig, ax = plt.subplots(figsize=(9.2, 6.2))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    colors = plt.get_cmap("tab10").colors
    for index, (reference_alpha, reference_cl, reynolds) in enumerate(
        reference_data
    ):
        color = colors[index % len(colors)]
        ax.plot(
            reference_alpha,
            reference_cl,
            color=color,
            linewidth=1.4,
            marker="none",
            markersize=3.5,
            markevery=max(1, len(reference_alpha) // 14),
            alpha=0.5,
            label=f"Experimental Data (Re = {reynolds:,.0f})",
            zorder=3,
        )

    ax.axhline(0, color="#263238", linewidth=1.3, zorder=2)
    ax.axvline(0, color="#263238", linewidth=1.3, zorder=2)
    ax.plot(
        cfd_alpha,
        cfd_cl,
        color="#172554",
        linewidth=2.4,
        marker="o",
        markersize=6.5,
        markerfacecolor="#172554",
        markeredgecolor="white",
        markeredgewidth=1.2,
        label="CFD results",
        zorder=4,
    )

    ax.set_xlabel("Angle of attack, $\\alpha$ (deg)", fontsize=16)
    ax.set_ylabel("Lift coefficient, $C_L$", fontsize=16)
    # ax.set_title(
    #     "NACA 2412 lift coefficient versus angle of attack",
    #     fontsize=16,
    #     pad=12,
    # )
    ax.grid(True, color="#dbe3ec", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#94a3b8")
    ax.tick_params(colors="#334155")
    ax.legend(
        loc="lower right",
        frameon=True,
        facecolor="white",
        edgecolor="#e2e8f0",
    )
    fig.tight_layout()
    fig.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight",
        facecolor=fig.get_facecolor(),
    )
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Plot NACA CFD lift results against an XFOIL reference polar."
    )
    parser.add_argument(
        "--cfd",
        type=Path,
        default=Path("naca_cl_vs_alpha.csv"),
        help="CFD sweep CSV (default: naca_cl_vs_alpha.csv)",
    )
    parser.add_argument(
        "--reference",
        type=Path,
        action="append",
        help=(
            "reference polar text file; repeat to select multiple files "
            "(default: all experimental_data_Re_*.txt beside --cfd)"
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("naca_cl_comparison.png"),
        help="output image path (default: naca_cl_comparison.png)",
    )
    args = parser.parse_args()

    cfd_alpha, cfd_cl = read_cfd_results(args.cfd)
    reference_files = args.reference
    if reference_files is None:
        reference_files = sorted(
            args.cfd.parent.glob("experimental_data_Re_*.txt")
        )
    if not reference_files:
        raise FileNotFoundError(
            "No reference polars found; provide one or more --reference files"
        )
    reference_data = [
        read_xfoil_polar(reference_file) for reference_file in reference_files
    ]
    reference_data.sort(key=lambda data: data[2])
    plot_comparison(
        cfd_alpha,
        cfd_cl,
        reference_data,
        args.output,
    )
    print(f"Saved lift comparison to {args.output}")


if __name__ == "__main__":
    main()
