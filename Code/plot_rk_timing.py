#!/usr/bin/env python3
"""Plot user CPU time per step for RK1-RK4."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from routines import gen_cols


RK_ORDERS = ("RK1", "RK2", "RK3", "RK4")
STEP_COUNT = 10_000
USER_SECONDS = (1.871, 3.619, 5.351, 7.046)


def main():
    positions = np.arange(len(RK_ORDERS))
    cpu_ms_per_step = np.asarray(USER_SECONDS) / STEP_COUNT * 1000
    colors = gen_cols()[:len(RK_ORDERS)]

    figure, axis = plt.subplots(figsize=(8, 5))
    axis.bar(
        positions,
        cpu_ms_per_step,
        color=colors,
        label="CPU (user)",
    )
    axis.set_xticks(positions, RK_ORDERS)
    axis.set_xlabel("Runge-Kutta method", fontsize=16)
    axis.set_ylabel("Time per step (ms)", fontsize=16)
    axis.grid(axis="y", alpha=0.3)
    axis.set_axisbelow(True)
    axis.legend()
    figure.tight_layout()

    output_file = (
        Path(__file__).resolve().parent.parent
        / "Cases"
        / "Runge-Kutta"
        / "timing_plot_RK1-RK4.png"
    )
    figure.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(figure)
    print(f"Saved plot to {output_file}")


if __name__ == "__main__":
    main()
