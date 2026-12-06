#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd -- "$SCRIPT_DIR/.." && pwd)"
PYTHON="${PYTHON:-python3}"
CASES=("$@")

if ((${#CASES[@]} == 0)); then
    CASES=(bump)
fi

for case_name in "${CASES[@]}"; do
    if [[ ! "$case_name" =~ ^[[:alnum:]_-]+$ ]]; then
        printf 'Invalid case name: %s\n' "$case_name" >&2
        exit 2
    fi

    input_file="$ROOT_DIR/Cases/input_${case_name}.txt"
    if [[ ! -f "$input_file" ]]; then
        printf 'Case input not found: %s\n' "$input_file" >&2
        exit 1
    fi
done

make -C "$ROOT_DIR/Code" solver

results_root="$SCRIPT_DIR/sensitivity_results"
mkdir -p "$results_root"
results_dir="$(mktemp -d "$results_root/run_$(date -u +%Y%m%dT%H%M%SZ)_XXXXXX")"
printf 'Saving sensitivity-analysis results under %s\n' "$results_dir"

for case_name in "${CASES[@]}"; do
    input_file="$ROOT_DIR/Cases/input_${case_name}.txt"
    case_output="$results_dir/$case_name"
    mkdir -p "$case_output"
    cp "$input_file" "$case_output/"

    mesh_size="$(awk 'NR == 5 {print $1}' "$input_file")"
    if [[ "$mesh_size" == "-1" ]]; then
        geometry_file="$ROOT_DIR/Cases/mesh_${case_name}.bin"
    else
        geometry_file="$ROOT_DIR/Cases/geom_${case_name}.txt"
    fi
    if [[ ! -f "$geometry_file" ]]; then
        printf 'Case geometry not found: %s\n' "$geometry_file" >&2
        exit 1
    fi
    cp "$geometry_file" "$case_output/"

    printf '\nRunning stability analysis for %s\n' "$case_name"

    (
        cd "$case_output"
        "$PYTHON" "$ROOT_DIR/Code/run_stability_analysis.py" "$case_name"

        if ! "$ROOT_DIR/Code/solver.x" < "input_${case_name}.txt" \
            > "baseline_${case_name}.log" 2>&1; then
            cat "baseline_${case_name}.log" >&2
            printf 'Baseline solver run failed for %s\n' "$case_name" >&2
            exit 1
        fi
        for output_file in "conv_${case_name}.csv" "out_final_${case_name}.bin"; do
            if [[ ! -s "$output_file" ]]; then
                printf 'Baseline solver did not create %s\n' "$output_file" >&2
                exit 1
            fi
        done

        "$PYTHON" "$ROOT_DIR/Code/plot_conv.py" "$case_name"
        "$PYTHON" "$ROOT_DIR/Code/plot_contours.py" "$case_name"
    )
done

printf '\nAnalysis complete. Results: %s\n' "$results_dir"
