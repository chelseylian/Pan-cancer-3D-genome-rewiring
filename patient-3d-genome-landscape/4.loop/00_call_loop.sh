#!/usr/bin/env bash
# Run from any working directory; input and output paths share the project root.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

JUICE_TOOLS="software/juicer_tools.2.20.00.jar"
RESOLUTION=10000
THREADS=32

for group in control cancer; do
    hic_dir="data/patient-3d-genome-landscape/hic/$group"
    output_base="results/patient-3d-genome-landscape/4.loop/called_loops/$group"
    for hic_file in "$hic_dir"/*.hic; do
        if [[ ! -f "$hic_file" ]]; then
            echo "No .hic input found in $hic_dir" >&2
            exit 1
        fi
        sample_name=$(basename "$hic_file" .hic)
        output_dir="$output_base/$sample_name"
        mkdir -p "$output_dir"
        echo "Calling loops: $group / $sample_name"
        java -jar "$JUICE_TOOLS" hiccups --cpu \
            -r "$RESOLUTION" --threads "$THREADS" \
            -t 0.02,1.5,1.75,2 "$hic_file" "$output_dir"
    done
done
