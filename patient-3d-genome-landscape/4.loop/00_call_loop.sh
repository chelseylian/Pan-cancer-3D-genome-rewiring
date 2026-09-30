#!/usr/bin/env bash
set -euo pipefail

JUICE_TOOLS="software/juicer_tools.2.20.00.jar"
HIC_DIR="data/patient-3d-genome-landscape/hic/control"
OUTPUT_BASE="results/patient-3d-genome-landscape/4.loop/control"
RESOLUTION=10000
THREADS=32

CPU_MODE="--cpu"
THRESHOLDS="-t 0.02,1.5,1.75,2"

for hic_file in "$HIC_DIR"/*.hic; do
    if [ ! -f "$hic_file" ]; then
        echo "Warning: no .hic files were found"
        exit 1
    fi
    
    sample_name=$(basename "$hic_file" .hic)
    
    output_dir="$OUTPUT_BASE/$sample_name"
    mkdir -p "$output_dir"
    
    echo "Processing: $sample_name"
    echo "  Input: $hic_file"
    echo "  Output directory: $output_dir"
    
    if java -jar "$JUICE_TOOLS" hiccups $CPU_MODE \
        -r "$RESOLUTION" \
        --threads "$THREADS" \
        $THRESHOLDS \
        "$hic_file" \
        "$output_dir"; then
        echo "Completed: $sample_name"
    else
        echo "Failed: $sample_name"
    fi
    echo "---"
done

echo "All files have been processed."
