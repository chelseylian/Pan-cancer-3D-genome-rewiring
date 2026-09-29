#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SAMPLE_TABLE="${SCRIPT_DIR}/../00.config/samples.tsv"

tail -n +2 "${SAMPLE_TABLE}" | cut -f 1 | while read -r sample; do
    "${SCRIPT_DIR}/01_trim_adapters.sh" "${sample}"
    "${SCRIPT_DIR}/02_remove_rrna.sh" "${sample}"
    "${SCRIPT_DIR}/03_downsample_reads.sh" "${sample}"
    "${SCRIPT_DIR}/04_align_star.sh" "${sample}"
done
