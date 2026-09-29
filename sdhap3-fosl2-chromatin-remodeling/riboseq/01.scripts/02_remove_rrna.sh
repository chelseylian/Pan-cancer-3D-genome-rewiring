#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 SAMPLE" >&2
    exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=00_load_sample_config.sh
source "${SCRIPT_DIR}/00_load_sample_config.sh" "$1"

RRNA_INPUT="${TRIM1}"

mkdir -p "${WORK}/logs"

bowtie2 \
    -x "${RRNA_INDEX}" \
    -U "${RRNA_INPUT}" \
    --un-gz "${NON_RRNA}" \
    -S "${WORK}/rRNA_alignment.sam" \
    -p "${THREADS}" \
    2> "${WORK}/logs/bowtie2_rRNA.log"
