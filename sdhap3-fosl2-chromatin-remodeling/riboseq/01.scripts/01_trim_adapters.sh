#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 SAMPLE" >&2
    exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=00_load_sample_config.sh
source "${SCRIPT_DIR}/00_load_sample_config.sh" "$1"

mkdir -p "${WORK}/fastq" "${WORK}/reference" "${WORK}/logs"

ADAPTER_FASTA="${WORK}/reference/adapter.fa"
printf '>adapter\nAGATCGGAAGAGCACACGTCT\n' > "${ADAPTER_FASTA}"

# The source study applied three consecutive Flexbar adapter-trimming rounds.
flexbar \
    -r "${RAW_FASTQ}" \
    -t "${WORK}/fastq/${SAMPLE}_trim1" \
    -a "${ADAPTER_FASTA}" \
    -n "${THREADS}" \
    -z GZ

flexbar \
    -r "${TRIM1}" \
    -t "${WORK}/fastq/${SAMPLE}_trim2" \
    -a "${ADAPTER_FASTA}" \
    -n "${THREADS}" \
    -z GZ

flexbar \
    -r "${TRIM2}" \
    -t "${WORK}/fastq/${SAMPLE}_trim3" \
    -a "${ADAPTER_FASTA}" \
    -n "${THREADS}" \
    -z GZ

