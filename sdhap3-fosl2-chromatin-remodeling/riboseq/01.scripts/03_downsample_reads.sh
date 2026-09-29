#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 SAMPLE" >&2
    exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=00_load_sample_config.sh
source "${SCRIPT_DIR}/00_load_sample_config.sh" "$1"

mkdir -p "${WORK}/fastq" "${WORK}/logs"

command -v seqtk >/dev/null 2>&1 || {
    echo "seqtk is required for downsampling." >&2
    exit 1
}

if [[ ! -s "${NON_RRNA}" ]]; then
    echo "Input FASTQ does not exist or is empty: ${NON_RRNA}" >&2
    exit 1
fi

count_fastq_reads() {
    gzip -cd -- "$1" | awk '
        END {
            if (NR % 4 != 0) {
                print "FASTQ line count is not divisible by four." > "/dev/stderr"
                exit 2
            }
            printf "%.0f\n", NR / 4
        }
    '
}

input_reads="$(count_fastq_reads "${NON_RRNA}")"
if (( input_reads < DOWNSAMPLE_READS )); then
    echo "${NON_RRNA} contains fewer reads than the target." >&2
    exit 1
fi

temporary_fastq="${DOWNSAMPLED_FASTQ}.tmp.$$"
trap 'rm -f "${temporary_fastq}"' EXIT

if command -v pigz >/dev/null 2>&1; then
    seqtk sample -s "${DOWNSAMPLE_SEED}" "${NON_RRNA}" "${DOWNSAMPLE_READS}" |
        pigz -p "${THREADS}" -c > "${temporary_fastq}"
    compressor="pigz"
else
    seqtk sample -s "${DOWNSAMPLE_SEED}" "${NON_RRNA}" "${DOWNSAMPLE_READS}" |
        gzip -c > "${temporary_fastq}"
    compressor="gzip"
fi

output_reads="$(count_fastq_reads "${temporary_fastq}")"
if (( output_reads != DOWNSAMPLE_READS )); then
    echo "Expected ${DOWNSAMPLE_READS} reads but obtained ${output_reads}." >&2
    exit 1
fi

mv "${temporary_fastq}" "${DOWNSAMPLED_FASTQ}"
trap - EXIT

{
    echo "sample=${SAMPLE}"
    echo "input_fastq=${NON_RRNA}"
    echo "input_reads=${input_reads}"
    echo "target_reads=${DOWNSAMPLE_READS}"
    echo "output_fastq=${DOWNSAMPLED_FASTQ}"
    echo "output_reads=${output_reads}"
    echo "seed=${DOWNSAMPLE_SEED}"
    echo "compressor=${compressor}"
} > "${WORK}/logs/downsampling.${SAMPLE}.log"

