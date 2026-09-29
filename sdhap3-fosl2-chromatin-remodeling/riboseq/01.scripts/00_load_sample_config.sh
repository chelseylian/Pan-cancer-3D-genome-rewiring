#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "Usage: source 00_load_sample_config.sh SAMPLE" >&2
    return 2 2>/dev/null || exit 2
fi

SAMPLE="$1"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RIBOSEQ_CODE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
REPOSITORY_ROOT="$(cd "${RIBOSEQ_CODE_DIR}/../.." && pwd)"
CONFIG_FILE="${RIBOSEQ_CODE_DIR}/00.config/config.sh"
SAMPLE_TABLE="${RIBOSEQ_CODE_DIR}/00.config/samples.tsv"

if [[ ! -f "${CONFIG_FILE}" ]]; then
    echo "Missing ${CONFIG_FILE}. Copy config.example.sh to config.sh first." >&2
    return 2 2>/dev/null || exit 2
fi

# shellcheck source=/dev/null
source "${CONFIG_FILE}"

sample_record="$({
    awk -F '\t' -v sample="${SAMPLE}" '
        NR > 1 && $1 == sample { print $0; found = 1 }
        END { if (!found) exit 1 }
    ' "${SAMPLE_TABLE}"
} || true)"

if [[ -z "${sample_record}" ]]; then
    echo "Sample ${SAMPLE} was not found in ${SAMPLE_TABLE}." >&2
    return 2 2>/dev/null || exit 2
fi

IFS=$'\t' read -r SAMPLE CELL_LINE RAW_FASTQ_RELATIVE <<< "${sample_record}"

resolve_repo_path() {
    local path="$1"
    if [[ "${path}" = /* ]]; then
        printf '%s\n' "${path}"
    else
        printf '%s/%s\n' "${REPOSITORY_ROOT}" "${path}"
    fi
}

WORK="$(resolve_repo_path "${RIBOSEQ_ROOT}/${SAMPLE}")"
RAW_FASTQ="$(resolve_repo_path "${RAW_FASTQ_RELATIVE}")"
GENOME_FASTA="$(resolve_repo_path "${GENOME_FASTA}")"
GENOME_GTF="$(resolve_repo_path "${GENOME_GTF}")"
STAR_INDEX="$(resolve_repo_path "${STAR_INDEX}")"
RRNA_INDEX="$(resolve_repo_path "${RRNA_INDEX}")"

TRIM1="${WORK}/fastq/${SAMPLE}_trim1.fastq.gz"
TRIM2="${WORK}/fastq/${SAMPLE}_trim2.fastq.gz"
TRIM3="${WORK}/fastq/${SAMPLE}_trim3.fastq.gz"
NON_RRNA="${WORK}/fastq/${SAMPLE}.non_rRNA.fastq.gz"
DOWNSAMPLED_FASTQ="${WORK}/fastq/${SAMPLE}.non_rRNA.downsampled_32M.fastq.gz"

STAR_PREFIX="${WORK}/star/${SAMPLE}."
GENOME_BAM="${WORK}/bam/${SAMPLE}.genome.sorted.bam"
TRANSCRIPTOME_BAM="${WORK}/bam/${SAMPLE}.transcriptome.sorted.bam"

export SAMPLE CELL_LINE WORK RAW_FASTQ
export GENOME_FASTA GENOME_GTF STAR_INDEX RRNA_INDEX
export TRIM1 TRIM2 TRIM3 NON_RRNA DOWNSAMPLED_FASTQ
export STAR_PREFIX GENOME_BAM TRANSCRIPTOME_BAM

