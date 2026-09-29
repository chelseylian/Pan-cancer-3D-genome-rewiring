#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 SAMPLE" >&2
    exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=00_load_sample_config.sh
source "${SCRIPT_DIR}/00_load_sample_config.sh" "$1"

mkdir -p "${STAR_INDEX}" "${WORK}/star" "${WORK}/bam" "${WORK}/logs"

if [[ ! -s "${STAR_INDEX}/Genome" ]]; then
    STAR \
        --runThreadN "${THREADS}" \
        --runMode genomeGenerate \
        --genomeDir "${STAR_INDEX}" \
        --genomeFastaFiles "${GENOME_FASTA}" \
        --sjdbGTFfile "${GENOME_GTF}"
fi

STAR \
    --runThreadN "${THREADS}" \
    --runRNGseed 0 \
    --genomeDir "${STAR_INDEX}" \
    --sjdbGTFfile "${GENOME_GTF}" \
    --readFilesIn "${DOWNSAMPLED_FASTQ}" \
    --readFilesCommand zcat \
    --outFileNamePrefix "${STAR_PREFIX}" \
    --outSAMtype BAM Unsorted \
    --outSAMstrandField intronMotif \
    --outSAMattributes All \
    --outSAMattrRGline "ID:${SAMPLE}" "SM:${SAMPLE}" \
    --outFilterMultimapNmax 20 \
    --alignSJDBoverhangMin 1 \
    --alignEndsType EndToEnd \
    --quantMode TranscriptomeSAM \
    --quantTranscriptomeSAMoutput BanSingleEnd \
    --twopassMode Basic

samtools sort \
    -@ "${THREADS}" \
    -o "${GENOME_BAM}" \
    "${STAR_PREFIX}Aligned.out.bam"

samtools index -@ "${THREADS}" "${GENOME_BAM}"

samtools sort \
    -@ "${THREADS}" \
    -o "${TRANSCRIPTOME_BAM}" \
    "${STAR_PREFIX}Aligned.toTranscriptome.out.bam"

