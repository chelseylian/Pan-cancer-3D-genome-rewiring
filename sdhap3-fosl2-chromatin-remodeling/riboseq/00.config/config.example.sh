#!/usr/bin/env bash

# Copy this file to config.sh and update paths for the local installation.
# All paths are resolved relative to this repository unless explicitly changed.

RIBOSEQ_ROOT="data/riboseq"
REFERENCE_ROOT="reference/riboseq/hg38"

THREADS=16
DOWNSAMPLE_READS=32000000
DOWNSAMPLE_SEED=2026

GENOME_FASTA="${REFERENCE_ROOT}/hg38.fa"
GENOME_GTF="${REFERENCE_ROOT}/hg38.knownGene.gtf"
STAR_INDEX="${REFERENCE_ROOT}/hg38_STAR"
RRNA_INDEX="${REFERENCE_ROOT}/hg38_rRNA/hg38_rRNA"

# rRNA depletion is performed on the first-round trimmed FASTQ (TRIM1).

# STAR alignment and downstream ORF annotation use hg38 coordinates.
RIBOCODE_GTF="${GENOME_GTF}"
