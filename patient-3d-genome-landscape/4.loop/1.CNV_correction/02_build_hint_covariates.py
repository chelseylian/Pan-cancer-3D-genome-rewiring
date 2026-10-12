#!/usr/bin/env python3
"""Build HiNT-CNV GC, mappability, and DpnII covariates."""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from Bio import SeqIO

from workflow_config import REFERENCE_ROOT, RESOLUTIONS, RESULT_ROOT

ROOT = RESULT_ROOT
REFERENCE_DIR = ROOT / "01_references"
CANONICAL = [f"chr{i}" for i in range(1, 23)]

REFERENCE_CONFIG = {
    "hg19": {
        "fasta": REFERENCE_ROOT / "hg19.fa",
        "mappability": REFERENCE_ROOT / "hg19/wgEncodeCrgMapabilityAlign50mer.bw",
        "mappability_source": (
            "https://hgdownload.soe.ucsc.edu/gbdb/hg19/bbi/"
            "wgEncodeCrgMapabilityAlign50mer.bw"
        ),
    },
    "hg38": {
        "fasta": REFERENCE_ROOT / "hg38/hg38.fa",
        "mappability": REFERENCE_ROOT / "hg38/k50.Umap.MultiTrackMappability.bw",
        "mappability_source": (
            "https://hgdownload.soe.ucsc.edu/gbdb/hg38/hoffmanMappability/"
            "k50.Umap.MultiTrackMappability.bw"
        ),
    },
}


def gc_fraction(sequence: str) -> float:
    sequence = sequence.upper()
    if not sequence:
        return np.nan
    return (sequence.count("G") + sequence.count("C")) / len(sequence)


def dpnii_counts(sequence: str, resolution: int) -> np.ndarray:
    n_bins = math.ceil(len(sequence) / resolution)
    counts = np.zeros(n_bins, dtype=np.int64)
    for match in re.finditer("GATC", sequence.upper()):
        counts[match.start() // resolution] += 1
    return counts


def mappability_means(
    bigwig: pyBigWig.pyBigWig,
    chrom: str,
    chrom_length: int,
    resolution: int,
) -> list[float]:
    values = []
    for start in range(0, chrom_length, resolution):
        end = min(start + resolution, chrom_length)
        value = bigwig.stats(chrom, start, end, type="mean", exact=True)[0]
        values.append(0.0 if value is None or not np.isfinite(value) else value)
    return values


def build_for_genome(build: str) -> None:
    config = REFERENCE_CONFIG[build]
    fasta = config["fasta"]
    bigwig_path = config["mappability"]
    if not fasta.exists():
        raise FileNotFoundError(fasta)
    if not bigwig_path.exists():
        raise FileNotFoundError(
            f"Missing mappability track: {bigwig_path}\n"
            f"Download from: {config['mappability_source']}"
        )

    output_dir = REFERENCE_DIR / build
    output_dir.mkdir(parents=True, exist_ok=True)
    rows_by_resolution = {resolution: [] for resolution in RESOLUTIONS}
    lengths = []

    with pyBigWig.open(str(bigwig_path)) as bigwig:
        for record in SeqIO.parse(str(fasta), "fasta"):
            chrom = record.id.split()[0]
            if chrom not in CANONICAL:
                continue
            sequence = str(record.seq).upper()
            chrom_length = len(sequence)
            lengths.append((chrom, chrom_length))

            for resolution in RESOLUTIONS:
                cut_counts = dpnii_counts(sequence, resolution)
                map_scores = mappability_means(bigwig, chrom, chrom_length, resolution)
                for bin_index, start in enumerate(range(0, chrom_length, resolution)):
                    end = min(start + resolution, chrom_length)
                    rows_by_resolution[resolution].append(
                        {
                            "chrom": chrom,
                            "start": start,
                            "end": end,
                            "bin_index": bin_index,
                            "gcper": gc_fraction(sequence[start:end]),
                            "mapscore": map_scores[bin_index],
                            "cutSitesNumber": int(cut_counts[bin_index]),
                        }
                    )

    pd.DataFrame(lengths, columns=["chrom", "length"]).to_csv(
        output_dir / f"{build}.len", sep="\t", index=False, header=False
    )
    for resolution, rows in rows_by_resolution.items():
        output = output_dir / f"{build}_{resolution // 1000}kb_covariates.tsv"
        pd.DataFrame(rows).to_csv(output, sep="\t", index=False)

    provenance = pd.DataFrame(
        [
            {
                "genome_build": build,
                "fasta": str(fasta),
                "mappability_file": str(bigwig_path),
                "mappability_source": config["mappability_source"],
                "restriction_enzyme": "DpnII",
                "restriction_motif": "GATC",
            }
        ]
    )
    provenance.to_csv(output_dir / "reference_provenance.tsv", sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genome", choices=sorted(REFERENCE_CONFIG))
    args = parser.parse_args()
    builds = [args.genome] if args.genome else sorted(REFERENCE_CONFIG)
    for build in builds:
        build_for_genome(build)


if __name__ == "__main__":
    main()
