#!/usr/bin/env python3
"""Recalculate the H3K27ac gene-peak Hi-C circos after HiNT CNV masking."""

from __future__ import annotations

import sys
from pathlib import Path as FilePath

sys.path.insert(0, str(FilePath(__file__).resolve().parents[4]))
from workflow_config import (
    MULTIOMICS_ROOT,
    REFERENCE_ROOT,
    CIRCOS_ROOT,
    COOL_ROOT,
    HINT_MASK,
)


import importlib.util
import os
from pathlib import Path

import cooler
import numpy as np
import pandas as pd

HERE = CIRCOS_ROOT / "H3K27ac"
PARENT = Path(__file__).resolve().parent
CALCULATION_SCRIPT = PARENT / "1.calculate_gene_h3k27ac_hic_interactions.py"
PLOTTING_SCRIPT = PARENT / "2.plot_gene_h3k27ac_hic_circular.py"
CNV_MASK = HINT_MASK


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def normalize_chromosome(value: object) -> str:
    value = str(value)
    return value if value.startswith("chr") else f"chr{value}"


def add_cnv_overlap_flags(candidate: pd.DataFrame) -> pd.DataFrame:
    mask = pd.read_csv(CNV_MASK, sep="\t")
    mask["chrom"] = mask["chrom"].map(normalize_chromosome)
    intervals = {
        chrom: (sub["start"].to_numpy(dtype=int), sub["end"].to_numpy(dtype=int))
        for chrom, sub in mask.groupby("chrom", sort=False)
    }

    def point_overlaps(chrom: object, position: object) -> bool:
        chromosome = normalize_chromosome(chrom)
        if chromosome not in intervals or pd.isna(position):
            return False
        starts, ends = intervals[chromosome]
        pos = int(position)
        return bool(np.any((starts <= pos) & (ends > pos)))

    result = candidate.copy()
    result["gene_endpoint_CNV"] = [
        point_overlaps(chrom, position)
        for chrom, position in zip(result["gene_chr"], result["gene_tss"])
    ]
    result["peak_endpoint_CNV"] = [
        point_overlaps(chrom, position)
        for chrom, position in zip(result["peak_chr"], result["peak_center"])
    ]
    result["CNV_associated"] = result["gene_endpoint_CNV"] | result["peak_endpoint_CNV"]
    return result


def extract_candidate_contacts(
    candidate: pd.DataFrame, cool_files: list[str]
) -> pd.DataFrame:
    """Extract requested balanced pixels without loading chromosome-wide matrices."""
    result = candidate.copy()
    unique_pairs = result[["bin_lo", "bin_hi"]].drop_duplicates()
    contact_columns = []

    for cool_file in cool_files:
        sample = os.path.basename(cool_file).replace(".cool", "")
        column = f"contact__{sample}"
        contact_columns.append(column)
        clr = cooler.Cooler(cool_file)
        try:
            selector = clr.matrix(balance=True, sparse=False)
        except Exception:
            selector = clr.matrix(balance=False, sparse=False)

        values = {}
        for row in unique_pairs.itertuples(index=False):
            pair = (int(row.bin_lo), int(row.bin_hi))
            try:
                value = float(np.asarray(selector[pair[0], pair[1]]).reshape(-1)[0])
            except Exception:
                value = 0.0
            values[pair] = value if np.isfinite(value) else 0.0

        result[column] = [
            values[(int(lo), int(hi))]
            for lo, hi in zip(result["bin_lo"], result["bin_hi"])
        ]

    result["n_valid_samples"] = result[contact_columns].notna().sum(axis=1)
    result["mean_contact"] = result[contact_columns].mean(axis=1, skipna=True)
    return (
        result.loc[result["mean_contact"] > 0]
        .sort_values("mean_contact", ascending=False)
        .reset_index(drop=True)
    )


def calculate_interactions():
    calc = load_module("original_h3k27ac_calculation", CALCULATION_SCRIPT)
    calc.OUTPUT_DIR = str(HERE)

    peaks = calc.load_h3k27ac_peak_file(calc.H3K27AC_PEAK_FILE)
    strong_peaks = calc.filter_strong_h3k27ac_peaks(peaks)
    strong_peaks.to_csv(
        HERE / "strong_differential_h3k27ac_peaks_used_initial.csv", index=False
    )

    genes = calc.load_gene_file(calc.GENE_FILE)
    strong_genes = calc.filter_candidate_genes_log2fc_moderate(genes)
    annotation = calc.load_gene_annotation(calc.ANNOTATION_FILE)
    strong_genes = strong_genes.merge(annotation, on="gene_name", how="left")
    strong_genes = strong_genes.dropna(subset=["chr", "tss"]).copy()
    strong_genes["tss"] = strong_genes["tss"].astype(int)
    strong_peaks = calc.add_force_gene_nearby_h3k27ac_peaks(
        strong_peaks=strong_peaks,
        all_peaks=peaks,
        strong_genes=strong_genes,
    )
    strong_genes["promoter_start"] = (
        (strong_genes["tss"] - calc.PROMOTER_UPSTREAM).clip(lower=0).astype(int)
    )
    strong_genes["promoter_end"] = (
        strong_genes["tss"] + calc.PROMOTER_DOWNSTREAM
    ).astype(int)

    cool_files = calc.find_cool_files(calc.COOL_DIR)
    binsize, _, bins_by_chr = calc.load_bins_from_cool(cool_files[0])
    if binsize != 10_000:
        raise ValueError(f"Expected 10-kb cool files, observed {binsize}")
    strong_genes = calc.assign_positions_to_bins(
        strong_genes, "chr", "tss", bins_by_chr, "gene_bin"
    )
    strong_peaks = calc.assign_positions_to_bins(
        strong_peaks, "chr", "peak_center", bins_by_chr, "peak_bin"
    )
    strong_genes.to_csv(HERE / "strong_differential_genes_used.csv", index=False)
    strong_peaks.to_csv(
        HERE / "strong_differential_h3k27ac_peaks_used_with_bins.csv", index=False
    )

    candidate = calc.build_candidate_pairs_binned(strong_genes, strong_peaks)
    audited = add_cnv_overlap_flags(candidate)
    audited.to_csv(
        HERE / "candidate_gene_h3k27ac_pairs_HiNT_CNV_audit.csv", index=False
    )
    neutral = audited.loc[~audited["CNV_associated"]].copy()
    neutral.to_csv(
        HERE / "candidate_cis_gene_h3k27ac_peak_pairs_binned.csv", index=False
    )
    if neutral.empty:
        raise RuntimeError("No CN-neutral gene-H3K27ac candidates remain")

    interactions = extract_candidate_contacts(neutral, cool_files)
    interactions = calc.select_final_interactions_score_based_log2fc_moderate(
        interactions, output_dir=str(HERE)
    )
    interactions.to_csv(HERE / "gene_h3k27ac_hic_interactions_all.csv", index=False)
    if interactions.empty:
        raise RuntimeError("No positive-contact CN-neutral interactions remain")

    pd.DataFrame(
        [
            {
                "candidate_pairs_before_CNV_filter": len(audited),
                "CNV_associated_candidate_pairs": int(audited["CNV_associated"].sum()),
                "CN_neutral_candidate_pairs": len(neutral),
                "CN_neutral_candidate_genes": neutral["gene_name"].nunique(),
                "positive_selected_interactions": len(interactions),
                "selected_genes": interactions["gene_name"].nunique(),
                "selected_peaks": interactions["peak_id"].nunique(),
            }
        ]
    ).to_csv(HERE / "CNV_filter_summary.tsv", sep="\t", index=False)


def draw_figure():
    plot = load_module("original_h3k27ac_circos", PLOTTING_SCRIPT)
    plot.INPUT_INTERACTION_FILE = str(HERE / "gene_h3k27ac_hic_interactions_all.csv")
    plot.OUTPUT_DIR = str(HERE)
    plot.main()


def main():
    HERE.mkdir(parents=True, exist_ok=True)
    calculate_interactions()
    draw_figure()


if __name__ == "__main__":
    main()
