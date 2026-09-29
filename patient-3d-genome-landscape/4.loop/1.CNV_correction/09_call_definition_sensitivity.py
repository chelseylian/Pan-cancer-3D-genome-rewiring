#!/usr/bin/env python3
"""Audit how amplitude and tumor-support rules affect the Common gene set."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from workflow_config import ANNOTATION_ROOT, PRIMARY_RESOLUTION, RESULT_ROOT

ROOT = RESULT_ROOT
RUNNER_PATH = Path(__file__).resolve().parent / "03_run_hint_cnv.py"
SPEC = importlib.util.spec_from_file_location("hint_runner", RUNNER_PATH)
RUNNER = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(RUNNER)
RESOLUTION = PRIMARY_RESOLUTION


def canonical(value: str) -> str:
    value = str(value)
    return value if value.startswith("chr") else f"chr{value}"


def assign_segments(cancer: str, sample: str, threshold: float, bins: pd.DataFrame):
    path = (
        RUNNER.sample_dir(cancer, sample, RESOLUTION)
        / "HiNT_CNV_segments.standardized.tsv"
    )
    segments = pd.read_csv(path, sep="\t")
    states = np.zeros(len(bins), dtype=np.int8)
    for row in segments.itertuples(index=False):
        mean = float(row.segment_mean)
        state = 1 if mean > threshold else -1 if mean < -threshold else 0
        if state == 0:
            continue
        selected = (
            bins["chrom"].eq(row.chrom)
            & bins["start"].lt(int(row.end))
            & bins["end"].gt(int(row.start))
        )
        states[selected.to_numpy()] = state
    return states


def cancer_mask(cancer: str, threshold: float, minimum_tumors: int):
    build = RUNNER.SAMPLES[cancer]["build"]
    bins = pd.read_csv(
        ROOT
        / "01_references"
        / build
        / f"{build}_{RESOLUTION // 1000}kb_covariates.tsv",
        sep="\t",
    )[["chrom", "start", "end"]]
    bins = bins[bins["chrom"].isin(RUNNER.CANONICAL)].reset_index(drop=True)
    tumors = RUNNER.SAMPLES[cancer]["tumor"]
    normals = RUNNER.SAMPLES[cancer]["normal"]
    tumor_states = np.vstack(
        [assign_segments(cancer, sample, threshold, bins) for sample in tumors]
    )
    normal_states = np.vstack(
        [assign_segments(cancer, sample, threshold, bins) for sample in normals]
    )
    normal_majority = len(normals) // 2 + 1
    normal_gain = (normal_states == 1).sum(axis=0) >= normal_majority
    normal_loss = (normal_states == -1).sum(axis=0) >= normal_majority
    tumor_gain_n = (tumor_states == 1).sum(axis=0)
    tumor_loss_n = (tumor_states == -1).sum(axis=0)
    altered = ((tumor_gain_n >= minimum_tumors) & ~normal_gain) | (
        (tumor_loss_n >= minimum_tumors) & ~normal_loss
    )
    bins = bins.copy()
    bins["altered"] = altered
    return bins


def loop_file(cancer: str) -> Path:
    names = {
        "NSCLC": "NSCLC_diff_23chr_merged.consensus_ge3.sig.filtered.bedpe",
        "BRCA": "BRCA_diff_23chr_merged.consensus_ge3.sig.bedpe",
        "LAML": "LAML_diff_23chr_merged.consensus_ge3.sig.bedpe",
    }
    return ANNOTATION_ROOT / names[cancer]


def load_loops(cancer: str):
    path = loop_file(cancer)
    header = None
    with path.open() as handle:
        for line in handle:
            if line.startswith("#chr1"):
                header = line[1:].rstrip().split("\t")
                break
    loops = pd.read_csv(path, sep="\t", comment="#", names=header)
    loops["chr1"] = loops["chr1"].map(canonical)
    loops["chr2"] = loops["chr2"].map(canonical)
    return loops


def neutral_loop_keys(cancer: str, mask: pd.DataFrame):
    altered_by_chrom = {
        chrom: group[group["altered"]][["start", "end"]].to_numpy(int)
        for chrom, group in mask.groupby("chrom")
    }

    def anchor_altered(chrom, start, end):
        intervals = altered_by_chrom.get(chrom)
        if intervals is None or not len(intervals):
            return False
        return bool(np.any((intervals[:, 0] < end) & (intervals[:, 1] > start)))

    keys = set()
    loops = load_loops(cancer)
    for row in loops.itertuples(index=False):
        if anchor_altered(row.chr1, int(row.x1), int(row.x2)):
            continue
        if anchor_altered(row.chr2, int(row.y1), int(row.y2)):
            continue
        keys.add(
            (
                row.chr1,
                int(row.x1),
                int(row.x2),
                row.chr2,
                int(row.y1),
                int(row.y2),
            )
        )
    return keys, len(loops)


def neutral_genes(cancer: str, keys: set[tuple]):
    association = pd.read_csv(
        ANNOTATION_ROOT / cancer / f"{cancer}_diff_associated.genes.bed",
        sep="\t",
    )
    genes = set()
    for row in association.itertuples(index=False):
        key = (
            canonical(row.chr1),
            int(row.x1),
            int(row.x2),
            canonical(row.chr2),
            int(row.y1),
            int(row.y2),
        )
        if key not in keys:
            continue
        for column in ("anchor1_genes", "anchor2_genes"):
            value = getattr(row, column)
            if pd.notna(value) and str(value) != ".":
                genes.update(str(value).split(","))
    deg = pd.read_csv(
        ANNOTATION_ROOT / cancer / f"{cancer}_diff_deg_matched_results.csv"
    )
    significant = set(
        deg.loc[
            pd.to_numeric(deg["padj"], errors="coerce").lt(0.05), "external_gene_name"
        ]
        .dropna()
        .astype(str)
    )
    return genes.intersection(significant)


def main() -> None:
    rows = []
    for threshold in (0.3, 0.4, 0.5):
        for support_label in ("at_least_1", "at_least_2", "majority"):
            sets = {}
            result = {
                "segment_log2_threshold": threshold,
                "tumor_support_rule": support_label,
            }
            for cancer, config in RUNNER.SAMPLES.items():
                minimum = (
                    1
                    if support_label == "at_least_1"
                    else (
                        2
                        if support_label == "at_least_2"
                        else len(config["tumor"]) // 2 + 1
                    )
                )
                mask = cancer_mask(cancer, threshold, minimum)
                keys, total = neutral_loop_keys(cancer, mask)
                sets[cancer] = neutral_genes(cancer, keys)
                result[f"{cancer}_minimum_tumors"] = minimum
                result[f"{cancer}_CNV_bin_fraction"] = float(mask["altered"].mean())
                result[f"{cancer}_CN_neutral_loops"] = len(keys)
                result[f"{cancer}_total_loops"] = total
                result[f"{cancer}_CN_neutral_loop_DEGs"] = len(sets[cancer])
            common = set.intersection(*sets.values())
            result["Common_CN_neutral_genes"] = len(common)
            rows.append(result)
    output = ROOT / "09_tables" / "HiNT_call_definition_sensitivity.tsv"
    pd.DataFrame(rows).to_csv(output, sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
