#!/usr/bin/env python3
"""Standardize HiNT segments and remove CNV-associated differential loops."""

from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from importlib.util import module_from_spec, spec_from_file_location

from workflow_config import (
    ANNOTATION_ROOT,
    MINIMUM_SAME_DIRECTION_TUMOR_SUPPORT,
    RESULT_ROOT,
)

ROOT = RESULT_ROOT
RUNNER_PATH = Path(__file__).resolve().parent / "03_run_hint_cnv.py"
SPEC = spec_from_file_location("hint_runner", RUNNER_PATH)
RUNNER = module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(RUNNER)

LOOP_FILES = {
    "NSCLC": "NSCLC_diff_23chr_merged.consensus_ge3.sig.filtered.bedpe",
    "BRCA": "BRCA_diff_23chr_merged.consensus_ge3.sig.bedpe",
    "LAML": "LAML_diff_23chr_merged.consensus_ge3.sig.bedpe",
}
MINIMUM_TUMOR_SUPPORT = MINIMUM_SAME_DIRECTION_TUMOR_SUPPORT


def bh_adjust(pvalues: pd.Series) -> np.ndarray:
    values = pd.to_numeric(pvalues, errors="coerce").to_numpy(float)
    adjusted = np.full(len(values), np.nan)
    finite = np.isfinite(values)
    p = values[finite]
    if not len(p):
        return adjusted
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    restored = np.empty(len(ranked))
    restored[order] = np.minimum(q, 1.0)
    adjusted[finite] = restored
    return adjusted


def standardize_sample(cancer: str, sample: str, resolution: int) -> pd.DataFrame:
    directory = RUNNER.sample_dir(cancer, sample, resolution)
    source = directory / "hint_bicseq_segments.tsv"
    segments = pd.read_csv(source, sep="\t")
    required = {
        "chrom",
        "start",
        "end",
        "binNum",
        "log2.copyRatio",
    }
    missing = required.difference(segments.columns)
    if missing:
        raise ValueError(f"Missing BIC-seq2 fields in {source}: {sorted(missing)}")
    # BIC-seq2 0.7.2 emits one bootstrap p-value in one-sample mode.  Older
    # releases can additionally label the same one-sample comparison as
    # pvalue.TumorVsExpected.
    pvalue_column = (
        "pvalue.TumorVsExpected"
        if "pvalue.TumorVsExpected" in segments.columns
        else "pvalue"
    )
    if pvalue_column not in segments.columns:
        raise ValueError(f"No bootstrap p-value found in {source}")
    segments = segments.rename(
        columns={
            "log2.copyRatio": "segment_mean",
            pvalue_column: "pvalue_tumor_vs_expected",
        }
    )
    segments["start"] = segments["start"].astype(int)
    # BIC-seq2 reports inclusive segment ends; BED/loop coordinates are half-open.
    segments["end_inclusive"] = segments["end"].astype(int)
    segments["end"] = segments["end_inclusive"] + 1
    segments["qvalue_tumor_vs_expected"] = bh_adjust(
        segments["pvalue_tumor_vs_expected"]
    )
    segments["bootstrap_significant_BH_q05"] = segments["qvalue_tumor_vs_expected"].le(
        0.05
    )
    # HiNT's published evaluation defines gain and loss after BIC-seq2
    # segmentation using log2 copy-ratio thresholds of +0.3 and -0.3.
    segments["CNV_called"] = segments["segment_mean"].abs().gt(0.3)
    segments["state"] = "CN-neutral"
    segments.loc[segments["CNV_called"] & segments["segment_mean"].gt(0), "state"] = (
        "relative_gain"
    )
    segments.loc[segments["CNV_called"] & segments["segment_mean"].lt(0), "state"] = (
        "relative_loss"
    )
    segments["cancer_type"] = cancer
    segments["sample_id"] = sample
    segments["sample_role"] = next(
        role for role in ("tumor", "normal") if sample in RUNNER.SAMPLES[cancer][role]
    )
    segments["genome_build"] = RUNNER.SAMPLES[cancer]["build"]
    segments["resolution"] = resolution
    output = directory / "HiNT_CNV_segments.standardized.tsv"
    segments.to_csv(output, sep="\t", index=False)
    called = segments[segments["CNV_called"]].copy()
    called[
        ["chrom", "start", "end", "state", "segment_mean", "qvalue_tumor_vs_expected"]
    ].to_csv(directory / "HiNT_CNV_calls.bed", sep="\t", index=False, header=False)
    return segments


def read_bedpe(path: Path) -> pd.DataFrame:
    header = None
    with path.open() as handle:
        for line in handle:
            if line.startswith("#chr1"):
                header = line[1:].rstrip("\n").split("\t")
                break
    if header is None:
        raise ValueError(f"No #chr1 header found in {path}")
    frame = pd.read_csv(path, sep="\t", comment="#", names=header)
    frame["chr1"] = frame["chr1"].astype(str).map(canonical_chrom)
    frame["chr2"] = frame["chr2"].astype(str).map(canonical_chrom)
    return frame


def canonical_chrom(value: str) -> str:
    value = str(value)
    return value if value.startswith("chr") else f"chr{value}"


def loop_key(row) -> tuple:
    return (
        canonical_chrom(row.chr1),
        int(row.x1),
        int(row.x2),
        canonical_chrom(row.chr2),
        int(row.y1),
        int(row.y2),
    )


def build_interval_index(sample_segments: dict[str, pd.DataFrame]):
    index = defaultdict(list)
    for sample, segments in sample_segments.items():
        called = segments[segments["CNV_called"]]
        for row in called.itertuples(index=False):
            index[row.chrom].append(
                (
                    int(row.start),
                    int(row.end),
                    row.state,
                    sample,
                    float(row.segment_mean),
                )
            )
    for chrom in index:
        index[chrom].sort(key=lambda item: item[0])
    return index


def build_control_filtered_index(
    cancer: str,
    resolution: int,
    all_segments: dict,
    output_dir: Path,
):
    """Build a tumor-union mask after removing recurrent normal artifacts.

    A bin is considered a recurrent normal artifact only when a strict
    majority of controls carries the same HiNT gain/loss state.  This removes
    reproducible assay/reference coverage troughs without selecting a
    favorable individual normal sample.
    """
    build = RUNNER.SAMPLES[cancer]["build"]
    bins = pd.read_csv(
        ROOT
        / "01_references"
        / build
        / f"{build}_{resolution // 1000}kb_covariates.tsv",
        sep="\t",
    )[["chrom", "start", "end"]].copy()
    bins = bins[bins["chrom"].isin(RUNNER.CANONICAL)].reset_index(drop=True)

    def assign_states(sample: str) -> tuple[np.ndarray, np.ndarray]:
        states = np.full(len(bins), "CN-neutral", dtype=object)
        means = np.zeros(len(bins), dtype=float)
        segments = all_segments[(cancer, sample)]
        for segment in segments[segments["CNV_called"]].itertuples(index=False):
            selected = (
                bins["chrom"].eq(segment.chrom)
                & bins["start"].lt(int(segment.end))
                & bins["end"].gt(int(segment.start))
            )
            states[selected.to_numpy()] = segment.state
            means[selected.to_numpy()] = float(segment.segment_mean)
        return states, means

    normal_names = RUNNER.SAMPLES[cancer]["normal"]
    tumor_names = RUNNER.SAMPLES[cancer]["tumor"]
    normal_states = {sample: assign_states(sample)[0] for sample in normal_names}
    tumor_profiles = {sample: assign_states(sample) for sample in tumor_names}
    majority = len(normal_names) // 2 + 1
    normal_gain_n = np.sum(
        np.vstack([normal_states[s] == "relative_gain" for s in normal_names]),
        axis=0,
    )
    normal_loss_n = np.sum(
        np.vstack([normal_states[s] == "relative_loss" for s in normal_names]),
        axis=0,
    )
    artifact_state = np.full(len(bins), "none", dtype=object)
    artifact_state[normal_gain_n >= majority] = "relative_gain"
    artifact_state[normal_loss_n >= majority] = "relative_loss"

    rows = []
    for position, bin_row in bins.iterrows():
        candidate_hits = []
        for sample in tumor_names:
            states, means = tumor_profiles[sample]
            state = states[position]
            if state == "CN-neutral" or state == artifact_state[position]:
                continue
            candidate_hits.append((state, sample, means[position]))
        retained_states = {
            state
            for state in ("relative_gain", "relative_loss")
            if sum(hit[0] == state for hit in candidate_hits) >= MINIMUM_TUMOR_SUPPORT
        }
        hits = [hit for hit in candidate_hits if hit[0] in retained_states]
        states_here = sorted({hit[0] for hit in hits})
        combined_state = (
            "CN-neutral"
            if not states_here
            else states_here[0] if len(states_here) == 1 else "mixed_gain_loss"
        )
        rows.append(
            {
                "chrom": bin_row.chrom,
                "start": int(bin_row.start),
                "end": int(bin_row.end),
                "normal_gain_count": int(normal_gain_n[position]),
                "normal_loss_count": int(normal_loss_n[position]),
                "normal_artifact_state": artifact_state[position],
                "tumor_CNV_state": combined_state,
                "tumor_samples": ",".join(sorted({hit[1] for hit in hits})) or ".",
                "maximum_absolute_segment_mean": max(
                    [abs(hit[2]) for hit in hits], default=0.0
                ),
            }
        )
    mask = pd.DataFrame(rows)
    mask.to_csv(
        output_dir / "cancer_level_HiNT_CNV_bin_mask.tsv", sep="\t", index=False
    )

    # Merge adjacent bins only when their state and supporting sample set match.
    merged = []
    altered = mask[mask["tumor_CNV_state"] != "CN-neutral"]
    for chrom, chromosome in altered.groupby("chrom", sort=False):
        chromosome = chromosome.sort_values("start")
        current = None
        for row in chromosome.itertuples(index=False):
            signature = (row.tumor_CNV_state, row.tumor_samples)
            if (
                current is not None
                and current["end"] == int(row.start)
                and current["signature"] == signature
            ):
                current["end"] = int(row.end)
                current["maximum_absolute_segment_mean"] = max(
                    current["maximum_absolute_segment_mean"],
                    float(row.maximum_absolute_segment_mean),
                )
            else:
                if current is not None:
                    merged.append(current)
                current = {
                    "chrom": chrom,
                    "start": int(row.start),
                    "end": int(row.end),
                    "state": row.tumor_CNV_state,
                    "samples": row.tumor_samples,
                    "maximum_absolute_segment_mean": float(
                        row.maximum_absolute_segment_mean
                    ),
                    "signature": signature,
                }
        if current is not None:
            merged.append(current)
    merged_frame = pd.DataFrame(merged)
    if not merged_frame.empty:
        merged_frame = merged_frame.drop(columns="signature")
    merged_frame.to_csv(
        output_dir / "cancer_level_HiNT_CNV_mask.bed",
        sep="\t",
        index=False,
    )

    index = defaultdict(list)
    for row in merged_frame.itertuples(index=False):
        for sample in str(row.samples).split(","):
            index[row.chrom].append(
                (
                    int(row.start),
                    int(row.end),
                    row.state,
                    sample,
                    float(row.maximum_absolute_segment_mean),
                )
            )
    for chrom in index:
        index[chrom].sort(key=lambda item: item[0])
    return index, mask


def anchor_hits(index, chrom: str, start: int, end: int):
    hits = []
    for seg_start, seg_end, state, sample, mean in index.get(chrom, []):
        if seg_start >= end:
            break
        if seg_end > start:
            hits.append((state, sample, mean))
    return hits


def summarize_anchor(hits) -> str:
    states = sorted({hit[0] for hit in hits})
    if not states:
        return "CN-neutral"
    if len(states) == 1:
        return states[0]
    return "mixed_gain_loss"


def filter_cancer(cancer: str, resolution: int, all_segments: dict) -> dict:
    tumor_segments = {
        sample: all_segments[(cancer, sample)]
        for sample in RUNNER.SAMPLES[cancer]["tumor"]
    }
    output_dir = ROOT / "03_CN_neutral_loops" / cancer / f"res_{resolution // 1000}kb"
    output_dir.mkdir(parents=True, exist_ok=True)
    index, cancer_mask = build_control_filtered_index(
        cancer, resolution, all_segments, output_dir
    )
    loops = read_bedpe(ANNOTATION_ROOT / LOOP_FILES[cancer])
    annotations = []
    for loop_id, row in enumerate(loops.itertuples(index=False)):
        hits1 = anchor_hits(index, row.chr1, int(row.x1), int(row.x2))
        hits2 = anchor_hits(index, row.chr2, int(row.y1), int(row.y2))
        annotations.append(
            {
                "chr1": row.chr1,
                "start1": int(row.x1),
                "end1": int(row.x2),
                "chr2": row.chr2,
                "start2": int(row.y1),
                "end2": int(row.y2),
                "loop_id": loop_id,
                "anchor1_CNV": summarize_anchor(hits1),
                "anchor2_CNV": summarize_anchor(hits2),
                "anchor1_CNV_samples": ",".join(sorted({x[1] for x in hits1})) or ".",
                "anchor2_CNV_samples": ",".join(sorted({x[1] for x in hits2})) or ".",
                "anchor1_max_abs_segment_mean": max(
                    [abs(x[2]) for x in hits1], default=0
                ),
                "anchor2_max_abs_segment_mean": max(
                    [abs(x[2]) for x in hits2], default=0
                ),
                "CNV_associated": bool(hits1 or hits2),
                "CN_neutral": not bool(hits1 or hits2),
                "overlap_category": (
                    "both_anchors_CNV"
                    if hits1 and hits2
                    else (
                        "anchor1_CNV"
                        if hits1
                        else "anchor2_CNV" if hits2 else "both_neutral"
                    )
                ),
            }
        )
    annotated = pd.DataFrame(annotations)
    annotated.to_csv(
        output_dir / "differential_loop_HiNT_CNV_annotation.tsv",
        sep="\t",
        index=False,
    )
    neutral_ids = set(annotated.loc[annotated["CN_neutral"], "loop_id"])
    loops.loc[loops.index.isin(neutral_ids)].to_csv(
        output_dir / "CN_neutral_differential_loops.bedpe",
        sep="\t",
        index=False,
    )

    associated = pd.read_csv(
        ANNOTATION_ROOT / cancer / f"{cancer}_diff_associated.genes.bed", sep="\t"
    )
    neutral_keys = {
        (
            row.chr1,
            row.start1,
            row.end1,
            row.chr2,
            row.start2,
            row.end2,
        )
        for row in annotated[annotated["CN_neutral"]].itertuples(index=False)
    }
    genes = set()
    retained_gene_rows = []
    for row in associated.itertuples(index=False):
        if loop_key(row) not in neutral_keys:
            continue
        retained_gene_rows.append(row)
        for column in ("anchor1_genes", "anchor2_genes"):
            value = getattr(row, column)
            if pd.notna(value) and str(value) != ".":
                genes.update(str(value).split(","))
    deg = pd.read_csv(
        ANNOTATION_ROOT / cancer / f"{cancer}_diff_deg_matched_results.csv"
    )
    significant_deg = set(
        deg.loc[
            pd.to_numeric(deg["padj"], errors="coerce").lt(0.05), "external_gene_name"
        ]
        .dropna()
        .astype(str)
    )
    neutral_deg = sorted(genes.intersection(significant_deg))
    pd.Series(neutral_deg, name="gene").to_csv(
        output_dir / f"{cancer}_CN_neutral_loop_DEG.txt", index=False, header=False
    )
    summary = {
        "cancer_type": cancer,
        "resolution": resolution,
        "CNV_call_rule": "HiNT official segmented log2 copy ratio >+0.3 or <-0.3",
        "minimum_same_direction_tumor_support": MINIMUM_TUMOR_SUPPORT,
        "normal_artifact_filter": "same-direction call in a strict majority of cancer-matched controls",
        "tumor_samples": len(tumor_segments),
        "normal_samples": len(RUNNER.SAMPLES[cancer]["normal"]),
        "differential_loops": len(annotated),
        "CNV_associated_loops": int(annotated["CNV_associated"].sum()),
        "CN_neutral_loops": int(annotated["CN_neutral"].sum()),
        "CNV_associated_fraction": float(annotated["CNV_associated"].mean()),
        "CN_neutral_loop_DEGs": len(neutral_deg),
        "recurrent_normal_artifact_bin_fraction": float(
            cancer_mask["normal_artifact_state"].ne("none").mean()
        ),
        "control_filtered_tumor_CNV_bin_fraction": float(
            cancer_mask["tumor_CNV_state"].ne("CN-neutral").mean()
        ),
    }
    pd.DataFrame([summary]).to_csv(output_dir / "summary.tsv", sep="\t", index=False)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--resolution", type=int, choices=(50_000, 100_000))
    args = parser.parse_args()
    resolutions = [args.resolution] if args.resolution else [50_000, 100_000]
    summaries = []
    call_summaries = []
    for resolution in resolutions:
        all_segments = {}
        for cancer, config in RUNNER.SAMPLES.items():
            for role in ("tumor", "normal"):
                for sample in config[role]:
                    segments = standardize_sample(cancer, sample, resolution)
                    all_segments[(cancer, sample)] = segments
                    autosomal_bp = float(segments.groupby("chrom")["end"].max().sum())
                    called_bp = float(
                        (
                            segments.loc[segments["CNV_called"], "end"]
                            - segments.loc[segments["CNV_called"], "start"]
                        ).sum()
                    )
                    call_summaries.append(
                        {
                            "cancer_type": cancer,
                            "sample_id": sample,
                            "role": role,
                            "resolution": resolution,
                            "segments": len(segments),
                            "called_segments": int(segments["CNV_called"].sum()),
                            "relative_gain_segments": int(
                                (segments["state"] == "relative_gain").sum()
                            ),
                            "relative_loss_segments": int(
                                (segments["state"] == "relative_loss").sum()
                            ),
                            "called_bp": called_bp,
                            "CNV_burden": (
                                called_bp / autosomal_bp if autosomal_bp else np.nan
                            ),
                            "maximum_absolute_segment_mean": float(
                                segments["segment_mean"].abs().max()
                            ),
                        }
                    )
        for cancer in RUNNER.SAMPLES:
            summaries.append(filter_cancer(cancer, resolution, all_segments))
    table_dir = ROOT / "09_tables"
    table_dir.mkdir(exist_ok=True)
    pd.DataFrame(call_summaries).to_csv(
        table_dir / "HiNT_CNV_sample_summary.tsv", sep="\t", index=False
    )
    pd.DataFrame(summaries).to_csv(
        table_dir / "HiNT_CNV_loop_robustness_summary.tsv", sep="\t", index=False
    )


if __name__ == "__main__":
    main()
