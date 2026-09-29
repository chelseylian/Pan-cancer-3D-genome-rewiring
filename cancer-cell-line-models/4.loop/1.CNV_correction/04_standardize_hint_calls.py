#!/usr/bin/env python3
"""Standardize HiNT segments and classify relative CN at the official threshold."""

from pathlib import Path

import numpy as np
import pandas as pd

from workflow_config import HINT_LOG2_RATIO_CUTOFF, RESULT_ROOT

BASE = RESULT_ROOT
MANIFEST = BASE / "00_input_audit/cell_line_HiNT_input_manifest.tsv"
COVARIATES = BASE / "01_references/hg19/hg19_100kb_covariates.tsv"
THRESHOLD = HINT_LOG2_RATIO_CUTOFF


def bh_adjust(values: pd.Series) -> np.ndarray:
    p = pd.to_numeric(values, errors="coerce").to_numpy(float)
    out = np.full(len(p), np.nan)
    valid = np.isfinite(p)
    ranked = p[valid]
    if not len(ranked):
        return out
    order = np.argsort(ranked)
    q = ranked[order] * len(ranked) / np.arange(1, len(ranked) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    restored = np.empty(len(ranked))
    restored[order] = np.minimum(q, 1.0)
    out[valid] = restored
    return out


def main() -> None:
    manifest = pd.read_csv(MANIFEST, sep="\t")
    bins = pd.read_csv(COVARIATES, sep="\t")[["chrom", "start", "end"]]
    summaries = []
    all_calls = []
    for record in manifest.itertuples(index=False):
        directory = BASE / "02_HiNT_CNV" / record.cell_line
        segments = pd.read_csv(directory / "hint_bicseq_segments.tsv", sep="\t")
        segments = segments.rename(
            columns={"log2.copyRatio": "segment_mean", "pvalue": "bootstrap_pvalue"}
        )
        segments["start"] = segments.start.astype(int)
        segments["end_inclusive"] = segments.end.astype(int)
        segments["end"] = segments.end_inclusive + 1
        segments["bootstrap_BH_qvalue"] = bh_adjust(segments.bootstrap_pvalue)
        segments["cn_state"] = "CN_neutral"
        segments.loc[segments.segment_mean.gt(THRESHOLD), "cn_state"] = "relative_gain"
        segments.loc[segments.segment_mean.lt(-THRESHOLD), "cn_state"] = "relative_loss"
        segments["cell_line"] = record.cell_line
        segments["cancer"] = record.cancer
        segments.to_csv(
            directory / "HiNT_CNV_segments.standardized.tsv", sep="\t", index=False
        )
        calls = segments.loc[segments.cn_state.ne("CN_neutral")].copy()
        calls[["chrom", "start", "end", "cn_state", "segment_mean"]].to_csv(
            directory / "HiNT_CNV_calls.bed", sep="\t", index=False, header=False
        )
        all_calls.append(calls)

        profile = bins.copy()
        profile["segment_id"] = -1
        profile["segment_mean"] = np.nan
        profile["cn_state"] = "CN_neutral"
        for segment_id, segment in segments.iterrows():
            overlap = (
                profile.chrom.eq(segment.chrom)
                & profile.start.lt(int(segment.end))
                & profile.end.gt(int(segment.start))
            )
            profile.loc[overlap, "segment_id"] = segment_id + 1
            profile.loc[overlap, "segment_mean"] = float(segment.segment_mean)
            profile.loc[overlap, "cn_state"] = segment.cn_state
        coverage = pd.read_csv(record.raw_coverage_path, sep="\t")
        profile = profile.merge(coverage, on=["chrom", "start", "end"], how="left")
        profile["coverage"] = profile.coverage.fillna(0)
        profile["cell_line"] = record.cell_line
        profile.to_csv(
            BASE / "02_HiNT_CNV" / f"{record.cell_line}_CNV_100kb.tsv",
            sep="\t",
            index=False,
        )
        altered = profile.cn_state.ne("CN_neutral")
        summaries.append(
            {
                "cell_line": record.cell_line,
                "cancer": record.cancer,
                "segments": len(segments),
                "gain_segments": int(calls.cn_state.eq("relative_gain").sum()),
                "loss_segments": int(calls.cn_state.eq("relative_loss").sum()),
                "relative_gain_bin_fraction": float(
                    profile.cn_state.eq("relative_gain").mean()
                ),
                "relative_loss_bin_fraction": float(
                    profile.cn_state.eq("relative_loss").mean()
                ),
                "cnv_burden": float(altered.mean()),
                "zero_coverage_bins": int(profile.coverage.eq(0).sum()),
                "maximum_absolute_segment_mean": float(
                    segments.segment_mean.abs().max()
                ),
                "call_definition": "HiNT segment_mean >+0.3 or <-0.3",
            }
        )
    output = BASE / "09_tables"
    output.mkdir(exist_ok=True)
    pd.DataFrame(summaries).to_csv(
        output / "cell_line_HiNT_CNV_summary.tsv", sep="\t", index=False
    )
    pd.concat(all_calls, ignore_index=True).to_csv(
        output / "all_cell_line_HiNT_CNV_segments.tsv", sep="\t", index=False
    )
    print(
        pd.DataFrame(summaries)
        .groupby("cancer")
        .cnv_burden.agg(["count", "mean", "median"])
    )


if __name__ == "__main__":
    main()
