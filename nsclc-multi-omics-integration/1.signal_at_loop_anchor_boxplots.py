#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unified anchor-level ATAC and H3K27ac loop-anchor analysis.

This script combines the analysis and plotting logic used for the ATAC and
H3K27ac datasets. The same statistical design is applied to both marks:

1. Parse BEDPE loop anchors and create fixed 10-kb merged anchor regions.
2. Calculate mean group-level bigWig signal for each anchor.
3. Calculate the mean signal of the two matched flanks for each anchor.
4. Generate five shifted background regions per anchor and average their
   signals before statistical testing.
5. Use paired Wilcoxon signed-rank tests for within-group comparisons.
6. Compare cancer and control anchor enrichment scores with two-sided
   Mann-Whitney U tests.
7. Apply Benjamini-Hochberg FDR correction across all reported tests.
8. Draw the original six-box layout: three blue control boxes and three
   pink cancer boxes labelled 0bin, 1bin, and 3-5bin.

The input bigWig files are group-level tracks. Therefore, the inferential
unit is a merged genomic anchor region, not an individual patient.
"""

from pathlib import Path
import bisect
import random
import argparse

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon, mannwhitneyu
import pyBigWig

from workflow_config import FILTERED_LOOPS, MULTIOMICS_ROOT, REFERENCE_ROOT, RESULT_ROOT

# -----------------------------------------------------------------------------
# Global analysis settings
# -----------------------------------------------------------------------------

CHROM_SIZE_FILE = REFERENCE_ROOT / "hg19.chrom.sizes"
CENTER_RADIUS = 5000
FLANK_SIZE = 10000
SHIFT_DISTANCES = [30000, 40000, 50000]
N_SHIFT_PER_ANCHOR = 5
RANDOM_SEED = 12345

CONTROL_BLUE = ["#4B6388", "#6F86AE", "#A7B9D8"]
CANCER_PINK = ["#D9233F", "#F46F8E", "#FFA5B9"]


ANALYSES = {
    "ATAC": {
        "bedpe_control": FILTERED_LOOPS["Control"],
        "bedpe_cancer": FILTERED_LOOPS["Cancer"],
        "bigwig_control": (
            MULTIOMICS_ROOT
            / "atac/group_mean_bigwig/normal_mean_ATACshift_RPGC_100x.bw"
        ),
        "bigwig_cancer": (
            MULTIOMICS_ROOT
            / "atac/group_mean_bigwig/cancer_mean_ATACshift_RPGC_100x.bw"
        ),
        "output_dir": RESULT_ROOT / "01_anchor_signal/ATAC",
        "ylim_max": 350,
        "output_prefix": "loop_anchor_boxplot_ylim350_anchor_level_corrected",
    },
    "H3K27ac": {
        "bedpe_control": FILTERED_LOOPS["Control"],
        "bedpe_cancer": FILTERED_LOOPS["Cancer"],
        "bigwig_control": (
            MULTIOMICS_ROOT / "H3K27ac/group_mean_bigwig/Normal_mean_FC_log2.bw"
        ),
        "bigwig_cancer": (
            MULTIOMICS_ROOT / "H3K27ac/group_mean_bigwig/Tumor_mean_FC_log2.bw"
        ),
        "output_dir": RESULT_ROOT / "01_anchor_signal/H3K27ac",
        "ylim_max": 150,
        "output_prefix": "loop_anchor_boxplot_ylim150_anchor_level",
    },
}


# -----------------------------------------------------------------------------
# Genomic region and signal functions
# -----------------------------------------------------------------------------


def read_chrom_sizes(path):
    """Read a two-column chromosome-size file."""
    return {
        fields[0]: int(fields[1])
        for fields in (line.split() for line in path.read_text().splitlines())
        if len(fields) >= 2
    }


def clip_region(region, chrom_sizes):
    """Clip a genomic interval to chromosome boundaries."""
    chrom, start, end = region
    if chrom not in chrom_sizes:
        return None
    start = max(0, int(start))
    end = min(int(end), chrom_sizes[chrom])
    return (chrom, start, end) if end > start else None


def parse_bedpe(path):
    """Read the first six BEDPE columns."""
    loops = []
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            try:
                chrom1, start1, end1, chrom2, start2, end2 = fields[:6]
                start1, end1, start2, end2 = map(int, (start1, end1, start2, end2))
            except ValueError:
                continue
            chrom1 = chrom1 if chrom1.startswith("chr") else "chr" + chrom1
            chrom2 = chrom2 if chrom2.startswith("chr") else "chr" + chrom2
            if end1 > start1 and end2 > start2:
                loops.append((chrom1, start1, end1, chrom2, start2, end2))
    return loops


def merge_regions(regions):
    """Merge overlapping or directly adjacent intervals."""
    merged = []
    for chrom, start, end in sorted(regions, key=lambda x: (x[0], x[1], x[2])):
        if not merged or chrom != merged[-1][0] or start > merged[-1][2]:
            merged.append([chrom, start, end])
        else:
            merged[-1][2] = max(merged[-1][2], end)
    return [tuple(region) for region in merged]


def get_merged_anchor_regions(bedpe_path, chrom_sizes):
    """Create 10-kb midpoint-centered merged anchor regions."""
    regions = []
    for chrom1, start1, end1, chrom2, start2, end2 in parse_bedpe(bedpe_path):
        for chrom, start, end in ((chrom1, start1, end1), (chrom2, start2, end2)):
            center = (start + end) // 2
            region = clip_region(
                (chrom, center - CENTER_RADIUS, center + CENTER_RADIUS),
                chrom_sizes,
            )
            if region is not None:
                regions.append(region)
    return merge_regions(regions)


def overlaps(a, b):
    """Return whether two genomic intervals overlap."""
    return a[0] == b[0] and a[1] < b[2] and b[1] < a[2]


def make_overlap_index(regions):
    """Build a chromosome-indexed interval list for fast overlap checks."""
    index = {}
    for region in regions:
        index.setdefault(region[0], []).append(region)
    for chrom in index:
        index[chrom].sort(key=lambda x: (x[1], x[2]))
    return index


def overlaps_index(region, index):
    """Check overlap against an indexed, sorted interval list."""
    candidates = index.get(region[0], [])
    starts = [candidate[1] for candidate in candidates]
    position = bisect.bisect_left(starts, region[2])
    for candidate in candidates[max(0, position - 2) : position + 1]:
        if overlaps(region, candidate):
            return True
    return False


def mean_bigwig_signal(bigwig, region):
    """Calculate mean bigWig signal for one interval."""
    value = bigwig.stats(region[0], region[1], region[2], type="mean")[0]
    return np.nan if value is None else float(value)


def make_anchor_table(bedpe_path, bigwig_path, chrom_sizes, rng):
    """Generate one row per merged anchor with matched signals."""
    anchors = get_merged_anchor_regions(bedpe_path, chrom_sizes)
    observed_index = make_overlap_index(anchors)
    rows = []
    bigwig = pyBigWig.open(str(bigwig_path))

    try:
        for index, anchor in enumerate(anchors):
            chrom, start, end = anchor
            left = clip_region((chrom, start - FLANK_SIZE, start), chrom_sizes)
            right = clip_region((chrom, end, end + FLANK_SIZE), chrom_sizes)
            flank_regions = [region for region in (left, right) if region is not None]
            flank_values = [
                mean_bigwig_signal(bigwig, region) for region in flank_regions
            ]

            shifted_regions = []
            attempts = 0
            while len(shifted_regions) < N_SHIFT_PER_ANCHOR and attempts < 500:
                attempts += 1
                distance = int(rng.choice(SHIFT_DISTANCES))
                direction = int(rng.choice([-1, 1]))
                center = (start + end) // 2 + direction * distance
                candidate = clip_region(
                    (chrom, center - CENTER_RADIUS, center + CENTER_RADIUS),
                    chrom_sizes,
                )
                if candidate is None:
                    continue
                if overlaps_index(candidate, observed_index):
                    continue
                if any(overlaps(candidate, region) for region in shifted_regions):
                    continue
                shifted_regions.append(candidate)

            shifted_values = [
                mean_bigwig_signal(bigwig, region) for region in shifted_regions
            ]
            observed_value = mean_bigwig_signal(bigwig, anchor)
            flank_value = (
                float(np.nanmean(flank_values))
                if np.isfinite(flank_values).any()
                else np.nan
            )
            shifted_value = (
                float(np.nanmean(shifted_values))
                if np.isfinite(shifted_values).any()
                else np.nan
            )

            rows.append(
                {
                    "anchor_id": f"A{index + 1:06d}",
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "observed_signal": observed_value,
                    "flank_signal": flank_value,
                    "shifted_signal": shifted_value,
                    "n_shifted_used": int(np.isfinite(shifted_values).sum()),
                }
            )
    finally:
        bigwig.close()

    table = pd.DataFrame(rows)
    table["observed_minus_flank"] = table["observed_signal"] - table["flank_signal"]
    table["observed_minus_shifted"] = table["observed_signal"] - table["shifted_signal"]
    table["flank_minus_shifted"] = table["flank_signal"] - table["shifted_signal"]
    return table


# -----------------------------------------------------------------------------
# Statistical functions
# -----------------------------------------------------------------------------


def paired_wilcoxon(a, b):
    """Run a paired two-sided Wilcoxon test after removing missing pairs."""
    pair = pd.DataFrame({"a": a, "b": b}).replace([np.inf, -np.inf], np.nan).dropna()
    if len(pair) < 2:
        return np.nan, np.nan, len(pair)
    differences = pair["a"].to_numpy() - pair["b"].to_numpy()
    if np.allclose(differences, 0):
        return 0.0, 1.0, len(pair)
    result = wilcoxon(
        pair["a"], pair["b"], alternative="two-sided", zero_method="wilcox"
    )
    return float(result.statistic), float(result.pvalue), len(pair)


def benjamini_hochberg(pvalues):
    """Calculate BH-adjusted p values while preserving missing values."""
    pvalues = np.asarray(pvalues, dtype=float)
    adjusted = np.full(len(pvalues), np.nan)
    valid = np.isfinite(pvalues)
    if not valid.any():
        return adjusted
    p = pvalues[valid]
    order = np.argsort(p)
    ranked = p[order]
    q = np.minimum.accumulate(
        (ranked * len(ranked) / np.arange(1, len(ranked) + 1))[::-1]
    )[::-1]
    restored = np.empty_like(q)
    restored[order] = np.minimum(q, 1.0)
    adjusted[valid] = restored
    return adjusted


def run_statistics(tables):
    """Run within-group paired tests and between-group enrichment tests."""
    tests = []
    comparisons = [
        ("Observed_vs_Flank", "observed_signal", "flank_signal"),
        ("Observed_vs_Shifted", "observed_signal", "shifted_signal"),
        ("Flank_vs_Shifted", "flank_signal", "shifted_signal"),
    ]

    for group, table in tables.items():
        for label, first, second in comparisons:
            statistic, pvalue, n_pairs = paired_wilcoxon(table[first], table[second])
            tests.append(
                {
                    "test_family": "within_group_paired",
                    "group": group,
                    "comparison": label,
                    "n_anchor_pairs": n_pairs,
                    "statistic": statistic,
                    "p_value": pvalue,
                }
            )

    for label, column in (
        ("Observed_minus_Flank", "observed_minus_flank"),
        ("Observed_minus_Shifted", "observed_minus_shifted"),
    ):
        cancer = tables["Cancer"][column].dropna().to_numpy()
        control = tables["Control"][column].dropna().to_numpy()
        result = mannwhitneyu(cancer, control, alternative="two-sided")
        tests.append(
            {
                "test_family": "between_group_anchor_enrichment",
                "group": "Cancer_vs_Control",
                "comparison": label,
                "n_anchor_pairs": f"{len(cancer)} vs {len(control)}",
                "statistic": float(result.statistic),
                "p_value": float(result.pvalue),
            }
        )

    statistics = pd.DataFrame(tests)
    statistics["BH_FDR"] = benjamini_hochberg(statistics["p_value"].to_numpy())
    statistics["Significant_FDR_0.05"] = statistics["BH_FDR"] < 0.05
    return statistics


# -----------------------------------------------------------------------------
# Plotting
# -----------------------------------------------------------------------------


def draw_original_boxplot(tables, output_pdf, output_png, ylim_max):
    """Draw the six-box layout used by the original loop-anchor figure."""
    data = [
        tables["Control"]["observed_signal"].dropna().to_numpy(),
        tables["Control"]["flank_signal"].dropna().to_numpy(),
        tables["Control"]["shifted_signal"].dropna().to_numpy(),
        tables["Cancer"]["observed_signal"].dropna().to_numpy(),
        tables["Cancer"]["flank_signal"].dropna().to_numpy(),
        tables["Cancer"]["shifted_signal"].dropna().to_numpy(),
    ]
    colors = CONTROL_BLUE + CANCER_PINK

    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    boxplot = ax.boxplot(
        data,
        positions=[1, 2, 3, 4, 5, 6],
        patch_artist=True,
        widths=0.62,
        showfliers=False,
        whis=1.5,
    )

    for patch, color in zip(boxplot["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_edgecolor(color)
        patch.set_linewidth(1.5)
    for whisker in boxplot["whiskers"]:
        whisker.set_color("#4A4A4A")
        whisker.set_linewidth(1.2)
    for cap in boxplot["caps"]:
        cap.set_visible(False)
    for median in boxplot["medians"]:
        median.set_color("white")
        median.set_linewidth(2.2)

    ax.set_xticks([1, 2, 3, 4, 5, 6])
    ax.set_xticklabels(
        ["0bin", "1bin", "3-5bin", "0bin", "1bin", "3-5bin"], fontsize=17
    )
    ax.set_ylabel("Mean bigWig signal", fontsize=15)
    ax.set_ylim(-10, ylim_max * 1.05)
    ax.set_yticks(np.arange(0, ylim_max + 1, 50))
    ax.tick_params(axis="y", labelsize=17, width=1.8, length=5)
    ax.tick_params(axis="x", labelsize=17, width=1.8, length=0, pad=8)
    ax.axvline(x=3.5, color="#DDDDDD", linestyle=(0, (5, 4)), linewidth=1.6, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.8)
    ax.spines["bottom"].set_linewidth(1.8)
    ax.set_xlim(0.5, 6.5)

    fig.tight_layout()
    fig.savefig(output_pdf, dpi=600, bbox_inches="tight")
    fig.savefig(output_png, dpi=600, bbox_inches="tight")
    plt.close(fig)


# -----------------------------------------------------------------------------
# Dataset runner
# -----------------------------------------------------------------------------


def run_one_analysis(name, config):
    """Run one mark-specific analysis using the shared workflow."""
    output_dir = config["output_dir"]
    output_dir.mkdir(parents=True, exist_ok=True)

    for key in ("bedpe_control", "bedpe_cancer", "bigwig_control", "bigwig_cancer"):
        if not config[key].exists():
            raise FileNotFoundError(f"{name}: missing input {config[key]}")

    chrom_sizes = read_chrom_sizes(CHROM_SIZE_FILE)
    rng = np.random.default_rng(RANDOM_SEED)
    tables = {
        "Control": make_anchor_table(
            config["bedpe_control"], config["bigwig_control"], chrom_sizes, rng
        ),
        "Cancer": make_anchor_table(
            config["bedpe_cancer"], config["bigwig_cancer"], chrom_sizes, rng
        ),
    }

    for group, table in tables.items():
        table.to_csv(
            output_dir / f"{group.lower()}_anchor_level_signals.tsv",
            sep="\t",
            index=False,
            float_format="%.8g",
        )

    statistics = run_statistics(tables)
    statistics.to_csv(
        output_dir / "anchor_level_statistics.tsv",
        sep="\t",
        index=False,
        float_format="%.8g",
    )

    draw_original_boxplot(
        tables,
        output_dir / f"{config['output_prefix']}.pdf",
        output_dir / f"{config['output_prefix']}.png",
        config["ylim_max"],
    )

    readme = (
        f"{name} anchor-level reanalysis\n"
        "Statistical unit: merged loop anchor.\n"
        "Five shifted regions per anchor were averaged before testing.\n"
        "Within-group tests: paired two-sided Wilcoxon signed-rank tests.\n"
        "Between-group tests: two-sided Mann-Whitney U tests on anchor enrichment.\n"
        "Multiple testing: Benjamini-Hochberg FDR across all reported tests.\n"
        "Signal source: group-mean bigWig; inference is regional-level, not patient-level.\n"
    )
    (output_dir / "README.txt").write_text(readme)

    print(f"\n[{name}] analysis completed")
    print(statistics.to_string(index=False))


def main():
    """Run the requested mark-specific analyses."""
    random.seed(RANDOM_SEED)
    np.random.seed(RANDOM_SEED)
    parser = argparse.ArgumentParser(
        description="Run unified ATAC/H3K27ac anchor-level analysis"
    )
    parser.add_argument(
        "--analysis",
        choices=["ATAC", "H3K27ac", "both"],
        default="both",
        help="Select one analysis or run both (default: both).",
    )
    args = parser.parse_args()
    selected = list(ANALYSES) if args.analysis == "both" else [args.analysis]
    for name in selected:
        config = ANALYSES[name]
        run_one_analysis(name, config)


if __name__ == "__main__":
    main()
