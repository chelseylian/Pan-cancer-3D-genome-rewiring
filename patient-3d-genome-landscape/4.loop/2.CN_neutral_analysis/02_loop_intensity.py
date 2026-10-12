#!/usr/bin/env python3
"""Reanalyse patient loop intensity with the primary 100-kb HiNT CNV masks."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_paths import LOOP_ROOT as ROOT, RESULT_ROOT as HINT, INTENSITY_ROOT as OUT

OUT.mkdir(parents=True, exist_ok=True)
DATA = {
    "NSCLC": {
        "Normal": ROOT / "NSCLC_control_merged_loops.bedpe",
        "Tumor": ROOT / "NSCLC_cancer_merged_loops.bedpe",
    },
    "BRCA": {
        "Normal": ROOT / "BRCA_control_merged_loops.bedpe",
        "Tumor": ROOT / "BRCA_cancer_merged_loops.bedpe",
    },
    "LAML": {
        "Normal": ROOT / "LAML_control_20000.loops.bedpe",
        "Tumor": ROOT / "LAML_cancer_20000.loops.bedpe",
    },
}
COLORS = {"NSCLC": "#C35050", "BRCA": "#ec8e24", "LAML": "#7DC04F"}
RNG = np.random.default_rng(20260929)


def canonical(chrom):
    chrom = str(chrom)
    return chrom if chrom.startswith("chr") else "chr" + chrom


def bh(values):
    values = np.asarray(values, float)
    order = np.argsort(values)
    ranked = values[order]
    adjusted = np.minimum.accumulate(
        (ranked * len(ranked) / np.arange(1, len(ranked) + 1))[::-1]
    )[::-1]
    result = np.empty(len(values))
    result[order] = np.minimum(adjusted, 1.0)
    return result


def load_mask(cancer):
    source = (
        HINT / f"03_CN_neutral_loops/{cancer}/res_100kb/cancer_level_HiNT_CNV_mask.bed"
    )
    if not source.exists():
        raise FileNotFoundError(f"CNV mask is required: {source}")
    if source.stat().st_size <= 1:
        mask = pd.DataFrame(columns=["chrom", "start", "end", "state"])
    else:
        mask = pd.read_csv(source, sep="\t").iloc[:, :4]
        mask.columns = ["chrom", "start", "end", "state"]
        mask["chrom"] = mask.chrom.map(canonical)
        mask[["start", "end"]] = mask[["start", "end"]].astype(int)
    mask.to_csv(
        OUT / f"{cancer}_primary_HiNT_CNV_mask.bed", sep="\t", index=False, header=False
    )
    return {
        chrom: group[["start", "end"]].sort_values("start").to_numpy(int)
        for chrom, group in mask.groupby("chrom")
    }


def overlaps(mask, chrom, start, end):
    intervals = mask.get(canonical(chrom))
    if intervals is None or not len(intervals):
        return False
    index = np.searchsorted(intervals[:, 0], int(end), side="left")
    return bool(index and np.any(intervals[:index, 1] > int(start)))


def filter_loops(path, mask, cancer, group):
    table = pd.read_csv(path, sep="\t", header=None, comment="#")
    keep = []
    for row in table.itertuples(index=False, name=None):
        hit = overlaps(mask, row[0], row[1], row[2]) or overlaps(
            mask, row[3], row[4], row[5]
        )
        keep.append(not hit)
    filtered = table.loc[np.asarray(keep)].copy()
    output = OUT / f"{cancer}_{group}_HiNT_CN_neutral.bedpe"
    filtered.to_csv(output, sep="\t", header=False, index=False)
    return table, filtered, output


def describe(values):
    values = np.asarray(values, float)
    values = values[np.isfinite(values) & (values > 0)]
    mean = values.mean()
    sem = values.std(ddof=1) / np.sqrt(len(values))
    return {
        "n": len(values),
        "mean_intensity": mean,
        "median_intensity": np.median(values),
        "std_intensity": values.std(ddof=1),
        "sem_intensity": sem,
        "value": np.log2(mean + 1),
        "error": sem / ((mean + 1) * np.log(2)),
        **{f"p{p}": np.percentile(values, p) for p in (10, 25, 50, 75, 90, 95, 99)},
    }


def bootstrap_change(normal, tumor, iterations=10000):
    draws = np.empty(iterations)
    for index in range(iterations):
        normal_mean = RNG.choice(normal, len(normal), replace=True).mean()
        tumor_mean = RNG.choice(tumor, len(tumor), replace=True).mean()
        draws[index] = (tumor_mean / normal_mean - 1) * 100
    return np.percentile(draws, [2.5, 97.5])


def main():
    records = []
    tests = []
    for cancer, groups in DATA.items():
        mask = load_mask(cancer)
        values = {}
        for group, path in groups.items():
            original, filtered, output = filter_loops(path, mask, cancer, group)
            intensity = pd.to_numeric(filtered[11], errors="coerce").to_numpy(float)
            intensity = intensity[np.isfinite(intensity) & (intensity > 0)]
            values[group] = intensity
            summary = describe(intensity)
            summary.update(
                {
                    "cancer": cancer,
                    "group": group,
                    "input_file": str(path),
                    "cn_neutral_file": str(output),
                    "n_input": len(original),
                    "n_removed_cnv": len(original) - len(filtered),
                }
            )
            records.append(summary)
        normal, tumor = values["Normal"], values["Tumor"]
        statistic, pvalue = mannwhitneyu(
            normal, tumor, alternative="two-sided", method="auto"
        )
        lower, upper = bootstrap_change(normal, tumor)
        pooled_sd = np.sqrt((normal.var(ddof=1) + tumor.var(ddof=1)) / 2)
        tests.append(
            {
                "cancer": cancer,
                "test": "two-sided Mann-Whitney U",
                "U": statistic,
                "p_value": pvalue,
                "normal_n": len(normal),
                "tumor_n": len(tumor),
                "normal_mean": normal.mean(),
                "tumor_mean": tumor.mean(),
                "mean_fold_tumor_vs_normal": tumor.mean() / normal.mean(),
                "percent_change": (tumor.mean() / normal.mean() - 1) * 100,
                "percent_change_CI95_lower": lower,
                "percent_change_CI95_upper": upper,
                "Cohens_d": (tumor.mean() - normal.mean()) / pooled_sd,
                "tumor_fraction_above_normal_median": np.mean(
                    tumor > np.median(normal)
                ),
            }
        )
    summary = pd.DataFrame(records)
    tests = pd.DataFrame(tests)
    tests["BH_FDR"] = bh(tests.p_value)
    summary.to_csv(
        OUT / "loop_intensity_HiNT_CN_neutral_statistics.tsv", sep="\t", index=False
    )
    tests.to_csv(
        OUT / "loop_intensity_HiNT_CN_neutral_tests.tsv", sep="\t", index=False
    )

    plt.rcParams.update(
        {"font.family": "Liberation Sans", "pdf.fonttype": 42, "ps.fonttype": 42}
    )
    fig, ax = plt.subplots(figsize=(6, 10))
    positions = [0.3, 0.7]
    for cancer in DATA:
        current = (
            summary.loc[summary.cancer.eq(cancer)]
            .set_index("group")
            .loc[["Normal", "Tumor"]]
        )
        ax.errorbar(
            positions,
            current.value,
            yerr=current.error,
            marker="o",
            markersize=15,
            linewidth=5,
            elinewidth=2.5,
            capsize=5,
            capthick=2.5,
            color=COLORS[cancer],
            label=cancer,
        )
    ax.set_xlim(0.2, 0.8)
    ax.set_xticks(positions, ["Normal", "Tumor"])
    ax.set_ylabel("log2(mean loop intensity + 1)", fontsize=16)
    ax.set_title("Chromatin Loop Intensity Change", fontsize=16, pad=15)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.5)
    ax.spines["bottom"].set_linewidth(1.5)
    ax.tick_params(axis="both", which="major", labelsize=11)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(
        OUT / "loop_intensity_lineplot_with_errorbar_HiNT_CN_neutral.pdf",
        dpi=600,
        bbox_inches="tight",
    )
    fig.savefig(
        OUT / "loop_intensity_lineplot_with_errorbar_HiNT_CN_neutral.png",
        dpi=600,
        bbox_inches="tight",
    )
    plt.close(fig)

    (OUT / "loop_intensity_HiNT_CN_neutral_report.md").write_text(
        "# HiNT CN-neutral patient loop-intensity analysis\n\n"
        "The primary 100-kb HiNT cancer-level mask uses segment log2 ratio +/-0.3 "
        "and requires at least two tumors with the same direction. The same tumor-derived "
        "mask was applied to the cancer-matched Normal and Tumor merged-loop sets. "
        "P values are two-sided loop-level Mann-Whitney U tests; BH-FDR is across the "
        "three cancer comparisons. Error bars are SEM propagated through log2(mean + 1).\n\n"
        + "```text\n"
        + tests.to_csv(sep="\t", index=False)
        + "```"
        + "\n"
    )
    print(tests.to_string(index=False))


if __name__ == "__main__":
    main()
