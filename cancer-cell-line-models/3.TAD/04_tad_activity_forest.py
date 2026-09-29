#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

# =========================================================
# =========================================================

OUTDIR = "output/3.TAD/5.pan_cancer_intra_inter"

INPUT_FILE = os.path.join(
    OUTDIR, "all_projects_sample_level_boundary_interaction_ratio_summary.tsv"
)

BOUNDARY_TYPES = ["attenuated", "reinforced", "all"]

VALUE_COL = "mean_ratio"

CONTROL_LABEL = "Control"

PLOT_ORDER = ["BRCA", "GBM", "NSCLC", "OS", "OV", "PRAD", "LAML", "MCL", "T-ALL"]

COLOR_MAP = {
    "BRCA": "#F79A19",
    "GBM": "#F4E300",
    "NSCLC": "#C35050",
    "OS": "#58B7E5",
    "OV": "#F08080",
    "PRAD": "#9C7A58",
    "LAML": "#7DC04F",
    "MCL": "#B7D7A8",
    "T-ALL": "#4FA984",
}

BOOTSTRAP_N = 10000
RANDOM_SEED = 2026

SHOW_STAT = "FDR"

SHOW_SAMPLE_N = True
FIGSIZE = (5.4, 4.5)
DPI = 600


# =========================================================
# =========================================================


def bh_fdr(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)
    qvalues = np.full(len(pvalues), np.nan, dtype=float)

    valid = np.isfinite(pvalues)
    if valid.sum() == 0:
        return qvalues

    p = pvalues[valid]
    order = np.argsort(p)
    ranked = p[order]
    m = len(ranked)

    adjusted = ranked * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)

    restored = np.empty_like(adjusted)
    restored[order] = adjusted
    qvalues[np.where(valid)[0]] = restored

    return qvalues


def format_p(p):
    if not np.isfinite(p):
        return "NA"
    if p < 0.001:
        return "<0.001"
    return f"{p:.3f}"


def bootstrap_log2_median_ratio(cancer_values, control_values, n_boot=10000, seed=2026):
    cancer_values = np.asarray(cancer_values, dtype=float)
    control_values = np.asarray(control_values, dtype=float)

    cancer_values = cancer_values[np.isfinite(cancer_values) & (cancer_values > 0)]
    control_values = control_values[np.isfinite(control_values) & (control_values > 0)]

    if len(cancer_values) == 0 or len(control_values) == 0:
        return np.nan, np.nan, np.nan

    estimate = np.log2(np.median(cancer_values) / np.median(control_values))

    if len(cancer_values) < 2 or len(control_values) < 2:
        return estimate, np.nan, np.nan

    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot, dtype=float)

    for i in range(n_boot):
        cancer_boot = rng.choice(cancer_values, size=len(cancer_values), replace=True)
        control_boot = rng.choice(
            control_values, size=len(control_values), replace=True
        )

        boot[i] = np.log2(np.median(cancer_boot) / np.median(control_boot))

    ci_low, ci_high = np.percentile(boot, [2.5, 97.5])
    return estimate, ci_low, ci_high


# =========================================================
# =========================================================

if not os.path.exists(INPUT_FILE):
    raise FileNotFoundError(
        f"Existing result table was not found:\n{INPUT_FILE}\n\n"
        "Confirm that the upstream script completed and generated:\n"
        "all_projects_sample_level_boundary_interaction_ratio_summary.tsv"
    )

df = pd.read_csv(INPUT_FILE, sep="\t")

required_cols = {"project", "boundary_type", "sample", "sample_group", VALUE_COL}

missing = required_cols - set(df.columns)
if missing:
    raise ValueError(
        f"Input file is missing columns:{sorted(missing)}\n"
        f"Available columns:{df.columns.tolist()}"
    )

df[VALUE_COL] = pd.to_numeric(df[VALUE_COL], errors="coerce")
df = df.replace([np.inf, -np.inf], np.nan)
df = df.dropna(subset=["project", "boundary_type", "sample", "sample_group", VALUE_COL])

sample_df = df.groupby(
    ["project", "boundary_type", "sample", "sample_group"], as_index=False
)[VALUE_COL].mean()

bad = sample_df[VALUE_COL] <= 0
if bad.any():
    print(
        "[WARN] The following non-positive sample values cannot be used to calculate the log2 ratio and were removed:"
    )
    print(
        sample_df.loc[
            bad, ["project", "boundary_type", "sample", "sample_group", VALUE_COL]
        ].to_string(index=False)
    )
    sample_df = sample_df.loc[~bad].copy()


# =========================================================
# =========================================================

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["font.family"] = "Arial"

for boundary_type in BOUNDARY_TYPES:

    sub = sample_df[sample_df["boundary_type"] == boundary_type].copy()

    if sub.empty:
        print(f"[WARN] {boundary_type}: no data; skipping")
        continue

    records = []

    for index, project in enumerate(PLOT_ORDER):
        project_df = sub[sub["project"] == project].copy()

        if project_df.empty:
            continue

        control_df = project_df[project_df["sample_group"] == CONTROL_LABEL].copy()

        cancer_df = project_df[project_df["sample_group"] == project].copy()

        control_values = control_df[VALUE_COL].to_numpy(dtype=float)
        cancer_values = cancer_df[VALUE_COL].to_numpy(dtype=float)

        if len(control_values) == 0 or len(cancer_values) == 0:
            print(
                f"[WARN] {boundary_type} {project}: "
                f"Control n={len(control_values)}, Cancer n={len(cancer_values)}; skipping"
            )
            continue

        estimate, ci_low, ci_high = bootstrap_log2_median_ratio(
            cancer_values=cancer_values,
            control_values=control_values,
            n_boot=BOOTSTRAP_N,
            seed=RANDOM_SEED + index,
        )

        if len(control_values) >= 1 and len(cancer_values) >= 1:
            statistic, p_value = mannwhitneyu(
                cancer_values, control_values, alternative="two-sided"
            )
        else:
            statistic, p_value = np.nan, np.nan

        records.append(
            {
                "project": project,
                "boundary_type": boundary_type,
                "value_col": VALUE_COL,
                "n_control_cell_lines": len(control_values),
                "n_cancer_cell_lines": len(cancer_values),
                "control_cell_lines": ";".join(control_df["sample"].astype(str)),
                "cancer_cell_lines": ";".join(cancer_df["sample"].astype(str)),
                "control_median": np.median(control_values),
                "cancer_median": np.median(cancer_values),
                "cancer_over_control_ratio": (
                    np.median(cancer_values) / np.median(control_values)
                ),
                "log2_median_ratio": estimate,
                "bootstrap_CI95_low": ci_low,
                "bootstrap_CI95_high": ci_high,
                "CI_excludes_zero": (
                    bool(ci_low > 0 or ci_high < 0)
                    if np.isfinite(ci_low) and np.isfinite(ci_high)
                    else np.nan
                ),
                "mannwhitney_statistic": statistic,
                "p_value": p_value,
            }
        )

    result_df = pd.DataFrame(records)

    if result_df.empty:
        print(f"[WARN] {boundary_type}: no plottable results")
        continue

    result_df["BH_FDR"] = bh_fdr(result_df["p_value"].to_numpy(dtype=float))

    result_file = os.path.join(
        OUTDIR,
        f"pan_cancer_{boundary_type}_sample_level_mean_ratio_"
        f"log2_vs_control_forest.statistics.tsv",
    )
    result_df.to_csv(result_file, sep="\t", index=False)

    # -----------------------------
    # Forest plot
    # -----------------------------
    fig, ax = plt.subplots(figsize=FIGSIZE, facecolor="white")

    y_positions = np.arange(len(result_df))[::-1]

    for i, row in result_df.iterrows():
        y = y_positions[i]
        project = row["project"]
        color = COLOR_MAP.get(project, "#808080")

        estimate = row["log2_median_ratio"]
        low = row["bootstrap_CI95_low"]
        high = row["bootstrap_CI95_high"]

        if np.isfinite(low) and np.isfinite(high):
            ax.hlines(y=y, xmin=low, xmax=high, color=color, linewidth=1.35, zorder=2)
            ax.vlines(
                x=[low, high],
                ymin=y - 0.075,
                ymax=y + 0.075,
                color=color,
                linewidth=0.9,
                zorder=2,
            )

        ax.scatter(
            estimate, y, s=40, color=color, edgecolor="white", linewidth=0.7, zorder=3
        )

    ax.axvline(0, color="#BDBDBD", linestyle="--", linewidth=1.1, zorder=1)

    y_labels = []
    for _, row in result_df.iterrows():
        if SHOW_SAMPLE_N:
            y_labels.append(
                f"{row['project']}  " f"(n={int(row['n_cancer_cell_lines'])})"
            )
        else:
            y_labels.append(row["project"])

    ax.set_yticks(y_positions)
    ax.set_yticklabels(y_labels, fontsize=9)

    ax.set_xlabel(r"log$_2$(Cancer / Control)", fontsize=10)

    title_name = boundary_type.capitalize()
    ax.set_title(
        f"{title_name} boundaries\n" "Mean intra-contact ratio", fontsize=10.5, pad=8
    )

    all_x = [0.0]
    for col in ["log2_median_ratio", "bootstrap_CI95_low", "bootstrap_CI95_high"]:
        all_x.extend(result_df[col].dropna().tolist())

    all_x = np.asarray(all_x, dtype=float)
    all_x = all_x[np.isfinite(all_x)]

    x_min = np.min(all_x)
    x_max = np.max(all_x)
    x_span = max(x_max - x_min, 0.05)

    left_pad = x_span * 0.18
    right_pad = x_span * (0.65 if SHOW_STAT.lower() != "none" else 0.18)

    ax.set_xlim(x_min - left_pad, x_max + right_pad)

    if SHOW_STAT.lower() != "none":
        if SHOW_STAT.upper() == "FDR":
            stat_col = "BH_FDR"
            stat_title = "FDR"
        else:
            stat_col = "p_value"
            stat_title = "P value"

        text_x = x_max + x_span * 0.20

        ax.text(
            text_x,
            y_positions[0] + 0.70,
            stat_title,
            fontsize=8.5,
            fontweight="bold",
            ha="left",
            va="bottom",
        )

        for i, row in result_df.iterrows():
            ax.text(
                text_x,
                y_positions[i],
                format_p(row[stat_col]),
                fontsize=8,
                color="#4D4D4D",
                ha="left",
                va="center",
            )

    ax.grid(axis="x", linestyle=":", linewidth=0.5, alpha=0.30)

    ax.tick_params(axis="x", labelsize=8, direction="out", length=3, width=0.8)
    ax.tick_params(axis="y", length=0)

    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)

    ax.spines["bottom"].set_linewidth(0.8)

    plt.tight_layout()

    output_prefix = os.path.join(
        OUTDIR,
        f"pan_cancer_{boundary_type}_sample_level_mean_ratio_"
        f"log2_vs_control_forest",
    )

    fig.savefig(output_prefix + ".pdf", dpi=DPI, bbox_inches="tight")
    fig.savefig(output_prefix + ".png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)

    print(f"[OK] {boundary_type}")
    print(f"     statistics: {result_file}")
    print(f"     PDF: {output_prefix}.pdf")
    print(f"     PNG: {output_prefix}.png")

print("\n[DONE] Redrawing completed; Hi-C data were not recalculated.")
