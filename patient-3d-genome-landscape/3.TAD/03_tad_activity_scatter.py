#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# =========================
# =========================
datasets = {
    "NSCLC": {
        "cancer_file": "results/patient-3d-genome-landscape/3.TAD/NSCLC/2.tad_activity/cancer_tad_strength_in_common_TADs.csv",
        "control_file": "results/patient-3d-genome-landscape/3.TAD/NSCLC/2.tad_activity/control_tad_strength_in_common_TADs.csv",
    },
    "BRCA": {
        "cancer_file": "results/patient-3d-genome-landscape/3.TAD/BRCA/2.tad_activity/cancer_tad_strength_in_common_TADs.csv",
        "control_file": "results/patient-3d-genome-landscape/3.TAD/BRCA/2.tad_activity/control_tad_strength_in_common_TADs.csv",
    },
    "LAML": {
        "cancer_file": "results/patient-3d-genome-landscape/3.TAD/LAML/2.tad_activity/cancer_tad_strength_in_common_TADs.csv",
        "control_file": "results/patient-3d-genome-landscape/3.TAD/LAML/2.tad_activity/control_tad_strength_in_common_TADs.csv",
    },
}

output_dir = "results/patient-3d-genome-landscape/3.TAD/tad_activity"
os.makedirs(output_dir, exist_ok=True)

fc_threshold = 0.585

use_global_axis = True

point_size = 9
point_alpha = 0.3

colors = {"Increased": "#ef6a4a", "Stable": "#bfbfbf", "Decreased": "#6f9ed4"}

figsize = (6, 7.5)

save_category_tables = True


# =========================
# =========================
def read_tad_activity(file_path):
    """
    Read a TAD activity file.
    Input format:
        chrom,start,end,activity
    No header.
    """
    df = pd.read_csv(
        file_path, header=None, names=["chrom", "start", "end", "activity"]
    )

    df["activity"] = pd.to_numeric(df["activity"], errors="coerce")
    df = df.dropna(subset=["activity"]).copy()

    df["start"] = pd.to_numeric(df["start"], errors="coerce")
    df["end"] = pd.to_numeric(df["end"], errors="coerce")
    df = df.dropna(subset=["start", "end"]).copy()

    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)

    df = df[df["end"] > df["start"]].copy()

    df["position"] = (
        df["chrom"].astype(str)
        + "_"
        + df["start"].astype(str)
        + "_"
        + df["end"].astype(str)
    )

    return df[["position", "chrom", "start", "end", "activity"]]


def prepare_dataset(cancer_file, control_file, fc_threshold):
    """
    Merge cancer and control values, then calculate log2FC and classes.
    """
    cancer_df = read_tad_activity(cancer_file).rename(columns={"activity": "cancer"})

    control_df = read_tad_activity(control_file).rename(columns={"activity": "control"})

    df = pd.merge(
        cancer_df[["position", "chrom", "start", "end", "cancer"]],
        control_df[["position", "control"]],
        on="position",
        how="inner",
    ).copy()

    epsilon = 1e-10

    df["log2FC"] = np.log2((df["cancer"] + epsilon) / (df["control"] + epsilon))

    df["category"] = np.select(
        condlist=[df["log2FC"] > fc_threshold, df["log2FC"] < -fc_threshold],
        choicelist=["Increased", "Decreased"],
        default="Stable",
    )

    return df


def nice_axis_max(x):
    """
    Choose a readable axis limit from the maximum value.
    """
    if not np.isfinite(x) or x <= 0:
        return 1

    raw = x * 1.08

    if raw <= 0.05:
        step = 0.01
    elif raw <= 0.1:
        step = 0.02
    elif raw <= 0.5:
        step = 0.05
    else:
        step = 0.1

    return np.ceil(raw / step) * step


# =========================
# =========================
all_results = {}
global_max = 0

for cancer_type, paths in datasets.items():
    df = prepare_dataset(paths["cancer_file"], paths["control_file"], fc_threshold)

    all_results[cancer_type] = df

    local_max = df[["control", "cancer"]].max().max()
    if np.isfinite(local_max) and local_max > global_max:
        global_max = local_max

if len(all_results) == 0:
    raise ValueError("No data were loaded; check the input paths.")

if use_global_axis:
    max_value = 0.04
else:
    max_value = None


# =========================
# =========================
n_panels = len(datasets)

fig, axes = plt.subplots(
    n_panels, 1, figsize=figsize, sharex=use_global_axis, sharey=use_global_axis
)

if n_panels == 1:
    axes = [axes]

for idx, (ax, (cancer_type, df)) in enumerate(zip(axes, all_results.items())):
    if use_global_axis:
        current_max = max_value
    else:
        current_max = nice_axis_max(df[["control", "cancer"]].max().max())

    lims = [0, current_max]

    plot_order = ["Stable", "Decreased", "Increased"]

    for cat in plot_order:
        subset = df[df["category"] == cat]

        ax.scatter(
            subset["control"],
            subset["cancer"],
            s=point_size,
            alpha=point_alpha,
            c=colors[cat],
            edgecolor="none",
            label=cat,
            rasterized=True,
        )

    ax.plot(lims, lims, linestyle="--", color="#8c8c8c", linewidth=0.8, alpha=0.8)

    ax.plot(
        lims,
        [x * (2**fc_threshold) for x in lims],
        linestyle="--",
        color=colors["Increased"],
        linewidth=0.7,
        alpha=0.55,
    )

    ax.plot(
        lims,
        [x / (2**fc_threshold) for x in lims],
        linestyle="--",
        color=colors["Decreased"],
        linewidth=0.7,
        alpha=0.45,
    )

    n_inc = int((df["category"] == "Increased").sum())
    n_dec = int((df["category"] == "Decreased").sum())
    n_sta = int((df["category"] == "Stable").sum())

    ax.text(
        0.02,
        0.85,
        f"Increased: (n={n_inc})",
        transform=ax.transAxes,
        fontsize=8,
        color=colors["Increased"],
        ha="left",
        va="center",
    )

    ax.text(
        0.98,
        0.15,
        f"Decreased: (n={n_dec})",
        transform=ax.transAxes,
        fontsize=8,
        color=colors["Decreased"],
        ha="right",
        va="center",
    )

    ax.set_xlim(lims)
    ax.set_ylim(lims)

    ax.set_ylabel(f"{cancer_type} Cancer\nTAD activity", fontsize=9, labelpad=8)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)

    ax.tick_params(axis="both", labelsize=8, width=0.8, length=3, pad=1.5)

    if idx < n_panels - 1:
        ax.tick_params(labelbottom=False)

axes[-1].set_xlabel("Control TAD activity", fontsize=9, labelpad=2)

fig.suptitle("TAD activity cancer vs. control", fontsize=10, y=0.988)

legend_elements = [
    Line2D(
        [0],
        [0],
        marker="o",
        color="none",
        markerfacecolor=colors["Increased"],
        markeredgecolor="none",
        markersize=5,
        label="Increased",
    ),
    Line2D(
        [0],
        [0],
        marker="o",
        color="none",
        markerfacecolor=colors["Stable"],
        markeredgecolor="none",
        markersize=5,
        label="Stable",
    ),
    Line2D(
        [0],
        [0],
        marker="o",
        color="none",
        markerfacecolor=colors["Decreased"],
        markeredgecolor="none",
        markersize=5,
        label="Decreased",
    ),
    Line2D([0], [0], linestyle="--", color="#8c8c8c", linewidth=0.8, label="y = x"),
]

fig.legend(
    handles=legend_elements,
    loc="upper center",
    bbox_to_anchor=(0.56, 0.96),
    ncol=4,
    frameon=False,
    fontsize=8,
    handlelength=1.1,
    handletextpad=0.3,
    columnspacing=0.6,
    borderaxespad=0,
)

plt.subplots_adjust(left=0.24, right=0.98, bottom=0.10, top=0.89, hspace=0.12)

# =========================
# =========================
output_pdf = os.path.join(output_dir, "three_cancer_tad_activity_scatter_vertical.pdf")

output_png = os.path.join(output_dir, "three_cancer_tad_activity_scatter_vertical.png")

plt.savefig(output_pdf, dpi=600, bbox_inches="tight")
plt.savefig(output_png, dpi=600, bbox_inches="tight")
plt.show()

print(f"Figure saved to: {output_pdf}")
print(f"Figure saved to: {output_png}")


# =========================
# =========================
if save_category_tables:
    for cancer_type, df in all_results.items():
        out_file = os.path.join(output_dir, f"{cancer_type}_tad_activity_category.tsv")

        df[["chrom", "start", "end", "control", "cancer", "log2FC", "category"]].to_csv(
            out_file, sep="\t", index=False, float_format="%.6f"
        )

        print(f"{cancer_type} classification results saved to: {out_file}")
