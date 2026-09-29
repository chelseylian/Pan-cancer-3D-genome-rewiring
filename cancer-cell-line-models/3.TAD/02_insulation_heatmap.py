#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

# =========================================================
# =========================================================

OUTPUT_BASE_DIR = "output/3.TAD/0.insulation_results"

BEST_CHOICE_FILE = os.path.join(OUTPUT_BASE_DIR, "best_parameter_choice.txt")

CORR_METHOD = "pearson"

USE_COMMON_BINS_ONLY = True

MIN_VALID_SAMPLE_FRACTION = 0.8

ZSCORE_EACH_SAMPLE = False

GROUP_ORDER = [
    "Control",
    "BRCA",
    "GBM",
    "NSCLC",
    "OS",
    "OV",
    "PAAD",
    "PRAD",
    "LAML",
    "MCL",
    "T_ALL",
]

GROUP_COLORS = {
    "Control": "#C0C0C0",
    "BRCA": "#E39A22",
    "GBM": "#E6D12A",
    "NSCLC": "#B94B55",
    "OS": "#4C72B0",
    "OV": "#D77FB3",
    "PAAD": "#9B6A8F",
    "PRAD": "#1F2E5A",
    "LAML": "#75B84A",
    "MCL": "#B7D7A8",
    "T_ALL": "#5AA06B",
}

VMIN = 0.5
VMAX = 0.85

# colormap
CMAP = "coolwarm"

FIGSIZE = (9.5, 8.8)

LABEL_FONTSIZE = 9
LEGEND_FONTSIZE = 9
CBAR_FONTSIZE = 9

MASK_UPPER_TRIANGLE = True

DRAW_GROUP_BOX = True

DRAW_DIAGONAL = True

PLOT_OUTDIR = os.path.join(OUTPUT_BASE_DIR, "03_best_parameter_correlation_heatmap")
os.makedirs(PLOT_OUTDIR, exist_ok=True)


# =========================================================
# =========================================================


def read_best_parameter(best_file):
    """
    Read BEST_RESOLUTION and BEST_WINDOW from best_parameter_choice.txt.
    """
    if not os.path.exists(best_file):
        raise FileNotFoundError(f"Cannot find best choice file: {best_file}")

    best_resolution = None
    best_window = None

    with open(best_file, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith("BEST_RESOLUTION="):
                best_resolution = int(line.split("=")[1])
            elif line.startswith("BEST_WINDOW="):
                best_window = int(line.split("=")[1])

    if best_resolution is None or best_window is None:
        raise ValueError(
            f"Cannot parse BEST_RESOLUTION or BEST_WINDOW from {best_file}"
        )

    return best_resolution, best_window


def find_score_col(df, window_bp):
    """
    Automatically identify the insulation score column.
    """
    candidates = [
        c for c in df.columns if ("insulation" in c.lower()) and (str(window_bp) in c)
    ]

    for c in candidates:
        if "log2_insulation_score" in c.lower():
            return c

    for c in candidates:
        if "insulation_score" in c.lower():
            return c

    raise ValueError(
        f"Cannot find insulation score column for window={window_bp}. "
        f"Available columns: {df.columns.tolist()}"
    )


def safe_sample_name(x):
    """
    Sanitize a filename.
    """
    x = str(x)
    x = re.sub(r"[^\w\-\.]+", "_", x)
    return x


def load_matched_meta(output_base_dir, resolution):
    """
    Read matched_cellline_group_info.tsv for the specified resolution.
    """
    res_kb = resolution // 1000

    meta_file = os.path.join(
        output_base_dir,
        f"{res_kb}kb_results",
        "01_cell_line_insulation",
        "matched_cellline_group_info.tsv",
    )

    if not os.path.exists(meta_file):
        raise FileNotFoundError(f"Cannot find matched meta file: {meta_file}")

    meta = pd.read_csv(meta_file, sep="\t")

    required_cols = ["cell_line", "group"]
    for c in required_cols:
        if c not in meta.columns:
            raise ValueError(f"Column '{c}' not found in {meta_file}")

    meta = meta.drop_duplicates(subset=["cell_line"], keep="first").copy()

    return meta, meta_file


def sort_meta_by_group(meta, group_order):
    """
    Sort according to the specified group order.
    Sort cell lines alphabetically within each group.
    """
    meta = meta.copy()

    group_rank = {g: i for i, g in enumerate(group_order)}
    meta["group_rank"] = meta["group"].map(group_rank).fillna(999).astype(int)

    meta = meta.sort_values(
        ["group_rank", "group", "cell_line"], ascending=[True, True, True]
    ).reset_index(drop=True)

    meta = meta.drop(columns=["group_rank"])

    return meta


def get_insulation_file(output_base_dir, resolution, window_bp, cell_line, group):
    """
    Locate the insulation file for one cell line using the existing output rules.
    """
    res_kb = resolution // 1000

    cellline_dir = os.path.join(
        output_base_dir, f"{res_kb}kb_results", "01_cell_line_insulation"
    )

    filename = f"{cell_line}.{group}.res{resolution}.win{window_bp}.insulation.tsv"
    filepath = os.path.join(cellline_dir, filename)

    return filepath


def build_feature_matrix(output_base_dir, meta, resolution, window_bp):
    """
    Build the genomic-bin × cell-line insulation score feature matrix.
    """
    feature_df = None
    missing_files = []
    used_samples = []

    for _, row in meta.iterrows():
        cell_line = row["cell_line"]
        group = row["group"]

        infile = get_insulation_file(
            output_base_dir=output_base_dir,
            resolution=resolution,
            window_bp=window_bp,
            cell_line=cell_line,
            group=group,
        )

        if not os.path.exists(infile):
            missing_files.append(infile)
            continue

        df = pd.read_csv(infile, sep="\t")
        score_col = find_score_col(df, window_bp)

        required_cols = ["chrom", "start", "end", score_col]
        for c in required_cols:
            if c not in df.columns:
                raise ValueError(f"Column '{c}' not found in {infile}")

        tmp = df[["chrom", "start", "end", score_col]].copy()
        tmp = tmp.rename(columns={score_col: cell_line})

        if feature_df is None:
            feature_df = tmp
        else:
            feature_df = feature_df.merge(
                tmp, on=["chrom", "start", "end"], how="outer"
            )

        used_samples.append(cell_line)

    if feature_df is None:
        raise ValueError("No valid insulation files were loaded.")

    if len(missing_files) > 0:
        missing_df = pd.DataFrame({"missing_file": missing_files})
        missing_df.to_csv(
            os.path.join(PLOT_OUTDIR, "missing_insulation_files.tsv"),
            sep="\t",
            index=False,
        )
        print(f"[WARN] {len(missing_files)} insulation files were missing.")
        print(
            f"[WARN] Missing file list saved to: {os.path.join(PLOT_OUTDIR, 'missing_insulation_files.tsv')}"
        )

    feature_df = feature_df.sort_values(["chrom", "start", "end"]).reset_index(
        drop=True
    )

    return feature_df, used_samples


def filter_feature_matrix(feature_df, sample_cols):
    """
    Filter to common genomic bins.
    """
    df = feature_df.copy()

    if USE_COMMON_BINS_ONLY:
        keep_mask = df[sample_cols].notna().all(axis=1)
    else:
        valid_fraction = df[sample_cols].notna().mean(axis=1)
        keep_mask = valid_fraction >= MIN_VALID_SAMPLE_FRACTION

    filtered = df.loc[keep_mask].copy()

    return filtered


def zscore_columns(mat):
    """
    Apply z-score normalization to each column.
    """
    out = mat.copy()
    for c in out.columns:
        x = out[c].astype(float)
        mean = np.nanmean(x)
        std = np.nanstd(x)
        if std == 0 or np.isnan(std):
            out[c] = 0
        else:
            out[c] = (x - mean) / std
    return out


def get_group_boundaries(meta_sorted):
    """
    Get the start and end positions of each group in the sorted matrix.
    """
    boundaries = []
    start = 0

    groups = meta_sorted["group"].tolist()
    n = len(groups)

    while start < n:
        g = groups[start]
        end = start
        while end + 1 < n and groups[end + 1] == g:
            end += 1

        boundaries.append(
            {"group": g, "start": start, "end": end, "size": end - start + 1}
        )

        start = end + 1

    return boundaries


def plot_lower_triangle_corr(corr_df, meta_sorted, out_pdf, out_png, title=None):
    """
    Draw the lower-triangular correlation heatmap.
    """
    samples = corr_df.index.tolist()
    n = len(samples)

    groups = meta_sorted.set_index("cell_line").loc[samples, "group"].tolist()
    group_boundaries = get_group_boundaries(meta_sorted)

    corr_mat = corr_df.values.copy()

    if MASK_UPPER_TRIANGLE:
        upper_mask = np.triu(np.ones_like(corr_mat, dtype=bool), k=1)
        corr_mat[upper_mask] = np.nan

    fig = plt.figure(figsize=FIGSIZE)

    ax = fig.add_axes([0.12, 0.12, 0.66, 0.66])

    cmap = plt.get_cmap(CMAP).copy()
    cmap.set_bad(color="white")

    im = ax.imshow(
        corr_mat,
        cmap=cmap,
        vmin=VMIN,
        vmax=VMAX,
        interpolation="nearest",
        aspect="equal",
    )

    ax.set_xticks(np.arange(n))
    ax.set_yticks(np.arange(n))

    ax.set_xticklabels(
        samples, rotation=90, ha="center", va="top", fontsize=LABEL_FONTSIZE
    )
    ax.set_yticklabels(samples, fontsize=LABEL_FONTSIZE)

    ax.tick_params(axis="both", length=0)

    for spine in ax.spines.values():
        spine.set_visible(False)

    if DRAW_DIAGONAL:
        for i in range(n):
            ax.add_patch(
                Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="none")
            )

    if DRAW_GROUP_BOX:
        for item in group_boundaries:
            s = item["start"]
            e = item["end"]
            size = item["size"]

            ax.add_patch(
                Rectangle(
                    (s - 0.5, s - 0.5),
                    size,
                    size,
                    fill=False,
                    edgecolor="#4A4A4A",
                    linewidth=0.8,
                    linestyle=(0, (4, 3)),
                )
            )

            ax.axhline(e + 0.5, color="#4A4A4A", linewidth=0.7, linestyle=(0, (4, 3)))

            ax.axvline(e + 0.5, color="#4A4A4A", linewidth=0.7, linestyle=(0, (4, 3)))

    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(n - 0.5, -0.5)

    if title is not None:
        ax.set_title(title, fontsize=11, pad=10)

    # colorbar
    cax = fig.add_axes([0.82, 0.43, 0.018, 0.34])
    cbar = fig.colorbar(im, cax=cax)
    cbar.ax.tick_params(labelsize=CBAR_FONTSIZE, length=2)
    cbar.set_label(
        f"{CORR_METHOD.capitalize()} correlation", fontsize=CBAR_FONTSIZE, labelpad=8
    )

    # legend
    present_groups = []
    for g in GROUP_ORDER:
        if g in groups:
            present_groups.append(g)

    for g in sorted(set(groups)):
        if g not in present_groups:
            present_groups.append(g)

    legend_handles = [
        Patch(facecolor=GROUP_COLORS.get(g, "#000000"), edgecolor="none", label=g)
        for g in present_groups
    ]

    ax_legend = fig.add_axes([0.36, 0.83, 0.45, 0.12])
    ax_legend.axis("off")
    ax_legend.legend(
        handles=legend_handles,
        loc="upper left",
        frameon=False,
        fontsize=LEGEND_FONTSIZE,
        ncol=4,
        handlelength=0.8,
        handletextpad=0.3,
        columnspacing=1.0,
        borderaxespad=0,
    )

    plt.savefig(out_pdf, bbox_inches="tight")
    plt.savefig(out_png, dpi=600, bbox_inches="tight")
    plt.close()

    print(f"[INFO] Saved PDF: {out_pdf}")
    print(f"[INFO] Saved PNG: {out_png}")


# =========================================================
# =========================================================


def main():
    print("=" * 100)
    print("[STEP 1] Read best parameter choice")
    print("=" * 100)

    best_resolution, best_window = read_best_parameter(BEST_CHOICE_FILE)

    print(f"[INFO] BEST_RESOLUTION = {best_resolution}")
    print(f"[INFO] BEST_WINDOW     = {best_window}")

    print("\n" + "=" * 100)
    print("[STEP 2] Load matched cell-line group information")
    print("=" * 100)

    meta, meta_file = load_matched_meta(
        output_base_dir=OUTPUT_BASE_DIR, resolution=best_resolution
    )

    print(f"[INFO] Loaded meta file: {meta_file}")
    print(f"[INFO] Number of samples in meta: {meta.shape[0]}")
    print(meta[["cell_line", "group"]].head())

    meta_sorted = sort_meta_by_group(meta, GROUP_ORDER)

    sorted_meta_file = os.path.join(
        PLOT_OUTDIR,
        f"sorted_cellline_group_info.res{best_resolution}.win{best_window}.tsv",
    )
    meta_sorted.to_csv(sorted_meta_file, sep="\t", index=False)

    print(f"[INFO] Sorted meta saved to: {sorted_meta_file}")

    print("\n" + "=" * 100)
    print("[STEP 3] Build genomic-bin by cell-line insulation feature matrix")
    print("=" * 100)

    feature_df, used_samples = build_feature_matrix(
        output_base_dir=OUTPUT_BASE_DIR,
        meta=meta_sorted,
        resolution=best_resolution,
        window_bp=best_window,
    )

    print(f"[INFO] Raw feature matrix shape: {feature_df.shape}")
    print(f"[INFO] Number of loaded samples: {len(used_samples)}")

    meta_sorted = meta_sorted[meta_sorted["cell_line"].isin(used_samples)].copy()
    sample_order = meta_sorted["cell_line"].tolist()

    feature_df = filter_feature_matrix(feature_df=feature_df, sample_cols=sample_order)

    print(f"[INFO] Filtered feature matrix shape: {feature_df.shape}")

    feature_outfile = os.path.join(
        PLOT_OUTDIR,
        f"common_bin_insulation_feature_matrix.res{best_resolution}.win{best_window}.tsv",
    )
    feature_df.to_csv(feature_outfile, sep="\t", index=False)

    print(f"[INFO] Feature matrix saved to: {feature_outfile}")

    print("\n" + "=" * 100)
    print("[STEP 4] Calculate cell-line correlation matrix")
    print("=" * 100)

    mat = feature_df[sample_order].copy()

    if ZSCORE_EACH_SAMPLE:
        mat = zscore_columns(mat)

    corr_df = mat.corr(method=CORR_METHOD)

    corr_outfile = os.path.join(
        PLOT_OUTDIR,
        f"cellline_{CORR_METHOD}_correlation.res{best_resolution}.win{best_window}.tsv",
    )
    corr_df.to_csv(corr_outfile, sep="\t")

    print(f"[INFO] Correlation matrix saved to: {corr_outfile}")

    print("\n" + "=" * 100)
    print("[STEP 5] Plot lower-triangle correlation heatmap")
    print("=" * 100)

    out_pdf = os.path.join(
        PLOT_OUTDIR,
        f"cellline_{CORR_METHOD}_correlation_lower_triangle.res{best_resolution}.win{best_window}.pdf",
    )

    out_png = os.path.join(
        PLOT_OUTDIR,
        f"cellline_{CORR_METHOD}_correlation_lower_triangle.res{best_resolution}.win{best_window}.png",
    )

    title = (
        f"{CORR_METHOD.capitalize()} correlation of insulation-score features\n"
        f"resolution = {best_resolution // 1000} kb, window = {best_window // 1000} kb"
    )

    plot_lower_triangle_corr(
        corr_df=corr_df,
        meta_sorted=meta_sorted,
        out_pdf=out_pdf,
        out_png=out_png,
        title=title,
    )

    print("\n" + "=" * 100)
    print("[ALL DONE]")
    print(f"Results saved in: {PLOT_OUTDIR}")
    print("=" * 100)


if __name__ == "__main__":
    main()
