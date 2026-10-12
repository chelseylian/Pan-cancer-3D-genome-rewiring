#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script 3 - center-oriented ribbon circular plot
Version B: H3K27ac peak outer ticks use one uniform pink color.

"""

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

import os
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl

from matplotlib import colors as mcolors
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Wedge, PathPatch
from matplotlib.path import Path

# =========================================================
# =========================================================
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["pdf.use14corefonts"] = False
mpl.rcParams["font.sans-serif"] = [
    "Arial",
    "Helvetica",
    "DejaVu Sans",
]
mpl.rcParams["font.family"] = "sans-serif"

warnings.filterwarnings("ignore")


# =========================================================
# =========================================================
INPUT_INTERACTION_FILE = str(
    CIRCOS_ROOT / "H3K27ac" / "gene_h3k27ac_hic_interactions_all.csv"
)
OUTPUT_DIR = str(CIRCOS_ROOT / "H3K27ac")


# =========================================================
# =========================================================
TOP_GENES_TO_PLOT = 17
TOP_PEAKS_TO_PLOT = 50
TOP_LINKS_TO_PLOT = 220

FORCE_GENES = ["SDHAP3", "CCNJL"]

PEAK_COLOR = "#cd5c5c"

MAX_LINKS_PER_GENE = 6

CENTER_ORIENTED_GENE_ORDER = True


# =========================================================
# =========================================================
DPI = 300
FIGSIZE = (8.8, 6.8)

R_OUTER = 1.00
R_RING_INNER = 0.92

R_RIBBON = 0.90

R_CONTROL = 0.02

R_LABEL = 1.01

GENE_START_DEG = 105
GENE_END_DEG = 255

PEAK_START_DEG = 75
PEAK_END_DEG = -75

GENE_LABEL_FONTSIZE = 12
PEAK_LABEL_FONTSIZE = 12

RIBBON_ALPHA = 0.78

MIN_RIBBON_SPAN_DEG = 0.18

GENE_GAP_DEG = 1.1
PEAK_GAP_DEG = 0.7

GENE_COLOR_ABS_MAX = 1.5


# =========================================================
# =========================================================
def sort_chr_key(chrom):
    chrom = str(chrom).replace("chr", "")
    if chrom.isdigit():
        return int(chrom)
    if chrom == "X":
        return 23
    if chrom == "Y":
        return 24
    if chrom in ["M", "MT"]:
        return 25
    return 100


def pol2cart(theta_deg, r):
    theta = np.deg2rad(theta_deg)
    return r * np.cos(theta), r * np.sin(theta)


def angle_opposite_to_peak(theta_peak):
    """ """
    theta = theta_peak + 180
    if theta > 360:
        theta -= 360
    return theta


def weighted_circular_mean_deg(angles_deg, weights):
    """ """
    angles = np.deg2rad(np.asarray(angles_deg, dtype=float))
    weights = np.asarray(weights, dtype=float)
    weights = np.maximum(weights, 1e-9)

    x = np.sum(weights * np.cos(angles))
    y = np.sum(weights * np.sin(angles))
    mean = np.rad2deg(np.arctan2(y, x))

    if mean > 180:
        mean -= 360
    if mean < -180:
        mean += 360

    return mean


def draw_arc_ring(ax, theta1, theta2, color, edgecolor="white", linewidth=0.75):
    wedge = Wedge(
        center=(0, 0),
        r=R_OUTER,
        theta1=theta1,
        theta2=theta2,
        width=(R_OUTER - R_RING_INNER),
        facecolor=color,
        edgecolor=edgecolor,
        linewidth=linewidth,
    )
    ax.add_patch(wedge)


def add_radial_label(ax, theta_deg, text, r, fontsize):
    """ """
    x, y = pol2cart(theta_deg, r)

    if 90 < theta_deg < 270:
        rotation = theta_deg + 180
        ha = "right"
    else:
        rotation = theta_deg
        ha = "left"

    txt = ax.text(
        x,
        y,
        str(text),
        rotation=rotation,
        rotation_mode="anchor",
        ha=ha,
        va="center",
        fontsize=fontsize,
        fontfamily="sans-serif",
    )
    return txt


def build_sector_layout(
    meta, weight_col, start_deg, end_deg, gap_deg=1.0, min_span_deg=2.0
):
    """ """
    meta = meta.copy().reset_index(drop=True)

    if meta.empty:
        return meta

    weights = meta[weight_col].fillna(1).astype(float).values
    weights = np.maximum(weights, 1e-8)
    weights = np.sqrt(weights)

    total_span = abs(end_deg - start_deg)

    if len(meta) == 1:
        meta["theta_start"] = min(start_deg, end_deg)
        meta["theta_end"] = max(start_deg, end_deg)
        meta["theta_mid"] = (start_deg + end_deg) / 2
        return meta

    usable_span = total_span - gap_deg * (len(meta) - 1)
    if usable_span <= 0:
        usable_span = total_span * 0.8
        gap_deg = total_span * 0.2 / max(len(meta) - 1, 1)

    spans = weights / weights.sum() * usable_span
    spans = np.maximum(spans, min_span_deg)
    spans = spans / spans.sum() * usable_span

    direction = 1 if end_deg > start_deg else -1
    cur = start_deg

    theta_start = []
    theta_end = []
    theta_mid = []

    for span in spans:
        next_cur = cur + direction * span

        theta_start.append(min(cur, next_cur))
        theta_end.append(max(cur, next_cur))
        theta_mid.append((cur + next_cur) / 2)

        cur = next_cur + direction * gap_deg

    meta["theta_start"] = theta_start
    meta["theta_end"] = theta_end
    meta["theta_mid"] = theta_mid

    return meta


def allocate_ribbon_segments(plot_df, gene_meta, peak_meta):
    """ """
    plot_df = plot_df.copy()

    gene_sector = gene_meta.set_index("gene_name")[
        ["theta_start", "theta_end"]
    ].to_dict("index")
    peak_sector = peak_meta.set_index("peak_id")[["theta_start", "theta_end"]].to_dict(
        "index"
    )

    for col in [
        "gene_seg_start",
        "gene_seg_end",
        "gene_seg_mid",
        "peak_seg_start",
        "peak_seg_end",
        "peak_seg_mid",
    ]:
        plot_df[col] = np.nan

    for gene, idx in plot_df.groupby("gene_name").groups.items():
        idx = list(idx)
        if gene not in gene_sector:
            continue

        sector_start = gene_sector[gene]["theta_start"]
        sector_end = gene_sector[gene]["theta_end"]
        sector_width = sector_end - sector_start

        sub = plot_df.loc[idx].copy()

        if "peak_target_gene_angle" in sub.columns:
            sub = sub.sort_values(
                ["peak_target_gene_angle", "mean_contact"], ascending=[True, False]
            )
        elif "peak_rank" in sub.columns:
            sub = sub.sort_values(
                ["peak_rank", "mean_contact"], ascending=[True, False]
            )
        else:
            sub = sub.sort_values("mean_contact", ascending=False)

        weights = sub["mean_contact"].astype(float).values
        weights = np.maximum(weights, 1e-8)
        weights = np.sqrt(weights)

        usable = max(sector_width * 0.90, sector_width - 0.2)
        left_margin = (sector_width - usable) / 2

        spans = weights / weights.sum() * usable
        spans = np.maximum(spans, MIN_RIBBON_SPAN_DEG)
        spans = spans / spans.sum() * usable

        cur = sector_start + left_margin

        for row_idx, span in zip(sub.index, spans):
            plot_df.loc[row_idx, "gene_seg_start"] = cur
            plot_df.loc[row_idx, "gene_seg_end"] = cur + span
            plot_df.loc[row_idx, "gene_seg_mid"] = cur + span / 2
            cur += span

    for peak, idx in plot_df.groupby("peak_id").groups.items():
        idx = list(idx)
        if peak not in peak_sector:
            continue

        sector_start = peak_sector[peak]["theta_start"]
        sector_end = peak_sector[peak]["theta_end"]
        sector_width = sector_end - sector_start

        sub = plot_df.loc[idx].copy()

        if "gene_target_angle" in sub.columns:
            sub = sub.sort_values(
                ["gene_target_angle", "mean_contact"], ascending=[True, False]
            )
        elif "gene_rank" in sub.columns:
            sub = sub.sort_values(
                ["gene_rank", "mean_contact"], ascending=[True, False]
            )
        else:
            sub = sub.sort_values("mean_contact", ascending=False)

        weights = sub["mean_contact"].astype(float).values
        weights = np.maximum(weights, 1e-8)
        weights = np.sqrt(weights)

        usable = max(sector_width * 0.90, sector_width - 0.2)
        left_margin = (sector_width - usable) / 2

        spans = weights / weights.sum() * usable
        spans = np.maximum(spans, MIN_RIBBON_SPAN_DEG)
        spans = spans / spans.sum() * usable

        cur = sector_start + left_margin

        for row_idx, span in zip(sub.index, spans):
            plot_df.loc[row_idx, "peak_seg_start"] = cur
            plot_df.loc[row_idx, "peak_seg_end"] = cur + span
            plot_df.loc[row_idx, "peak_seg_mid"] = cur + span / 2
            cur += span

    return plot_df


def draw_ribbon(ax, g1, g2, p1, p2, color):
    """ """
    xg1, yg1 = pol2cart(g1, R_RIBBON)
    xg2, yg2 = pol2cart(g2, R_RIBBON)
    xp1, yp1 = pol2cart(p1, R_RIBBON)
    xp2, yp2 = pol2cart(p2, R_RIBBON)

    cg1 = pol2cart(g1, R_CONTROL)
    cp2 = pol2cart(p2, R_CONTROL)
    cp1 = pol2cart(p1, R_CONTROL)
    cg2 = pol2cart(g2, R_CONTROL)

    verts = [
        (xg1, yg1),
        cg1,
        cp2,
        (xp2, yp2),
        (xp1, yp1),
        cp1,
        cg2,
        (xg2, yg2),
        (xg1, yg1),
    ]

    codes = [
        Path.MOVETO,
        Path.CURVE4,
        Path.CURVE4,
        Path.CURVE4,
        Path.LINETO,
        Path.CURVE4,
        Path.CURVE4,
        Path.CURVE4,
        Path.CLOSEPOLY,
    ]

    patch = PathPatch(
        Path(verts, codes), facecolor=color, edgecolor="none", alpha=RIBBON_ALPHA
    )
    ax.add_patch(patch)


# =========================================================
# =========================================================
def choose_plot_subset(interactions):
    interactions = interactions.copy()
    interactions["gene_name"] = interactions["gene_name"].astype(str).str.strip()

    interactions = interactions.dropna(
        subset=["gene_name", "peak_id", "mean_contact"]
    ).copy()
    interactions = interactions[interactions["mean_contact"] > 0].copy()

    if interactions.empty:
        return interactions, pd.DataFrame(), pd.DataFrame()

    interactions = (
        interactions.sort_values(["gene_name", "mean_contact"], ascending=[True, False])
        .groupby("gene_name", group_keys=False)
        .head(MAX_LINKS_PER_GENE)
        .reset_index(drop=True)
    )

    gene_score = (
        interactions.groupby("gene_name")["mean_contact"]
        .agg(["max", "mean", "sum", "count"])
        .reset_index()
    )
    gene_score["score"] = 0.6 * gene_score["max"] + 0.4 * gene_score["mean"]

    force_set = set([g for g in FORCE_GENES if g in interactions["gene_name"].values])

    normal_gene_score = gene_score[~gene_score["gene_name"].isin(force_set)].copy()
    top_normal_n = max(TOP_GENES_TO_PLOT - len(force_set), 0)

    genes_keep = set(
        normal_gene_score.sort_values("score", ascending=False)
        .head(top_normal_n)["gene_name"]
        .tolist()
    )
    genes_keep |= force_set

    tmp = interactions[interactions["gene_name"].isin(genes_keep)].copy()

    peak_score = (
        tmp.groupby("peak_id")["mean_contact"].max().sort_values(ascending=False)
    )
    peaks_keep = set(peak_score.head(TOP_PEAKS_TO_PLOT).index)

    tmp = tmp[tmp["peak_id"].isin(peaks_keep)].copy()
    tmp = (
        tmp.sort_values("mean_contact", ascending=False).head(TOP_LINKS_TO_PLOT).copy()
    )

    add_rows = []
    for g in FORCE_GENES:
        if g in interactions["gene_name"].values and g not in tmp["gene_name"].values:
            add = (
                interactions[interactions["gene_name"] == g]
                .sort_values("mean_contact", ascending=False)
                .head(MAX_LINKS_PER_GENE)
            )
            add_rows.append(add)

    if add_rows:
        tmp = pd.concat([tmp] + add_rows, ignore_index=True)

    tmp = tmp.drop_duplicates(
        subset=["gene_name", "peak_id", "bin_lo", "bin_hi"], keep="first"
    ).reset_index(drop=True)

    peak_meta = (
        tmp[
            [
                "peak_id",
                "peak_chr",
                "peak_start",
                "peak_end",
                "peak_log2FC",
                "peak_padj",
                "peak_change",
            ]
        ]
        .drop_duplicates()
        .copy()
    )

    peak_meta["chr_order"] = peak_meta["peak_chr"].apply(sort_chr_key)
    peak_meta = peak_meta.sort_values(
        ["peak_log2FC", "chr_order", "peak_start"], ascending=[False, True, True]
    ).reset_index(drop=True)
    peak_meta = peak_meta.drop(columns=["chr_order"])

    peak_meta["peak_label"] = [str(i + 1) for i in range(len(peak_meta))]

    if len(peak_meta) == 1:
        peak_meta["tmp_theta_mid"] = (PEAK_START_DEG + PEAK_END_DEG) / 2
    else:
        peak_meta["tmp_theta_mid"] = np.linspace(
            PEAK_START_DEG, PEAK_END_DEG, len(peak_meta)
        )

    tmp = tmp.merge(
        peak_meta[["peak_id", "peak_label", "tmp_theta_mid"]], on="peak_id", how="left"
    )

    tmp["peak_target_gene_angle"] = tmp["tmp_theta_mid"].apply(angle_opposite_to_peak)

    gene_base = tmp[["gene_name", "gene_log2FC"]].drop_duplicates().copy()

    gene_targets = []
    for gene, sub in tmp.groupby("gene_name"):
        mean_peak_angle = weighted_circular_mean_deg(
            sub["tmp_theta_mid"].values, sub["mean_contact"].values
        )
        target_angle = angle_opposite_to_peak(mean_peak_angle)
        gene_targets.append({"gene_name": gene, "target_gene_angle": target_angle})

    gene_targets = pd.DataFrame(gene_targets)
    gene_meta = gene_base.merge(gene_targets, on="gene_name", how="left")

    if CENTER_ORIENTED_GENE_ORDER:
        gene_meta = gene_meta.sort_values(
            "target_gene_angle", ascending=True
        ).reset_index(drop=True)
    else:
        gene_meta = gene_meta.sort_values("gene_log2FC", ascending=False).reset_index(
            drop=True
        )

    gene_rank = {g: i for i, g in enumerate(gene_meta["gene_name"].tolist())}
    peak_rank = {p: i for i, p in enumerate(peak_meta["peak_id"].tolist())}

    tmp["gene_rank"] = tmp["gene_name"].map(gene_rank)
    tmp["peak_rank"] = tmp["peak_id"].map(peak_rank)
    tmp["gene_target_angle"] = tmp["gene_name"].map(
        dict(zip(gene_meta["gene_name"], gene_meta["target_gene_angle"]))
    )

    tmp = tmp.sort_values(
        ["gene_rank", "peak_rank", "mean_contact"], ascending=[True, True, False]
    ).reset_index(drop=True)

    return tmp, gene_meta, peak_meta


# =========================================================
# =========================================================
def plot_gene_peak_circular_chord(plot_df, gene_meta, peak_meta, out_png, out_pdf):
    """ """
    if plot_df.empty:
        print("[WARN] 没有可绘图的 interaction。")
        return

    gene_meta = gene_meta.copy().reset_index(drop=True)
    peak_meta = peak_meta.copy().reset_index(drop=True)
    plot_df = plot_df.copy().reset_index(drop=True)

    gene_weights = (
        plot_df.groupby("gene_name")["mean_contact"]
        .sum()
        .reset_index()
        .rename(columns={"mean_contact": "sector_weight"})
    )

    peak_weights = (
        plot_df.groupby("peak_id")["mean_contact"]
        .sum()
        .reset_index()
        .rename(columns={"mean_contact": "sector_weight"})
    )

    gene_meta = gene_meta.merge(gene_weights, on="gene_name", how="left")
    peak_meta = peak_meta.merge(peak_weights, on="peak_id", how="left")

    gene_meta["sector_weight"] = gene_meta["sector_weight"].fillna(1)
    peak_meta["sector_weight"] = peak_meta["sector_weight"].fillna(1)

    gene_meta = build_sector_layout(
        gene_meta,
        weight_col="sector_weight",
        start_deg=GENE_START_DEG,
        end_deg=GENE_END_DEG,
        gap_deg=GENE_GAP_DEG,
        min_span_deg=3.0,
    )

    peak_meta = build_sector_layout(
        peak_meta,
        weight_col="sector_weight",
        start_deg=PEAK_START_DEG,
        end_deg=PEAK_END_DEG,
        gap_deg=PEAK_GAP_DEG,
        min_span_deg=1.5,
    )

    real_peak_angle = dict(zip(peak_meta["peak_id"], peak_meta["theta_mid"]))
    real_gene_angle = dict(zip(gene_meta["gene_name"], gene_meta["theta_mid"]))

    plot_df["real_peak_angle"] = plot_df["peak_id"].map(real_peak_angle)
    plot_df["peak_target_gene_angle"] = plot_df["real_peak_angle"].apply(
        angle_opposite_to_peak
    )
    plot_df["gene_target_angle"] = plot_df["gene_name"].map(real_gene_angle)

    plot_df = allocate_ribbon_segments(plot_df, gene_meta, peak_meta)

    gene_fc_abs = np.abs(gene_meta["gene_log2FC"].astype(float).values)
    gene_fc_abs_max = max(float(GENE_COLOR_ABS_MAX), 1e-6)

    gene_fc_norm = mcolors.TwoSlopeNorm(
        vmin=-gene_fc_abs_max, vcenter=0, vmax=gene_fc_abs_max
    )

    gene_fc_cmap = mcolors.LinearSegmentedColormap.from_list(
        "blue_white_red", ["#08306B", "#F7F7F7", "#E31A1C"]
    )

    # peak outer ticks: uniform pink

    # interaction color
    contact_min = plot_df["mean_contact"].min()
    contact_max = plot_df["mean_contact"].max()

    if contact_min == contact_max:
        contact_min = 0

    contact_norm = mcolors.Normalize(vmin=contact_min, vmax=contact_max)
    contact_cmap = mcolors.LinearSegmentedColormap.from_list(
        "interaction_red", ["#FDE0DD", "#FB6A4A", "#CB181D"]
    )

    fig = plt.figure(figsize=FIGSIZE)

    ax = fig.add_axes([0.02, 0.03, 0.72, 0.94])
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-1.15, 1.15)

    plot_order = plot_df.sort_values("mean_contact", ascending=True)

    for _, row in plot_order.iterrows():
        color = contact_cmap(contact_norm(row["mean_contact"]))

        draw_ribbon(
            ax,
            row["gene_seg_start"],
            row["gene_seg_end"],
            row["peak_seg_start"],
            row["peak_seg_end"],
            color=color,
        )

    for _, row in gene_meta.iterrows():
        color = gene_fc_cmap(gene_fc_norm(row["gene_log2FC"]))

        draw_arc_ring(
            ax,
            row["theta_start"],
            row["theta_end"],
            color,
            edgecolor="white",
            linewidth=0.8,
        )

        add_radial_label(
            ax,
            row["theta_mid"],
            row["gene_name"],
            r=R_LABEL,
            fontsize=GENE_LABEL_FONTSIZE,
        )

    for _, row in peak_meta.iterrows():
        draw_arc_ring(
            ax,
            row["theta_start"],
            row["theta_end"],
            PEAK_COLOR,
            edgecolor="white",
            linewidth=0.5,
        )

        add_radial_label(
            ax,
            row["theta_mid"],
            row["peak_label"],
            r=R_LABEL,
            fontsize=PEAK_LABEL_FONTSIZE,
        )

    # colorbar: gene logFC
    cax1 = fig.add_axes([0.78, 0.58, 0.025, 0.28])
    sm1 = ScalarMappable(norm=gene_fc_norm, cmap=gene_fc_cmap)
    sm1.set_array([])

    cb1 = fig.colorbar(sm1, cax=cax1)
    cb1.set_ticks([gene_fc_abs_max, 0, -gene_fc_abs_max])
    cb1.set_ticklabels(["Up", "No\nchange", "Down"])
    cb1.ax.tick_params(labelsize=10, length=0)
    cb1.set_label("log FC (Genes)", fontsize=12, rotation=90)

    # colorbar: interaction strength
    cax2 = fig.add_axes([0.78, 0.20, 0.025, 0.28])
    sm2 = ScalarMappable(norm=contact_norm, cmap=contact_cmap)
    sm2.set_array([])

    cb2 = fig.colorbar(sm2, cax=cax2)
    mid_contact = (contact_min + contact_max) / 2
    cb2.set_ticks([contact_max, mid_contact, contact_min])
    cb2.set_ticklabels(["Strong", "Neutral", "Weak"])
    cb2.ax.tick_params(labelsize=10, length=0)
    cb2.set_label("Interaction Strength", fontsize=12, rotation=90)

    fig.text(
        0.78, 0.10, "Pink outer ticks:\nH3K27ac peaks", fontsize=10, ha="left", va="top"
    )

    fig.savefig(out_png, dpi=DPI, bbox_inches="tight")

    fig.savefig(
        out_pdf,
        format="pdf",
        dpi=DPI,
        bbox_inches="tight",
        metadata={"Creator": "Python/matplotlib", "Producer": "matplotlib"},
        facecolor="none",
        edgecolor="none",
    )

    out_svg = out_pdf.replace(".pdf", ".svg")
    fig.savefig(out_svg, format="svg", bbox_inches="tight")
    print(f"[INFO] 同时保存了SVG格式: {out_svg} (在Ai中打开SVG可能文本兼容性更好)")

    plt.close(fig)


# =========================================================
# =========================================================
def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    print("=" * 80)
    print("Step 1. 读取 interaction 文件")
    print("=" * 80)

    if not os.path.exists(INPUT_INTERACTION_FILE):
        raise FileNotFoundError(f"没有找到文件: {INPUT_INTERACTION_FILE}")

    interactions = pd.read_csv(INPUT_INTERACTION_FILE, low_memory=False)
    print(f"读取 interactions 数量: {len(interactions)}")
    print(f"原始 gene 数量: {interactions['gene_name'].nunique()}")
    print(f"原始 peak 数量: {interactions['peak_id'].nunique()}")

    print("=" * 80)
    print("Step 2. 选择绘图数据，并按 peak 对侧位置重排 gene")
    print("=" * 80)

    plot_df, gene_meta, peak_meta = choose_plot_subset(interactions)

    print(f"绘图 interaction 数量: {len(plot_df)}")
    print(
        f"绘图 gene 数量: {plot_df['gene_name'].nunique() if not plot_df.empty else 0}"
    )
    print(f"绘图 peak 数量: {plot_df['peak_id'].nunique() if not plot_df.empty else 0}")

    print("\n[INFO] gene order:")
    print(
        gene_meta[["gene_name", "gene_log2FC", "target_gene_angle"]].to_string(
            index=False
        )
    )

    plot_df_out = os.path.join(
        OUTPUT_DIR,
        "gene_h3k27ac_hic_interactions_for_plot_center_oriented_uniform_peak_pink.csv",
    )
    gene_meta_out = os.path.join(
        OUTPUT_DIR, "gene_meta_for_h3k27ac_plot_center_oriented_uniform_peak_pink.csv"
    )
    peak_meta_out = os.path.join(
        OUTPUT_DIR, "h3k27ac_peak_label_mapping_center_oriented_uniform_peak_pink.csv"
    )

    plot_df.to_csv(plot_df_out, index=False)
    gene_meta.to_csv(gene_meta_out, index=False)
    peak_meta.to_csv(peak_meta_out, index=False)

    print(f"输出: {plot_df_out}")
    print(f"输出: {gene_meta_out}")
    print(f"输出: {peak_meta_out}")

    print("=" * 80)
    print("Step 3. 绘制 center-oriented ribbon circos 图")
    print("=" * 80)

    out_png = os.path.join(
        OUTPUT_DIR,
        "gene_h3k27ac_hic_circular_chord_plot_center_oriented_uniform_peak_pink.png",
    )
    out_pdf = os.path.join(
        OUTPUT_DIR,
        "gene_h3k27ac_hic_circular_chord_plot_center_oriented_uniform_peak_pink.pdf",
    )

    plot_gene_peak_circular_chord(plot_df, gene_meta, peak_meta, out_png, out_pdf)

    print(f"输出图片: {out_png}")
    print(f"输出图片: {out_pdf}")

    print("=" * 80)
    print("绘图完成！")
    print("已生成的文件包括:")
    print("  - PDF (文字可编辑，适用于Adobe Illustrator)")
    print("  - PNG (栅格图)")
    print("  - SVG (备选矢量格式)")
    print("=" * 80)


if __name__ == "__main__":
    main()
