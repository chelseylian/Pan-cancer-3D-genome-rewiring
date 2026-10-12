#!/usr/bin/env python3
"""Draw a separate mixed-biotype figure from existing correlation results."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hashlib
import json
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update(
    {
        "font.family": "Liberation Sans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
    }
)
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from gene_annotation_sources import ROOT
from scipy.cluster.hierarchy import linkage, leaves_list

from workflow_paths import CELL_CYCLE_ROOT as OUT

SOURCE = OUT / "cell_cycle_protein_coding_non_protein_coding_correlations.tsv"
PREFIX = "cell_cycle_mixed_biotypes_grouped"
CANCERS = ["NSCLC", "BRCA", "LAML"]
MEMBERSHIP_CANCERS = ["BRCA", "LAML", "NSCLC"]
CODING = ["MYC", "PTPRC", "PLCB4", "MET", "IDH1", "CDC6"]
REQUESTED_CODING = [
    "CDC6",
    "MKI67",
    "KRAS",
    "PIK3CA",
    "TP53",
    "PTPRC",
    "CD79B",
    "PLCB4",
    "CEBPA",
    "MECOM",
    "PIM1",
    "MET",
    "IDH1",
    "SOX17",
    "ERBB2",
    "RET",
]
NONCODING = ["SDHAP3", "KRT18P13", "AP003068.18", "RPS2P32", "MALAT1"]
REQUESTED = [
    "KRT18P13",
    "LINC00887",
    "ATP6V1E1P1",
    "CCAT1",
    "FTH1P10",
    "PSMD10P2",
    "PVT1",
    "RN7SL40P",
    "RPL34P6",
    "RPS2P32",
    "ST13P19",
]
COLORS = {"protein_coding": "#A52A2A", "non_protein_coding": "#6B3FA0"}
SOURCES = {"MYC": "https://pubmed.ncbi.nlm.nih.gov/2682663/"}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def output(suffix):
    return OUT / (PREFIX + suffix)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    original = list(OUT.glob("cell_cycle_protein_coding_non_protein_coding*")) + list(
        OUT.glob("direct_loop_biotype*")
    )
    original = [p for p in original if not p.name.startswith(PREFIX)]
    original_hashes = {str(p): sha(p) for p in original}
    stats = pd.read_csv(SOURCE, sep="\t")
    coding_audit = []
    for gene in REQUESTED_CODING:
        sub = stats.loc[stats.gene_name.eq(gene)]
        coding_audit.append(
            {
                "gene_name": gene,
                "present_in_candidates": len(sub) > 0,
                "cancers": ",".join(sub.cancer),
                "categories": ",".join(sorted(sub.category.unique())),
                "evaluated_cancers": ",".join(sub.loc[sub.rho.notna(), "cancer"]),
                "selected_label": gene in CODING,
            }
        )
    pd.DataFrame(coding_audit).to_csv(
        output("_requested_coding_audit.tsv"), sep="\t", index=False
    )
    assert not stats.duplicated(["cancer", "gene_name"]).any()
    labels = {g: "protein_coding" for g in CODING} | {
        g: "non_protein_coding" for g in NONCODING
    }
    for gene, category in labels.items():
        sub = stats[stats.gene_name.eq(gene)]
        assert (
            len(sub) and sub.category.eq(category).all() and sub.rho.notna().any()
        ), gene
    genes = sorted(stats.gene_name.unique())
    grid = stats.pivot(index="gene_name", columns="cancer", values="rho").reindex(
        index=genes, columns=CANCERS
    )
    membership = (
        pd.crosstab(stats.gene_name, stats.cancer)
        .reindex(index=genes, columns=MEMBERSHIP_CANCERS)
        .gt(0)
    )
    patterns = membership.astype(int).astype(str).agg("".join, axis=1)
    group_names = {
        "111": "Common",
        "100": "BRCA only",
        "010": "LAML only",
        "001": "NSCLC only",
        "110": "BRCA + LAML",
        "101": "BRCA + NSCLC",
        "011": "LAML + NSCLC",
    }
    group_order = ["111", "110", "101", "011", "100", "010", "001"]
    removed = grid.index[~grid.notna().any(axis=1)].tolist()
    pd.DataFrame(
        {
            "gene_name": removed,
            "membership_pattern": patterns.reindex(removed).values,
            "reason": "rho missing in all three cancers",
        }
    ).to_csv(output("_removed_all_white_rows.tsv"), sep="\t", index=False)
    grid = grid.loc[grid.notna().any(axis=1)]
    genes = []
    groups = []
    trees = {}
    for pattern in group_order:
        sub = grid.loc[patterns.reindex(grid.index).eq(pattern)]
        observed = sub.loc[sub.notna().any(axis=1)]
        if len(observed) > 1:
            tree = linkage(
                observed.reindex(columns=MEMBERSHIP_CANCERS).fillna(0).to_numpy(),
                method="ward",
                metric="euclidean",
                optimal_ordering=False,
            )
            block = observed.index[leaves_list(tree)].tolist()
            trees[pattern] = tree
        else:
            block = observed.index.tolist()
        groups.append(
            {
                "pattern": pattern,
                "group": group_names[pattern],
                "gene_n": len(block),
                "start_row": len(genes),
                "end_row_exclusive": len(genes) + len(block),
            }
        )
        genes.extend(block)
    grid = grid.reindex(genes)
    np.savez(output("_within_group_linkage.npz"), **trees)
    pd.DataFrame(groups).to_csv(output("_group_summary.tsv"), sep="\t", index=False)
    requested_audit = []
    for gene in REQUESTED:
        sub = stats.loc[stats.gene_name.eq(gene)]
        requested_audit.append(
            {
                "gene_name": gene,
                "present_in_candidates": len(sub) > 0,
                "cancers": ",".join(sub.cancer),
                "biotypes": ",".join(sorted(sub.category.unique())),
                "evaluated_cancers": ",".join(sub.loc[sub.rho.notna(), "cancer"]),
                "selected_label": gene in NONCODING,
            }
        )
    pd.DataFrame(requested_audit).to_csv(
        output("_requested_noncoding_audit.tsv"), sep="\t", index=False
    )
    cats = stats.pivot(index="gene_name", columns="cancer", values="category").reindex(
        index=genes, columns=CANCERS
    )
    fig = plt.figure(figsize=(12, 10.5), facecolor="white")
    ax = fig.add_axes([0.23, 0.13, 0.53, 0.73])
    norm = TwoSlopeNorm(vmin=-0.65, vcenter=0, vmax=0.65)
    cmap = plt.get_cmap("coolwarm").copy()
    cmap.set_bad("#efefef")
    ax.imshow(
        np.ma.masked_invalid(grid.to_numpy()),
        aspect="auto",
        interpolation="none",
        origin="upper",
        cmap=cmap,
        norm=norm,
    )
    ax.set_xticks(range(3), CANCERS, fontsize=11)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=6)
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    group_y = np.array(
        [
            1 - (g["start_row"] + g["end_row_exclusive"]) / (2 * len(genes))
            for g in groups
        ]
    )
    text_y = group_y.copy()
    for i in range(1, len(text_y)):
        text_y[i] = min(text_y[i], text_y[i - 1] - 0.045)
    if text_y[-1] < 0.025:
        text_y += 0.025 - text_y[-1]
    for i in range(len(text_y) - 2, -1, -1):
        text_y[i] = max(text_y[i], text_y[i + 1] + 0.045)
    if text_y[0] > 0.98:
        text_y -= text_y[0] - 0.98
    for group, y, ty in zip(groups, group_y, text_y):
        boundary = group["end_row_exclusive"] - 0.5
        if group["end_row_exclusive"] < len(genes):
            ax.axhline(boundary, color="#666666", lw=0.55)
        ax.annotate(
            f"{group['group']}\n(n={group['gene_n']:,})",
            xy=(1, y),
            xycoords="axes fraction",
            xytext=(1.055, ty),
            textcoords="axes fraction",
            ha="left",
            va="center",
            fontsize=8,
            arrowprops={"arrowstyle": "-", "color": "#666666", "lw": 0.5},
            annotation_clip=False,
        )
    # Labels use their true row coordinates; leader lines prevent overlapping text.
    label_order = sorted(labels, key=genes.index)
    true_y = np.array([1 - (genes.index(g) + 0.5) / len(genes) for g in label_order])
    label_y = np.clip(true_y, 0.02, 0.98)
    gap = 0.022
    for i in range(1, len(label_y)):
        label_y[i] = min(label_y[i], label_y[i - 1] - gap)
    if len(label_y) and label_y[-1] < 0.02:
        label_y[-1] = 0.02
    for i in range(len(label_y) - 2, -1, -1):
        label_y[i] = max(label_y[i], label_y[i + 1] + gap)
    annotations = []
    for gene, real_y, text_y in zip(label_order, true_y, label_y):
        category = labels[gene]
        color = COLORS[category]
        ax.text(
            -0.065,
            text_y,
            gene,
            transform=ax.transAxes,
            ha="right",
            va="center",
            fontsize=9 if gene == "AP003068.18" else 10,
            fontweight="bold",
            color=color,
            clip_on=False,
        )
        if np.isclose(real_y, text_y):
            ax.plot(
                [-0.055, -0.005],
                [real_y, real_y],
                transform=ax.transAxes,
                color=color,
                lw=0.65,
                clip_on=False,
            )
        else:
            ax.plot(
                [-0.055, -0.030, -0.030, -0.005],
                [text_y, text_y, real_y, real_y],
                transform=ax.transAxes,
                color=color,
                lw=0.65,
                clip_on=False,
            )
        annotations.append(
            {
                "gene_name": gene,
                "category": category,
                "font_color": color,
                "row_order": genes.index(gene),
                "label_y_axes_fraction": text_y,
                "row_y_axes_fraction": real_y,
                "oncogene_source": SOURCES.get(gene, ""),
            }
        )
    cax = fig.add_axes([0.91, 0.22, 0.020, 0.53])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_label("Spearman rho", fontsize=10)
    cb.ax.tick_params(labelsize=9)
    fig.suptitle("Cell cycle", x=0.54, y=0.962, fontsize=15, fontweight="bold")
    fig.text(
        0.54,
        0.932,
        f"Protein-coding and non-protein-coding genes (n = {len(genes):,})",
        ha="center",
        fontsize=10,
    )
    fig.text(
        0.54,
        0.910,
        "Common → pairwise shared → BRCA only → LAML only → NSCLC only",
        ha="center",
        fontsize=9,
    )
    fig.text(
        0.54,
        0.890,
        "Light gray: not a candidate / not evaluated; all-missing rows omitted",
        ha="center",
        fontsize=8,
    )
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                color=COLORS["protein_coding"],
                lw=0,
                marker=None,
                label="Protein-coding gene labels",
            ),
            Line2D(
                [],
                [],
                color=COLORS["non_protein_coding"],
                lw=0,
                marker=None,
                label="Non-protein-coding gene labels",
            ),
        ],
        loc="lower center",
        bbox_to_anchor=(0.54, 0.035),
        ncol=2,
        frameon=False,
        fontsize=9,
        labelcolor="linecolor",
        handlelength=0,
        handletextpad=0,
    )
    fig.savefig(output("_heatmap.pdf"))
    fig.savefig(output("_heatmap.png"), dpi=400)
    plt.close(fig)
    grid.to_csv(output("_heatmap_values.tsv"), sep="\t", index_label="gene_name")
    cats.to_csv(output("_biotype_by_cancer.tsv"), sep="\t", index_label="gene_name")
    pd.DataFrame(annotations).to_csv(
        output("_selected_labels.tsv"), sep="\t", index=False
    )
    pd.DataFrame(
        {
            "row_order": range(len(genes)),
            "gene_name": genes,
            "membership_pattern": patterns.reindex(genes).values,
            "group": [group_names[p] for p in patterns.reindex(genes)],
        }
    ).to_csv(output("_row_order.tsv"), sep="\t", index=False)
    assert all(sha(Path(p)) == v for p, v in original_hashes.items())
    audit = {
        "status": "passed",
        "source": str(SOURCE),
        "source_sha256": sha(SOURCE),
        "script_sha256": sha(Path(__file__)),
        "row_order": "111,110,101,011,100,010,001; Ward clustering within each membership block; all-missing rows removed",
        "clustering_missing_values": "0 only for distance calculation; original missing values retained in heatmap",
        "group_counts": {g["pattern"]: g["gene_n"] for g in groups},
        "membership_definition": "candidate association in original cancer-specific CN-neutral Diff loop gene sets, independent of rho significance or expression availability",
        "optimal_ordering": False,
        "requested_noncoding": REQUESTED,
        "display_column_order": CANCERS,
        "membership_bit_order": MEMBERSHIP_CANCERS,
        "all_white_rows_removed_n": len(removed),
        "significance_dots": False,
        "noncoding_label_replacement": {
            "replaced": "FTH1P10",
            "replacement": "AP003068.18",
            "reason": "NSCLC-only candidate, evaluated noncoding pseudogene; strong correlation and sufficient label spacing",
        },
        "colormap": "coolwarm",
        "gene_label_leaders": "horizontal; orthogonal elbow only for adjacent overlapping labels, targeting true gene row",
        "unique_gene_n": len(genes),
        "candidate_gene_cancer_n": len(stats),
        "evaluated_cells": int(grid.notna().sum().sum()),
        "coding_labels": CODING,
        "noncoding_labels": NONCODING,
        "missing_color": "#efefef",
        "label_colors": COLORS,
        "statistics": "unchanged existing Spearman rho and per-cancer BH FDR",
        "original_files_unchanged": True,
        "coding_label_selection": "Previous five labels retained; CDC6 added. Requested MIK67 interpreted as MKI67; absent from all current candidate sets, so no row was added",
        "requested_coding": REQUESTED_CODING,
        "biotype_conflicts": "retain cancer-specific categories in biotype_by_cancer.tsv; each symbol appears once",
        "input_original_sha256": original_hashes,
    }
    output("_parameters.json").write_text(json.dumps(audit, indent=2) + "\n")
    counts = "、".join(f"{g['group']} {g['gene_n']}个" for g in groups)
    output("_METHODS.md").write_text(
        "# Cell cycle 按癌种归属分组热图\n\n图列顺序为NSCLC、BRCA、LAML；membership_pattern的位顺序仍为BRCA、LAML、NSCLC，保证分组含义与行顺序不变。使用原 HiNT CN-neutral Diff loop 直接关联基因候选集合定义癌种归属，不按相关性显著性或表达是否可评价重新定义共享/特有。行块从上到下为三癌种共有111、BRCA/LAML共有110、BRCA/NSCLC共有101、LAML/NSCLC共有011、BRCA特有100、LAML特有010、NSCLC特有001。每个块内按三癌种rho进行Euclidean距离、Ward层次聚类，缺失仅在距离计算时填0，热图中显示浅灰色#efefef。\n\n过滤三列rho均缺失的全白行（不删除数值为0或仅近白色的有效相关结果）。删除名单保存于 removed_all_white_rows.tsv。图中全部显著性黑点移除，原统计表rho和BH FDR不改变。\n\n展示数量："
        + counts
        + f"；共显示{len(genes)}个基因，过滤{len(removed)}个全白行。"
        + "\n\n编码标签为MYC、PTPRC、PLCB4、MET、IDH1、CDC6；保留原5个标签并新增CDC6。用户所写MIK67按MKI67核对，但MKI67不在当前三个癌种的loop直接关联候选集合中，因此没有对应热图行，未加入该基因。逐个核对结果保存于requested_coding_audit.tsv。\n\n非编码标签为SDHAP3、KRT18P13、AP003068.18、RPS2P32、MALAT1。AP003068.18替换FTH1P10以避免标签重叠；它在当前Diff loop候选中仅属于NSCLC，biotype为pseudogene，rho=0.484216、FDR=1.183432e-30。NSCLC特有仅指本分析的直接关联候选集合归属，不表示该基因只在NSCLC表达或在其他癌种没有功能。\n\n热图及colorbar使用coolwarm，缺失显示为浅灰色#efefef；编码/非编码标签字体颜色保持不变，共11个标签。引线水平；相邻标签重叠时错开标签，使用水平和垂直的直角引线连接到真实基因行。覆盖 grouped_heatmap.pdf/PNG及对应行序、分组和绘图文件；原统计结果及其他版本图保留。group_summary.tsv、row_order.tsv和within_group_linkage.npz保存分组、行序与各组聚类结果。\n\n复现命令（CNV项目根目录）：\n\n`python 4.loop/2.CN_neutral_analysis/08_plot_cell_cycle_grouped_heatmap.py`\n"
    )
    print(
        json.dumps(
            {
                k: audit[k]
                for k in [
                    "status",
                    "unique_gene_n",
                    "evaluated_cells",
                    "original_files_unchanged",
                ]
            }
        )
    )
    print(output("_heatmap.pdf"))


if __name__ == "__main__":
    main()
