#!/usr/bin/env python3
import csv
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch
from scipy.cluster.hierarchy import linkage, leaves_list, fcluster

plt.rcParams["font.family"] = "Liberation Sans"
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"

ROOT = Path("data/pan_cancer_hic_analysis/3_type_patient/0.analysis")
GENE_FILE = ROOT / "5.tcga_rnaseq/shared_DEGs_all_three.tsv"
SAMPLE_FILES = {
    "BRCA": ROOT / "1.ab_compartment/ab_change/BRCA_gene_annotated.bed",
    "LAML": ROOT / "1.ab_compartment/ab_change/LAML_gene_annotated.bed",
    "NSCLC": ROOT / "1.ab_compartment/ab_change/NSCLC_gene_annotated.bed",
}
OUT = (
    ROOT
    / "1.ab_compartment/semi_circle_plot/heatmap_3_tumor/vertical_heatmap_shared_DEGs_out"
)
COLORS = {
    "A2A": "#e5404c",
    "A2B": "#f89b90",
    "B2A": "#70c9df",
    "B2B": "#3771a5",
    "NA": "#D3D3D3",
}


def read_genes(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    genes = df["Gene_symbol"].fillna("").str.strip()
    genes = (
        genes[(genes != "") & (genes.str.lower() != "gene")].drop_duplicates().tolist()
    )
    return genes


def normalize_state(x):
    x = str(x).strip()
    return {"StableA": "A2A", "StableB": "B2B"}.get(x, x if x in COLORS else "NA")


def parse_bed(path, candidates):
    states = {}
    with path.open() as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 5:
                continue
            state = normalize_state(row[3])
            for gene in row[4].replace(";", ",").replace("|", ",").split(","):
                gene = gene.strip()
                if gene in candidates:
                    states.setdefault(gene, []).append(state)
    # Match the R script: choose the most frequent state, with fixed state order.
    order = list(COLORS)
    return {
        g: max(order, key=lambda s: (vals.count(s), -order.index(s)))
        for g, vals in states.items()
    }


def main():
    genes = read_genes(GENE_FILE)
    candidate = set(genes)
    mat = pd.DataFrame("NA", index=genes, columns=list(SAMPLE_FILES))
    for cancer, path in SAMPLE_FILES.items():
        mapping = parse_bed(path, candidate)
        for gene, state in mapping.items():
            mat.loc[gene, cancer] = state
        print(f"[INFO] {cancer} matched genes: {len(mapping)}")

    # Final figure: retain only genes with a defined compartment state in all
    # three tumor tracks, so no NA/gray cells remain in the plotted matrix.
    keep = (mat != "NA").all(axis=1)
    print(f"[INFO] Removed genes with any NA state: {(~keep).sum()}")
    mat = mat.loc[keep]
    genes = mat.index.tolist()

    # Same categorical one-hot / average-linkage ordering as the original R script.
    state_order = list(COLORS)
    one_hot = np.hstack(
        [
            np.eye(len(state_order))[
                pd.Categorical(mat[c], categories=state_order).codes
            ]
            for c in mat.columns
        ]
    )
    if len(genes) > 1:
        z = linkage(one_hot, method="average", metric="euclidean")
        order_idx = leaves_list(z)
        clusters = fcluster(z, t=min(12, len(genes)), criterion="maxclust")
    else:
        order_idx = np.array([0])
        clusters = np.array([1])
    ordered = mat.iloc[order_idx].copy()
    ordered_clusters = clusters[order_idx]
    ordered_summary = pd.DataFrame(
        {
            "gene": ordered.index,
            "detected_tumors": (ordered != "NA").sum(axis=1).to_numpy(),
            "switch_tumors": ((ordered == "A2B") | (ordered == "B2A"))
            .sum(axis=1)
            .to_numpy(),
            "state_diversity": [
                len(set(row[row != "NA"])) for row in ordered.to_numpy()
            ],
            "input_order": [genes.index(g) + 1 for g in ordered.index],
            "cluster": ordered_clusters,
            "semi_circle_order": np.arange(1, len(ordered) + 1),
        }
    )
    OUT.mkdir(parents=True, exist_ok=True)
    ordered.to_csv(
        OUT / "clustered_compartment_matrix.tsv",
        sep="\t",
        index=True,
        index_label="gene",
    )
    ordered_summary.to_csv(OUT / "clustered_gene_order.csv", index=False)
    pd.DataFrame({"gene": genes}).to_csv(
        OUT / "input_shared_DEGs.txt", index=False, header=False
    )

    n = len(ordered)
    inner = 0.42
    width = 0.17
    gap = 0.012
    outer = inner + 3 * width + 2 * gap
    fig, ax = plt.subplots(figsize=(14, 8), dpi=600)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-outer - 0.18, outer + 0.82)
    ax.set_ylim(-0.17, outer + 0.18)
    edges = np.linspace(np.pi, 0, n + 1)
    cluster_levels = sorted(set(ordered_clusters))
    cluster_palette = plt.get_cmap("Dark2")(
        np.linspace(0, 1, max(3, len(cluster_levels)))
    )
    cluster_color = {k: cluster_palette[i] for i, k in enumerate(cluster_levels)}
    for i, gene in enumerate(ordered.index):
        a, b = edges[i], edges[i + 1]

        def wedge(r0, r1, color):
            pts = [
                (r0 * np.cos(a), r0 * np.sin(a)),
                (r1 * np.cos(a), r1 * np.sin(a)),
                (r1 * np.cos(b), r1 * np.sin(b)),
                (r0 * np.cos(b), r0 * np.sin(b)),
            ]
            ax.add_patch(
                Polygon(
                    pts,
                    closed=True,
                    facecolor=color,
                    edgecolor="none",
                    antialiased=False,
                )
            )

        wedge(inner - 0.08, inner - 0.025, cluster_color[ordered_clusters[i]])
        for j, cancer in enumerate(ordered.columns):
            r0 = inner + j * (width + gap)
            wedge(r0, r0 + width, COLORS[ordered.iloc[i, j]])
    theta = np.linspace(0, np.pi, 600)
    for r, col, lw in [(inner - 0.08, "#777777", 0.4), (inner - 0.025, "#777777", 0.4)]:
        ax.plot(r * np.cos(theta), r * np.sin(theta), color=col, lw=lw)
    for j in range(3):
        r = inner + j * (width + gap)
        ax.plot(r * np.cos(theta), r * np.sin(theta), color="white", lw=0.8)
        ax.plot(
            (r + width) * np.cos(theta),
            (r + width) * np.sin(theta),
            color="white",
            lw=0.8,
        )
    changes = np.where(ordered_clusters[:-1] != ordered_clusters[1:])[0]
    for i in changes:
        t = edges[i + 1]
        ax.plot(
            [(inner - 0.08) * np.cos(t), outer * np.cos(t)],
            [(inner - 0.08) * np.sin(t), outer * np.sin(t)],
            color="white",
            lw=0.65,
        )
    for j, cancer in enumerate(ordered.columns):
        r = inner + j * (width + gap) + width / 2
        ax.plot([r, r], [0, -0.035], color="#555555", lw=0.6)
        ax.text(
            r,
            -0.055,
            cancer,
            rotation=45,
            ha="right",
            va="center",
            fontsize=11,
            fontweight="bold",
        )
    ax.text(
        0,
        outer + 0.10,
        "Compartment States across Three Tumors",
        ha="center",
        va="bottom",
        fontsize=18,
        fontweight="bold",
    )
    ax.text(
        0,
        inner * 0.34,
        f"{n:,} genes\nclustered by all three tumor states",
        ha="center",
        va="center",
        fontsize=10,
        color="#444444",
    )
    ax.text(
        0,
        inner - 0.025 - 0.035,
        f"inner band: {len(cluster_levels)} hierarchical clusters",
        ha="center",
        va="top",
        fontsize=8,
        color="#555555",
    )
    # NA genes are excluded from the final figure; omit the unused NA legend key.
    handles = [
        Patch(facecolor=COLORS[k], edgecolor="none", label=k)
        for k in ["A2A", "A2B", "B2A", "B2B"]
    ]
    ax.legend(
        handles=handles,
        title="Compartment",
        loc="lower left",
        bbox_to_anchor=(0.59, -0.02),
        frameon=False,
        ncol=5,
        fontsize=11,
        title_fontsize=11,
    )
    for ext, dpi in [("pdf", None), ("svg", None), ("png", 600)]:
        fig.savefig(
            OUT / f"three_tumor_semi_circle_shared_DEGs.{ext}",
            dpi=dpi,
            bbox_inches="tight",
            facecolor="white",
        )
    plt.close(fig)
    print(f"[OK] Input genes: {n}; output: {OUT}")


if __name__ == "__main__":
    main()
