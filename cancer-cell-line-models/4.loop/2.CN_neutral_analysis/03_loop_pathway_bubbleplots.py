#!/usr/bin/env python3
"""Plot pathway support from the CN-neutral loop-associated gene analysis.

The original TCGA_GSEA_top10 figure is an external cancer-level GSEA result and
is therefore retained as a reference. This script generates the corresponding
new-data plot from CN-neutral cell-line loop-associated genes using the same
bubble-plot visual language.
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm

plt.rcParams.update(
    {
        "font.family": "Liberation Sans",
        "font.sans-serif": ["Liberation Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
)

HERE = Path("output/4.loop/HiNT_CNV")
TABLES = HERE / "04_reanalysis/08.tables"
OUT = HERE / "05_pathway_bubbleplots"
OUT.mkdir(parents=True, exist_ok=True)


def save(fig, stem):
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / f"{stem}.png", dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / f"{stem}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    enrichment = pd.read_csv(
        TABLES / "cell_line_pathway_enrichment_associated_genes.tsv", sep="\t"
    )
    support = pd.read_csv(
        TABLES / "pan_cancer_pathway_support_associated_genes.tsv", sep="\t"
    )
    rows = []
    for pathway, group in enrichment.groupby("pathway"):
        support_row = support.loc[support.pathway.eq(pathway)].iloc[0]
        rows.append(
            {
                "pathway": pathway,
                "support_rate": float(support_row.PanCancerSupport),
                "supporting_cancer_count": int(support_row.supporting_cancer_count),
                "n_cancers": int(support_row.n_cancers),
                "significant_cell_line_count": int((group.FDR < 0.05).sum()),
                "cell_line_count": int(group.cell_line.nunique()),
                "mean_score": float(group.score.mean()),
                "mean_FDR": float(group.FDR.mean()),
            }
        )
    result = pd.DataFrame(rows)
    result["pathway_label"] = result.pathway.str.replace("_", " ", regex=False)
    result = result.sort_values(
        ["support_rate", "mean_score", "pathway"], ascending=[True, True, True]
    ).reset_index(drop=True)
    result.to_csv(OUT / "CN_neutral_pathway_bubbleplot_data.tsv", sep="\t", index=False)

    y = np.arange(len(result))
    valid = result.mean_score.notna()
    vmax = max(1.0, float(np.nanmax(np.abs(result.loc[valid, "mean_score"]))))
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    fig, ax = plt.subplots(figsize=(10.0, 6.6))
    sizes = 70 + 900 * result.loc[valid, "support_rate"].to_numpy()
    sc = ax.scatter(
        result.loc[valid, "mean_score"],
        y[valid],
        s=sizes,
        c=result.loc[valid, "mean_score"],
        cmap="coolwarm",
        norm=norm,
        alpha=0.88,
        edgecolors="black",
        linewidths=0.35,
    )
    ax.set_yticks(y)
    ax.set_yticklabels(result.pathway_label, fontsize=9)
    ax.set_ylim(-0.7, len(result) - 0.3)
    ax.set_xlabel("Mean pathway score across pan-cancer cell lines", fontsize=11)
    ax.set_ylabel("Pathway", fontsize=11)
    ax.set_title(
        "Pathway enrichment after removing CNV-associated loops\n"
        "CN-neutral loop-associated genes",
        fontsize=13,
        fontweight="bold",
        pad=12,
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    cb = fig.colorbar(sc, ax=ax, pad=0.025, fraction=0.035)
    cb.set_label("Mean signed pathway score", fontsize=10)
    cb.ax.tick_params(labelsize=8)
    handles = [
        plt.scatter(
            [],
            [],
            s=70 + 900 * p,
            color="#9ECAE1",
            edgecolors="black",
            linewidths=0.35,
            label=f"{p:.0%} cancer support",
        )
        for p in (0.50, 0.75, 1.00)
    ]
    ax.legend(
        handles=handles,
        title="Bubble size",
        loc="upper left",
        bbox_to_anchor=(1.02, 1),
        frameon=False,
        fontsize=8,
        title_fontsize=9,
    )
    fig.subplots_adjust(left=0.25, right=0.78, bottom=0.13, top=0.84)
    save(fig, "Figure_pathway_bubbleplot_CN_neutral_7_programs")

    tcga_dir = HERE.parent / "4.diff_loop_gene_analysis/pan_cancer_loop_DEG_GSEA"
    tcga_top = pd.read_csv(tcga_dir / "Common_pan_cancer_GSEA_programs.csv")
    tcga_top.head(10).to_csv(OUT / "TCGA_GSEA_common_top10_reference.tsv", index=False)
    (OUT / "analysis_summary.md").write_text(
        "# CN-neutral pathway bubbleplot summary\n\n"
        "The new-data plot uses `cell_line_pathway_enrichment_associated_genes.tsv` "
        "and `pan_cancer_pathway_support_associated_genes.tsv` generated after "
        "removing CNV-associated loops. Bubble size is equal-cancer pathway support; "
        "color and x position are the mean signed pathway score.\n\n"
        "The original `Figure_pathway_bubbleplot_TCGA_GSEA_top10.pdf` is based on "
        "the external cancer-level TCGA GSEA files in `4.diff_loop_gene_analysis/` "
        "and does not use cell-line loop coordinates. Therefore its ten TCGA pathways "
        "are a fixed reference and are not re-estimated by CNV filtering. The exact "
        "reference top-ten table is saved as `TCGA_GSEA_common_top10_reference.tsv`.\n"
    )
    print(
        result[
            [
                "pathway",
                "support_rate",
                "supporting_cancer_count",
                "n_cancers",
                "mean_score",
            ]
        ].to_string(index=False)
    )
    print(f"saved={OUT}")


if __name__ == "__main__":
    main()
