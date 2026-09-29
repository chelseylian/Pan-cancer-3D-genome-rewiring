#!/usr/bin/env python3
"""Plot the 100% structural-heterogeneity bar for HiNT CN-neutral genes."""

from __future__ import annotations

import argparse
from itertools import combinations
import json
from pathlib import Path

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
import pandas as pd

from workflow_config import ANNOTATION_ROOT, RESULT_ROOT

ROOT = RESULT_ROOT
CANCERS = ["NSCLC", "BRCA", "LAML"]


def canonical(value: str) -> str:
    value = str(value)
    return value if value.startswith("chr") else f"chr{value}"


def annotation_key(row) -> tuple:
    return (
        canonical(row.chr1),
        int(row.x1),
        int(row.x2),
        canonical(row.chr2),
        int(row.y1),
        int(row.y2),
    )


def overlap_key(row) -> tuple:
    return (
        canonical(row.chr1),
        int(row.start1),
        int(row.end1),
        canonical(row.chr2),
        int(row.start2),
        int(row.end2),
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--resolution", type=int, default=100_000)
    args = parser.parse_args()
    resolution_label = f"res_{args.resolution // 1000}kb"
    target = (
        ROOT
        / "analysis"
        / "cross_cancer"
        / resolution_label
        / "HiNT_official_0.3"
        / "redrawn_exact_original_style"
    )
    target.mkdir(parents=True, exist_ok=True)

    gene_loops = {}
    for cancer in CANCERS:
        overlap = pd.read_csv(
            ROOT
            / "03_CN_neutral_loops"
            / cancer
            / resolution_label
            / "differential_loop_HiNT_CNV_annotation.tsv",
            sep="\t",
        )
        neutral_loops = {
            overlap_key(row)
            for row in overlap[overlap["CN_neutral"]].itertuples(index=False)
        }
        neutral_genes = set(
            (
                ROOT
                / "03_CN_neutral_loops"
                / cancer
                / resolution_label
                / f"{cancer}_CN_neutral_loop_DEG.txt"
            )
            .read_text()
            .split()
        )
        association = pd.read_csv(
            ANNOTATION_ROOT / cancer / f"{cancer}_diff_associated.genes.bed",
            sep="\t",
        )
        mapping = {}
        for row in association.itertuples(index=False):
            key = annotation_key(row)
            if key not in neutral_loops:
                continue
            genes = set()
            for column in ("anchor1_genes", "anchor2_genes"):
                value = getattr(row, column, ".")
                if pd.notna(value) and str(value) != ".":
                    genes.update(
                        gene.strip()
                        for gene in str(value).replace("，", ",").split(",")
                        if gene.strip()
                    )
            for gene in genes.intersection(neutral_genes):
                mapping.setdefault(gene, set()).add(key)
        gene_loops[cancer] = mapping

    common = set.intersection(*(set(gene_loops[cancer]) for cancer in CANCERS))
    heterogeneous = set()
    exact_shared = set()
    for gene in common:
        shared = any(
            gene_loops[first][gene].intersection(gene_loops[second][gene])
            for first, second in combinations(CANCERS, 2)
        )
        (exact_shared if shared else heterogeneous).add(gene)
    denominator = len(common)
    values = pd.DataFrame(
        [
            {
                "category": "Structurally heterogeneous",
                "count": len(heterogeneous),
                "percentage": 100 * len(heterogeneous) / denominator,
            },
            {
                "category": "At least one exact loop shared",
                "count": len(exact_shared),
                "percentage": 100 * len(exact_shared) / denominator,
            },
        ]
    )
    values.to_csv(
        target / "Figure1K_100pct_stacked_bar_values.tsv", sep="\t", index=False
    )

    figure, axis = plt.subplots(figsize=(5.6, 5.0))
    bottom = 0.0
    colors = ["#B2182B", "#777777"]
    for (_, row), color in zip(values.iterrows(), colors):
        axis.bar(
            ["HiNT CN-neutral common\nloop-associated DEGs"],
            [row["percentage"]],
            bottom=[bottom],
            color=color,
            width=0.58,
            label=row["category"],
            edgecolor="white",
            linewidth=0.8,
        )
        axis.text(
            0,
            bottom + row["percentage"] / 2,
            f"{int(row['count']):,}\n{row['percentage']:.1f}%",
            ha="center",
            va="center",
            color="white",
            fontsize=11,
            fontweight="bold",
        )
        bottom += row["percentage"]
    axis.set_ylim(0, 100)
    axis.set_ylabel("Percentage of genes (%)")
    axis.set_yticks([0, 25, 50, 75, 100])
    axis.set_title(
        "CN-neutral structural heterogeneity of common loop-associated DEGs",
        fontsize=11,
        fontweight="bold",
    )
    axis.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.12))
    axis.spines[["top", "right"]].set_visible(False)
    figure.subplots_adjust(bottom=0.25, left=0.16, right=0.96, top=0.88)
    figure.savefig(
        target / "Figure1K_structural_heterogeneity_100pct_stacked_bar.pdf",
        bbox_inches="tight",
    )
    figure.savefig(
        target / "Figure1K_structural_heterogeneity_100pct_stacked_bar.png",
        dpi=600,
        bbox_inches="tight",
    )
    plt.close(figure)
    parameters = {
        "resolution": f"{args.resolution // 1000}kb",
        "CNV_call_rule": "HiNT segmented log2 copy ratio >+0.3 or <-0.3",
        "minimum_same_direction_tumor_support": 2,
        "common_gene_n": denominator,
        "heterogeneous_definition": (
            "no exact complete loop coordinate shared by any cancer pair"
        ),
        "denominator": "common HiNT CN-neutral loop-associated DEGs",
    }
    (target / "Figure1K_100pct_stacked_bar_parameters.json").write_text(
        json.dumps(parameters, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
