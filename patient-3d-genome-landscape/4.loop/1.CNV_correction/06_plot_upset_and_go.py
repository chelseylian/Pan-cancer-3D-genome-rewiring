#!/usr/bin/env python3
"""Plot the HiNT CN-neutral UpSet and semantic-reduced GO bubble figures."""

from __future__ import annotations

import argparse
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
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd

from workflow_config import RESULT_ROOT

ROOT = RESULT_ROOT
CANCERS = ["NSCLC", "BRCA", "LAML"]
GROUPS = ["Common", "BRCA_specific", "LAML_specific", "NSCLC_specific"]


def output_dir(resolution: int) -> Path:
    path = (
        ROOT
        / "analysis"
        / "cross_cancer"
        / f"res_{resolution // 1000}kb"
        / "HiNT_official_0.3"
        / "redrawn_exact_original_style"
    )
    path.mkdir(parents=True, exist_ok=True)
    return path


def gene_sets(resolution: int) -> dict[str, set[str]]:
    sets = {}
    for cancer in CANCERS:
        path = (
            ROOT
            / "03_CN_neutral_loops"
            / cancer
            / f"res_{resolution // 1000}kb"
            / f"{cancer}_CN_neutral_loop_DEG.txt"
        )
        sets[cancer] = set(path.read_text().split())
    return sets


def plot_upset(sets: dict[str, set[str]], target: Path) -> None:
    universe = sorted(set().union(*sets.values()))
    membership = [tuple(int(gene in sets[c]) for c in CANCERS) for gene in universe]
    counts = pd.Series(membership).value_counts().sort_values(ascending=False)
    combinations = list(counts.index)
    values = counts.to_numpy()

    fig = plt.figure(figsize=(7, 5))
    grid = fig.add_gridspec(2, 1, height_ratios=[2.2, 1.25], hspace=0.05)
    bars = fig.add_subplot(grid[0, 0])
    matrix = fig.add_subplot(grid[1, 0])
    x = np.arange(len(combinations))
    bars.bar(x, values, color="#B84D4E", width=0.72)
    for position, value in zip(x, values):
        bars.text(
            position,
            value + max(values) * 0.012,
            f"{int(value):,}",
            ha="center",
            va="bottom",
            fontsize=8,
        )
    bars.set_ylabel("Intersection size")
    bars.spines[["top", "right"]].set_visible(False)
    bars.set_xticks([])

    for row, cancer in enumerate(CANCERS):
        for column, combination in enumerate(combinations):
            if combination[row]:
                matrix.scatter(column, row, s=42, color="black", zorder=3)
        matrix.plot(
            range(len(combinations)),
            [row] * len(combinations),
            color="#d0d0d0",
            lw=0.5,
            zorder=0,
        )
    for column, combination in enumerate(combinations):
        active = [row for row, value in enumerate(combination) if value]
        if len(active) > 1:
            matrix.plot(
                [column, column],
                [min(active), max(active)],
                color="black",
                lw=1.5,
                zorder=2,
            )
    # With increasing y positions, this displays LAML at top and NSCLC at bottom.
    matrix.set_yticks(range(3), CANCERS)
    matrix.set_xticks(
        x,
        ["".join(map(str, combination)) for combination in combinations],
        rotation=70,
        ha="right",
    )
    matrix.set_xlabel("Intersection membership")
    matrix.spines[["top", "right"]].set_visible(False)
    fig.savefig(target / "diff_loop_DEG_UpSet.pdf", bbox_inches="tight")
    fig.savefig(target / "diff_loop_DEG_UpSet.png", dpi=600, bbox_inches="tight")
    plt.close(fig)

    table = pd.DataFrame(
        [
            {
                "NSCLC": combination[0],
                "BRCA": combination[1],
                "LAML": combination[2],
                "gene_count": int(value),
            }
            for combination, value in zip(combinations, values)
        ]
    )
    table.to_csv(target / "UpSet_intersection_counts.tsv", sep="\t", index=False)


def best(frame: pd.DataFrame, mask: pd.Series):
    selected = frame[mask].sort_values(["pvalue", "Description"])
    return selected.iloc[0].copy() if len(selected) else None


def plot_go(target: Path) -> None:
    go = pd.read_csv(target / "CN_neutral_GO_BP_simplified.csv")
    clean = (
        go[go["Group"].isin(GROUPS)]
        .dropna(subset=["pvalue", "Count", "Description"])
        .copy()
    )
    clean["neglog10"] = -np.log10(clean["pvalue"].clip(lower=1e-300))
    common = clean[clean["Group"] == "Common"]
    selected = []

    requirements = [
        (
            common["Description"].str.contains(
                r"DNA.*replication", case=False, na=False, regex=True
            ),
            "DNA replication",
        ),
        (
            common["Description"].str.contains("cell cycle", case=False, na=False),
            "Cell cycle",
        ),
        (
            common["Description"].str.contains(
                "chromosome segregation|chromatid separation",
                case=False,
                na=False,
            ),
            "Chromosome segregation",
        ),
        (
            common["Description"].str.contains("transcription", case=False, na=False),
            "RNA transcription/regulation",
        ),
    ]
    for mask, label in requirements:
        row = best(common, mask)
        if row is not None:
            row["label"] = label
            selected.append(row)

    used_ids = {row["ID"] for row in selected}
    remaining = common[~common["ID"].isin(used_ids)].sort_values(
        ["pvalue", "Description"]
    )
    if len(remaining):
        row = remaining.iloc[0].copy()
        row["label"] = row["Description"]
        selected.append(row)

    parts = [pd.DataFrame(selected)]
    for group in GROUPS[1:]:
        group_data = (
            clean[clean["Group"] == group]
            .sort_values(["pvalue", "Description"])
            .head(5)
            .copy()
        )
        group_data["label"] = group_data["Description"]
        parts.append(group_data)
    plot_data = pd.concat(parts, ignore_index=True)

    y_positions = {
        "NSCLC_specific": 0.0,
        "LAML_specific": 0.54,
        "BRCA_specific": 1.08,
        "Common": 1.62,
    }
    plot_data["y"] = plot_data["Group"].map(y_positions)
    common_order = [
        "DNA replication",
        "Cell cycle",
        "Chromosome segregation",
        "RNA transcription/regulation",
    ]
    labels = [
        label
        for label in common_order
        if label in set(plot_data.loc[plot_data["Group"] == "Common", "label"])
    ]
    labels.extend(
        label
        for label in plot_data.loc[plot_data["Group"] == "Common", "label"]
        if label not in labels
    )
    for group in GROUPS[1:]:
        labels.extend(
            plot_data.loc[plot_data["Group"] == group]
            .sort_values(["pvalue", "label"])["label"]
            .tolist()
        )
    labels = list(dict.fromkeys(labels))
    plot_data["x"] = plot_data["label"].map(
        {label: position for position, label in enumerate(labels)}
    )

    fig, axis = plt.subplots(figsize=(11, 4.5))
    cmap = LinearSegmentedColormap.from_list(
        "deep_red", ["#E58F8F", "#C94D4D", "#8E1F1F"]
    )
    norm = Normalize(vmin=0, vmax=max(1.0, float(plot_data["neglog10"].max())))
    sizes = 115 + 42 * np.sqrt(plot_data["Count"].astype(float))
    axis.scatter(
        plot_data["x"],
        plot_data["y"],
        s=sizes,
        c=plot_data["neglog10"],
        cmap=cmap,
        norm=norm,
        alpha=0.92,
        edgecolors="none",
    )
    axis.set_xlim(-0.55, max(0.55, len(labels) - 0.45))
    axis.set_ylim(-0.22, 1.86)
    axis.set_xticks(range(len(labels)))
    axis.set_xticklabels(labels, rotation=45, ha="right", va="top", fontsize=9)
    axis.set_yticks([1.62, 1.08, 0.54, 0.0])
    axis.set_yticklabels(
        ["Common", "BRCA_specific", "AML_specific", "NSCLC_specific"],
        fontsize=12,
    )
    axis.tick_params(axis="y", length=0, pad=8)
    axis.spines[["top", "right"]].set_visible(False)
    colorbar = fig.colorbar(
        plt.cm.ScalarMappable(norm=norm, cmap=cmap),
        ax=axis,
        pad=0.025,
        fraction=0.045,
    )
    colorbar.set_label("-log10(P value)", fontsize=11)

    counts = [
        int(plot_data["Count"].min()),
        int(np.median(plot_data["Count"])),
        int(plot_data["Count"].max()),
    ]
    counts = list(dict.fromkeys(counts))
    handles = [
        plt.scatter(
            [],
            [],
            s=115 + 42 * np.sqrt(count),
            color="#A52E2E",
            alpha=0.92,
            label=str(count),
        )
        for count in counts
    ]
    fig.legend(
        handles=handles,
        title="Gene count",
        frameon=False,
        loc="center left",
        bbox_to_anchor=(0.84, 0.36),
        fontsize=8,
        title_fontsize=9,
    )
    fig.subplots_adjust(left=0.16, right=0.77, bottom=0.42, top=0.96)
    fig.savefig(
        target / "common_specific_loop_DEG_GO_simplified_bubble.pdf",
        bbox_inches="tight",
    )
    fig.savefig(
        target / "common_specific_loop_DEG_GO_simplified_bubble.png",
        dpi=600,
        bbox_inches="tight",
    )
    plt.close(fig)
    plot_data.to_csv(target / "GO_bubble_plot_data.tsv", sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--resolution", type=int, default=100_000)
    parser.add_argument("--skip-go", action="store_true")
    args = parser.parse_args()
    target = output_dir(args.resolution)
    plot_upset(gene_sets(args.resolution), target)
    if not args.skip_go:
        plot_go(target)


if __name__ == "__main__":
    main()
