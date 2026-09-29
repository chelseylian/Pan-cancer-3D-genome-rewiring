#!/usr/bin/env python3
"""Recompute Figure J from HiNT CN-neutral loops using fresh null models."""

from __future__ import annotations

import argparse
import importlib.util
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
import numpy as np
import pandas as pd

from workflow_config import ANNOTATION_ROOT, REFERENCE_ROOT, RESULT_ROOT

ROOT = RESULT_ROOT
ORIGINAL_MODULE = (
    Path(__file__).resolve().parents[1] / "2.CN_neutral_analysis/00_convergence_core.py"
)
PROGRAM_MAP = REFERENCE_ROOT / "go_program_gene_map.csv"
PROGRAMS = [
    "Apoptosis",
    "Cell_cycle",
    "Chromosome_segregation",
    "DNA_repair",
    "DNA_replication",
    "Immune_response",
]


def load_original_module(target: Path):
    spec = importlib.util.spec_from_file_location("figure_j_original", ORIGINAL_MODULE)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    module.HERE = target
    module.PROJECT = ANNOTATION_ROOT
    module.PROGRAM_MAP = PROGRAM_MAP
    module.PROGRAMS = PROGRAMS
    return module


def neutral_set(cancer: str, resolution: int) -> set[str]:
    path = (
        ROOT
        / "03_CN_neutral_loops"
        / cancer
        / f"res_{resolution // 1000}kb"
        / f"{cancer}_CN_neutral_loop_DEG.txt"
    )
    return set(path.read_text().split())


def output_dir(resolution: int) -> Path:
    target = (
        ROOT
        / "analysis"
        / "cross_cancer"
        / f"res_{resolution // 1000}kb"
        / "HiNT_official_0.3"
        / "redrawn_exact_original_style"
        / "strict_CN_neutral_FigureJ"
    )
    target.mkdir(parents=True, exist_ok=True)
    return target


def kde(values, grid):
    values = np.asarray(values, float)
    bandwidth = max(1.06 * values.std(ddof=1) * len(values) ** (-0.2), 1e-9)
    scaled = (grid[:, None] - values[None, :]) / bandwidth
    return np.exp(-(scaled**2) / 2).sum(axis=1) / (
        len(values) * bandwidth * np.sqrt(2 * np.pi)
    )


def plot_figure_j(target, gene_null, loop_null, observed_common, observed_hits):
    endpoints = [
        (
            "intersection_n",
            "Shared loop-associated DEG count",
            "Number of shared loop-associated DEGs",
            len(observed_common),
        ),
        (
            "oncogenic_hits",
            "Pan-oncogenic gene count",
            "Number of shared pan-oncogenic loop-associated DEGs",
            observed_hits,
        ),
    ]
    models = [
        (gene_null, "DEG-matched permutation null", "#A9D4EA"),
        (loop_null, "Loop-level permutation null", "#2F67A0"),
    ]
    figure, axes = plt.subplots(1, 2, figsize=(8.6, 3.85))
    for axis, (column, title, xlabel, observed) in zip(axes, endpoints):
        all_values = np.concatenate(
            [data[column].to_numpy(float) for data, _, _ in models]
        )
        lower = min(all_values.min(), observed)
        upper = max(all_values.max(), observed)
        padding = max((upper - lower) * 0.08, 1)
        grid = np.linspace(lower - padding, upper + padding, 900)
        for data, label, color in models:
            values = data[column].to_numpy(float)
            density = kde(values, grid)
            axis.fill_between(grid, density, color=color, alpha=0.38, label=label)
            axis.plot(grid, density, color=color, lw=0.65)
            axis.axvline(np.median(values), color=color, ls="--", lw=0.65)
            empirical = (1 + (values >= observed).sum()) / (len(values) + 1)
            axis.text(
                0.98,
                0.82 if label.startswith("DEG") else 0.67,
                f"O/E = {observed / np.mean(values):.2f}×\nPemp = {empirical:.3g}",
                transform=axis.transAxes,
                ha="right",
                va="center",
                color=color,
                fontsize=8,
            )
        axis.axvline(observed, color="#C62828", lw=1)
        axis.text(
            0.98,
            0.94,
            f"Observed = {observed:,}",
            transform=axis.transAxes,
            ha="right",
            va="top",
            color="#C62828",
            fontsize=8,
        )
        axis.set_title(title, fontsize=10.5, fontweight="bold")
        axis.set_xlabel(xlabel, fontsize=9)
        axis.set_ylabel("Permutation density", fontsize=9)
        axis.legend(frameon=False, fontsize=8, loc="upper left")
        axis.spines[["top", "right"]].set_visible(False)
    common_ymax = max(axis.get_ylim()[1] for axis in axes)
    for axis in axes:
        axis.set_ylim(0, common_ymax)
    figure.text(
        0.5,
        0.01,
        "Dashed lines: null medians; red line: observed value",
        ha="center",
        fontsize=7.5,
    )
    figure.tight_layout(rect=[0, 0.04, 1, 1])
    figure.savefig(target / "Figure_J_compact.pdf", bbox_inches="tight")
    figure.savefig(target / "Figure_J_compact.png", dpi=600, bbox_inches="tight")
    plt.close(figure)


def plot_supplementary(
    target, gene_null, loop_null, observed_hits: int, observed_n: int
):
    observed = observed_hits / observed_n
    gene_proportion = (
        gene_null["oncogenic_hits"] / gene_null["intersection_n"].replace(0, np.nan)
    ).dropna()
    loop_proportion = (
        loop_null["oncogenic_hits"] / loop_null["intersection_n"].replace(0, np.nan)
    ).dropna()
    figure, axis = plt.subplots(figsize=(6.3, 4.4))
    models = [
        ("DEG-matched permutation null", gene_proportion, "#EFB4B7"),
        ("CN-neutral loop-level null", loop_proportion, "#F8D8B5"),
    ]
    for label, values, color in models:
        axis.hist(
            values,
            bins=45,
            density=True,
            histtype="stepfilled",
            alpha=0.68,
            color=color,
            edgecolor=color,
            label=label,
        )
    axis.axvline(
        observed,
        color="black",
        ls="--",
        lw=1.1,
        label=f"Observed CN-neutral {observed_hits}/{observed_n}",
    )
    axis.set_title(
        "Sensitivity of pan-oncogenic-program enrichment\n"
        "under fixed-size CN-neutral permutation",
        fontsize=11,
        fontweight="bold",
    )
    axis.set_xlabel("Proportion of shared genes assigned to oncogenic programs")
    axis.set_ylabel("Relative frequency across permutations")
    axis.set_xlim(0, 1)
    axis.legend(frameon=False, loc="upper center", fontsize=8)
    axis.spines[["top", "right"]].set_visible(False)
    figure.tight_layout()
    figure.savefig(
        target / "Supplementary_fixed_size_program_proportion.pdf",
        bbox_inches="tight",
    )
    figure.savefig(
        target / "Supplementary_fixed_size_program_proportion.png",
        dpi=600,
        bbox_inches="tight",
    )
    plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--resolution", type=int, default=100_000)
    parser.add_argument("--iterations", type=int, default=10_000)
    args = parser.parse_args()
    target = output_dir(args.resolution)
    module = load_original_module(target)
    data, program_map, program_sets, oncogenic, audit = module.prepare()
    neutral = {
        cancer: neutral_set(cancer, args.resolution) for cancer in module.CANCERS
    }
    neutral_loop_counts = {}
    for cancer in module.CANCERS:
        data[cancer]["real"] = neutral[cancer]
        overlap_path = (
            ROOT
            / "03_CN_neutral_loops"
            / cancer
            / f"res_{args.resolution // 1000}kb"
            / "differential_loop_HiNT_CNV_annotation.tsv"
        )
        overlap = pd.read_csv(overlap_path, sep="\t")
        retained_ids = set(overlap.loc[overlap["CN_neutral"], "loop_id"].astype(int))
        data[cancer]["loops"] = (
            data[cancer]["loops"]
            .loc[data[cancer]["loops"].index.isin(retained_ids)]
            .reset_index(drop=True)
        )
        neutral_loop_counts[cancer] = len(data[cancer]["loops"])

    background_common = set.intersection(
        *(set(data[cancer]["deg"].gene) for cancer in module.CANCERS)
    )
    programs = {"Pan_oncogenic": oncogenic, **program_sets}
    background_rates = {
        program: len(background_common & genes) / len(background_common)
        for program, genes in programs.items()
    }
    observed_common = set.intersection(*neutral.values())
    observed = module.metrics(observed_common, programs, background_rates)

    rng = np.random.default_rng(module.SEED)
    gene_null, gene_program = module.gene_null(
        data, program_sets, oncogenic, background_rates, args.iterations, rng
    )
    loop_null, loop_program = module.loop_null(
        data, program_sets, oncogenic, background_rates, args.iterations, rng
    )
    observed_hits = int(observed["Pan_oncogenic"][0])
    plot_figure_j(target, gene_null, loop_null, observed_common, observed_hits)
    plot_supplementary(
        target, gene_null, loop_null, observed_hits, len(observed_common)
    )

    rows = []
    for label, frame in [
        ("DEG-matched permutation null", gene_null),
        ("Loop-level permutation null", loop_null),
    ]:
        values = frame["oncogenic_hits"].to_numpy(float)
        rows.append(
            {
                "null_model": label,
                "observed_hits": observed_hits,
                "null_mean": values.mean(),
                "null_median": np.median(values),
                "null_q025": np.quantile(values, 0.025),
                "null_q975": np.quantile(values, 0.975),
                "O_E": observed_hits / values.mean(),
                "empirical_P": (1 + (values >= observed_hits).sum())
                / (len(values) + 1),
                "valid_iterations": len(values),
            }
        )
    pd.DataFrame(rows).to_csv(
        target / "strict_FigureJ_statistics.tsv", sep="\t", index=False
    )
    parameters = {
        "iterations": args.iterations,
        "seed": module.SEED,
        "programs": PROGRAMS,
        "metabolic_process_excluded": True,
        "minimum_same_direction_tumor_support": 2,
        "observed_common_n": len(observed_common),
        "observed_pan_oncogenic_n": observed_hits,
        "neutral_loop_counts": neutral_loop_counts,
        "gene_null": (
            "direction + absolute log2FC quintile + chromosome matched; "
            "HiNT CN-neutral observed set sizes"
        ),
        "loop_null": (
            "chromosome-wise circular shift of HiNT CN-neutral differential loops"
        ),
    }
    (target / "strict_analysis_parameters.json").write_text(
        json.dumps(parameters, indent=2)
    )


if __name__ == "__main__":
    main()
