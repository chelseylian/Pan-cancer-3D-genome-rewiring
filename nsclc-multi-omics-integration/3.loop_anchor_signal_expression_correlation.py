#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate unified ATAC/DAR and H3K27ac/DHR loop-anchor correlation plots.

Relative directory structure:
patient_multi_omics/
├── atac/1.analysis/3.atac_hic_rnaseq/2.correalation/
└── H3K27ac/1.analysis/3.h3k27ac_hic_rnaseq/2.correalation/

By default, the script reads an existing ``*_pair_table.tsv`` and recalculates
Pearson/Spearman correlations and plots. ``--recompute`` rebuilds pair tables
from RNA DEGs, differential peaks, and HiNT CN-neutral loop annotations.
"""

from pathlib import Path
import argparse
import warnings

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, t
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "pdf.use14corefonts": False,
        "font.family": "DejaVu Sans",
        "font.sans-serif": ["DejaVu Sans"],
        "axes.unicode_minus": False,
    }
)
import matplotlib.pyplot as plt

from workflow_config import MULTIOMICS_ROOT, RESULT_ROOT, TARGETED_LOOP_ANNOTATION

CONFIG = {
    "ATAC": {
        "peak_file": Path(
            "atac/diff_peak_normal_vs_cancer/DESeq2_diff_peaks_cancer_vs_normal_all.csv"
        ),
        "peak_prefix": "atac",
        "pair_prefix": "DARs_signals_gene_expression_correlation_at_loop_anchors",
        "x_label": "ATAC log2FC",
        "point_color": "#4C9A5A",
        "line_color": "#2F7D32",
        "title": "ALL ATAC-seq signals and\ngene expression correlation\nat loop anchors",
        "peak_group_col": "change",
    },
    "H3K27ac": {
        "peak_file": Path(
            "H3K27ac/diff_peak_normal_vs_tumor/DESeq2_results/DESeq2_H3K27ac_Tumor_vs_Normal_all.csv"
        ),
        "peak_prefix": "h3k27ac",
        "pair_prefix": "DHRs_signals_gene_expression_correlation_at_loop_anchors",
        "x_label": "H3K27ac log2FC",
        "point_color": "#CD5C5C",
        "line_color": "#CD5C5C",
        "title": "DHRs signals and\ngene expression correlation\nat loop anchors",
        "peak_group_col": "change",
    },
}
DEG_FILE = MULTIOMICS_ROOT / "rnaseq/patient_deg_fdr.csv"


def read_gene_fc(path):
    d = pd.read_csv(path)
    d.columns = d.columns.str.strip()
    required = {"Genes", "log2FC(Tumor/Control)"}
    if not required.issubset(d.columns):
        raise ValueError(f"DEG table needs {sorted(required)}")
    d = d.rename(columns={"Genes": "gene", "log2FC(Tumor/Control)": "gene_log2FC"})
    d["gene"] = d.gene.astype(str).str.strip()
    d["gene_log2FC"] = pd.to_numeric(d.gene_log2FC, errors="coerce")
    d = d.dropna(subset=["gene", "gene_log2FC"])
    d["abs_fc"] = d.gene_log2FC.abs()
    return (
        d.sort_values("abs_fc", ascending=False)
        .drop_duplicates("gene")
        .set_index("gene")
        .gene_log2FC.to_dict()
    )


def read_peaks(path, prefix, group_col):
    d = pd.read_csv(path)
    required = {
        "peak_id",
        "chr",
        "start",
        "end",
        "log2FoldChange",
        "pvalue",
        "padj",
        group_col,
    }
    if not required.issubset(d.columns):
        raise ValueError(f"Peak table needs {sorted(required)}")
    d = d.rename(
        columns={
            "chr": "peak_chr",
            "start": "peak_start",
            "end": "peak_end",
            "log2FoldChange": f"{prefix}_log2FC",
            "pvalue": f"{prefix}_pvalue",
            "padj": f"{prefix}_padj",
            group_col: f"{prefix}_group",
        }
    )
    d.peak_id = d.peak_id.astype(str)
    for col in [
        "peak_start",
        "peak_end",
        f"{prefix}_log2FC",
        f"{prefix}_pvalue",
        f"{prefix}_padj",
    ]:
        d[col] = pd.to_numeric(d[col], errors="coerce")
    return d.dropna(
        subset=["peak_chr", "peak_start", "peak_end", f"{prefix}_log2FC"]
    ).copy()


def output_directory(dataset):
    return RESULT_ROOT / "03_correlation" / dataset


def read_pairs(dataset):
    cfg = CONFIG[dataset]
    directory = output_directory(dataset)
    pair_file = directory / f"{cfg['pair_prefix']}_pair_table.tsv"
    if pair_file.exists():
        return pd.read_csv(pair_file, sep="\t"), directory
    raise FileNotFoundError(f"Missing pair table: {pair_file}")


def recompute_pairs(dataset):
    cfg = CONFIG[dataset]
    directory = output_directory(dataset)
    gene_fc = read_gene_fc(DEG_FILE)
    peaks = read_peaks(
        MULTIOMICS_ROOT / cfg["peak_file"],
        cfg["peak_prefix"],
        cfg["peak_group_col"],
    )
    loops = pd.read_csv(TARGETED_LOOP_ANNOTATION, sep="\t")
    loops.columns = loops.columns.str.strip()
    required = {
        "chr1",
        "x1",
        "x2",
        "chr2",
        "y1",
        "y2",
        "observed",
        "anchor1_genes",
        "anchor2_genes",
    }
    if not required.issubset(loops.columns):
        raise ValueError(f"Loop annotation needs {sorted(required)}")
    for col in ["x1", "x2", "y1", "y2", "observed"]:
        loops[col] = pd.to_numeric(loops[col], errors="coerce")
    loops = loops.dropna(subset=["x1", "x2", "y1", "y2"])
    records = []
    by_chr = {c: x.reset_index(drop=True) for c, x in peaks.groupby("peak_chr")}
    for i, loop in loops.reset_index(drop=True).iterrows():
        for side, chrom, start, end, gene_field in [
            ("anchor1", loop.chr1, loop.x1, loop.x2, loop.anchor1_genes),
            ("anchor2", loop.chr2, loop.y1, loop.y2, loop.anchor2_genes),
        ]:
            if chrom not in by_chr:
                continue
            overlap = by_chr[chrom][
                (by_chr[chrom].peak_start < end) & (by_chr[chrom].peak_end > start)
            ]
            genes = [
                g.strip()
                for g in str(gene_field).split(",")
                if g.strip() and g.strip().lower() != "nan"
            ]
            for _, peak in overlap.iterrows():
                for gene in genes:
                    if gene not in gene_fc:
                        continue
                    records.append(
                        {
                            "loop_id": f"loop_{i+1}",
                            "anchor_id": f"loop_{i+1}_{side}",
                            "anchor_side": side,
                            "anchor_chr": chrom,
                            "anchor_start": int(start),
                            "anchor_end": int(end),
                            "observed": loop.observed,
                            "peak_chr": peak.peak_chr,
                            "peak_start": int(peak.peak_start),
                            "peak_end": int(peak.peak_end),
                            "peak_id": peak.peak_id,
                            f"{cfg['peak_prefix']}_log2FC": peak[
                                f"{cfg['peak_prefix']}_log2FC"
                            ],
                            f"{cfg['peak_prefix']}_pvalue": peak[
                                f"{cfg['peak_prefix']}_pvalue"
                            ],
                            f"{cfg['peak_prefix']}_padj": peak[
                                f"{cfg['peak_prefix']}_padj"
                            ],
                            f"{cfg['peak_prefix']}_group": peak[
                                f"{cfg['peak_prefix']}_group"
                            ],
                            "gene": gene,
                            "gene_log2FC": gene_fc[gene],
                        }
                    )
    pair = pd.DataFrame(records).drop_duplicates(
        subset=["loop_id", "anchor_id", "peak_chr", "peak_start", "peak_end", "gene"]
    )
    if pair.empty:
        raise RuntimeError(f"{dataset}: no valid peak-anchor-gene pairs")
    pair_file = directory / f"{cfg['pair_prefix']}_pair_table.tsv"
    directory.mkdir(parents=True, exist_ok=True)
    pair.to_csv(pair_file, sep="\t", index=False)
    return pair, directory


def plot_dataset(dataset, pair, directory):
    cfg = CONFIG[dataset]
    x = pd.to_numeric(pair[f"{cfg['peak_prefix']}_log2FC"], errors="coerce").to_numpy()
    y = pd.to_numeric(pair.gene_log2FC, errors="coerce").to_numpy()
    valid = np.isfinite(x) & np.isfinite(y)
    x, y = x[valid], y[valid]
    if len(x) < 3:
        raise RuntimeError(f"{dataset}: fewer than 3 valid pairs")
    pearson_r, pearson_p = pearsonr(x, y)
    spearman_r, spearman_p = spearmanr(x, y)
    prefix = cfg["pair_prefix"]
    summary = pd.DataFrame(
        {
            "method": ["Pearson", "Spearman"],
            "correlation": [pearson_r, spearman_r],
            "pvalue": [pearson_p, spearman_p],
            "n_pairs": [len(x), len(x)],
            "n_unique_peaks": [pair.peak_id.nunique()] * 2,
            "n_unique_anchors": [pair.anchor_id.nunique()] * 2,
            "n_unique_genes": [pair.gene.nunique()] * 2,
        }
    )
    summary.to_csv(
        directory / f"{prefix}_correlation_results.tsv", sep="\t", index=False
    )
    fig, ax = plt.subplots(figsize=(2.6, 5.0))
    ax.scatter(x, y, s=10, alpha=0.55, color=cfg["point_color"], edgecolors="none")
    order = np.argsort(x)
    xs = x[order]
    coef = np.polyfit(x, y, 1)
    ys = np.polyval(coef, xs)
    n = len(x)
    residual = y - np.polyval(coef, x)
    mse = np.sum(residual**2) / max(n - 2, 1)
    xmean = x.mean()
    denom = np.sum((x - xmean) ** 2)
    if denom > 0 and n > 2:
        se = np.sqrt(mse * (1 / n + (xs - xmean) ** 2 / denom))
        delta = t.ppf(0.975, n - 2) * se
        ax.fill_between(xs, ys - delta, ys + delta, color=cfg["line_color"], alpha=0.2)
    ax.plot(xs, ys, color=cfg["line_color"], linewidth=2)
    ax.set_xlabel(cfg["x_label"], fontsize=13)
    ax.set_ylabel(r"Gene log$_2$FC (Tumor/Control)", fontsize=13)
    ax.set_title(cfg["title"], fontsize=12, pad=8)
    ptext = "P < 1e-300" if pearson_p < 1e-300 else f"P = {pearson_p:.1e}"
    ax.text(
        x.min() + 0.08 * (x.max() - x.min()),
        y.min() + 0.12 * (y.max() - y.min()),
        f"r = {pearson_r:.3f}\n{ptext}",
        fontsize=12,
        fontweight="bold",
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_linewidth(1.2)
    ax.tick_params(axis="both", labelsize=11, width=1.2, length=4)
    fig.tight_layout()
    pdf = directory / f"{prefix}.pdf"
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    fig.savefig(
        pdf.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white"
    )
    plt.close(fig)
    print(f"{dataset}: {len(x)} pairs; Pearson r={pearson_r:.4f}, P={pearson_p:.3g}")
    print(f"saved {pdf}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", choices=["ATAC", "H3K27ac", "all"], default="all")
    parser.add_argument(
        "--recompute",
        action="store_true",
        help="rebuild the pair table from DEGs, differential peaks, and loop annotations",
    )
    args = parser.parse_args()
    names = list(CONFIG) if args.dataset == "all" else [args.dataset]
    for name in names:
        if args.recompute:
            pair, directory = recompute_pairs(name)
        else:
            pair, directory = read_pairs(name)
        plot_dataset(name, pair, directory)


if __name__ == "__main__":
    main()
