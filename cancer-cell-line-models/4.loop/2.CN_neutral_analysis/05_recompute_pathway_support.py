#!/usr/bin/env python3
"""Recompute pathway enrichment using all loop-associated genes.

This focused script does not touch loop-similarity tables or rerun any
permutation analysis.  It preserves the previous targeted-gene Figure F and
replaces the canonical Figure F with the associated-gene analysis.
"""

from pathlib import Path
import math
import shutil
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont

HERE = Path("output/4.loop/HiNT_CNV/04_reanalysis")
TAB = HERE / "08.tables"
FIG = HERE / "07.figures"
META = HERE / "00.audit/cell_line_name_mapping.tsv"
PROGRAM = Path("reference/go_program_gene_map.csv")
RNA_DIR = Path(
    "data/pan_cancer_hic_analysis/pan_cancer_cell_line/0.analysis/"
    "3.loop/4.diff_loop_gene_analysis/gene"
)
RNA_MAP = {
    "BRCA": "brca_diff_deg_matched_results.csv",
    "GBM": "gbm_diff_deg_matched_results.csv",
    "LAML": "laml_diff_deg_matched_results.csv",
    "MCL": "laml_diff_deg_matched_results.csv",
    "T-ALL": "laml_diff_deg_matched_results.csv",
    "NSCLC": "nsclc_diff_deg_matched_results.csv",
    "OS": "os_diff_deg_matched_results.csv",
    "OV": "ov_diff_deg_matched_results.csv",
    "PRAD": "prad_ge2_diff_deg_matched_results.csv",
}


def bh(values):
    """Benjamini-Hochberg adjustment, matching the original analysis."""
    p = np.asarray(values, dtype=float)
    n = len(p)
    out = np.full(n, np.nan)
    ok = np.isfinite(p)
    order = np.argsort(p[ok])
    ranked = np.where(ok)[0][order]
    running = 1.0
    for rank, idx in reversed(list(enumerate(ranked, start=1))):
        running = min(running, p[idx] * len(ranked) / rank)
        out[idx] = running
    return np.minimum(out, 1.0)


def hypergeom_upper(a, b, c, d):
    """P(X >= a) for the 2x2 table [[a,b],[c,d]]."""
    N, K, n = a + b + c + d, a + b, a + c
    den = math.lgamma(N + 1) - math.lgamma(n + 1) - math.lgamma(N - n + 1)
    total = 0.0
    for x in range(a, min(K, n) + 1):
        term = (
            math.lgamma(K + 1)
            - math.lgamma(x + 1)
            - math.lgamma(K - x + 1)
            + math.lgamma(N - K + 1)
            - math.lgamma(n - x + 1)
            - math.lgamma(N - K - n + x + 1)
            - den
        )
        total += math.exp(term)
    return min(1.0, total)


def load_deg(cancer):
    path = RNA_DIR / RNA_MAP[cancer]
    x = pd.read_csv(path)
    gene_col = next(
        c
        for c in x.columns
        if c.lower() in {"external_gene_name", "gene", "gene_name", "symbol"}
    )
    genes = (
        x[gene_col]
        .astype(str)
        .str.replace(r"\.[0-9]+$", "", regex=True)
        .replace({"nan": np.nan})
        .dropna()
    )
    return set(genes)


def main():
    mapping = pd.read_csv(META, sep="\t")
    associated = pd.read_csv(TAB / "cell_line_unique_associated_genes.tsv", sep="\t")
    associated = associated[associated["annotation"].eq("associated")]
    program = pd.read_csv(PROGRAM)
    gene_col = "gene" if "gene" in program.columns else program.columns[0]
    program_col = "program" if "program" in program.columns else program.columns[1]
    pathways = [
        (str(name), set(group[gene_col].astype(str)))
        for name, group in program.groupby(program_col)
    ]
    deg = {cancer: load_deg(cancer) for cancer in RNA_MAP}

    rows = []
    for cell, group in associated.groupby("cell_line", sort=False):
        cancer = str(group["cancer"].iloc[0])
        if cancer not in deg:
            continue
        all_genes = set(group["gene"].astype(str))
        loop_deg = all_genes & deg[cancer]
        U, K = len(all_genes), len(loop_deg)
        for pathway, pathway_genes in pathways:
            a = len(loop_deg & pathway_genes)
            b = K - a
            c = len((all_genes - loop_deg) & pathway_genes)
            d = max(0, U - a - b - c)
            odds = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
            rows.append(
                {
                    "cell_line": cell,
                    "cancer": cancer,
                    "pathway": pathway,
                    "annotation": "associated",
                    "direction": "all",
                    "input_gene_count": K,
                    "background_gene_count": U,
                    "overlap_gene_count": a,
                    "odds_ratio": odds,
                    "log2_odds_ratio": math.log2(odds),
                    "pvalue": hypergeom_upper(a, b, c, d),
                    "RNA_reference": str(RNA_DIR / RNA_MAP[cancer]),
                    "database_source": str(PROGRAM),
                }
            )

    enrichment = pd.DataFrame(rows)
    enrichment["FDR"] = enrichment.groupby(["cell_line", "annotation", "direction"])[
        "pvalue"
    ].transform(lambda x: bh(x.values))
    enrichment["score"] = (
        np.sign(enrichment["log2_odds_ratio"])
        * np.minimum(-np.log10(enrichment["FDR"].clip(lower=1e-300)), 20)
        * enrichment["log2_odds_ratio"].abs()
    )
    out_enrich = TAB / "cell_line_pathway_enrichment_associated_genes.tsv"
    enrichment.to_csv(out_enrich, sep="\t", index=False)

    cancer_order = ["BRCA", "GBM", "NSCLC", "OS", "OV", "PRAD", "LAML", "MCL", "T-ALL"]
    support = []
    for pathway in enrichment["pathway"].unique():
        rates = []
        for cancer in cancer_order:
            q = enrichment[
                (enrichment["pathway"].eq(pathway)) & (enrichment["cancer"].eq(cancer))
            ]
            rates.append(float((q["FDR"] < 0.05).mean()) if len(q) else np.nan)
        support.append(
            {
                "pathway": pathway,
                "PanCancerSupport": float(np.nanmean(rates)),
                "supporting_cancer_count": int(
                    sum(v >= 0.5 for v in rates if np.isfinite(v))
                ),
                "n_cancers": len([v for v in rates if np.isfinite(v)]),
                "gene_universe": "all loop-associated genes",
            }
        )
    support = pd.DataFrame(support).sort_values("PanCancerSupport", ascending=False)
    out_support = TAB / "pan_cancer_pathway_support_associated_genes.tsv"
    support.to_csv(out_support, sep="\t", index=False)

    # Preserve the previous targeted-gene rendering before updating canonical Figure F.
    for suffix in ("pdf", "png"):
        old = FIG / f"Figure_F_pan_cancer_pathway_support.{suffix}"
        backup = FIG / f"Figure_F_pan_cancer_pathway_support_targeted_original.{suffix}"
        if old.exists() and not backup.exists():
            shutil.copy2(old, backup)

    try:
        bold = ImageFont.truetype(
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 42
        )
        label_font = ImageFont.truetype(
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 24
        )
        value_font = ImageFont.truetype(
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 22
        )
    except OSError:
        bold = label_font = value_font = ImageFont.load_default()
    image = Image.new("RGB", (1700, 900), "white")
    draw = ImageDraw.Draw(image)
    draw.text(
        (60, 40), "Equal-weight pan-cancer pathway support", font=bold, fill="#222222"
    )
    display = support.sort_values("PanCancerSupport", ascending=True).reset_index(
        drop=True
    )
    for i, row in display.iterrows():
        y = 130 + i * 95
        val = float(row["PanCancerSupport"])
        draw.text(
            (70, y), row["pathway"].replace("_", " "), font=label_font, fill="#222222"
        )
        draw.rectangle((550, y + 5, 550 + int(900 * val), y + 42), fill="#B2182B")
        draw.text(
            (1480, y),
            f"{val:.2f} ({int(row['supporting_cancer_count'])}/{int(row['n_cancers'])})",
            font=value_font,
            fill="#222222",
        )
    image.save(FIG / "Figure_F_pan_cancer_pathway_support.png", dpi=(300, 300))
    image.save(FIG / "Figure_F_pan_cancer_pathway_support.pdf", "PDF", resolution=300)
    print(f"saved {out_enrich}")
    print(f"saved {out_support}")
    print(f"updated {FIG / 'Figure_F_pan_cancer_pathway_support.pdf'}")


if __name__ == "__main__":
    main()
