#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import os
import re
import warnings
from pathlib import Path

import pandas as pd

warnings.filterwarnings("ignore")


GROUP_COLORS = {
    "Control": "#c0c0c0",
    "BRCA": "#F79A19",
    "GBM": "#FFE52A",
    "NSCLC": "#C35050",
    "OS": "#6C8FD6",
    "OV": "#F49AC2",
    "PRAD": "#9f7856",
    "LAML": "#94C973",
    "MCL": "#CFE3C1",
    "T_ALL": "#59AC77",
}

GROUP_ORDER = list(GROUP_COLORS)


def normalize_label(value):
    """Normalize cell-line names and filenames for permissive matching."""
    return re.sub(r"[^a-z0-9]+", "", str(value).lower())


def normalize_tumor(value):
    return str(value).strip().replace("-", "_")


def read_xlsx_with_openpyxl(path, sheet=None):
    """Read xlsx sheets without pandas' xlrd/openpyxl engine dispatch."""
    try:
        from openpyxl import load_workbook
    except ImportError as exc:
        raise ImportError(
            "Reading .xlsx mapping files requires openpyxl. Install it with: "
            "conda install -c conda-forge openpyxl or pip install openpyxl"
        ) from exc

    workbook = load_workbook(path, read_only=True, data_only=True)
    sheet_names = [sheet] if sheet is not None else workbook.sheetnames
    tables = {}
    for sheet_name in sheet_names:
        if sheet_name not in workbook.sheetnames:
            raise ValueError("Sheet '%s' not found in %s" % (sheet_name, path))
        ws = workbook[sheet_name]
        rows = list(ws.iter_rows(values_only=True))
        if not rows:
            tables[sheet_name] = pd.DataFrame()
            continue

        header = ["" if value is None else str(value).strip() for value in rows[0]]
        data = rows[1:]
        tables[sheet_name] = pd.DataFrame(data, columns=header)

    return tables[sheet] if sheet is not None else tables


def read_mapping(path, sheet=None):
    """Read a mapping table with Cell Line and Abbreviation columns."""
    path = str(path)
    if path.lower().endswith(".xlsx"):
        sheets = read_xlsx_with_openpyxl(path, sheet=sheet)
        if isinstance(sheets, pd.DataFrame):
            candidates = [(sheet, sheets)]
        else:
            candidates = list(sheets.items())
    elif path.lower().endswith(".xls"):
        sheets = pd.read_excel(path, sheet_name=None if sheet is None else sheet)
        if isinstance(sheets, pd.DataFrame):
            candidates = [(sheet, sheets)]
        else:
            candidates = list(sheets.items())
    else:
        candidates = [(None, pd.read_csv(path))]

    for sheet_name, df in candidates:
        clean = df.copy()
        clean.columns = [str(c).strip().lower() for c in clean.columns]
        if {"cell line", "abbreviation"}.issubset(clean.columns):
            if "sample type" in clean.columns:
                clean = clean[
                    clean["sample type"].astype(str).str.strip().str.lower()
                    == "cell line"
                ]
            clean = clean[["cell line", "abbreviation"]].dropna(how="all")
            clean["cell line"] = clean["cell line"].astype(str).str.strip()
            clean["abbreviation"] = clean["abbreviation"].map(normalize_tumor)
            clean = clean[(clean["cell line"] != "") & (clean["abbreviation"] != "")]
            clean = clean[clean["cell line"].str.lower() != "nan"]
            clean = clean[clean["abbreviation"].str.lower() != "nan"]
            clean = clean.drop_duplicates(["cell line", "abbreviation"])
            clean["cell_key"] = clean["cell line"].map(normalize_label)
            clean = clean[clean["cell_key"] != ""]
            print(f"[INFO] mapping sheet: {sheet_name}; rows: {len(clean)}")
            return clean.reset_index(drop=True)

    found = {name: list(df.columns) for name, df in candidates}
    raise ValueError(
        "Could not find a mapping table with columns 'Cell Line' and "
        f"'Abbreviation'. Sheets/columns seen: {found}"
    )


def discover_cool_files(cool_dir, recursive=False):
    root = Path(cool_dir)
    pattern = "**/*.cool" if recursive else "*.cool"
    files = sorted(root.glob(pattern))
    if not files:
        raise FileNotFoundError(f"No .cool files found in {root}")
    return [str(p) for p in files]


def match_cellline(cool_path, mapping_df):
    """Match by longest normalized cell-line name contained in the filename."""
    filename_key = normalize_label(Path(cool_path).stem)
    matches = []
    for _, row in mapping_df.iterrows():
        cell_key = row["cell_key"]
        if cell_key and cell_key in filename_key:
            matches.append((len(cell_key), row))

    if not matches:
        return None

    matches.sort(key=lambda item: item[0], reverse=True)
    return matches[0][1].to_dict()


def build_view_df(clr, genome):
    import bioframe

    chromsizes = bioframe.fetch_chromsizes(genome)
    centromeres = bioframe.fetch_centromeres(genome)
    arms = bioframe.make_chromarms(chromsizes, centromeres)
    return arms[arms.chrom.isin(clr.chromnames)].reset_index(drop=True)


def compute_expected_one(cool_path, genome, nproc):
    """Compute distance-vs-contact probability for one .cool file."""
    import cooler
    import cooltools
    import numpy as np

    clr = cooler.Cooler(cool_path)
    view_df = build_view_df(clr, genome)

    expected = cooltools.expected_cis(
        clr=clr,
        view_df=view_df,
        smooth=True,
        aggregate_smoothed=True,
        smooth_sigma=0.1,
        nproc=nproc,
    )
    expected = pd.DataFrame(expected)

    contact_col = next(
        (
            c
            for c in ["balanced.avg.smoothed.agg", "balanced.avg", "count.avg"]
            if c in expected.columns
        ),
        None,
    )
    if contact_col is None:
        raise ValueError(
            f"{cool_path}: no usable contact column in {list(expected.columns)}"
        )

    dist_col = "dist_bp" if "dist_bp" in expected.columns else "dist"
    if dist_col not in expected.columns:
        raise ValueError(
            f"{cool_path}: no dist_bp/dist column in {list(expected.columns)}"
        )

    out = expected[[dist_col, contact_col]].rename(
        columns={dist_col: "dist_bp", contact_col: "contact"}
    )
    out = out.copy()
    out["contact"] = pd.to_numeric(out["contact"], errors="coerce")
    out["dist_bp"] = pd.to_numeric(out["dist_bp"], errors="coerce")
    out = out.replace([np.inf, -np.inf], np.nan).dropna(subset=["dist_bp", "contact"])
    out = out[(out["dist_bp"] > 0) & (out["contact"] > 0)]
    return out


def aggregate_by_tumor(curves):
    import numpy as np

    per_sample = pd.concat(curves, ignore_index=True)
    tumor_mean = per_sample.groupby(["tumor", "dist_bp"], as_index=False)[
        "contact"
    ].agg(mean="mean", sd="std", n="count")
    tumor_mean["sem"] = tumor_mean["sd"] / np.sqrt(tumor_mean["n"].clip(lower=1))
    return per_sample, tumor_mean


def ordered_tumors(tumors):
    known = [g for g in GROUP_ORDER if g in set(tumors)]
    extra = sorted(g for g in tumors if g not in set(GROUP_ORDER))
    return known + extra


def plot_tumor_decay(
    tumor_mean,
    out_png,
    title=None,
    min_dist=1e5,
    max_dist=None,
    linewidth=1.5,
    show_legend=True,
):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(3.2, 2.35))

    for tumor in ordered_tumors(tumor_mean["tumor"].dropna().unique()):
        sub = tumor_mean[tumor_mean["tumor"] == tumor].sort_values("dist_bp")
        sub = sub[sub["dist_bp"] >= min_dist]
        if max_dist is not None:
            sub = sub[sub["dist_bp"] <= max_dist]
        if sub.empty:
            continue

        ax.loglog(
            sub["dist_bp"].to_numpy(),
            sub["mean"].to_numpy(),
            color=GROUP_COLORS.get(tumor),
            label=tumor,
            linewidth=linewidth,
        )

    ax.set_xlabel("Genomic separation (bp)")
    ax.set_ylabel("Contact probability")
    if title:
        ax.set_title(title, fontsize=10)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.2)
    ax.spines["bottom"].set_linewidth(1.2)
    ax.tick_params(direction="out", length=3, width=1, labelsize=8)
    ax.xaxis.label.set_size(9)
    ax.yaxis.label.set_size(9)
    ax.grid(False)

    if show_legend:
        ax.legend(
            frameon=False, fontsize=6, loc="center left", bbox_to_anchor=(1.02, 0.5)
        )

    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Compute cell-line interaction decay from .cool files, map cell lines "
            "to tumor abbreviations, average by tumor, and plot tumor-level curves."
        )
    )
    parser.add_argument(
        "--cool_dir", required=True, help="Folder containing cell-line .cool files."
    )
    parser.add_argument(
        "--mapping",
        default="cellline_to_cancer.xlsx",
        help="CSV/XLSX mapping with Cell Line and Abbreviation columns.",
    )
    parser.add_argument(
        "--mapping_sheet", default=None, help="Optional Excel sheet name."
    )
    parser.add_argument(
        "--genome", default="hg19", help="Genome name for bioframe, e.g. hg19 or hg38."
    )
    parser.add_argument(
        "--nproc",
        type=int,
        default=4,
        help="Processes passed to cooltools.expected_cis.",
    )
    parser.add_argument(
        "--recursive", action="store_true", help="Search .cool files recursively."
    )
    parser.add_argument(
        "--min_dist", type=float, default=1e5, help="Minimum plotted distance in bp."
    )
    parser.add_argument(
        "--max_dist", type=float, default=None, help="Maximum plotted distance in bp."
    )
    parser.add_argument(
        "--out_png", default="tumor_interaction_decay.png", help="Output PNG path."
    )
    parser.add_argument(
        "--out_csv", default="tumor_interaction_decay_mean.csv", help="Tumor mean CSV."
    )
    parser.add_argument(
        "--out_sample_csv",
        default="cellline_interaction_decay_samples.csv",
        help="Per-cell-line curve CSV.",
    )
    parser.add_argument("--title", default=None, help="Optional plot title.")
    parser.add_argument("--no_legend", action="store_true", help="Hide legend.")
    args = parser.parse_args()

    mapping_df = read_mapping(args.mapping, sheet=args.mapping_sheet)
    cool_files = discover_cool_files(args.cool_dir, recursive=args.recursive)

    curves = []
    unmatched = []
    for cool_path in cool_files:
        meta = match_cellline(cool_path, mapping_df)
        if meta is None:
            unmatched.append(os.path.basename(cool_path))
            continue

        print(
            f"[INFO] {os.path.basename(cool_path)} -> {meta['cell line']} -> {meta['abbreviation']}"
        )
        curve = compute_expected_one(cool_path, genome=args.genome, nproc=args.nproc)
        curve["sample"] = os.path.basename(cool_path)
        curve["cell_line"] = meta["cell line"]
        curve["tumor"] = meta["abbreviation"]
        curves.append(curve)

    if unmatched:
        print("[WARN] unmatched .cool files skipped:")
        for name in unmatched:
            print(f"  - {name}")

    if not curves:
        raise RuntimeError("No .cool files matched the mapping table; cannot plot.")

    per_sample, tumor_mean = aggregate_by_tumor(curves)
    per_sample.to_csv(args.out_sample_csv, index=False)
    tumor_mean.to_csv(args.out_csv, index=False)

    plot_tumor_decay(
        tumor_mean=tumor_mean,
        out_png=args.out_png,
        title=args.title,
        min_dist=args.min_dist,
        max_dist=args.max_dist,
        show_legend=not args.no_legend,
    )

    print(f"[OK] wrote {args.out_sample_csv}")
    print(f"[OK] wrote {args.out_csv}")
    print(f"[OK] wrote {args.out_png}")


if __name__ == "__main__":
    main()
