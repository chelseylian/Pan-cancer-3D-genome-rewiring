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
    "NSCLC-Control": "#b7c4ca",
    "NSCLC-Cancer": "#c44e52",
    "BRCA-Control": "#cfd3d2",
    "BRCA-Cancer": "#f28e2b",
    "LAML-Control": "#b7c9a5",
    "LAML-Cancer": "#59a14f",
}

GROUP_ORDER = [
    "LAML-Control",
    "LAML-Cancer",
    "NSCLC-Control",
    "NSCLC-Cancer",
    "BRCA-Control",
    "BRCA-Cancer",
]

DISPLAY_TUMOR = {
    "LAML": "LAML",
}

DEFAULT_GENOMES = {
    "LAML": "hg38",
    "NSCLC": "hg19",
    "BRCA": "hg19",
}


def normalize_label(value):
    """Normalize cell-line names and filenames for permissive matching."""
    return re.sub(r"[^a-z0-9]+", "", str(value).lower())


def normalize_tumor(value):
    return str(value).strip().replace("-", "_")


def display_tumor(value):
    tumor = normalize_tumor(value).upper()
    return DISPLAY_TUMOR.get(tumor, tumor)


def genome_for_tumor(tumor, args):
    if args.genome:
        return args.genome
    return {
        "LAML": args.laml_genome,
        "NSCLC": args.nsclc_genome,
        "BRCA": args.brca_genome,
    }.get(tumor, "hg19")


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


def infer_condition_from_path(cool_path, tumor_dir):
    """Infer Cancer/Control from path components under one manually supplied tumor folder."""
    path = Path(cool_path)
    root = Path(tumor_dir)
    try:
        rel_parts = path.relative_to(root).parts
    except ValueError:
        rel_parts = path.parts

    lower_parts = [p.lower() for p in rel_parts]
    if "cancer" in lower_parts:
        return "Cancer"
    elif "normal" in lower_parts or "control" in lower_parts:
        return "Control"
    return None


def discover_manual_group_files(tumor_dirs, only_10kb=False):
    """Discover .cool files from manually supplied LAML/NSCLC/BRCA folders."""
    records = []
    missing = []
    unmatched = []
    skipped_resolution = []
    for tumor, folder in tumor_dirs.items():
        root = Path(folder)
        if not root.exists():
            missing.append(f"{tumor}: {root}")
            continue

        files = sorted(root.glob("**/*.cool"))
        if only_10kb:
            skipped_resolution.extend(
                str(p) for p in files if not p.stem.endswith("_10kb")
            )
            files = [p for p in files if p.stem.endswith("_10kb")]
        if not files:
            missing.append(f"{tumor}: {root} (no .cool files)")
            continue

        tumor = display_tumor(tumor)
        for cool_path in files:
            condition = infer_condition_from_path(cool_path, root)
            if condition is None:
                unmatched.append(str(cool_path))
                continue
            records.append(
                (
                    str(cool_path),
                    {
                        "tumor": tumor,
                        "condition": condition,
                        "group": f"{tumor}-{condition}",
                    },
                )
            )

    if missing:
        print("[WARN] folders without usable .cool files:")
        for item in missing:
            print(f"  - {item}")
    if unmatched:
        print("[WARN] .cool files without cancer/normal/control in their path skipped:")
        for item in unmatched:
            print(f"  - {item}")
    if skipped_resolution:
        print("[WARN] non-_10kb .cool files skipped:")
        for item in skipped_resolution:
            print(f"  - {item}")
    return records


def infer_group_from_path(cool_path, cool_dir):
    """Infer tumor and Cancer/Control class from a root folder layout."""
    path = Path(cool_path)
    root = Path(cool_dir)
    try:
        rel_parts = path.relative_to(root).parts
    except ValueError:
        rel_parts = path.parts

    condition = infer_condition_from_path(cool_path, cool_dir)
    if condition is None:
        return None

    tumor = None
    for part in rel_parts[:-1]:
        if part.lower() in {"single_sample", "cool", "cancer", "normal", "control"}:
            continue
        tumor = part
        break
    if tumor is None:
        return None

    tumor = display_tumor(tumor)
    return {
        "tumor": tumor,
        "condition": condition,
        "group": f"{tumor}-{condition}",
    }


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


def aggregate_by_group(curves):
    import numpy as np

    per_sample = pd.concat(curves, ignore_index=True)
    group_mean = per_sample.groupby(
        ["group", "tumor", "condition", "dist_bp"], as_index=False
    )["contact"].agg(mean="mean", sd="std", n="count")
    group_mean["sem"] = group_mean["sd"] / np.sqrt(group_mean["n"].clip(lower=1))
    return per_sample, group_mean


def ordered_groups(groups):
    group_set = set(groups)
    known = [g for g in GROUP_ORDER if g in group_set]
    extra = sorted(g for g in group_set if g not in set(GROUP_ORDER))
    return known + extra


def style_axis(ax, labelsize=8, spine_width=1.0):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(spine_width)
    ax.spines["bottom"].set_linewidth(spine_width)
    ax.tick_params(direction="out", length=3, width=spine_width, labelsize=labelsize)
    ax.grid(False)


def plot_decay_lines(ax, group_mean, min_dist, max_dist, linewidth=1.2, labels=True):
    handles = []
    for group in ordered_groups(group_mean["group"].dropna().unique()):
        sub = group_mean[group_mean["group"] == group].sort_values("dist_bp")
        sub = sub[sub["dist_bp"] >= min_dist]
        if max_dist is not None:
            sub = sub[sub["dist_bp"] <= max_dist]
        if sub.empty:
            continue

        handle = ax.loglog(
            sub["dist_bp"].to_numpy(),
            sub["mean"].to_numpy(),
            color=GROUP_COLORS.get(group, "#666666"),
            label=group if labels else None,
            linewidth=linewidth,
        )[0]
        handles.append(handle)
    return handles


def plot_tumor_decay(
    group_mean,
    out_png,
    title=None,
    min_dist=1e5,
    max_dist=None,
    linewidth=1.5,
    show_legend=True,
    figure_label="B",
):
    import matplotlib.pyplot as plt
    import numpy as np

    fig, ax = plt.subplots(figsize=(9.0, 9.15))
    handles = plot_decay_lines(ax, group_mean, min_dist, max_dist, linewidth=linewidth)

    ax.set_xlabel("Distance (bp)")
    ax.set_ylabel("Contact Probability")
    if title:
        ax.set_title(title, fontsize=10)

    style_axis(ax, labelsize=8, spine_width=1.0)
    ax.xaxis.label.set_size(9)
    ax.yaxis.label.set_size(9)
    ax.set_xlim(min_dist, max_dist or group_mean["dist_bp"].max())

    y_values = group_mean.loc[group_mean["dist_bp"] >= min_dist, "mean"]
    if not y_values.empty:
        ymin = 10 ** np.floor(np.log10(y_values.min()))
        ax.set_ylim(max(ymin, y_values.min() * 0.6), y_values.max() * 1.6)

    ax.text(-0.45, 1.12, figure_label, transform=ax.transAxes, fontsize=14, va="top")

    if show_legend:
        labels = [h.get_label() for h in handles]
        fig.legend(
            handles,
            labels,
            frameon=False,
            fontsize=7,
            loc="lower center",
            bbox_to_anchor=(0.56, 0.02),
            ncol=2,
            handlelength=1.6,
            columnspacing=1.3,
            handletextpad=0.5,
        )

    fig.subplots_adjust(left=0.24, right=0.96, top=0.90, bottom=0.34)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Compute interaction decay from manually supplied LAML/NSCLC/BRCA "
            "folders, average by Cancer/Control groups, and plot group-level curves."
        )
    )
    parser.add_argument(
        "--laml_dir", required=True, help="Folder for LAML .cool files."
    )
    parser.add_argument(
        "--nsclc_dir", required=True, help="Folder for NSCLC .cool files."
    )
    parser.add_argument(
        "--brca_dir", required=True, help="Folder for BRCA .cool files."
    )
    parser.add_argument(
        "--only_10kb",
        action="store_true",
        help="Only use .cool files whose filename stem ends with _10kb.",
    )
    parser.add_argument(
        "--mapping",
        default=None,
        help=argparse.SUPPRESS,
    )
    parser.add_argument("--mapping_sheet", default=None, help=argparse.SUPPRESS)
    parser.add_argument(
        "--genome",
        default=None,
        help="Optional global genome override for all tumors, e.g. hg19 or hg38.",
    )
    parser.add_argument(
        "--laml_genome", default=DEFAULT_GENOMES["LAML"], help="Genome for LAML files."
    )
    parser.add_argument(
        "--nsclc_genome",
        default=DEFAULT_GENOMES["NSCLC"],
        help="Genome for NSCLC files.",
    )
    parser.add_argument(
        "--brca_genome", default=DEFAULT_GENOMES["BRCA"], help="Genome for BRCA files."
    )
    parser.add_argument(
        "--nproc",
        type=int,
        default=4,
        help="Processes passed to cooltools.expected_cis.",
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
        "--out_pdf", default="tumor_interaction_decay.pdf", help="Output PDF path."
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

    grouped_files = discover_manual_group_files(
        {
            "LAML": args.laml_dir,
            "NSCLC": args.nsclc_dir,
            "BRCA": args.brca_dir,
        },
        only_10kb=args.only_10kb,
    )

    curves = []
    for cool_path, meta in grouped_files:
        genome = genome_for_tumor(meta["tumor"], args)
        print(f"[INFO] {os.path.basename(cool_path)} -> {meta['group']} ({genome})")
        curve = compute_expected_one(cool_path, genome=genome, nproc=args.nproc)
        curve["sample"] = os.path.basename(cool_path)
        curve["tumor"] = meta["tumor"]
        curve["condition"] = meta["condition"]
        curve["group"] = meta["group"]
        if "cell line" in meta:
            curve["cell_line"] = meta["cell line"]
        curves.append(curve)

    if not curves:
        raise RuntimeError("No usable LAML/NSCLC/BRCA .cool files found; cannot plot.")

    per_sample, group_mean = aggregate_by_group(curves)
    per_sample.to_csv(args.out_sample_csv, index=False)
    group_mean.to_csv(args.out_csv, index=False)

    plot_tumor_decay(
        group_mean=group_mean,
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
