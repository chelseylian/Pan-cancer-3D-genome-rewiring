#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import glob
import numpy as np
import pandas as pd
import cooler
import cooltools

# =========================================================
# =========================================================
BASE_DIR = "data/pan_cancer_hic_analysis/pan_cancer_cell_line"

COOL_BASE_DIR = os.path.join(BASE_DIR, "cool")

RESOLUTION_DIRS = {
    10000: os.path.join(COOL_BASE_DIR, "10kb"),
    25000: os.path.join(COOL_BASE_DIR, "25kb"),
    50000: os.path.join(COOL_BASE_DIR, "50kb"),
}

GROUP_FILE = os.path.join(BASE_DIR, "0.analysis/2.tad/cell_group.csv")

OUTPUT_BASE_DIR = "output/3.TAD/0.insulation_results"
os.makedirs(OUTPUT_BASE_DIR, exist_ok=True)

PARAM_SCAN_DIR = os.path.join(OUTPUT_BASE_DIR, "00_parameter_scan")
os.makedirs(PARAM_SCAN_DIR, exist_ok=True)

OUTPUT_DIRS = {}
for resolution in RESOLUTION_DIRS.keys():
    res_kb = resolution // 1000
    outdir = os.path.join(OUTPUT_BASE_DIR, f"{res_kb}kb_results")
    os.makedirs(outdir, exist_ok=True)

    cellline_outdir = os.path.join(outdir, "01_cell_line_insulation")
    os.makedirs(cellline_outdir, exist_ok=True)

    group_outdir = os.path.join(outdir, "02_group_insulation")
    os.makedirs(group_outdir, exist_ok=True)

    OUTPUT_DIRS[resolution] = {
        "base": outdir,
        "cellline": cellline_outdir,
        "group": group_outdir,
    }

WINDOW_MULTIPLIERS = [5, 10, 25]

USE_WEIGHT = "weight"

BAD_BIN_DISTANCE = 2

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]

GROUP_COLORS = {
    "Control": "#c0c0c0",
    "BRCA": "#FFE52A",
    "GBM": "#F79A19",
    "NSCLC": "#C35050",
    "OS": "#4874CA",
    "OV": "#FF99CC",
    "PAAD": "#A67197",
    "PRAD": "#002060",
    "LAML": "#7DC04F",
    "MCL": "#C5E0B4",
    "T_ALL": "#59AC77",
}

SKIP_IF_EXISTS = True


# =========================================================
# =========================================================
def normalize_name(x):
    if pd.isna(x):
        return ""
    x = str(x).strip().upper()
    x = re.sub(r"[^A-Z0-9]", "", x)
    return x


def parse_cellline_from_filename(filepath, resolution):
    """
    Example:
    A172_10kb.cool -> A172
    A172_25kb.cool -> A172
    A172_50kb.cool -> A172
    """
    base = os.path.basename(filepath)
    if not base.endswith(".cool"):
        return None

    stem = base[:-5]

    if resolution == 10000:
        suffix = r"10kb$"
    elif resolution == 25000:
        suffix = r"25kb$"
    elif resolution == 50000:
        suffix = r"50kb$"
    else:
        suffix = r"\d+kb$"

    m = re.match(r"(.+?)[._-]?" + suffix, stem)
    if m is None:
        return None

    cellline = m.group(1)
    cellline = re.sub(r"[._-]+$", "", cellline)
    return cellline


def find_score_col(df, window_bp):
    candidates = [
        c for c in df.columns if ("insulation" in c.lower()) and (str(window_bp) in c)
    ]
    for c in candidates:
        if "log2_insulation_score" in c.lower():
            return c
    for c in candidates:
        if "insulation_score" in c.lower():
            return c
    raise ValueError(
        f"No column for window={window_bp}  matching the insulation score; available columns: {df.columns.tolist()}"
    )


def find_boundary_col(df, window_bp):
    candidates = [
        c for c in df.columns if ("is_boundary" in c.lower()) and (str(window_bp) in c)
    ]
    if len(candidates) > 0:
        return candidates[0]
    raise ValueError(
        f"No column for window={window_bp}  matching is_boundary; available columns: {df.columns.tolist()}"
    )


def find_boundary_strength_col(df, window_bp):
    candidates = [
        c
        for c in df.columns
        if ("boundary_strength" in c.lower()) and (str(window_bp) in c)
    ]
    if len(candidates) > 0:
        return candidates[0]
    raise ValueError(
        f"No column for window={window_bp}  matching boundary_strength; available columns: {df.columns.tolist()}"
    )


def build_view_df(clr, chroms):
    chromsizes = clr.chromsizes.reset_index()
    chromsizes.columns = ["chrom", "end"]
    chromsizes = chromsizes[chromsizes["chrom"].isin(chroms)].copy()
    chromsizes["start"] = 0
    chromsizes["name"] = chromsizes["chrom"]
    return chromsizes[["chrom", "start", "end", "name"]].copy()


def compute_bad_bin_distance(merged_df, bad_col="is_bad_bin"):
    merged_df = merged_df.copy()
    merged_df["bad_dist_bin"] = np.nan

    for chrom, sub_idx in merged_df.groupby("chrom").groups.items():
        idx = np.array(list(sub_idx))
        bad_mask = merged_df.loc[idx, bad_col].fillna(False).astype(bool).values
        pos = np.arange(len(idx))

        if bad_mask.sum() == 0:
            merged_df.loc[idx, "bad_dist_bin"] = np.inf
            continue

        bad_pos = pos[bad_mask]
        insert_pos = np.searchsorted(bad_pos, pos)

        left_dist = np.full(len(pos), np.inf)
        right_dist = np.full(len(pos), np.inf)

        valid_left = insert_pos > 0
        left_dist[valid_left] = pos[valid_left] - bad_pos[insert_pos[valid_left] - 1]

        valid_right = insert_pos < len(bad_pos)
        right_dist[valid_right] = bad_pos[insert_pos[valid_right]] - pos[valid_right]

        merged_df.loc[idx, "bad_dist_bin"] = np.minimum(left_dist, right_dist)

    return merged_df


def filter_boundaries_near_bad_bins(ins_df, clr, weight_col="weight", max_bad_dist=2):
    ins_df = ins_df.copy()

    all_bins = clr.bins()[:].copy()
    bins_df = all_bins[["chrom", "start", "end"]].copy()

    if weight_col is not None and weight_col in all_bins.columns:
        w = all_bins[weight_col].values
        bins_df["is_bad_bin_from_bins"] = ~np.isfinite(w)
    else:
        bins_df["is_bad_bin_from_bins"] = False

    bins_df = bins_df[bins_df["chrom"].isin(CHROMS)].copy()
    ins_df = ins_df[ins_df["chrom"].isin(CHROMS)].copy()

    if "is_bad_bin" in ins_df.columns:
        ins_df = ins_df.drop(columns=["is_bad_bin"])

    merged = ins_df.merge(bins_df, on=["chrom", "start", "end"], how="left")

    if "is_bad_bin_from_bins" in merged.columns:
        merged["is_bad_bin"] = merged["is_bad_bin_from_bins"].fillna(False).astype(bool)
        merged = merged.drop(columns=["is_bad_bin_from_bins"])
    else:
        merged["is_bad_bin"] = False

    merged = compute_bad_bin_distance(merged, bad_col="is_bad_bin")

    boundary_cols = [c for c in merged.columns if "is_boundary" in c.lower()]
    strength_cols = [c for c in merged.columns if "boundary_strength" in c.lower()]

    low_conf = merged["bad_dist_bin"] <= max_bad_dist

    for c in boundary_cols:
        merged.loc[low_conf, c] = False
    for c in strength_cols:
        merged.loc[low_conf, c] = np.nan

    return merged


def compute_insulation_table(cool_path, window_bp):
    clr = cooler.Cooler(cool_path)
    view_df = build_view_df(clr, CHROMS)

    ins = cooltools.insulation(
        clr,
        window_bp=[window_bp],
        view_df=view_df,
        ignore_diags=None,
        clr_weight_name=USE_WEIGHT,
    )

    if "chrom" in ins.columns:
        ins = ins[ins["chrom"].isin(CHROMS)].copy()

    ins = filter_boundaries_near_bad_bins(
        ins_df=ins, clr=clr, weight_col=USE_WEIGHT, max_bad_dist=BAD_BIN_DISTANCE
    )

    return ins


def summarize_one_insulation_table(ins_df, window_bp):
    score_col = find_score_col(ins_df, window_bp)
    boundary_col = find_boundary_col(ins_df, window_bp)
    strength_col = find_boundary_strength_col(ins_df, window_bp)

    boundary_df = ins_df[ins_df[boundary_col].fillna(False).astype(bool)].copy()
    boundary_df = boundary_df[np.isfinite(boundary_df[strength_col])].copy()

    out = {
        "n_bins": len(ins_df),
        "n_boundaries": int(boundary_df.shape[0]),
        "n_valid_boundaries": int(boundary_df.shape[0]),
        "mean_score_all_bins": float(np.nanmean(ins_df[score_col].values)),
        "median_score_all_bins": float(np.nanmedian(ins_df[score_col].values)),
        "mean_boundary_strength": (
            float(np.nanmean(boundary_df[strength_col].values))
            if len(boundary_df) > 0
            else np.nan
        ),
        "median_boundary_strength": (
            float(np.nanmedian(boundary_df[strength_col].values))
            if len(boundary_df) > 0
            else np.nan
        ),
        "mean_insulation_score_at_boundaries": (
            float(np.nanmean(boundary_df[score_col].values))
            if len(boundary_df) > 0
            else np.nan
        ),
    }
    return out


def merge_group_insulation(cellline_tables, meta_df, group_name, window_bp):
    group_samples = meta_df.loc[meta_df["group"] == group_name, "cell_line"].tolist()
    if len(group_samples) == 0:
        return None

    score_col_list = []
    boundary_col_list = []
    strength_col_list = []

    merged = None

    for sample in group_samples:
        if sample not in cellline_tables:
            continue

        df = cellline_tables[sample].copy()
        score_col = find_score_col(df, window_bp)
        boundary_col = find_boundary_col(df, window_bp)
        strength_col = find_boundary_strength_col(df, window_bp)

        tmp = df[
            ["chrom", "start", "end", score_col, boundary_col, strength_col]
        ].copy()
        tmp = tmp.rename(
            columns={
                score_col: f"{sample}__score",
                boundary_col: f"{sample}__boundary",
                strength_col: f"{sample}__strength",
            }
        )

        score_col_list.append(f"{sample}__score")
        boundary_col_list.append(f"{sample}__boundary")
        strength_col_list.append(f"{sample}__strength")

        if merged is None:
            merged = tmp
        else:
            merged = merged.merge(tmp, on=["chrom", "start", "end"], how="outer")

    if merged is None:
        return None

    merged["group_mean_score"] = merged[score_col_list].mean(axis=1, skipna=True)
    merged["group_median_score"] = merged[score_col_list].median(axis=1, skipna=True)
    merged["group_std_score"] = merged[score_col_list].std(axis=1, skipna=True)
    merged["group_n_score"] = merged[score_col_list].notna().sum(axis=1)

    for c in boundary_col_list:
        merged[c] = merged[c].fillna(False).astype(bool).astype(int)
    merged["group_boundary_freq"] = merged[boundary_col_list].mean(axis=1)
    merged["group_boundary_count"] = merged[boundary_col_list].sum(axis=1)

    merged["group_mean_boundary_strength"] = merged[strength_col_list].mean(
        axis=1, skipna=True
    )
    merged["group_median_boundary_strength"] = merged[strength_col_list].median(
        axis=1, skipna=True
    )
    merged["group_std_boundary_strength"] = merged[strength_col_list].std(
        axis=1, skipna=True
    )
    merged["group_n_boundary_strength"] = merged[strength_col_list].notna().sum(axis=1)

    merged = merged.sort_values(["chrom", "start", "end"]).reset_index(drop=True)
    merged["group_consensus_boundary"] = merged["group_boundary_freq"] >= 0.5

    return merged


def load_group_file(group_file):
    if not os.path.exists(group_file):
        raise FileNotFoundError(f"Group file not found: {group_file}")

    group_df = pd.read_csv(group_file, header=None, names=["Cell Line", "Abbreviation"])

    if group_df.isnull().any().any():
        print(
            "[WARN] group file contains missing values; rows with missing values will be removed"
        )
        group_df = group_df.dropna()

    group_df["Cell Line"] = group_df["Cell Line"].astype(str).str.strip()
    group_df["Abbreviation"] = group_df["Abbreviation"].astype(str).str.strip()

    group_df = group_df[["Cell Line", "Abbreviation"]].copy()
    group_df.columns = ["cell_line_raw", "group"]
    group_df["cell_line_norm"] = group_df["cell_line_raw"].map(normalize_name)

    print(f"[INFO] Successfully loaded group file; total {len(group_df)} cell lines")
    print(f"[INFO] Group composition:\n{group_df['group'].value_counts()}")

    return group_df


def fuzzy_match_cellline(cellline_from_file, group_df, threshold=0.85):
    """
    Fuzzy-match cell-line names
    Return the matched row and matching score.
    """
    from difflib import SequenceMatcher

    cellline_norm = normalize_name(cellline_from_file)

    exact_match = group_df[group_df["cell_line_norm"] == cellline_norm]
    if not exact_match.empty:
        return exact_match.iloc[0], 1.0

    def normalize_delimiters(name):
        name = str(name).upper()
        name = re.sub(r"[._\-]+", "", name)
        name = re.sub(r"[^A-Z0-9]", "", name)
        return name

    cellline_no_delim = normalize_delimiters(cellline_from_file)
    for idx, row in group_df.iterrows():
        row_norm_no_delim = normalize_delimiters(row["cell_line_raw"])
        if cellline_no_delim == row_norm_no_delim:
            return row, 0.95

    best_match = None
    best_score = 0
    for idx, row in group_df.iterrows():
        score = SequenceMatcher(None, cellline_norm, row["cell_line_norm"]).ratio()
        if score > best_score:
            best_score = score
            best_match = row

    if best_score >= threshold:
        return best_match, best_score

    return None, 0


def scan_and_match_cool_files(cool_dir, resolution, group_df, fuzzy_threshold=0.85):
    """
    Scan cool files and match them to the group table with fuzzy matching.
    """
    cool_files = sorted(glob.glob(os.path.join(cool_dir, "*.cool")))
    if len(cool_files) == 0:
        return pd.DataFrame(), []

    sample_records = []
    unmatched_files = []
    fuzzy_matches = []

    for cool_path in cool_files:
        cellline = parse_cellline_from_filename(cool_path, resolution)
        if cellline is None:
            unmatched_files.append((cool_path, "Filename could not be parsed"))
            continue

        matched_row, match_score = fuzzy_match_cellline(
            cellline, group_df, threshold=fuzzy_threshold
        )

        if matched_row is None:
            unmatched_files.append(
                (
                    cool_path,
                    f"Cell line was not matched in the group file: {cellline} (best_score={match_score:.2f})",
                )
            )
            continue

        match_type = (
            "exact"
            if match_score == 1.0
            else ("delimiter" if match_score >= 0.95 else "fuzzy")
        )

        sample_records.append(
            {
                "cell_line": cellline,
                "cell_line_norm": normalize_name(cellline),
                "group": matched_row["group"],
                "cool_path": cool_path,
                "resolution": resolution,
                "match_score": match_score,
                "match_type": match_type,
                "matched_raw_name": matched_row["cell_line_raw"],
            }
        )

        if match_type != "exact":
            fuzzy_matches.append(
                {
                    "cool_file": cellline,
                    "matched_group_name": matched_row["cell_line_raw"],
                    "score": match_score,
                    "type": match_type,
                }
            )

    meta = pd.DataFrame(sample_records)
    if not meta.empty:
        meta = meta.sort_values(["group", "cell_line"]).reset_index(drop=True)

    if fuzzy_matches:
        print("\n[INFO] Fuzzy matching records:")
        for fm in fuzzy_matches:
            print(
                f"  {fm['cool_file']} -> {fm['matched_group_name']} (score={fm['score']:.3f}, type={fm['type']})"
            )

    return meta, unmatched_files


# =========================================================
# =========================================================
group_df = load_group_file(GROUP_FILE)

color_df = pd.DataFrame(
    {"group": list(GROUP_COLORS.keys()), "color": list(GROUP_COLORS.values())}
)
color_df.to_csv(
    os.path.join(OUTPUT_BASE_DIR, "group_colors.tsv"), sep="\t", index=False
)

# =========================================================
# =========================================================
scan_combo_records = []
all_resolutions_results = {}

for resolution, cool_dir in RESOLUTION_DIRS.items():
    print("\n" + "=" * 100)
    print(f"Processing resolution: {resolution} bp ({resolution//1000}kb)")
    print(f"Cooler directory: {cool_dir}")
    print("=" * 100)

    if not os.path.exists(cool_dir):
        print(f"[WARN] Directory does not exist; skipping: {cool_dir}")
        continue

    meta, unmatched_files = scan_and_match_cool_files(cool_dir, resolution, group_df)
    if meta.empty:
        print(
            f"[WARN] resolution {resolution} had no successfully matched samples; skipping"
        )
        continue

    cellline_outdir = OUTPUT_DIRS[resolution]["cellline"]
    group_outdir = OUTPUT_DIRS[resolution]["group"]

    meta.to_csv(
        os.path.join(cellline_outdir, "matched_cellline_group_info.tsv"),
        sep="\t",
        index=False,
    )

    if len(unmatched_files) > 0:
        unmatched_df = pd.DataFrame(unmatched_files, columns=["cool_path", "reason"])
        unmatched_df.to_csv(
            os.path.join(cellline_outdir, "unmatched_cool_files.tsv"),
            sep="\t",
            index=False,
        )

    print("=" * 100)
    print(f"Successfully matched sample information (resolution {resolution}):")
    print(meta.head(20))
    print("=" * 100)

    windows_bp = [resolution * x for x in WINDOW_MULTIPLIERS]

    cellline_tables = {}
    cellline_summary_records = []
    combo_level_records_this_res = []

    # -----------------------------------------------------
    # -----------------------------------------------------
    for _, row in meta.iterrows():
        cell_line = row["cell_line"]
        group = row["group"]
        cool_path = row["cool_path"]

        print("\n" + "=" * 100)
        print(
            f"[CELL LINE] Processing: {cell_line} | group={group} | resolution={resolution}"
        )
        print(f"cool path: {cool_path}")
        print("=" * 100)

        per_window_tables = {}

        for window_bp in windows_bp:
            print(
                f"[INFO] computing insulation: sample={cell_line}, window={window_bp}"
            )

            outfile = os.path.join(
                cellline_outdir,
                f"{cell_line}.{group}.res{resolution}.win{window_bp}.insulation.tsv",
            )

            try:
                if SKIP_IF_EXISTS and os.path.exists(outfile):
                    ins = pd.read_csv(outfile, sep="\t")
                else:
                    ins = compute_insulation_table(cool_path, window_bp)
                    ins.to_csv(outfile, sep="\t", index=False)

                per_window_tables[window_bp] = ins

                summary = summarize_one_insulation_table(ins, window_bp)
                summary["cell_line"] = cell_line
                summary["group"] = group
                summary["resolution"] = resolution
                summary["window_bp"] = window_bp
                summary["outfile"] = outfile
                cellline_summary_records.append(summary)

                print(f"[INFO] saved: {outfile}")

            except Exception as e:
                print(
                    f"[ERROR] Failed to process {cell_line}, window={window_bp}: {str(e)}"
                )
                continue

        cellline_tables[cell_line] = per_window_tables

    if cellline_summary_records:
        cellline_summary_df = pd.DataFrame(cellline_summary_records)
        cellline_summary_df = cellline_summary_df.sort_values(
            ["group", "cell_line", "window_bp"]
        ).reset_index(drop=True)
        cellline_summary_df.to_csv(
            os.path.join(cellline_outdir, "cell_line_insulation_summary.tsv"),
            sep="\t",
            index=False,
        )

        # -------------------------------------------------
        # -------------------------------------------------
        for window_bp in windows_bp:
            sub = cellline_summary_df[
                cellline_summary_df["window_bp"] == window_bp
            ].copy()
            if sub.empty:
                continue

            combo_stat = {
                "resolution": resolution,
                "window_bp": window_bp,
                "n_samples": int(sub["cell_line"].nunique()),
                "mean_boundary_strength_across_samples": float(
                    sub["mean_boundary_strength"].mean(skipna=True)
                ),
                "median_boundary_strength_across_samples": float(
                    sub["median_boundary_strength"].mean(skipna=True)
                ),
                "mean_valid_boundary_count": float(
                    sub["n_valid_boundaries"].mean(skipna=True)
                ),
                "mean_insulation_score_at_boundaries": float(
                    sub["mean_insulation_score_at_boundaries"].mean(skipna=True)
                ),
            }
            combo_level_records_this_res.append(combo_stat)
            scan_combo_records.append(combo_stat)

        combo_df_this_res = pd.DataFrame(combo_level_records_this_res)
        if not combo_df_this_res.empty:
            combo_df_this_res = combo_df_this_res.sort_values(
                ["mean_boundary_strength_across_samples", "mean_valid_boundary_count"],
                ascending=[False, False],
            ).reset_index(drop=True)

            combo_df_this_res.to_csv(
                os.path.join(
                    OUTPUT_DIRS[resolution]["base"],
                    "parameter_combinations_summary.tsv",
                ),
                sep="\t",
                index=False,
            )

    print("\n" + "#" * 100)
    print(f"[DONE] Cell-line level insulation finished for resolution {resolution}.")
    print("#" * 100)

    # -----------------------------------------------------
    # -----------------------------------------------------
    group_summary_records = []
    all_groups = sorted(meta["group"].dropna().unique().tolist())

    for group_name in all_groups:
        print("\n" + "=" * 100)
        print(f"[GROUP] Processing: {group_name} | resolution={resolution}")
        print("=" * 100)

        group_meta = meta[meta["group"] == group_name].copy()
        n_samples = group_meta.shape[0]
        print(f"[INFO] n cell lines in {group_name}: {n_samples}")

        for window_bp in windows_bp:
            print(f"[INFO] aggregating group={group_name}, window={window_bp}")

            current_window_tables = {}
            for sample in group_meta["cell_line"]:
                if sample in cellline_tables and window_bp in cellline_tables[sample]:
                    current_window_tables[sample] = cellline_tables[sample][window_bp]

            if len(current_window_tables) == 0:
                print(
                    f"[WARN] group={group_name}, window={window_bp} no usable samples; skipping."
                )
                continue

            merged = merge_group_insulation(
                cellline_tables=current_window_tables,
                meta_df=group_meta,
                group_name=group_name,
                window_bp=window_bp,
            )

            if merged is None or merged.empty:
                print(
                    f"[WARN] group={group_name}, window={window_bp} aggregated result is empty; skipping."
                )
                continue

            outfile = os.path.join(
                group_outdir,
                f"{group_name}.res{resolution}.win{window_bp}.group_insulation.tsv",
            )
            merged.to_csv(outfile, sep="\t", index=False)

            group_summary_records.append(
                {
                    "group": group_name,
                    "resolution": resolution,
                    "window_bp": window_bp,
                    "n_cell_lines": n_samples,
                    "n_bins": merged.shape[0],
                    "mean_group_score_across_bins": float(
                        np.nanmean(merged["group_mean_score"].values)
                    ),
                    "median_group_score_across_bins": float(
                        np.nanmedian(merged["group_mean_score"].values)
                    ),
                    "mean_boundary_freq_across_bins": float(
                        np.nanmean(merged["group_boundary_freq"].values)
                    ),
                    "mean_group_boundary_strength_across_bins": float(
                        np.nanmean(merged["group_mean_boundary_strength"].values)
                    ),
                    "outfile": outfile,
                    "color": GROUP_COLORS.get(group_name, "#000000"),
                }
            )

            print(f"[INFO] saved: {outfile}")

    if group_summary_records:
        group_summary_df = pd.DataFrame(group_summary_records)
        group_summary_df = group_summary_df.sort_values(
            ["group", "window_bp"]
        ).reset_index(drop=True)
        group_summary_df.to_csv(
            os.path.join(group_outdir, "group_insulation_summary.tsv"),
            sep="\t",
            index=False,
        )

    print("\n" + "#" * 100)
    print(f"[DONE] Group-level insulation finished for resolution {resolution}.")
    print("#" * 100)

    all_resolutions_results[resolution] = {
        "meta": meta,
        "cellline_tables": cellline_tables,
        "cellline_summary": cellline_summary_records,
        "group_summary": group_summary_records,
    }

# =========================================================
# =========================================================
scan_summary_file = os.path.join(
    PARAM_SCAN_DIR, "all_parameter_combinations_summary.tsv"
)
best_choice_file = os.path.join(OUTPUT_BASE_DIR, "best_parameter_choice.txt")

if len(scan_combo_records) == 0:
    raise ValueError(
        "Parameter scan failed; no valid parameter combination was obtained."
    )

scan_summary_df = pd.DataFrame(scan_combo_records)

scan_summary_df = scan_summary_df.sort_values(
    ["mean_boundary_strength_across_samples", "mean_valid_boundary_count"],
    ascending=[False, False],
).reset_index(drop=True)

scan_summary_df.to_csv(scan_summary_file, sep="\t", index=False)

best_row = scan_summary_df.iloc[0]
BEST_RESOLUTION = int(best_row["resolution"])
BEST_WINDOW = int(best_row["window_bp"])

with open(best_choice_file, "w") as f:
    f.write(f"BEST_RESOLUTION={BEST_RESOLUTION}\n")
    f.write(f"BEST_WINDOW={BEST_WINDOW}\n")
    f.write(
        "SELECTION_RULE=sort by mean_boundary_strength_across_samples desc, then mean_valid_boundary_count desc\n"
    )
    f.write("\n[BEST_COMBINATION]\n")
    f.write(best_row.to_string() + "\n")

print("\n" + "#" * 100)
print("[BEST PARAMETER COMBINATION]")
print(best_row.to_string())
print("#" * 100 + "\n")

# =========================================================
# =========================================================
readme_file = os.path.join(OUTPUT_BASE_DIR, "README.txt")
with open(readme_file, "w") as f:
    f.write("Pan-cancer cell line insulation score analysis (Multiple Resolutions)\n")
    f.write("=" * 80 + "\n")
    f.write(f"Cool base dir: {COOL_BASE_DIR}\n")
    f.write(f"Group file: {GROUP_FILE}\n")
    f.write(f"Output base dir: {OUTPUT_BASE_DIR}\n\n")

    f.write("Processed resolutions:\n")
    for resolution in sorted(RESOLUTION_DIRS.keys()):
        f.write(f"  - {resolution} bp ({resolution//1000}kb)\n")

    f.write(f"\nWindow multipliers: {WINDOW_MULTIPLIERS}\n")
    f.write(f"Weight column: {USE_WEIGHT}\n")
    f.write(f"BAD_BIN_DISTANCE: {BAD_BIN_DISTANCE}\n")
    f.write(f"Chromosomes: {','.join(CHROMS)}\n\n")

    f.write("Parameter scan:\n")
    f.write(f"  - 9 combinations summary: {scan_summary_file}\n")
    f.write(f"  - best parameter choice: {best_choice_file}\n")
    f.write(f"  - BEST_RESOLUTION={BEST_RESOLUTION}\n")
    f.write(f"  - BEST_WINDOW={BEST_WINDOW}\n\n")

    f.write("Output structure:\n")
    for resolution in sorted(RESOLUTION_DIRS.keys()):
        res_kb = resolution // 1000
        f.write(f"\n{res_kb}kb results:\n")
        f.write(
            f"  Cell-line insulation tables: {OUTPUT_DIRS[resolution]['cellline']}\n"
        )
        f.write(
            f"    file format: {{cell_line}}.{{group}}.res{resolution}.winXXXXX.insulation.tsv\n"
        )
        f.write(
            f"  Group-level aggregated insulation tables: {OUTPUT_DIRS[resolution]['group']}\n"
        )
        f.write(
            f"    file format: {{group}}.res{resolution}.winXXXXX.group_insulation.tsv\n"
        )
        f.write(
            f"  Resolution-level parameter summary: {OUTPUT_DIRS[resolution]['base']}/parameter_combinations_summary.tsv\n"
        )

    f.write("\nGroup-level table columns include:\n")
    f.write("- group_mean_score\n")
    f.write("- group_median_score\n")
    f.write("- group_std_score\n")
    f.write("- group_n_score\n")
    f.write("- group_boundary_freq\n")
    f.write("- group_boundary_count\n")
    f.write("- group_mean_boundary_strength\n")
    f.write("- group_median_boundary_strength\n")
    f.write("- group_std_boundary_strength\n")
    f.write("- group_n_boundary_strength\n")
    f.write("- group_consensus_boundary (boundary frequency >= 0.5)\n")

print("\n" + "=" * 100)
print("[ALL DONE]")
print(f"Results saved in: {OUTPUT_BASE_DIR}")
print(f"9-combination summary saved in: {scan_summary_file}")
print(f"Best parameter choice saved in: {best_choice_file}")
print(f"README saved in: {readme_file}")
print("=" * 100)
