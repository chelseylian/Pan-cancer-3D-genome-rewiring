#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import glob
import numpy as np
import pandas as pd
import cooler
import cooltools
import matplotlib.pyplot as plt

from scipy.stats import mannwhitneyu

# =========================================================
# 1. Parameters
# =========================================================
CANCER_DIR = "data/patient-3d-genome-landscape/cool/cancer"
CONTROL_DIR = "data/patient-3d-genome-landscape/cool/control"

OUTDIR = "results/patient-3d-genome-landscape/3.TAD/1.multi_res_boundary_analysis"
os.makedirs(OUTDIR, exist_ok=True)

# Resolutions to scan
RESOLUTIONS = [10000, 25000, 50000]

# Three windows for each resolution: 5x / 10x / 25x
WINDOW_MULTIPLIERS = [5, 10, 25]

# Set to "weight" if the .cool file has a weight column; otherwise use None
USE_WEIGHT = "weight"

# Filter boundaries within <= 2 bins of bad/unmappable bins
BAD_BIN_DISTANCE = 2

# Within-group consensus boundary threshold
CONSENSUS_RATIO = 0.5

# -------- Suggested adjustment 1: mean is more robust for the local valley --------
LOCAL_VALLEY_RADIUS = 1
LOCAL_VALLEY_MODE = "mean"  # "min" or "mean"

# Thresholds for selecting significantly changed TAD boundaries
# Criteria: FDR < 0.05 and |Δ insulation score| >= 0.2
# Δ insulation score = Cancer_mean_valley_score - Control_mean_valley_score
FDR_THRESHOLD = 0.05
MIN_EFFECT_SIZE = 0.2

# Boundary set used for statistical testing
# "candidate" = union of control/cancer consensus boundaries, including shared / control_specific / cancer_specific
# "shared"    = intersection of consensus boundaries; analyzes strength changes only at boundaries present in both groups
TEST_BOUNDARY_SET = "candidate"

# Plotting parameters
FLANK_BP = 500000
PLOT_SEM = False

# Anchor mode:
# "candidate" = union of control/cancer consensus boundaries
# "shared"    = intersection of the two consensus sets
# "control"   = control consensus boundaries
# "cancer"    = cancer consensus boundaries
ANCHOR_MODE = "candidate"

# Skip parameter scanning and final insulation recalculation if files already exist
SKIP_IF_EXISTS = True

# Standard chromosomes
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]

# Plot colors and labels
CONTROL_COLOR = "#384B70"
CANCER_COLOR = "#B8001F"
CONTROL_LABEL = "Control"
CANCER_LABEL = "Cancer"


# =========================================================
# 2. Utility functions
# =========================================================
def parse_resolution_and_sample(filepath):
    base = os.path.basename(filepath).replace(".cool", "")
    m = re.search(r"(.+?)[._-](10|25|50)kb$", base)
    if m is None:
        return None, None
    sample_id = m.group(1)
    res_kb = int(m.group(2))
    resolution = res_kb * 1000
    return sample_id, resolution


def bh_fdr(pvals):
    pvals = np.asarray(pvals, dtype=float)
    out = np.full(len(pvals), np.nan)

    valid = np.isfinite(pvals)
    if valid.sum() == 0:
        return out

    pv = pvals[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * len(ranked) / (np.arange(1, len(ranked) + 1))
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0, 1)

    tmp = np.empty_like(adj)
    tmp[order] = adj
    out[np.where(valid)[0]] = tmp
    return out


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
        f"No insulation score column found for window={window_bp}. Available columns: {df.columns.tolist()}"
    )


def find_boundary_col(df, window_bp):
    candidates = [
        c for c in df.columns if ("is_boundary" in c.lower()) and (str(window_bp) in c)
    ]
    if len(candidates) > 0:
        return candidates[0]
    raise ValueError(
        f"No is_boundary column found for window={window_bp}. Available columns: {df.columns.tolist()}"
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
        f"No boundary_strength column found for window={window_bp}. Available columns: {df.columns.tolist()}"
    )


def build_view_df(clr, chroms):
    """
    Build view_df while preserving the chromosome order in the cooler file.
    """
    # Get the actual chromosome order from cooler
    cooler_chroms = clr.chroms()[:]["name"].values

    # Keep only requested chromosomes in cooler order
    chroms_to_keep = [c for c in cooler_chroms if c in chroms]

    if len(chroms_to_keep) == 0:
        # If no chromosomes match, try using all chromosomes
        chroms_to_keep = cooler_chroms
        print(
            f"Warning: none of the specified chromosomes {chroms} were found; using all chromosomes in cooler"
        )

    # Get chromosome sizes
    chromsizes = clr.chromsizes.reset_index()
    chromsizes.columns = ["chrom", "end"]
    chromsizes = chromsizes[chromsizes["chrom"].isin(chroms_to_keep)].copy()
    chromsizes["start"] = 0
    chromsizes["name"] = chromsizes["chrom"]

    # Sort according to cooler order (using Categorical)
    chromsizes["chrom"] = pd.Categorical(
        chromsizes["chrom"], categories=chroms_to_keep, ordered=True
    )
    chromsizes = chromsizes.sort_values("chrom").reset_index(drop=True)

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


def compute_insulation_table(cool_path, window_bp, outdir=None, suffix=None):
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

    if outdir is not None and suffix is not None:
        outfile = os.path.join(outdir, suffix)
        ins.to_csv(outfile, sep="\t", index=False)

    return ins


def summarize_combo_per_sample(ins_df, window_bp):
    score_col = find_score_col(ins_df, window_bp)
    bd_col = find_boundary_col(ins_df, window_bp)
    bs_col = find_boundary_strength_col(ins_df, window_bp)

    tmp = ins_df[[score_col, bd_col, bs_col]].copy()
    tmp = tmp[tmp[bd_col].fillna(False).astype(bool)].copy()
    tmp = tmp[np.isfinite(tmp[bs_col])].copy()

    if len(tmp) == 0:
        return {
            "n_valid_boundaries": 0,
            "mean_boundary_strength": np.nan,
            "median_boundary_strength": np.nan,
            "mean_insulation_score_at_boundaries": np.nan,
        }

    return {
        "n_valid_boundaries": int(len(tmp)),
        "mean_boundary_strength": float(np.nanmean(tmp[bs_col].values)),
        "median_boundary_strength": float(np.nanmedian(tmp[bs_col].values)),
        "mean_insulation_score_at_boundaries": float(np.nanmean(tmp[score_col].values)),
    }


def get_group_consensus_boundaries(boundary_tables, ref_bins, samples, ratio=0.5):
    dfs = []
    for s in samples:
        tmp = boundary_tables[s][["bin_id", "is_boundary"]].copy()
        tmp = tmp.rename(columns={"is_boundary": s})
        dfs.append(tmp)

    merged = dfs[0]
    for tmp in dfs[1:]:
        merged = merged.merge(tmp, on="bin_id", how="outer")

    val_cols = [c for c in merged.columns if c != "bin_id"]
    for c in val_cols:
        merged[c] = merged[c].fillna(False).astype(bool).astype(int)

    merged["boundary_freq"] = merged[val_cols].mean(axis=1)
    merged["consensus"] = merged["boundary_freq"] >= ratio

    out = ref_bins.merge(
        merged[["bin_id", "boundary_freq", "consensus"]], on="bin_id", how="left"
    )
    out["boundary_freq"] = out["boundary_freq"].fillna(0)
    out["consensus"] = out["consensus"].fillna(False)
    return out


def extract_local_valley_value(
    score_map, chrom_map, center_bin, center_chrom, radius=1, mode="min"
):
    vals = []
    for off in range(-radius, radius + 1):
        bid = center_bin + off
        if bid not in score_map:
            continue
        if chrom_map[bid] != center_chrom:
            continue
        val = score_map[bid]
        if np.isfinite(val):
            vals.append(val)

    if len(vals) == 0:
        return np.nan

    if mode == "min":
        return float(np.nanmin(vals))
    elif mode == "mean":
        return float(np.nanmean(vals))
    else:
        raise ValueError("LOCAL_VALLEY_MODE must be 'min' or 'mean'")


def load_existing_best_parameter(outdir):
    best_file = os.path.join(outdir, "best_parameter_choice.txt")
    if not os.path.exists(best_file):
        return None, None

    best_res = None
    best_win = None
    with open(best_file) as f:
        for line in f:
            line = line.strip()
            if line.startswith("BEST_RESOLUTION="):
                best_res = int(line.split("=")[1])
            elif line.startswith("BEST_WINDOW="):
                best_win = int(line.split("=")[1])
    return best_res, best_win


def expected_final_insulation_files(final_dir, best_meta):
    files = []
    for _, row in best_meta.iterrows():
        files.append(
            os.path.join(final_dir, f"{row['group']}_{row['sample']}.insulation.tsv")
        )
    return files


# =========================================================
# 3. Scan all input files
# =========================================================
cancer_files = sorted(glob.glob(os.path.join(CANCER_DIR, "*.cool")))
control_files = sorted(glob.glob(os.path.join(CONTROL_DIR, "*.cool")))

if len(cancer_files) == 0:
    raise FileNotFoundError(f"No .cool files found under {CANCER_DIR}")
if len(control_files) == 0:
    raise FileNotFoundError(f"No .cool files found under {CONTROL_DIR}")

sample_info = []
for f in cancer_files:
    sample_id, res = parse_resolution_and_sample(f)
    if sample_id is None or res not in RESOLUTIONS:
        continue
    sample_info.append((sample_id, "Cancer", res, f))

for f in control_files:
    sample_id, res = parse_resolution_and_sample(f)
    if sample_id is None or res not in RESOLUTIONS:
        continue
    sample_info.append((sample_id, "Control", res, f))

meta = pd.DataFrame(sample_info, columns=["sample", "group", "resolution", "cool_path"])
meta = meta.sort_values(["group", "sample", "resolution"]).reset_index(drop=True)

if meta.empty:
    raise ValueError(
        "No 10kb/25kb/50kb .cool files were recognized; check that filenames end like sample_10kb.cool"
    )

meta.to_csv(
    os.path.join(OUTDIR, "sample_group_resolution_info.tsv"), sep="\t", index=False
)

print("=" * 100)
print("Recognized sample information:")
print(meta.head(20))
print("=" * 100)

summary_chk = meta.groupby(["group", "sample"])["resolution"].apply(list).reset_index()
summary_chk.to_csv(
    os.path.join(OUTDIR, "sample_resolution_check.tsv"), sep="\t", index=False
)

# =========================================================
# 4. Scan 9 parameter combinations and select the best (skippable)
# =========================================================
scan_dir = os.path.join(OUTDIR, "00_parameter_scan")
os.makedirs(scan_dir, exist_ok=True)

BEST_RES, BEST_WINDOW = None, None

if SKIP_IF_EXISTS:
    BEST_RES, BEST_WINDOW = load_existing_best_parameter(OUTDIR)

if BEST_RES is None or BEST_WINDOW is None:
    combo_records = []

    for res in RESOLUTIONS:
        sub_meta = meta[meta["resolution"] == res].copy()
        if sub_meta.empty:
            continue

        windows = [res * m for m in WINDOW_MULTIPLIERS]

        for window_bp in windows:
            combo_name = f"res_{res}_win_{window_bp}"
            combo_outdir = os.path.join(scan_dir, combo_name)
            os.makedirs(combo_outdir, exist_ok=True)

            print("\n" + "=" * 100)
            print(f"[SCAN] Processing combo: resolution={res}, window={window_bp}")
            print("=" * 100)

            per_sample_stats = []

            for _, row in sub_meta.iterrows():
                sample = row["sample"]
                group = row["group"]
                cool_path = row["cool_path"]

                suffix = f"{group}_{sample}.insulation.tsv"

                ins = compute_insulation_table(
                    cool_path=cool_path,
                    window_bp=window_bp,
                    outdir=combo_outdir,
                    suffix=suffix,
                )

                stat = summarize_combo_per_sample(ins, window_bp)
                stat["sample"] = sample
                stat["group"] = group
                stat["resolution"] = res
                stat["window_bp"] = window_bp
                per_sample_stats.append(stat)

            stat_df = pd.DataFrame(per_sample_stats)
            stat_df.to_csv(
                os.path.join(combo_outdir, "per_sample_summary.tsv"),
                sep="\t",
                index=False,
            )

            combo_stat = {
                "resolution": res,
                "window_bp": window_bp,
                "n_samples": len(stat_df),
                "mean_boundary_strength_across_samples": stat_df[
                    "mean_boundary_strength"
                ].mean(skipna=True),
                "median_boundary_strength_across_samples": stat_df[
                    "median_boundary_strength"
                ].mean(skipna=True),
                "mean_valid_boundary_count": stat_df["n_valid_boundaries"].mean(
                    skipna=True
                ),
                "mean_insulation_score_at_boundaries": stat_df[
                    "mean_insulation_score_at_boundaries"
                ].mean(skipna=True),
            }
            combo_records.append(combo_stat)

    scan_summary = pd.DataFrame(combo_records)
    scan_summary = scan_summary.sort_values(
        ["mean_boundary_strength_across_samples", "mean_valid_boundary_count"],
        ascending=[False, False],
    ).reset_index(drop=True)

    scan_summary.to_csv(
        os.path.join(scan_dir, "all_parameter_combinations_summary.tsv"),
        sep="\t",
        index=False,
    )

    if scan_summary.empty:
        raise ValueError("Parameter scan failed; no combination results were produced.")

    best_row = scan_summary.iloc[0]
    BEST_RES = int(best_row["resolution"])
    BEST_WINDOW = int(best_row["window_bp"])

    with open(os.path.join(OUTDIR, "best_parameter_choice.txt"), "w") as f:
        f.write(f"BEST_RESOLUTION={BEST_RES}\n")
        f.write(f"BEST_WINDOW={BEST_WINDOW}\n")
        f.write(best_row.to_string() + "\n")

    print("\n" + "#" * 100)
    print("[BEST PARAMETER COMBINATION]")
    print(best_row.to_string())
    print("#" * 100 + "\n")
else:
    print("\n" + "#" * 100)
    print("[SKIP] Using existing best_parameter_choice.txt")
    print(f"BEST_RESOLUTION={BEST_RES}")
    print(f"BEST_WINDOW={BEST_WINDOW}")
    print("#" * 100 + "\n")

# =========================================================
# 5. Run the final analysis with the best parameters (skippable)
# =========================================================
final_dir = os.path.join(OUTDIR, f"01_final_res_{BEST_RES}_win_{BEST_WINDOW}")
os.makedirs(final_dir, exist_ok=True)

best_meta = meta[meta["resolution"] == BEST_RES].copy()
best_meta.to_csv(
    os.path.join(final_dir, "best_resolution_samples.tsv"), sep="\t", index=False
)

sample_tables = {}

expected_files = expected_final_insulation_files(final_dir, best_meta)
can_skip_step5 = (
    SKIP_IF_EXISTS
    and len(expected_files) > 0
    and all(os.path.exists(f) for f in expected_files)
)

if not can_skip_step5:
    print("=" * 100)
    print(
        f"[FINAL] Recompute insulation with BEST_RES={BEST_RES}, BEST_WINDOW={BEST_WINDOW}"
    )
    print("=" * 100)

    for _, row in best_meta.iterrows():
        sample = row["sample"]
        group = row["group"]
        cool_path = row["cool_path"]
        suffix = f"{group}_{sample}.insulation.tsv"

        ins = compute_insulation_table(
            cool_path=cool_path, window_bp=BEST_WINDOW, outdir=final_dir, suffix=suffix
        )
        sample_tables[sample] = ins
else:
    print("=" * 100)
    print("[SKIP] Final insulation TSVs already exist. Loading from disk ...")
    print("=" * 100)
    for _, row in best_meta.iterrows():
        sample = row["sample"]
        group = row["group"]
        infile = os.path.join(final_dir, f"{group}_{sample}.insulation.tsv")
        sample_tables[sample] = pd.read_csv(infile, sep="\t")

# =========================================================
# 6. Extract score / boundary / strength
# =========================================================
score_tables = {}
boundary_tables = {}
strength_tables = {}

for sample, df in sample_tables.items():
    score_col = find_score_col(df, BEST_WINDOW)
    boundary_col = find_boundary_col(df, BEST_WINDOW)
    strength_col = find_boundary_strength_col(df, BEST_WINDOW)

    print(f"[INFO] sample={sample}")
    print(f"       score_col    = {score_col}")
    print(f"       boundary_col = {boundary_col}")
    print(f"       strength_col = {strength_col}")

    tmp_score = df[["chrom", "start", "end", score_col]].copy()
    tmp_score = tmp_score.rename(columns={score_col: "score"})
    tmp_score["sample"] = sample

    tmp_bd = df[["chrom", "start", "end", boundary_col]].copy()
    tmp_bd = tmp_bd.rename(columns={boundary_col: "is_boundary"})
    tmp_bd["sample"] = sample

    tmp_strength = df[["chrom", "start", "end", strength_col]].copy()
    tmp_strength = tmp_strength.rename(columns={strength_col: "boundary_strength"})
    tmp_strength["sample"] = sample

    score_tables[sample] = tmp_score
    boundary_tables[sample] = tmp_bd
    strength_tables[sample] = tmp_strength

# =========================================================
# 7. Build a unified bin index
# =========================================================
ref_sample = best_meta["sample"].iloc[0]
ref_bins = (
    score_tables[ref_sample][["chrom", "start", "end"]].copy().reset_index(drop=True)
)
ref_bins["bin_id"] = np.arange(len(ref_bins))

for sample in best_meta["sample"]:
    score_tables[sample] = score_tables[sample].merge(
        ref_bins, on=["chrom", "start", "end"], how="inner"
    )
    boundary_tables[sample] = boundary_tables[sample].merge(
        ref_bins, on=["chrom", "start", "end"], how="inner"
    )
    strength_tables[sample] = strength_tables[sample].merge(
        ref_bins, on=["chrom", "start", "end"], how="inner"
    )

cancer_samples = best_meta.loc[best_meta["group"] == "Cancer", "sample"].tolist()
control_samples = best_meta.loc[best_meta["group"] == "Control", "sample"].tolist()

if len(cancer_samples) == 0 or len(control_samples) == 0:
    raise ValueError("Cancer or Control samples are empty; check the inputs.")

# =========================================================
# 8. Define within-group consensus boundaries
# =========================================================
control_consensus = get_group_consensus_boundaries(
    boundary_tables, ref_bins, control_samples, ratio=CONSENSUS_RATIO
)
cancer_consensus = get_group_consensus_boundaries(
    boundary_tables, ref_bins, cancer_samples, ratio=CONSENSUS_RATIO
)

control_consensus = control_consensus.rename(
    columns={"boundary_freq": "control_boundary_freq", "consensus": "control_consensus"}
)
cancer_consensus = cancer_consensus.rename(
    columns={"boundary_freq": "cancer_boundary_freq", "consensus": "cancer_consensus"}
)

candidate_boundaries = ref_bins.merge(
    control_consensus[["bin_id", "control_boundary_freq", "control_consensus"]],
    on="bin_id",
    how="left",
).merge(
    cancer_consensus[["bin_id", "cancer_boundary_freq", "cancer_consensus"]],
    on="bin_id",
    how="left",
)

candidate_boundaries["control_boundary_freq"] = candidate_boundaries[
    "control_boundary_freq"
].fillna(0)
candidate_boundaries["cancer_boundary_freq"] = candidate_boundaries[
    "cancer_boundary_freq"
].fillna(0)
candidate_boundaries["control_consensus"] = candidate_boundaries[
    "control_consensus"
].fillna(False)
candidate_boundaries["cancer_consensus"] = candidate_boundaries[
    "cancer_consensus"
].fillna(False)

candidate_boundaries = candidate_boundaries[
    candidate_boundaries["control_consensus"] | candidate_boundaries["cancer_consensus"]
].copy()

candidate_boundaries["recurrence_annotation"] = np.select(
    [
        candidate_boundaries["control_consensus"]
        & candidate_boundaries["cancer_consensus"],
        candidate_boundaries["control_consensus"]
        & (~candidate_boundaries["cancer_consensus"]),
        (~candidate_boundaries["control_consensus"])
        & candidate_boundaries["cancer_consensus"],
    ],
    ["shared", "control_specific", "cancer_specific"],
    default="unknown",
)

candidate_boundaries = candidate_boundaries.sort_values(["chrom", "start"]).reset_index(
    drop=True
)

candidate_bed = os.path.join(
    final_dir, f"candidate_TAD_boundaries_res{BEST_RES}_win{BEST_WINDOW}.bed"
)
candidate_boundaries[["chrom", "start", "end"]].to_csv(
    candidate_bed, sep="\t", index=False, header=False
)
print(f"[INFO] Saved candidate boundary BED: {candidate_bed}")

shared_boundaries = candidate_boundaries[
    candidate_boundaries["control_consensus"] & candidate_boundaries["cancer_consensus"]
].copy()

shared_bed = os.path.join(
    final_dir, f"shared_TAD_boundaries_res{BEST_RES}_win{BEST_WINDOW}.bed"
)
shared_boundaries[["chrom", "start", "end"]].to_csv(
    shared_bed, sep="\t", index=False, header=False
)
print(f"[INFO] Saved shared boundary BED: {shared_bed}")

# =========================================================
# 9. Select the boundary set for statistical testing
# =========================================================
if TEST_BOUNDARY_SET == "shared":
    test_boundaries = shared_boundaries.copy()
elif TEST_BOUNDARY_SET == "candidate":
    test_boundaries = candidate_boundaries.copy()
else:
    raise ValueError("TEST_BOUNDARY_SET must be 'shared' or 'candidate'")

print(f"[INFO] TEST_BOUNDARY_SET = {TEST_BOUNDARY_SET}, n = {len(test_boundaries)}")

# =========================================================
# 10. Extract the local valley insulation score for each test boundary
# =========================================================
boundary_score_df = test_boundaries[
    [
        "chrom",
        "start",
        "end",
        "bin_id",
        "control_boundary_freq",
        "cancer_boundary_freq",
        "control_consensus",
        "cancer_consensus",
        "recurrence_annotation",
    ]
].copy()

for s in best_meta["sample"]:
    df = score_tables[s].sort_values("bin_id").reset_index(drop=True)
    score_map = df.set_index("bin_id")["score"].to_dict()
    chrom_map = df.set_index("bin_id")["chrom"].to_dict()

    vals = []
    for _, row in boundary_score_df.iterrows():
        v = extract_local_valley_value(
            score_map=score_map,
            chrom_map=chrom_map,
            center_bin=row["bin_id"],
            center_chrom=row["chrom"],
            radius=LOCAL_VALLEY_RADIUS,
            mode=LOCAL_VALLEY_MODE,
        )
        vals.append(v)

    boundary_score_df[s] = vals

# =========================================================
# 11. Statistical test: Mann-Whitney U
# =========================================================
pvals = []
control_means = []
cancer_means = []
delta_vals = []

for _, row in boundary_score_df.iterrows():
    control_vals = row[control_samples].values.astype(float)
    cancer_vals = row[cancer_samples].values.astype(float)

    control_vals = control_vals[np.isfinite(control_vals)]
    cancer_vals = cancer_vals[np.isfinite(cancer_vals)]

    if len(control_vals) == 0 or len(cancer_vals) == 0:
        pvals.append(np.nan)
        control_means.append(np.nan)
        cancer_means.append(np.nan)
        delta_vals.append(np.nan)
        continue

    cmean = np.nanmean(control_vals)
    tmean = np.nanmean(cancer_vals)
    delta = tmean - cmean

    control_means.append(cmean)
    cancer_means.append(tmean)
    delta_vals.append(delta)

    all_vals = np.concatenate([control_vals, cancer_vals])
    if (
        len(all_vals) > 0
        and np.all(np.isfinite(all_vals))
        and np.nanmax(all_vals) == np.nanmin(all_vals)
    ):
        pvals.append(1.0)
        continue

    try:
        _, p = mannwhitneyu(cancer_vals, control_vals, alternative="two-sided")
    except Exception:
        p = np.nan

    pvals.append(p)

boundary_score_df["Control_mean_valley_score"] = control_means
boundary_score_df["Cancer_mean_valley_score"] = cancer_means
boundary_score_df["delta_insulation"] = delta_vals
boundary_score_df["p_value"] = pvals
boundary_score_df["FDR"] = bh_fdr(boundary_score_df["p_value"].values)


# =========================================================
# 12. Classification: reinforced / attenuated / stable
# Criteria: FDR < 0.05 and |Δ insulation score| >= 0.2
# Δ insulation score = Cancer_mean_valley_score - Control_mean_valley_score
#
# Interpretation:
# A lower insulation score means a deeper boundary valley and a stronger boundary.
# Therefore:
#   delta_insulation <= -0.2 means a stronger boundary in cancer, classified as reinforced
#   delta_insulation >=  0.2 means a weaker boundary in cancer, classified as attenuated
# =========================================================
def classify_boundary(delta, fdr, min_effect=0.2, fdr_thres=0.05):
    if not np.isfinite(delta) or not np.isfinite(fdr):
        return "stable"

    if (fdr < fdr_thres) and (delta <= -min_effect):
        return "reinforced"
    elif (fdr < fdr_thres) and (delta >= min_effect):
        return "attenuated"
    else:
        return "stable"


boundary_score_df["boundary_class"] = [
    classify_boundary(d, f, MIN_EFFECT_SIZE, FDR_THRESHOLD)
    for d, f in zip(boundary_score_df["delta_insulation"], boundary_score_df["FDR"])
]

# Add more intuitive filtering columns to the results table
boundary_score_df["abs_delta_insulation"] = boundary_score_df["delta_insulation"].abs()
boundary_score_df["is_significant_boundary_change"] = (
    boundary_score_df["FDR"] < FDR_THRESHOLD
) & (boundary_score_df["abs_delta_insulation"] >= MIN_EFFECT_SIZE)

boundary_score_df["candidate_event_annotation"] = "NA"
boundary_score_df.loc[
    (boundary_score_df["boundary_class"] == "reinforced")
    & (boundary_score_df["recurrence_annotation"] == "cancer_specific"),
    "candidate_event_annotation",
] = "candidate_gain"

boundary_score_df.loc[
    (boundary_score_df["boundary_class"] == "attenuated")
    & (boundary_score_df["recurrence_annotation"] == "control_specific"),
    "candidate_event_annotation",
] = "candidate_loss"

stats_file = os.path.join(
    final_dir,
    f"{TEST_BOUNDARY_SET}_boundary_statistics_res{BEST_RES}_win{BEST_WINDOW}.tsv",
)
boundary_score_df.to_csv(stats_file, sep="\t", index=False)
print(f"[INFO] Saved boundary statistics: {stats_file}")

# =========================================================
# 13. Output three BED files
# =========================================================
reinforced_df = boundary_score_df[
    boundary_score_df["boundary_class"] == "reinforced"
].copy()
attenuated_df = boundary_score_df[
    boundary_score_df["boundary_class"] == "attenuated"
].copy()
stable_df = boundary_score_df[boundary_score_df["boundary_class"] == "stable"].copy()

reinforced_bed = os.path.join(
    final_dir,
    f"{TEST_BOUNDARY_SET}_reinforced_TAD_boundaries_in_cancer_res{BEST_RES}_win{BEST_WINDOW}.bed",
)
attenuated_bed = os.path.join(
    final_dir,
    f"{TEST_BOUNDARY_SET}_attenuated_TAD_boundaries_in_cancer_res{BEST_RES}_win{BEST_WINDOW}.bed",
)
stable_bed = os.path.join(
    final_dir,
    f"{TEST_BOUNDARY_SET}_stable_TAD_boundaries_res{BEST_RES}_win{BEST_WINDOW}.bed",
)

reinforced_df[["chrom", "start", "end"]].to_csv(
    reinforced_bed, sep="\t", index=False, header=False
)
attenuated_df[["chrom", "start", "end"]].to_csv(
    attenuated_bed, sep="\t", index=False, header=False
)
stable_df[["chrom", "start", "end"]].to_csv(
    stable_bed, sep="\t", index=False, header=False
)

print(f"[INFO] Saved reinforced BED: {reinforced_bed} (n={len(reinforced_df)})")
print(f"[INFO] Saved attenuated BED: {attenuated_bed} (n={len(attenuated_df)})")
print(f"[INFO] Saved stable BED: {stable_bed} (n={len(stable_df)})")

# =========================================================
# 14. Output statistical summary
# =========================================================
summary_txt = os.path.join(final_dir, f"{TEST_BOUNDARY_SET}_summary.txt")
with open(summary_txt, "w") as f:
    f.write(f"BEST_RESOLUTION={BEST_RES}\n")
    f.write(f"BEST_WINDOW={BEST_WINDOW}\n")
    f.write(f"LOCAL_VALLEY_RADIUS={LOCAL_VALLEY_RADIUS}\n")
    f.write(f"LOCAL_VALLEY_MODE={LOCAL_VALLEY_MODE}\n")
    f.write(f"CONSENSUS_RATIO={CONSENSUS_RATIO}\n")
    f.write(f"FDR_THRESHOLD={FDR_THRESHOLD}\n")
    f.write(f"DELTA_INSULATION_THRESHOLD={MIN_EFFECT_SIZE}\n")
    f.write(
        f"SIGNIFICANT_CRITERIA=FDR < {FDR_THRESHOLD} and abs(delta_insulation) >= {MIN_EFFECT_SIZE}\n"
    )
    f.write(f"TEST_BOUNDARY_SET={TEST_BOUNDARY_SET}\n")
    f.write(f"TOTAL_TEST_BOUNDARIES={len(boundary_score_df)}\n")
    f.write(f"REINFORCED={len(reinforced_df)}\n")
    f.write(f"ATTENUATED={len(attenuated_df)}\n")
    f.write(f"STABLE={len(stable_df)}\n")

print("\n" + "=" * 100)
print("Boundary classification summary")
print(f"Best resolution: {BEST_RES}")
print(f"Best window: {BEST_WINDOW}")
print(f"Test boundary set: {TEST_BOUNDARY_SET}")
print(f"Total test boundaries: {len(boundary_score_df)}")
print(f"FDR threshold: {FDR_THRESHOLD}")
print(f"Delta insulation threshold: {MIN_EFFECT_SIZE}")
print(
    f"Significant criteria: FDR < {FDR_THRESHOLD} and abs(delta_insulation) >= {MIN_EFFECT_SIZE}"
)
print(
    f"Reinforced in cancer: {len(reinforced_df)} ({len(reinforced_df)/len(boundary_score_df)*100:.2f}%)"
)
print(
    f"Attenuated in cancer: {len(attenuated_df)} ({len(attenuated_df)/len(boundary_score_df)*100:.2f}%)"
)
print(
    f"Stable boundaries: {len(stable_df)} ({len(stable_df)/len(boundary_score_df)*100:.2f}%)"
)
print("=" * 100 + "\n")

# =========================================================
# 15. Select anchors for the aggregate curve
# =========================================================
if ANCHOR_MODE == "candidate":
    anchors = candidate_boundaries.copy()
elif ANCHOR_MODE == "shared":
    anchors = shared_boundaries.copy()
elif ANCHOR_MODE == "control":
    anchors = candidate_boundaries[candidate_boundaries["control_consensus"]].copy()
elif ANCHOR_MODE == "cancer":
    anchors = candidate_boundaries[candidate_boundaries["cancer_consensus"]].copy()
else:
    raise ValueError(
        "ANCHOR_MODE must be 'candidate' / 'shared' / 'control' / 'cancer'"
    )

anchors = anchors.sort_values(["chrom", "start"]).reset_index(drop=True)
print(f"[INFO] Anchor mode = {ANCHOR_MODE}, n={len(anchors)}")

# =========================================================
# 16. Extract the boundary-centered matrix
# =========================================================
FLANK_BINS = FLANK_BP // BEST_RES
offsets = np.arange(-FLANK_BINS, FLANK_BINS + 1)
x_kb = offsets * BEST_RES / 1000.0


def extract_anchor_matrix(sample, anchors_df):
    df = score_tables[sample].copy()
    df = df.sort_values("bin_id").reset_index(drop=True)

    score_map = df.set_index("bin_id")["score"].to_dict()
    chrom_map = df.set_index("bin_id")["chrom"].to_dict()

    mat = []
    for _, row in anchors_df.iterrows():
        center_bin = row["bin_id"]
        center_chrom = row["chrom"]

        vals = []
        for off in offsets:
            bid = center_bin + off
            if bid not in score_map:
                vals.append(np.nan)
                continue
            if chrom_map[bid] != center_chrom:
                vals.append(np.nan)
                continue
            vals.append(score_map[bid])

        mat.append(vals)

    return np.array(mat, dtype=float)


group_mats = {"Cancer": [], "Control": []}

for s in cancer_samples:
    group_mats["Cancer"].append(extract_anchor_matrix(s, anchors))

for s in control_samples:
    group_mats["Control"].append(extract_anchor_matrix(s, anchors))

group_mats["Cancer"] = np.array(group_mats["Cancer"], dtype=float)
group_mats["Control"] = np.array(group_mats["Control"], dtype=float)

print("[INFO] Cancer matrix shape :", group_mats["Cancer"].shape)
print("[INFO] Control matrix shape:", group_mats["Control"].shape)

# =========================================================
# 17. Calculate group mean curves
# =========================================================
cancer_sample_curves = np.nanmean(group_mats["Cancer"], axis=1)
control_sample_curves = np.nanmean(group_mats["Control"], axis=1)

cancer_mean = np.nanmean(cancer_sample_curves, axis=0)
control_mean = np.nanmean(control_sample_curves, axis=0)


def sem(a, axis=0):
    n = np.sum(~np.isnan(a), axis=axis)
    sd = np.nanstd(a, axis=axis, ddof=1)
    return sd / np.sqrt(np.maximum(n, 1))


cancer_sem = sem(cancer_sample_curves, axis=0)
control_sem = sem(control_sample_curves, axis=0)

plot_df = pd.DataFrame(
    {
        "position_kb": x_kb,
        "Cancer_mean": cancer_mean,
        "Cancer_sem": cancer_sem,
        "Control_mean": control_mean,
        "Control_sem": control_sem,
    }
)

plot_tsv = os.path.join(
    final_dir,
    f"boundary_centered_curve_{ANCHOR_MODE}_res{BEST_RES}_win{BEST_WINDOW}.tsv",
)
plot_df.to_csv(plot_tsv, sep="\t", index=False)
print(f"[INFO] Saved curve table: {plot_tsv}")

# =========================================================
# 18. Plotting
# =========================================================
plt.figure(figsize=(6, 6))

plt.plot(x_kb, control_mean, color=CONTROL_COLOR, linewidth=1.6, label=CONTROL_LABEL)
plt.plot(x_kb, cancer_mean, color=CANCER_COLOR, linewidth=1.6, label=CANCER_LABEL)

if PLOT_SEM:
    plt.fill_between(
        x_kb,
        control_mean - control_sem,
        control_mean + control_sem,
        color=CONTROL_COLOR,
        alpha=0.15,
        linewidth=0,
    )
    plt.fill_between(
        x_kb,
        cancer_mean - cancer_sem,
        cancer_mean + cancer_sem,
        color=CANCER_COLOR,
        alpha=0.15,
        linewidth=0,
    )

plt.axvline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.8)

plt.xlabel("TAD boundary\nGenomic regions (kb)", fontsize=10)
plt.ylabel("Mean insulation score", fontsize=10)

plt.xlim(-FLANK_BP / 1000, FLANK_BP / 1000)
plt.xticks([-FLANK_BP / 1000, 0, FLANK_BP / 1000])

ax = plt.gca()
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.legend(frameon=False, loc="upper right", fontsize=10)
plt.tight_layout()

pdf_file = os.path.join(
    final_dir,
    f"boundary_centered_curve_{ANCHOR_MODE}_res{BEST_RES}_win{BEST_WINDOW}.pdf",
)
png_file = os.path.join(
    final_dir,
    f"boundary_centered_curve_{ANCHOR_MODE}_res{BEST_RES}_win{BEST_WINDOW}.png",
)

plt.savefig(pdf_file, dpi=300, bbox_inches="tight")
plt.savefig(png_file, dpi=300, bbox_inches="tight")
plt.close()

print(f"[INFO] Saved plot: {pdf_file}")
print(f"[INFO] Saved plot: {png_file}")
print("[INFO] Done.")
