#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# =========================================================
# 1. Parameters
# =========================================================
PROJECT_DIRS = [
    "results/patient-3d-genome-landscape/3.TAD/NSCLC",
    "results/patient-3d-genome-landscape/3.TAD/BRCA",
    "results/patient-3d-genome-landscape/3.TAD/LAML",
]

PROJECT_LABELS = {
    "results/patient-3d-genome-landscape/3.TAD/NSCLC": "NSCLC",
    "results/patient-3d-genome-landscape/3.TAD/BRCA": "BRCA",
    "results/patient-3d-genome-landscape/3.TAD/LAML": "LAML",
}

# Default boundary mode
BOUNDARY_MODE = "attenuated"

# Whether to use a custom boundary BED
USE_CUSTOM_BOUNDARY_BED = False

BEST_RES = 50000
BEST_WINDOW = 250000

FLANK_BP = 500000
FLANK_BINS = FLANK_BP // BEST_RES

PLOT_SEM = False

# =========================================================
# 2. Score normalization and profile settings
# =========================================================
CENTER_BY_CHROM = True
USE_MAD_SCALING = False
MAD_EPS = 1e-8

PROFILE_BASELINE_CORRECTION = True
BASELINE_FLANK_KB = 250

DISPLAY_SMOOTH = True
SMOOTH_WINDOW_BINS = 3
SMOOTH_METHOD = "rolling"

# =========================================================
# 3. Anchor settings
# =========================================================
ANCHOR_MODE = "local_min_expand"
ANCHOR_EXPAND_BINS = 1

MIN_VALID_FRAC_PER_BOUNDARY = 0.9

# =========================================================
# 4. Strict boundary filtering
# =========================================================
STRICT_BOUNDARY_FILTER = True
MIN_GROUP_SUPPORT_RATIO = 0.5
MIN_LOCAL_CONTRAST = 0.05
MAX_ANCHOR_SHIFT_BINS = 2
LOCAL_CONTRAST_NEIGHBOR_BINS = 2


PROJECT_BOUNDARY_MODES = {
    "NSCLC": "attenuated",
    "BRCA": "attenuated",
    "LAML": "attenuated",
}

# In the BRCA script, TEST_BOUNDARY_SET = "candidate"
# Therefore, output filename prefixes are candidate_trend_reinforced... / candidate_trend_attenuated...
BRCA_TEST_BOUNDARY_SET_PREFIX = "candidate"

PROJECT_STRICT_BOUNDARY_FILTER = {
    "NSCLC": STRICT_BOUNDARY_FILTER,
    "BRCA": STRICT_BOUNDARY_FILTER,
    "LAML": STRICT_BOUNDARY_FILTER,
}

OUTDIR = "results/patient-3d-genome-landscape/3.TAD/2.tad_boundary_curve/attenuated"
os.makedirs(OUTDIR, exist_ok=True)


# =========================================================
# 5. Utility functions
# =========================================================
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


def sem(a, axis=0):
    a = np.asarray(a, dtype=float)
    n = np.sum(~np.isnan(a), axis=axis)
    sd = np.nanstd(a, axis=axis, ddof=1)
    out = sd / np.sqrt(np.maximum(n, 1))
    if np.isscalar(out):
        return np.nan if n <= 1 else out
    out = np.asarray(out, dtype=float)
    out[n <= 1] = np.nan
    return out


def robust_mad(x):
    x = np.asarray(x, dtype=float)
    med = np.nanmedian(x)
    mad = np.nanmedian(np.abs(x - med))
    return mad


def boundary_bed_to_string(boundary_bed):
    if isinstance(boundary_bed, list):
        return ";".join(boundary_bed)
    return boundary_bed


def build_sample_matrix(df, score_col):
    tmp = df[["chrom", "start", "end", score_col]].copy()
    tmp = tmp.rename(columns={score_col: "score"})
    tmp = tmp.sort_values(["chrom", "start"]).reset_index(drop=True)
    tmp["bin_id"] = np.arange(len(tmp))
    return tmp


def normalize_score_per_sample(
    df, center_by_chrom=True, use_mad_scaling=False, mad_eps=1e-6
):
    out = df.copy()
    norm_vals = np.full(len(out), np.nan, dtype=float)

    if center_by_chrom:
        for chrom, idx in out.groupby("chrom").groups.items():
            idx = list(idx)
            vals = out.loc[idx, "score"].values.astype(float)
            med = np.nanmedian(vals)
            centered = vals - med

            if use_mad_scaling:
                mad = robust_mad(centered)
                scale = mad if mad > mad_eps else 1.0
                centered = centered / scale

            norm_vals[idx] = centered
    else:
        vals = out["score"].values.astype(float)
        med = np.nanmedian(vals)
        centered = vals - med

        if use_mad_scaling:
            mad = robust_mad(centered)
            scale = mad if mad > mad_eps else 1.0
            centered = centered / scale

        norm_vals = centered

    out["score_norm"] = norm_vals
    return out


def get_boundary_bed(final_dir, mode, best_res, best_window, test_prefix="candidate"):
    """
    Return the boundary BED file path.
    Return list[str] for trend_all / candidate_gain_loss modes.
    Return str for other modes.
    """

    if mode == "shared":
        return os.path.join(
            final_dir, f"shared_TAD_boundaries_res{best_res}_win{best_window}.bed"
        )

    elif mode == "candidate":
        return os.path.join(
            final_dir, f"candidate_TAD_boundaries_res{best_res}_win{best_window}.bed"
        )

    elif mode == "reinforced":
        return os.path.join(
            final_dir,
            f"{test_prefix}_reinforced_TAD_boundaries_in_cancer_res{best_res}_win{best_window}.bed",
        )

    elif mode == "attenuated":
        return os.path.join(
            final_dir,
            f"{test_prefix}_attenuated_TAD_boundaries_in_cancer_res{best_res}_win{best_window}.bed",
        )

    elif mode == "stable":
        return os.path.join(
            final_dir,
            f"{test_prefix}_stable_TAD_boundaries_res{best_res}_win{best_window}.bed",
        )

    elif mode == "trend_reinforced":
        return os.path.join(
            final_dir,
            f"{test_prefix}_trend_reinforced_TAD_boundaries_in_cancer_res{best_res}_win{best_window}.bed",
        )

    elif mode == "trend_attenuated":
        return os.path.join(
            final_dir,
            f"{test_prefix}_trend_attenuated_TAD_boundaries_in_cancer_res{best_res}_win{best_window}.bed",
        )

    elif mode == "trend_all":
        return [
            os.path.join(
                final_dir,
                f"{test_prefix}_trend_reinforced_TAD_boundaries_in_cancer_res{best_res}_win{best_window}.bed",
            ),
            os.path.join(
                final_dir,
                f"{test_prefix}_trend_attenuated_TAD_boundaries_in_cancer_res{best_res}_win{best_window}.bed",
            ),
        ]

    elif mode == "candidate_gain":
        return os.path.join(
            final_dir,
            f"{test_prefix}_candidate_boundary_gain_in_cancer_res{best_res}_win{best_window}.bed",
        )

    elif mode == "candidate_loss":
        return os.path.join(
            final_dir,
            f"{test_prefix}_candidate_boundary_loss_in_cancer_res{best_res}_win{best_window}.bed",
        )

    elif mode == "candidate_gain_loss":
        return [
            os.path.join(
                final_dir,
                f"{test_prefix}_candidate_boundary_gain_in_cancer_res{best_res}_win{best_window}.bed",
            ),
            os.path.join(
                final_dir,
                f"{test_prefix}_candidate_boundary_loss_in_cancer_res{best_res}_win{best_window}.bed",
            ),
        ]

    else:
        raise ValueError(
            "mode must be shared / candidate / reinforced / attenuated / stable / "
            "trend_reinforced / trend_attenuated / trend_all / "
            "candidate_gain / candidate_loss / candidate_gain_loss"
        )


def read_boundary_bed(boundary_bed, best_res):
    """
    boundary_bed can be:
    1. A single BED path str
    2. Multiple BED paths list[str], such as trend_reinforced + trend_attenuated
    """

    if isinstance(boundary_bed, str):
        boundary_bed_list = [boundary_bed]
    else:
        boundary_bed_list = list(boundary_bed)

    all_anchors = []

    for bed in boundary_bed_list:
        if not os.path.exists(bed):
            raise FileNotFoundError(f"Boundary BED does not exist: {bed}")

        tmp = pd.read_csv(bed, sep="\t", header=None, comment="#")

        if tmp.empty:
            print(f"[WARN] Boundary BED is empty: {bed}")
            continue

        tmp = tmp.iloc[:, :3].copy()
        tmp.columns = ["chrom", "start", "end"]
        tmp["source_boundary_bed"] = bed
        all_anchors.append(tmp)

    if len(all_anchors) == 0:
        raise ValueError(f"No valid boundaries were read: {boundary_bed}")

    anchors = pd.concat(all_anchors, axis=0, ignore_index=True)
    anchors["start"] = anchors["start"].astype(int)
    anchors["end"] = anchors["end"].astype(int)

    # Remove duplicate boundaries
    anchors = anchors.drop_duplicates(subset=["chrom", "start", "end"]).copy()

    anchors["midpoint"] = ((anchors["start"] + anchors["end"]) // 2).astype(int)
    anchors = anchors.sort_values(["chrom", "start", "end"]).reset_index(drop=True)
    anchors["boundary_id"] = np.arange(len(anchors))

    return anchors


def find_anchor_bin_for_boundary(
    sample_df,
    chrom,
    start,
    end,
    midpoint,
    value_col="score_norm",
    best_res=50000,
    anchor_mode="midpoint",
    anchor_expand_bins=0,
):
    sub = sample_df[sample_df["chrom"] == chrom].copy()
    if sub.empty:
        return None, None, np.nan

    if anchor_mode == "midpoint":
        mid_bin_start = (midpoint // best_res) * best_res
        hit = sub[sub["start"] == mid_bin_start]
        if hit.empty:
            return None, None, np.nan
        row = hit.iloc[0]
        return int(row["bin_id"]), int(row["start"]), float(row[value_col])

    if anchor_mode == "local_min":
        search_start = start
        search_end = end
    elif anchor_mode == "local_min_expand":
        search_start = start - anchor_expand_bins * best_res
        search_end = end + anchor_expand_bins * best_res
    else:
        raise ValueError("Invalid ANCHOR_MODE")

    cand = sub[(sub["end"] > search_start) & (sub["start"] < search_end)].copy()
    cand = cand[~cand[value_col].isna()].copy()

    if cand.empty:
        mid_bin_start = (midpoint // best_res) * best_res
        hit = sub[sub["start"] == mid_bin_start]
        if hit.empty:
            return None, None, np.nan
        row = hit.iloc[0]
        return int(row["bin_id"]), int(row["start"]), float(row[value_col])

    min_val = cand[value_col].min()
    min_rows = cand[cand[value_col] == min_val].copy()
    min_rows["bin_mid"] = ((min_rows["start"] + min_rows["end"]) // 2).astype(int)
    min_rows["dist_to_mid"] = np.abs(min_rows["bin_mid"] - midpoint)
    min_rows = min_rows.sort_values(["dist_to_mid", "start"]).reset_index(drop=True)

    row = min_rows.iloc[0]
    return int(row["bin_id"]), int(row["start"]), float(row[value_col])


def extract_anchor_profile_one_sample(
    sample_df,
    anchors_df,
    flank_bins,
    value_col="score_norm",
    best_res=50000,
    anchor_mode="midpoint",
    anchor_expand_bins=0,
    min_valid_frac_per_boundary=0.7,
):
    sample_df = sample_df.sort_values(["chrom", "start"]).reset_index(drop=True)

    offsets = np.arange(-flank_bins, flank_bins + 1)
    value_map = sample_df.set_index("bin_id")[value_col].to_dict()
    chrom_map = sample_df.set_index("bin_id")["chrom"].to_dict()

    mat = []
    kept_boundary_ids = []
    kept_anchor_bin_starts = []
    kept_anchor_scores = []
    skipped = 0

    for _, row in anchors_df.iterrows():
        chrom = row["chrom"]
        start = int(row["start"])
        end = int(row["end"])
        midpoint = int(row["midpoint"])
        boundary_id = int(row["boundary_id"])

        anchor_bin, anchor_bin_start, anchor_score = find_anchor_bin_for_boundary(
            sample_df=sample_df,
            chrom=chrom,
            start=start,
            end=end,
            midpoint=midpoint,
            value_col=value_col,
            best_res=best_res,
            anchor_mode=anchor_mode,
            anchor_expand_bins=anchor_expand_bins,
        )

        if anchor_bin is None:
            skipped += 1
            continue

        vals = []
        for off in offsets:
            bid = anchor_bin + off
            if bid not in value_map or chrom_map[bid] != chrom:
                vals.append(np.nan)
            else:
                vals.append(value_map[bid])

        vals = np.asarray(vals, dtype=float)
        valid_frac = np.mean(~np.isnan(vals))

        if valid_frac < min_valid_frac_per_boundary:
            skipped += 1
            continue

        mat.append(vals)
        kept_boundary_ids.append(boundary_id)
        kept_anchor_bin_starts.append(anchor_bin_start)
        kept_anchor_scores.append(anchor_score)

    if len(mat) == 0:
        return (
            np.empty((0, len(offsets))),
            np.array([], dtype=int),
            np.array([], dtype=int),
            np.array([], dtype=float),
            0,
            skipped,
        )

    mat = np.array(mat, dtype=float)
    return (
        mat,
        np.array(kept_boundary_ids),
        np.array(kept_anchor_bin_starts),
        np.array(kept_anchor_scores),
        len(kept_boundary_ids),
        skipped,
    )


def baseline_correct_profile(profile, x_kb, flank_bp_kb=200):
    profile = np.asarray(profile, dtype=float)
    x_kb = np.asarray(x_kb, dtype=float)

    max_kb = np.nanmax(np.abs(x_kb))
    left_mask = (x_kb >= -max_kb) & (x_kb <= -(max_kb - flank_bp_kb))
    right_mask = (x_kb >= (max_kb - flank_bp_kb)) & (x_kb <= max_kb)
    flank_mask = left_mask | right_mask

    baseline = np.nanmean(profile[flank_mask])
    return profile - baseline, baseline


def baseline_correct_matrix(mat, x_kb, flank_bp_kb=200):
    mat = np.asarray(mat, dtype=float)
    corrected = np.full_like(mat, np.nan, dtype=float)
    baselines = np.full(mat.shape[0], np.nan, dtype=float)

    for i in range(mat.shape[0]):
        corrected[i, :], baselines[i] = baseline_correct_profile(
            mat[i, :], x_kb, flank_bp_kb
        )

    return corrected, baselines


def smooth_signal(y, window=3, method="rolling"):
    y = np.asarray(y, dtype=float)
    if window <= 1:
        return y.copy()
    if window % 2 == 0:
        window += 1
    s = pd.Series(y)
    return s.rolling(window=window, center=True, min_periods=1).mean().values


def read_project_meta(final_dir, label):
    meta_file = os.path.join(final_dir, "best_resolution_samples.tsv")
    if not os.path.exists(meta_file):
        raise FileNotFoundError(f"[{label}] Meta file does not exist: {meta_file}")

    meta = pd.read_csv(meta_file, sep="\t")
    meta["group"] = meta["group"].astype(str)
    meta["sample"] = meta["sample"].astype(str)
    return meta


def evaluate_boundary_quality(boundary_mat, center_idx, neighbor_bins=2):
    arr = np.asarray(boundary_mat, dtype=float)
    if arr.ndim == 1:
        arr = arr[None, :]

    out = []
    for i in range(arr.shape[0]):
        prof = arr[i, :]
        center_val = prof[center_idx]
        left = prof[max(0, center_idx - neighbor_bins) : center_idx]
        right = prof[center_idx + 1 : min(len(prof), center_idx + 1 + neighbor_bins)]
        flank_vals = (
            np.concatenate([left, right])
            if (len(left) + len(right)) > 0
            else np.array([np.nan])
        )
        flank_mean = np.nanmean(flank_vals)
        local_contrast = flank_mean - center_val

        out.append(
            {
                "center_val": center_val,
                "flank_mean": flank_mean,
                "local_contrast": local_contrast,
            }
        )

    return pd.DataFrame(out)


def select_high_confidence_boundaries(
    meta_valid,
    per_sample_kept_boundary_ids,
    per_sample_anchor_bin_starts,
    per_sample_boundary_quality,
    best_res=50000,
    min_group_support_ratio=0.5,
    min_local_contrast=0.05,
    max_anchor_shift_bins=2,
):
    cancer_samples = meta_valid.loc[
        meta_valid["group"].str.lower() == "cancer", "sample"
    ].tolist()
    control_samples = meta_valid.loc[
        meta_valid["group"].str.lower() == "control", "sample"
    ].tolist()

    all_ids = set()
    for s in cancer_samples + control_samples:
        all_ids.update(per_sample_kept_boundary_ids[s].tolist())
    all_ids = sorted(all_ids)

    keep_ids = []
    summary_rows = []

    for bid in all_ids:
        row = {"boundary_id": bid}

        for grp_name, samples in [
            ("cancer", cancer_samples),
            ("control", control_samples),
        ]:
            support = 0
            anchor_starts = []
            contrasts = []

            for s in samples:
                ids = per_sample_kept_boundary_ids[s]
                hit = np.where(ids == bid)[0]
                if len(hit) == 0:
                    continue

                idx = hit[0]
                support += 1
                anchor_starts.append(per_sample_anchor_bin_starts[s][idx])

                qdf = per_sample_boundary_quality[s]
                qhit = qdf[qdf["boundary_id"] == bid]
                if not qhit.empty:
                    contrasts.append(float(qhit["local_contrast"].iloc[0]))

            support_ratio = support / max(len(samples), 1)
            shift_bins = (
                (np.nanmax(anchor_starts) - np.nanmin(anchor_starts)) / best_res
                if len(anchor_starts) > 0
                else np.nan
            )
            mean_contrast = np.nanmean(contrasts) if len(contrasts) > 0 else np.nan

            row[f"{grp_name}_support_ratio"] = support_ratio
            row[f"{grp_name}_anchor_shift_bins"] = shift_bins
            row[f"{grp_name}_mean_local_contrast"] = mean_contrast

        pass_flag = (
            row["cancer_support_ratio"] >= min_group_support_ratio
            and row["control_support_ratio"] >= min_group_support_ratio
            and row["cancer_mean_local_contrast"] >= min_local_contrast
            and row["control_mean_local_contrast"] >= min_local_contrast
            and row["cancer_anchor_shift_bins"] <= max_anchor_shift_bins
            and row["control_anchor_shift_bins"] <= max_anchor_shift_bins
        )

        row["pass_filter"] = pass_flag
        summary_rows.append(row)

        if pass_flag:
            keep_ids.append(bid)

    return sorted(keep_ids), pd.DataFrame(summary_rows)


def rebuild_sample_profiles_using_selected_boundaries(
    meta_valid,
    common_boundary_ids,
    per_sample_kept_boundary_ids,
    per_sample_boundary_mats,
    x_kb,
    label,
):
    rows = []
    qc_rows = []

    for _, row in meta_valid.iterrows():
        sample = row["sample"]
        group = row["group"]

        ids = per_sample_kept_boundary_ids[sample]
        mat = per_sample_boundary_mats[sample]
        id2row = {bid: i for i, bid in enumerate(ids.tolist())}

        selected_rows = [id2row[bid] for bid in common_boundary_ids if bid in id2row]

        if len(selected_rows) == 0:
            print(
                f"[WARN] [{label}] {group}_{sample} has no selected boundary available for the profile"
            )
            continue

        selected_mat = mat[selected_rows, :]
        profile = np.nanmean(selected_mat, axis=0)

        rows.append(
            pd.DataFrame(
                {
                    "project": label,
                    "sample": sample,
                    "group": group,
                    "position_kb": x_kb,
                    "profile": profile,
                }
            )
        )

        qc_rows.append(
            {
                "project": label,
                "sample": sample,
                "group": group,
                "n_selected_boundaries_for_profile": len(selected_rows),
                "n_target_common_boundaries": len(common_boundary_ids),
            }
        )

    if len(rows) == 0:
        return pd.DataFrame(), pd.DataFrame(qc_rows)

    return pd.concat(rows, axis=0, ignore_index=True), pd.DataFrame(qc_rows)


def summarize_group_profiles(sample_profile_df, label):
    if sample_profile_df.empty:
        raise ValueError(
            f"[{label}] sample_profile_df is empty; cannot calculate the group summary"
        )

    group_rows = []

    for grp in ["Cancer", "Control"]:
        sub = sample_profile_df[
            sample_profile_df["group"].str.lower() == grp.lower()
        ].copy()
        if sub.empty:
            print(f"[WARN] [{label}] Missing {grp} profile")
            continue

        pivot = sub.pivot_table(index="sample", columns="position_kb", values="profile")
        pivot = pivot.sort_index(axis=1)

        group_rows.append(
            pd.DataFrame(
                {
                    "project": label,
                    "group": grp,
                    "position_kb": pivot.columns.values.astype(float),
                    "mean_profile": np.nanmean(pivot.values, axis=0),
                    "sem_profile": sem(pivot.values, axis=0),
                    "n_samples": pivot.shape[0],
                }
            )
        )

    if len(group_rows) == 0:
        raise ValueError(f"[{label}] No Cancer/Control group summary was generated")

    return pd.concat(group_rows, axis=0, ignore_index=True)


def build_delta_from_group_summary(group_summary_df, label, x_kb):
    cancer_df = group_summary_df[group_summary_df["group"] == "Cancer"].sort_values(
        "position_kb"
    )
    control_df = group_summary_df[group_summary_df["group"] == "Control"].sort_values(
        "position_kb"
    )

    if cancer_df.empty or control_df.empty:
        raise ValueError(f"[{label}] group_summary is missing Cancer or Control")

    delta_mean = cancer_df["mean_profile"].values - control_df["mean_profile"].values
    delta_sem = np.full(len(delta_mean), np.nan, dtype=float)

    return pd.DataFrame(
        {
            "project": label,
            "position_kb": x_kb,
            "delta_mean": delta_mean,
            "delta_sem": delta_sem,
            "n_boundaries": np.nan,
            "n_cancer_samples": cancer_df["n_samples"].iloc[0],
            "n_control_samples": control_df["n_samples"].iloc[0],
        }
    )


# =========================================================
# 6. Process each project
# =========================================================
def process_one_project(project_dir, label):
    final_dir = os.path.join(
        project_dir,
        "1.multi_res_boundary_analysis",
        f"01_final_res_{BEST_RES}_win_{BEST_WINDOW}",
    )

    meta = read_project_meta(final_dir, label)

    # Each project can use a different boundary mode
    project_boundary_mode = PROJECT_BOUNDARY_MODES.get(label, BOUNDARY_MODE)
    project_strict_filter = PROJECT_STRICT_BOUNDARY_FILTER.get(
        label, STRICT_BOUNDARY_FILTER
    )

    if USE_CUSTOM_BOUNDARY_BED:
        boundary_bed = CUSTOM_BOUNDARY_BED
    else:
        boundary_bed = get_boundary_bed(
            final_dir=final_dir,
            mode=project_boundary_mode,
            best_res=BEST_RES,
            best_window=BEST_WINDOW,
            test_prefix=(
                BRCA_TEST_BOUNDARY_SET_PREFIX if label == "BRCA" else "candidate"
            ),
        )

    print(f"[INFO] [{label}] boundary mode = {project_boundary_mode}")
    print(f"[INFO] [{label}] strict filter = {project_strict_filter}")
    print(f"[INFO] [{label}] boundary BED used = {boundary_bed}")

    anchors = read_boundary_bed(boundary_bed, BEST_RES)

    offsets = np.arange(-FLANK_BINS, FLANK_BINS + 1)
    x_kb = offsets * BEST_RES / 1000.0

    raw_sample_qc = []
    anchor_records = []

    per_sample_boundary_mats = {}
    per_sample_kept_boundary_ids = {}
    per_sample_anchor_bin_starts = {}
    per_sample_boundary_quality = {}

    for _, row in meta.iterrows():
        sample = row["sample"]
        group = row["group"]

        infile = os.path.join(final_dir, f"{group}_{sample}.insulation.tsv")
        if not os.path.exists(infile):
            print(f"[WARN] [{label}] File does not exist; skipping: {infile}")
            continue

        df = pd.read_csv(infile, sep="\t")
        score_col = find_score_col(df, BEST_WINDOW)

        sdf = build_sample_matrix(df, score_col)
        sdf = normalize_score_per_sample(
            sdf,
            center_by_chrom=CENTER_BY_CHROM,
            use_mad_scaling=USE_MAD_SCALING,
            mad_eps=MAD_EPS,
        )

        (
            boundary_mat,
            kept_boundary_ids,
            kept_anchor_bin_starts,
            kept_anchor_scores,
            kept_n,
            skipped_n,
        ) = extract_anchor_profile_one_sample(
            sample_df=sdf,
            anchors_df=anchors,
            flank_bins=FLANK_BINS,
            value_col="score_norm",
            best_res=BEST_RES,
            anchor_mode=ANCHOR_MODE,
            anchor_expand_bins=ANCHOR_EXPAND_BINS,
            min_valid_frac_per_boundary=MIN_VALID_FRAC_PER_BOUNDARY,
        )

        if boundary_mat.size == 0:
            print(
                f"[WARN] [{label}] {group}_{sample} yielded no valid boundary profile"
            )
            continue

        baseline_used = np.nan
        if PROFILE_BASELINE_CORRECTION:
            boundary_mat, baselines = baseline_correct_matrix(
                mat=boundary_mat, x_kb=x_kb, flank_bp_kb=BASELINE_FLANK_KB
            )
            baseline_used = np.nanmean(baselines)

        raw_sample_qc.append(
            {
                "project": label,
                "sample": sample,
                "group": group,
                "boundary_mode": project_boundary_mode,
                "strict_filter": project_strict_filter,
                "n_boundaries_total": len(anchors),
                "n_boundary_kept_before_strict_filter": kept_n,
                "n_boundary_skipped_before_strict_filter": skipped_n,
                "baseline_used": baseline_used,
                "boundary_bed_used": boundary_bed_to_string(boundary_bed),
            }
        )

        anchor_records.append(
            pd.DataFrame(
                {
                    "project": label,
                    "sample": sample,
                    "group": group,
                    "boundary_mode": project_boundary_mode,
                    "boundary_id": kept_boundary_ids,
                    "anchor_bin_start": kept_anchor_bin_starts,
                    "anchor_score_norm": kept_anchor_scores,
                }
            )
        )

        per_sample_boundary_mats[sample] = boundary_mat
        per_sample_kept_boundary_ids[sample] = kept_boundary_ids
        per_sample_anchor_bin_starts[sample] = kept_anchor_bin_starts

        qdf = evaluate_boundary_quality(
            boundary_mat=boundary_mat,
            center_idx=FLANK_BINS,
            neighbor_bins=LOCAL_CONTRAST_NEIGHBOR_BINS,
        )

        qdf["project"] = label
        qdf["sample"] = sample
        qdf["group"] = group
        qdf["boundary_mode"] = project_boundary_mode
        qdf["boundary_id"] = kept_boundary_ids
        qdf["anchor_bin_start"] = kept_anchor_bin_starts
        per_sample_boundary_quality[sample] = qdf.copy()

    meta_valid = meta[meta["sample"].isin(per_sample_boundary_mats.keys())].copy()

    if meta_valid.empty:
        raise ValueError(
            f"[{label}] No valid samples were found; check the insulation files and boundary BED"
        )

    if project_strict_filter:
        common_boundary_ids, boundary_filter_summary_df = (
            select_high_confidence_boundaries(
                meta_valid=meta_valid,
                per_sample_kept_boundary_ids=per_sample_kept_boundary_ids,
                per_sample_anchor_bin_starts=per_sample_anchor_bin_starts,
                per_sample_boundary_quality=per_sample_boundary_quality,
                best_res=BEST_RES,
                min_group_support_ratio=MIN_GROUP_SUPPORT_RATIO,
                min_local_contrast=MIN_LOCAL_CONTRAST,
                max_anchor_shift_bins=MAX_ANCHOR_SHIFT_BINS,
            )
        )
    else:
        common_boundary_ids = sorted(
            set().union(
                *[set(v.tolist()) for v in per_sample_kept_boundary_ids.values()]
            )
        )
        boundary_filter_summary_df = pd.DataFrame(
            {"boundary_id": common_boundary_ids, "pass_filter": True}
        )

    print(
        f"[INFO] [{label}] n selected boundaries for profile = {len(common_boundary_ids)}"
    )

    if len(common_boundary_ids) == 0:
        raise ValueError(
            f"[{label}] No boundaries remained after strict filtering; consider lowering thresholds or disabling strict filtering"
        )

    sample_profile_df, rebuilt_sample_qc_df = (
        rebuild_sample_profiles_using_selected_boundaries(
            meta_valid=meta_valid,
            common_boundary_ids=common_boundary_ids,
            per_sample_kept_boundary_ids=per_sample_kept_boundary_ids,
            per_sample_boundary_mats=per_sample_boundary_mats,
            x_kb=x_kb,
            label=label,
        )
    )

    group_summary_df = summarize_group_profiles(sample_profile_df, label)
    delta_df = build_delta_from_group_summary(group_summary_df, label, x_kb)

    sample_qc_df = pd.DataFrame(raw_sample_qc).merge(
        rebuilt_sample_qc_df, on=["project", "sample", "group"], how="left"
    )

    anchor_info_df = (
        pd.concat(anchor_records, axis=0, ignore_index=True)
        if len(anchor_records) > 0
        else pd.DataFrame()
    )

    boundary_quality_df = pd.concat(
        [per_sample_boundary_quality[s] for s in per_sample_boundary_quality],
        axis=0,
        ignore_index=True,
    )

    boundary_delta_long = pd.DataFrame(
        columns=["project", "boundary_id", "position_kb", "delta_score"]
    )

    boundary_filter_summary_df["project"] = label
    boundary_filter_summary_df["boundary_mode"] = project_boundary_mode
    boundary_filter_summary_df["strict_filter"] = project_strict_filter
    boundary_filter_summary_df["boundary_bed_used"] = boundary_bed_to_string(
        boundary_bed
    )

    return {
        "label": label,
        "x_kb": x_kb,
        "sample_profile_df": sample_profile_df,
        "sample_qc_df": sample_qc_df,
        "group_summary_df": group_summary_df,
        "delta_df": delta_df,
        "boundary_delta_long": boundary_delta_long,
        "anchor_info_df": anchor_info_df,
        "boundary_quality_df": boundary_quality_df,
        "boundary_filter_summary_df": boundary_filter_summary_df,
        "n_cancer_samples": sample_profile_df[
            sample_profile_df["group"].str.lower() == "cancer"
        ]["sample"].nunique(),
        "n_control_samples": sample_profile_df[
            sample_profile_df["group"].str.lower() == "control"
        ]["sample"].nunique(),
        "n_boundaries_total": len(anchors),
        "n_boundaries_used_for_delta": len(common_boundary_ids),
        "boundary_mode": project_boundary_mode,
        "strict_filter": project_strict_filter,
        "boundary_bed_used": boundary_bed_to_string(boundary_bed),
    }


# =========================================================
# 7. Main program
# =========================================================
all_results = []

for project_dir in PROJECT_DIRS:
    label = PROJECT_LABELS.get(project_dir, os.path.basename(project_dir))

    print("=" * 80)
    print(f"[INFO] Processing {label}")
    print("=" * 80)

    result = process_one_project(project_dir, label)
    all_results.append(result)

    print(
        f"[INFO] {label}: "
        f"boundary_mode={result['boundary_mode']}, "
        f"strict_filter={result['strict_filter']}, "
        f"used_for_delta={result['n_boundaries_used_for_delta']}"
    )


# =========================================================
# 8. Save results
# =========================================================
sample_profile_all = pd.concat(
    [x["sample_profile_df"] for x in all_results], axis=0, ignore_index=True
)
sample_qc_all = pd.concat(
    [x["sample_qc_df"] for x in all_results], axis=0, ignore_index=True
)
group_summary_all = pd.concat(
    [x["group_summary_df"] for x in all_results], axis=0, ignore_index=True
)
delta_all = pd.concat([x["delta_df"] for x in all_results], axis=0, ignore_index=True)
anchor_info_all = pd.concat(
    [x["anchor_info_df"] for x in all_results], axis=0, ignore_index=True
)
boundary_quality_all = pd.concat(
    [x["boundary_quality_df"] for x in all_results], axis=0, ignore_index=True
)
boundary_filter_summary_all = pd.concat(
    [x["boundary_filter_summary_df"] for x in all_results], axis=0, ignore_index=True
)

anchor_tag = f"{ANCHOR_MODE}"
if ANCHOR_MODE == "local_min_expand":
    anchor_tag += f"_expand{ANCHOR_EXPAND_BINS}bins"

# BRCA and NSCLC/LAML use different strict filters, so this is named projectSpecific
filter_tag = "projectSpecificFilter"

# Record each project's boundary mode in the filename
project_mode_tag = "_".join(
    [f"{res['label']}-{res['boundary_mode']}" for res in all_results]
)

suffix = f"smoothed{SMOOTH_WINDOW_BINS}bins" if DISPLAY_SMOOTH else "raw"

sample_profile_all.to_csv(
    os.path.join(
        OUTDIR,
        f"sample_level_boundary_profiles_groupmeanDelta_{project_mode_tag}_{anchor_tag}_{filter_tag}.tsv",
    ),
    sep="\t",
    index=False,
)

sample_qc_all.to_csv(
    os.path.join(
        OUTDIR,
        f"sample_level_boundary_profiles_qc_groupmeanDelta_{project_mode_tag}_{anchor_tag}_{filter_tag}.tsv",
    ),
    sep="\t",
    index=False,
)

group_summary_all.to_csv(
    os.path.join(
        OUTDIR,
        f"group_summary_boundary_profiles_groupmeanDelta_{project_mode_tag}_{anchor_tag}_{filter_tag}.tsv",
    ),
    sep="\t",
    index=False,
)

delta_all.to_csv(
    os.path.join(
        OUTDIR,
        f"groupmean_delta_boundary_profiles_{project_mode_tag}_{anchor_tag}_{filter_tag}.tsv",
    ),
    sep="\t",
    index=False,
)

anchor_info_all.to_csv(
    os.path.join(
        OUTDIR,
        f"boundary_anchor_positions_{project_mode_tag}_{anchor_tag}_{filter_tag}.tsv",
    ),
    sep="\t",
    index=False,
)

boundary_quality_all.to_csv(
    os.path.join(
        OUTDIR,
        f"boundary_quality_per_sample_{project_mode_tag}_{anchor_tag}_{filter_tag}.tsv",
    ),
    sep="\t",
    index=False,
)

boundary_filter_summary_all.to_csv(
    os.path.join(
        OUTDIR,
        f"boundary_filter_summary_{project_mode_tag}_{anchor_tag}_{filter_tag}.tsv",
    ),
    sep="\t",
    index=False,
)


# =========================================================
# 9. Figure 1: Cancer vs Control profile
# =========================================================
plt.figure(figsize=(7.0, 5.4))

# Cancer / Control colors for each project
project_colors = {
    "NSCLC": {"Cancer": "#ba4d4e", "Control": "#adbbbf"},
    "BRCA": {"Cancer": "#ec8e24", "Control": "#bac7cd"},
    "LAML": {"Cancer": "#76b04f", "Control": "#d1d9dd"},
}

for res in all_results:
    label = res["label"]
    gdf = res["group_summary_df"]

    # Cancer
    sub_cancer = gdf[gdf["group"] == "Cancer"].sort_values("position_kb")
    if not sub_cancer.empty:
        x = sub_cancer["position_kb"].values
        y = sub_cancer["mean_profile"].values
        y_plot = (
            smooth_signal(y, SMOOTH_WINDOW_BINS, SMOOTH_METHOD) if DISPLAY_SMOOTH else y
        )

        plt.plot(
            x,
            y_plot,
            linestyle="-",
            linewidth=2.0,
            color=project_colors[label]["Cancer"],
            label=f"{label} Cancer",
        )

    # Control
    sub_control = gdf[gdf["group"] == "Control"].sort_values("position_kb")
    if not sub_control.empty:
        x = sub_control["position_kb"].values
        y = sub_control["mean_profile"].values
        y_plot = (
            smooth_signal(y, SMOOTH_WINDOW_BINS, SMOOTH_METHOD) if DISPLAY_SMOOTH else y
        )

        plt.plot(
            x,
            y_plot,
            linestyle="--",
            linewidth=2.0,
            color=project_colors[label]["Control"],
            label=f"{label} Control",
        )

plt.axvline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.8)
plt.axhline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.8)

plt.xlabel("Distance from TAD boundary anchor (kb)", fontsize=12)
plt.ylabel("Chromosome-centered insulation score", fontsize=12)

plt.xlim(-FLANK_BP / 1000, FLANK_BP / 1000)
plt.xticks([-FLANK_BP / 1000, 0, FLANK_BP / 1000])

ax = plt.gca()
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.legend(frameon=False, fontsize=8, loc="best", ncol=2)
plt.tight_layout()

pdf_out = os.path.join(
    OUTDIR,
    f"multi_project_Cancer_vs_Control_boundary_profiles_groupmeanDelta_{project_mode_tag}_{anchor_tag}_{filter_tag}_{suffix}.pdf",
)

png_out = os.path.join(
    OUTDIR,
    f"multi_project_Cancer_vs_Control_boundary_profiles_groupmeanDelta_{project_mode_tag}_{anchor_tag}_{filter_tag}_{suffix}.png",
)

plt.savefig(pdf_out, dpi=300, bbox_inches="tight")
plt.savefig(png_out, dpi=300, bbox_inches="tight")
plt.close()

print(f"[INFO] Saved plot: {pdf_out}")
print(f"[INFO] Saved plot: {png_out}")
print("[INFO] Done.")
