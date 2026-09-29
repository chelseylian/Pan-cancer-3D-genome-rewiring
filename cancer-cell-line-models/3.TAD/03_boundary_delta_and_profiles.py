import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind

# =========================================================
# =========================================================
BASE_DIR = "data/pan_cancer_hic_analysis/pan_cancer_cell_line"

STEP1_OUTDIR = "output/3.TAD/0.insulation_results"

GROUP_FILE = os.path.join(BASE_DIR, "0.analysis/2.tad/cell_group.csv")

BEST_PARAM_FILE = os.path.join(STEP1_OUTDIR, "best_parameter_choice.txt")

OUTDIR = "output/3.TAD/4.pan_cancer_cellline_boundary_delta_and_profiles"
os.makedirs(OUTDIR, exist_ok=True)

# -------------------------
# -------------------------
CONSENSUS_RATIO = 0.5
LOCAL_VALLEY_RADIUS = 1
LOCAL_VALLEY_MODE = "min"  # "min" / "mean"

BIN_RADIUS_BY_RES = {10000: 2, 25000: 2, 50000: 1}

FDR_THRESHOLD = 0.05
MIN_EFFECT_SIZE = 0.2

TEST_BOUNDARY_SET = "candidate"

BOUNDARY_MODE = "reinforced"

# =========================================================
# =========================================================
FLANK_BP = 500000
PLOT_SEM = False

CENTER_BY_CHROM = True
USE_MAD_SCALING = False
MAD_EPS = 1e-6

PROFILE_BASELINE_CORRECTION = True
BASELINE_FLANK_KB = 250

DISPLAY_SMOOTH = True
SMOOTH_WINDOW_BINS = 3
SMOOTH_METHOD = "rolling"

ANCHOR_MODE = "local_min_expand"  # "midpoint" / "local_min" / "local_min_expand"
ANCHOR_EXPAND_BINS = 1

DIFF_TEST_USE_BASELINE_CORRECTED_CENTER = True

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]

# =========================================================
# =========================================================
BOUNDARY_CLASS_COLORS = {
    "reinforced": "#4C72B0",
    "attenuated": "#DD8452",
    "stable": "#C9C9C9",
}

LAST_GROUPS = ["LAML", "MCL", "T-ALL"]

CONTROL_COLOR = "#384B70"
DEFAULT_GROUP_COLOR = "#B8001F"
INDIVIDUAL_ALPHA = 0.25

GROUP_COLORS = {
    "NSCLC": "#b84d4e",
    "BRCA": "#ffee00",
    "OS": "#55b2e4",
    "PRAD": "#9f7856",
    "OV": "#ef7a7c",
    "GBM": "#ea8c24",
    "LAML": "#78b54f",
    "MCL": "#bfd8ae",
    "T-ALL": "#57a374",
}

MAIN_DELTA_PLOT_SEM = False

FIX_LINEPLOT_YLIM = True
LINEPLOT_YMIN = -0.6
LINEPLOT_YMAX = 0.6
LINEPLOT_YTICKS = [-0.6, -0.3, 0, 0.3, 0.6]

USE_GROUP_COLORS_IN_MAIN_DELTA = True


# =========================================================
# =========================================================
def normalize_name(x):
    if pd.isna(x):
        return ""
    x = str(x).strip().upper()
    x = re.sub(r"[^A-Z0-9]", "", x)
    return x


def load_group_file(group_file):
    if not os.path.exists(group_file):
        raise FileNotFoundError(f"Group file not found: {group_file}")

    df = pd.read_csv(group_file)
    expected_cols = {"Cell Line", "Abbreviation"}
    if not expected_cols.issubset(df.columns):
        raise ValueError(
            f"group file must contain columns {expected_cols}，available: {df.columns.tolist()}"
        )

    df = df[["Cell Line", "Abbreviation"]].copy()
    df.columns = ["cell_line_raw", "group"]
    df["cell_line_norm"] = df["cell_line_raw"].map(normalize_name)
    return df


def load_best_parameter(best_file):
    if not os.path.exists(best_file):
        raise FileNotFoundError(f"Best-parameter file not found: {best_file}")

    best_res = None
    best_win = None

    with open(best_file) as f:
        for line in f:
            line = line.strip()
            if line.startswith("BEST_RESOLUTION="):
                best_res = int(line.split("=")[1])
            elif line.startswith("BEST_WINDOW="):
                best_win = int(line.split("=")[1])

    if best_res is None or best_win is None:
        raise ValueError(
            "BEST_RESOLUTION or BEST_WINDOW was not found in best_parameter_choice.txt"
        )

    return best_res, best_win


def get_resolution_result_dir(step1_outdir, resolution):
    res_kb = resolution // 1000
    return os.path.join(step1_outdir, f"{res_kb}kb_results")


def load_matched_meta(step1_outdir, resolution):
    res_dir = get_resolution_result_dir(step1_outdir, resolution)
    meta_file = os.path.join(
        res_dir, "01_cell_line_insulation", "matched_cellline_group_info.tsv"
    )
    if not os.path.exists(meta_file):
        raise FileNotFoundError(f"Matched metadata file not found: {meta_file}")

    meta = pd.read_csv(meta_file, sep="\t")
    return meta


def get_insulation_file(step1_outdir, resolution, cell_line, group, window_bp):
    res_dir = get_resolution_result_dir(step1_outdir, resolution)
    f = os.path.join(
        res_dir,
        "01_cell_line_insulation",
        f"{cell_line}.{group}.res{resolution}.win{window_bp}.insulation.tsv",
    )
    return f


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


def get_group_color(group_name):
    return GROUP_COLORS.get(group_name, DEFAULT_GROUP_COLOR)


def get_group_consensus_boundaries(boundary_tables, ref_bins, samples, ratio=0.5):
    dfs = []
    for s in samples:
        tmp = boundary_tables[s][["bin_id", "is_boundary"]].copy()
        tmp = tmp.rename(columns={"is_boundary": s})
        dfs.append(tmp)

    if len(dfs) == 0:
        out = ref_bins.copy()
        out["boundary_freq"] = 0
        out["consensus"] = False
        return out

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


def build_sample_score_maps(score_tables, samples, value_col="score"):
    sample_score_maps = {}
    sample_chrom_maps = {}

    for s in samples:
        df = score_tables[s].sort_values("bin_id").reset_index(drop=True)
        sample_score_maps[s] = df.set_index("bin_id")[value_col].to_dict()
        sample_chrom_maps[s] = df.set_index("bin_id")["chrom"].to_dict()

    return sample_score_maps, sample_chrom_maps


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


def extract_boundary_bin_values(
    sample_score_maps, sample_chrom_maps, samples, center_bin, center_chrom, radius=2
):
    vals = []

    for s in samples:
        score_map = sample_score_maps[s]
        chrom_map = sample_chrom_maps[s]

        for off in range(-radius, radius + 1):
            bid = center_bin + off
            if bid not in score_map:
                continue
            if chrom_map[bid] != center_chrom:
                continue

            v = score_map[bid]
            if np.isfinite(v):
                vals.append(v)

    return np.array(vals, dtype=float)


def classify_boundary(delta, fdr, min_effect=0.0, fdr_thres=0.05):
    if not np.isfinite(delta) or not np.isfinite(fdr):
        return "stable"

    if fdr < fdr_thres and delta < -min_effect:
        return "reinforced"
    elif fdr < fdr_thres and delta > min_effect:
        return "attenuated"
    else:
        return "stable"


def order_groups_for_plot(groups, last_groups=None):
    if last_groups is None:
        last_groups = []

    groups = list(groups)
    front = [g for g in groups if g not in last_groups]
    tail = [g for g in last_groups if g in groups]
    return sorted(front) + tail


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


def smooth_signal(y, window=3, method="rolling"):
    y = np.asarray(y, dtype=float)

    if window is None or window <= 1:
        return y.copy()

    if window % 2 == 0:
        window += 1

    if method == "rolling":
        s = pd.Series(y)
        y_smooth = s.rolling(window=window, center=True, min_periods=1).mean().values
        return y_smooth
    else:
        raise ValueError("method currently supports only 'rolling'")


def baseline_correct_profile(profile, x_kb, flank_bp_kb=250):
    profile = np.asarray(profile, dtype=float)
    x_kb = np.asarray(x_kb, dtype=float)

    max_kb = np.nanmax(np.abs(x_kb))
    left_mask = (x_kb >= -max_kb) & (x_kb <= -(max_kb - flank_bp_kb))
    right_mask = (x_kb >= (max_kb - flank_bp_kb)) & (x_kb <= max_kb)

    flank_mask = left_mask | right_mask
    baseline = np.nanmean(profile[flank_mask])

    return profile - baseline, baseline


def baseline_correct_matrix(mat, x_kb, flank_bp_kb=250):
    mat = np.asarray(mat, dtype=float)
    corrected = np.full_like(mat, np.nan, dtype=float)
    baselines = np.full(mat.shape[0], np.nan, dtype=float)

    for i in range(mat.shape[0]):
        corrected[i, :], baselines[i] = baseline_correct_profile(
            profile=mat[i, :], x_kb=x_kb, flank_bp_kb=flank_bp_kb
        )
    return corrected, baselines


def find_anchor_bin_for_boundary(
    sample_df,
    chrom,
    start,
    end,
    midpoint,
    value_col="score_norm",
    best_res=50000,
    anchor_mode="local_min_expand",
    anchor_expand_bins=1,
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
        return (
            int(row["bin_id"]),
            int(row["start"]),
            float(row[value_col]) if pd.notna(row[value_col]) else np.nan,
        )

    if anchor_mode == "local_min":
        search_start = start
        search_end = end
    elif anchor_mode == "local_min_expand":
        search_start = start - anchor_expand_bins * best_res
        search_end = end + anchor_expand_bins * best_res
    else:
        raise ValueError(
            "ANCHOR_MODE must be 'midpoint' / 'local_min' / 'local_min_expand'"
        )

    cand = sub[(sub["end"] > search_start) & (sub["start"] < search_end)].copy()

    if cand.empty:
        mid_bin_start = (midpoint // best_res) * best_res
        hit = sub[sub["start"] == mid_bin_start]
        if hit.empty:
            return None, None, np.nan
        row = hit.iloc[0]
        return (
            int(row["bin_id"]),
            int(row["start"]),
            float(row[value_col]) if pd.notna(row[value_col]) else np.nan,
        )

    cand = cand[~cand[value_col].isna()].copy()
    if cand.empty:
        mid_bin_start = (midpoint // best_res) * best_res
        hit = sub[sub["start"] == mid_bin_start]
        if hit.empty:
            return None, None, np.nan
        row = hit.iloc[0]
        return (
            int(row["bin_id"]),
            int(row["start"]),
            float(row[value_col]) if pd.notna(row[value_col]) else np.nan,
        )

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
    anchor_mode="local_min_expand",
    anchor_expand_bins=1,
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
            if bid not in value_map:
                vals.append(np.nan)
                continue
            if chrom_map[bid] != chrom:
                vals.append(np.nan)
                continue
            vals.append(value_map[bid])

        mat.append(vals)
        kept_boundary_ids.append(boundary_id)
        kept_anchor_bin_starts.append(anchor_bin_start)
        kept_anchor_scores.append(anchor_score)

    if len(mat) == 0:
        return (
            np.empty((0, len(offsets))),
            np.full(len(offsets), np.nan),
            np.array([], dtype=int),
            np.array([], dtype=int),
            np.array([], dtype=float),
            0,
            skipped,
        )

    mat = np.array(mat, dtype=float)
    sample_profile = np.nanmean(mat, axis=0)

    return (
        mat,
        sample_profile,
        np.array(kept_boundary_ids, dtype=int),
        np.array(kept_anchor_bin_starts, dtype=int),
        np.array(kept_anchor_scores, dtype=float),
        len(kept_boundary_ids),
        skipped,
    )


def make_anchor_table_from_boundary_df(boundary_df, best_res):
    anchors = boundary_df[["chrom", "start", "end"]].copy().reset_index(drop=True)
    anchors["midpoint"] = ((anchors["start"] + anchors["end"]) // 2).astype(int)
    anchors["mid_bin_start"] = (
        np.floor(anchors["midpoint"] / best_res).astype(int) * best_res
    )
    anchors["mid_bin_end"] = anchors["mid_bin_start"] + best_res
    anchors["mid_bin_mid"] = anchors["mid_bin_start"] + best_res // 2
    anchors["boundary_id"] = np.arange(len(anchors))
    return anchors


def extract_center_bins_from_corrected_mats(
    per_sample_mats, per_sample_ids, samples, boundary_id, flank_bins, bin_radius
):
    vals = []
    center_idx = flank_bins

    for s in samples:
        if s not in per_sample_mats:
            continue

        ids = per_sample_ids[s]
        mat = per_sample_mats[s]

        id2row = {bid: i for i, bid in enumerate(ids.tolist())}
        if boundary_id not in id2row:
            continue

        row_idx = id2row[boundary_id]
        row = mat[row_idx, :]

        left = max(0, center_idx - bin_radius)
        right = min(len(row), center_idx + bin_radius + 1)

        v = row[left:right]
        v = v[np.isfinite(v)]
        if len(v) > 0:
            vals.extend(v.tolist())

    return np.array(vals, dtype=float)


# =========================================================
# =========================================================
BEST_RESOLUTION, BEST_WINDOW = load_best_parameter(BEST_PARAM_FILE)
BIN_RADIUS = BIN_RADIUS_BY_RES.get(BEST_RESOLUTION, 2)
FLANK_BINS = FLANK_BP // BEST_RESOLUTION

print("=" * 100)
print(f"[INFO] BEST_RESOLUTION = {BEST_RESOLUTION}")
print(f"[INFO] BEST_WINDOW     = {BEST_WINDOW}")
print(f"[INFO] BIN_RADIUS      = {BIN_RADIUS}")
print(f"[INFO] FLANK_BINS      = {FLANK_BINS}")
print("=" * 100)

meta = load_matched_meta(STEP1_OUTDIR, BEST_RESOLUTION)
meta = meta.sort_values(["group", "cell_line"]).reset_index(drop=True)

if "Control" not in meta["group"].unique():
    raise ValueError(
        "No Control group was found in matched metadata; group-versus-Control analysis cannot run."
    )

all_groups = sorted(meta["group"].dropna().unique().tolist())
target_groups = [g for g in all_groups if g != "Control"]

print(f"[INFO] groups found: {all_groups}")
print(f"[INFO] target groups for analysis: {target_groups}")

# =========================================================
# =========================================================
sample_tables = {}

for _, row in meta.iterrows():
    cell_line = row["cell_line"]
    group = row["group"]

    infile = get_insulation_file(
        STEP1_OUTDIR, BEST_RESOLUTION, cell_line, group, BEST_WINDOW
    )

    if not os.path.exists(infile):
        raise FileNotFoundError(f"Missing insulation file: {infile}")

    df = pd.read_csv(infile, sep="\t")
    df = df[df["chrom"].isin(CHROMS)].copy()
    sample_tables[cell_line] = df

print(f"[INFO] loaded {len(sample_tables)} sample insulation tables")

# =========================================================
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

ref_sample = meta["cell_line"].iloc[0]
ref_bins = (
    score_tables[ref_sample][["chrom", "start", "end"]].copy().reset_index(drop=True)
)
ref_bins["bin_id"] = np.arange(len(ref_bins))

for sample in meta["cell_line"]:
    score_tables[sample] = score_tables[sample].merge(
        ref_bins, on=["chrom", "start", "end"], how="inner"
    )
    boundary_tables[sample] = boundary_tables[sample].merge(
        ref_bins, on=["chrom", "start", "end"], how="inner"
    )
    strength_tables[sample] = strength_tables[sample].merge(
        ref_bins, on=["chrom", "start", "end"], how="inner"
    )

# =========================================================
# =========================================================
for sample in meta["cell_line"]:
    score_tables[sample] = normalize_score_per_sample(
        score_tables[sample],
        center_by_chrom=CENTER_BY_CHROM,
        use_mad_scaling=USE_MAD_SCALING,
        mad_eps=MAD_EPS,
    )

# =========================================================
# =========================================================
stacked_bar_records = []
all_delta_records = []
all_delta_plot_meta = []

for group_name in target_groups:
    print("\n" + "=" * 100)
    print(f"[ANALYSIS] {group_name} vs Control")
    print("=" * 100)

    group_outdir = os.path.join(OUTDIR, f"{group_name}_vs_Control")
    os.makedirs(group_outdir, exist_ok=True)

    stats_file = os.path.join(
        group_outdir,
        f"{TEST_BOUNDARY_SET}_boundary_statistics_res{BEST_RESOLUTION}_win{BEST_WINDOW}.tsv",
    )

    group_samples = meta.loc[meta["group"] == group_name, "cell_line"].tolist()
    control_samples = meta.loc[meta["group"] == "Control", "cell_line"].tolist()

    if len(group_samples) == 0:
        print(f"[WARN] no samples for {group_name}, skip")
        continue

    print(f"[INFO] group samples ({len(group_samples)}): {group_samples}")
    print(f"[INFO] control samples ({len(control_samples)}): {control_samples}")

    # -----------------------------------------------------
    # -----------------------------------------------------
    control_consensus = get_group_consensus_boundaries(
        boundary_tables, ref_bins, control_samples, ratio=CONSENSUS_RATIO
    )
    group_consensus = get_group_consensus_boundaries(
        boundary_tables, ref_bins, group_samples, ratio=CONSENSUS_RATIO
    )

    control_consensus = control_consensus.rename(
        columns={
            "boundary_freq": "control_boundary_freq",
            "consensus": "control_consensus",
        }
    )
    group_consensus = group_consensus.rename(
        columns={
            "boundary_freq": f"{group_name}_boundary_freq",
            "consensus": f"{group_name}_consensus",
        }
    )

    candidate_boundaries_all = ref_bins.merge(
        control_consensus[["bin_id", "control_boundary_freq", "control_consensus"]],
        on="bin_id",
        how="left",
    ).merge(
        group_consensus[
            ["bin_id", f"{group_name}_boundary_freq", f"{group_name}_consensus"]
        ],
        on="bin_id",
        how="left",
    )

    candidate_boundaries_all["control_boundary_freq"] = candidate_boundaries_all[
        "control_boundary_freq"
    ].fillna(0)
    candidate_boundaries_all[f"{group_name}_boundary_freq"] = candidate_boundaries_all[
        f"{group_name}_boundary_freq"
    ].fillna(0)
    candidate_boundaries_all["control_consensus"] = candidate_boundaries_all[
        "control_consensus"
    ].fillna(False)
    candidate_boundaries_all[f"{group_name}_consensus"] = candidate_boundaries_all[
        f"{group_name}_consensus"
    ].fillna(False)

    # union consensus
    candidate_boundaries_all = candidate_boundaries_all[
        candidate_boundaries_all["control_consensus"]
        | candidate_boundaries_all[f"{group_name}_consensus"]
    ].copy()

    candidate_boundaries_all["recurrence_annotation"] = np.select(
        [
            candidate_boundaries_all["control_consensus"]
            & candidate_boundaries_all[f"{group_name}_consensus"],
            candidate_boundaries_all["control_consensus"]
            & (~candidate_boundaries_all[f"{group_name}_consensus"]),
            (~candidate_boundaries_all["control_consensus"])
            & candidate_boundaries_all[f"{group_name}_consensus"],
        ],
        ["shared", "control_specific", f"{group_name}_specific"],
        default="unknown",
    )

    candidate_boundaries_all = candidate_boundaries_all.sort_values(
        ["chrom", "start"]
    ).reset_index(drop=True)

    union_bed = os.path.join(
        group_outdir,
        f"candidate_union_TAD_boundaries_res{BEST_RESOLUTION}_win{BEST_WINDOW}.bed",
    )
    candidate_boundaries_all[["chrom", "start", "end"]].to_csv(
        union_bed, sep="\t", index=False, header=False
    )

    # shared boundaries
    shared_boundaries = (
        candidate_boundaries_all[
            candidate_boundaries_all["control_consensus"]
            & candidate_boundaries_all[f"{group_name}_consensus"]
        ]
        .copy()
        .reset_index(drop=True)
    )

    shared_bed = os.path.join(
        group_outdir, f"shared_TAD_boundaries_res{BEST_RESOLUTION}_win{BEST_WINDOW}.bed"
    )
    shared_boundaries[["chrom", "start", "end"]].to_csv(
        shared_bed, sep="\t", index=False, header=False
    )

    candidate_bed = os.path.join(
        group_outdir,
        f"candidate_TAD_boundaries_res{BEST_RESOLUTION}_win{BEST_WINDOW}.bed",
    )
    shared_boundaries[["chrom", "start", "end"]].to_csv(
        candidate_bed, sep="\t", index=False, header=False
    )

    # -----------------------------------------------------
    # -----------------------------------------------------
    if TEST_BOUNDARY_SET == "candidate":
        test_boundaries = shared_boundaries.copy()
    else:
        raise ValueError("TEST_BOUNDARY_SET currently supports only 'candidate'")

    print(f"[INFO] TEST_BOUNDARY_SET = {TEST_BOUNDARY_SET}, n = {len(test_boundaries)}")
    if len(test_boundaries) == 0:
        print(f"[WARN] no test boundaries for {group_name}, skip")
        continue

    # -----------------------------------------------------
    # -----------------------------------------------------
    boundary_score_df = test_boundaries[
        [
            "chrom",
            "start",
            "end",
            "bin_id",
            "control_boundary_freq",
            f"{group_name}_boundary_freq",
            "control_consensus",
            f"{group_name}_consensus",
            "recurrence_annotation",
        ]
    ].copy()

    current_samples = control_samples + group_samples
    sample_score_maps_norm, sample_chrom_maps = build_sample_score_maps(
        score_tables, current_samples, value_col="score_norm"
    )

    for s in current_samples:
        vals = []
        print(f"[STEP10] processing sample: {s}")

        for i, (_, row) in enumerate(boundary_score_df.iterrows(), 1):
            v = extract_local_valley_value(
                score_map=sample_score_maps_norm[s],
                chrom_map=sample_chrom_maps[s],
                center_bin=row["bin_id"],
                center_chrom=row["chrom"],
                radius=LOCAL_VALLEY_RADIUS,
                mode=LOCAL_VALLEY_MODE,
            )
            vals.append(v)

            if i % 500 == 0:
                print(
                    f"[STEP10] sample={s}, processed {i}/{len(boundary_score_df)} boundaries"
                )

        boundary_score_df[s] = vals

    print("[STEP10] local valley extraction done.")

    # -----------------------------------------------------
    # -----------------------------------------------------
    test_anchors = make_anchor_table_from_boundary_df(test_boundaries, BEST_RESOLUTION)
    offsets = np.arange(-FLANK_BINS, FLANK_BINS + 1)
    x_kb = offsets * BEST_RESOLUTION / 1000.0

    per_sample_test_boundary_mats = {}
    per_sample_test_boundary_ids = {}
    diff_test_qc = []

    for _, row in meta[meta["cell_line"].isin(current_samples)].iterrows():
        sample = row["cell_line"]
        grp = row["group"]

        sdf = score_tables[sample][
            ["chrom", "start", "end", "bin_id", "score", "score_norm"]
        ].copy()
        sdf = sdf.sort_values(["chrom", "start"]).reset_index(drop=True)

        boundary_mat, _, kept_boundary_ids, _, _, kept_n, skipped_n = (
            extract_anchor_profile_one_sample(
                sample_df=sdf,
                anchors_df=test_anchors,
                flank_bins=FLANK_BINS,
                value_col="score_norm",
                best_res=BEST_RESOLUTION,
                anchor_mode=ANCHOR_MODE,
                anchor_expand_bins=ANCHOR_EXPAND_BINS,
            )
        )

        if boundary_mat.size == 0:
            print(
                f"[WARN] {group_name} sample={sample} failed to extract test boundary profiles"
            )
            continue

        baseline_used = np.nan
        if DIFF_TEST_USE_BASELINE_CORRECTED_CENTER:
            boundary_mat, baselines = baseline_correct_matrix(
                mat=boundary_mat, x_kb=x_kb, flank_bp_kb=BASELINE_FLANK_KB
            )
            baseline_used = np.nanmean(baselines)

        per_sample_test_boundary_mats[sample] = boundary_mat
        per_sample_test_boundary_ids[sample] = kept_boundary_ids

        diff_test_qc.append(
            {
                "sample": sample,
                "group": grp,
                "n_test_boundaries_total": len(test_anchors),
                "n_test_boundary_kept": kept_n,
                "n_test_boundary_skipped": skipped_n,
                "baseline_used": baseline_used,
                "anchor_mode": ANCHOR_MODE,
                "anchor_expand_bins": ANCHOR_EXPAND_BINS,
            }
        )

    if len(diff_test_qc) > 0:
        pd.DataFrame(diff_test_qc).to_csv(
            os.path.join(
                group_outdir, f"diff_test_qc_res{BEST_RESOLUTION}_win{BEST_WINDOW}.tsv"
            ),
            sep="\t",
            index=False,
        )

    # -----------------------------------------------------
    # 9D. t-test
    # -----------------------------------------------------
    pvals = []
    control_means = []
    group_means = []
    delta_vals = []
    n_ctrl_bins = []
    n_grp_bins = []

    for i, (_, row) in enumerate(boundary_score_df.iterrows(), 1):
        center_bin = row["bin_id"]
        center_chrom = row["chrom"]
        boundary_id = i - 1

        if DIFF_TEST_USE_BASELINE_CORRECTED_CENTER:
            ctrl_vals = extract_center_bins_from_corrected_mats(
                per_sample_mats=per_sample_test_boundary_mats,
                per_sample_ids=per_sample_test_boundary_ids,
                samples=control_samples,
                boundary_id=boundary_id,
                flank_bins=FLANK_BINS,
                bin_radius=BIN_RADIUS,
            )

            grp_vals = extract_center_bins_from_corrected_mats(
                per_sample_mats=per_sample_test_boundary_mats,
                per_sample_ids=per_sample_test_boundary_ids,
                samples=group_samples,
                boundary_id=boundary_id,
                flank_bins=FLANK_BINS,
                bin_radius=BIN_RADIUS,
            )
        else:
            ctrl_vals = extract_boundary_bin_values(
                sample_score_maps=sample_score_maps_norm,
                sample_chrom_maps=sample_chrom_maps,
                samples=control_samples,
                center_bin=center_bin,
                center_chrom=center_chrom,
                radius=BIN_RADIUS,
            )

            grp_vals = extract_boundary_bin_values(
                sample_score_maps=sample_score_maps_norm,
                sample_chrom_maps=sample_chrom_maps,
                samples=group_samples,
                center_bin=center_bin,
                center_chrom=center_chrom,
                radius=BIN_RADIUS,
            )

        n_ctrl_bins.append(len(ctrl_vals))
        n_grp_bins.append(len(grp_vals))

        if len(ctrl_vals) == 0 or len(grp_vals) == 0:
            pvals.append(np.nan)
            control_means.append(np.nan)
            group_means.append(np.nan)
            delta_vals.append(np.nan)

            if i % 500 == 0:
                print(f"[STEP11] processed {i}/{len(boundary_score_df)} boundaries")
            continue

        cmean = float(np.nanmean(ctrl_vals))
        gmean = float(np.nanmean(grp_vals))
        delta = gmean - cmean

        control_means.append(cmean)
        group_means.append(gmean)
        delta_vals.append(delta)

        all_vals = np.concatenate([ctrl_vals, grp_vals])
        if np.all(np.isfinite(all_vals)) and np.nanmax(all_vals) == np.nanmin(all_vals):
            pvals.append(1.0)
        else:
            try:
                _, p = ttest_ind(
                    grp_vals, ctrl_vals, equal_var=False, nan_policy="omit"
                )
            except Exception:
                p = np.nan
            pvals.append(p)

        if i % 500 == 0:
            print(f"[STEP11] processed {i}/{len(boundary_score_df)} boundaries")

    suffix_stat = (
        "bc_localbin" if DIFF_TEST_USE_BASELINE_CORRECTED_CENTER else "norm_localbin"
    )

    boundary_score_df["n_control_bins_used"] = n_ctrl_bins
    boundary_score_df["n_group_bins_used"] = n_grp_bins
    boundary_score_df[f"Control_mean_{suffix_stat}"] = control_means
    boundary_score_df[f"{group_name}_mean_{suffix_stat}"] = group_means
    boundary_score_df[f"delta_insulation_{suffix_stat}"] = delta_vals
    boundary_score_df["p_value"] = pvals
    boundary_score_df["FDR"] = bh_fdr(boundary_score_df["p_value"].values)

    # -----------------------------------------------------
    # -----------------------------------------------------
    boundary_score_df["boundary_class"] = [
        classify_boundary(d, f, MIN_EFFECT_SIZE, FDR_THRESHOLD)
        for d, f in zip(
            boundary_score_df[f"delta_insulation_{suffix_stat}"],
            boundary_score_df["FDR"],
        )
    ]

    boundary_score_df["candidate_event_annotation"] = "NA"
    boundary_score_df.loc[
        (boundary_score_df["boundary_class"] == "reinforced")
        & (boundary_score_df["recurrence_annotation"] == f"{group_name}_specific"),
        "candidate_event_annotation",
    ] = "candidate_gain"

    boundary_score_df.loc[
        (boundary_score_df["boundary_class"] == "attenuated")
        & (boundary_score_df["recurrence_annotation"] == "control_specific"),
        "candidate_event_annotation",
    ] = "candidate_loss"

    boundary_score_df.to_csv(stats_file, sep="\t", index=False)
    print(f"[INFO] saved boundary statistics: {stats_file}")

    # -----------------------------------------------------
    # -----------------------------------------------------
    reinforced_df = boundary_score_df[
        boundary_score_df["boundary_class"] == "reinforced"
    ].copy()
    attenuated_df = boundary_score_df[
        boundary_score_df["boundary_class"] == "attenuated"
    ].copy()
    stable_df = boundary_score_df[
        boundary_score_df["boundary_class"] == "stable"
    ].copy()

    reinforced_bed = os.path.join(
        group_outdir,
        f"candidate_reinforced_TAD_boundaries_in_{group_name}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.bed",
    )
    attenuated_bed = os.path.join(
        group_outdir,
        f"candidate_attenuated_TAD_boundaries_in_{group_name}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.bed",
    )
    stable_bed = os.path.join(
        group_outdir,
        f"candidate_stable_TAD_boundaries_res{BEST_RESOLUTION}_win{BEST_WINDOW}.bed",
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

    print(f"[INFO] saved reinforced BED: {reinforced_bed} (n={len(reinforced_df)})")
    print(f"[INFO] saved attenuated BED: {attenuated_bed} (n={len(attenuated_df)})")
    print(f"[INFO] saved stable BED: {stable_bed} (n={len(stable_df)})")

    # -----------------------------------------------------
    # -----------------------------------------------------
    if BOUNDARY_MODE == "shared":
        profile_boundaries = shared_boundaries.copy()
    elif BOUNDARY_MODE == "candidate":
        profile_boundaries = shared_boundaries.copy()
    elif BOUNDARY_MODE == "reinforced":
        profile_boundaries = reinforced_df[["chrom", "start", "end"]].copy()
    elif BOUNDARY_MODE == "attenuated":
        profile_boundaries = attenuated_df[["chrom", "start", "end"]].copy()
    elif BOUNDARY_MODE == "stable":
        profile_boundaries = stable_df[["chrom", "start", "end"]].copy()
    else:
        raise ValueError(
            "BOUNDARY_MODE must be shared / candidate / reinforced / attenuated / stable"
        )

    profile_boundaries = profile_boundaries.sort_values(["chrom", "start"]).reset_index(
        drop=True
    )
    print(
        f"[INFO] profile boundary mode = {BOUNDARY_MODE}, n = {len(profile_boundaries)}"
    )

    if len(profile_boundaries) == 0:
        print(f"[WARN] no profile boundaries for {group_name}, skip profile plots")
        continue

    anchors = make_anchor_table_from_boundary_df(profile_boundaries, BEST_RESOLUTION)
    offsets = np.arange(-FLANK_BINS, FLANK_BINS + 1)
    x_kb = offsets * BEST_RESOLUTION / 1000.0

    # -----------------------------------------------------
    # -----------------------------------------------------
    per_sample_boundary_mats = {}
    per_sample_kept_boundary_ids = {}
    sample_profiles = []
    sample_qc = []
    anchor_records = []

    for _, row in meta[meta["cell_line"].isin(current_samples)].iterrows():
        sample = row["cell_line"]
        grp = row["group"]

        sdf = score_tables[sample][
            ["chrom", "start", "end", "bin_id", "score", "score_norm"]
        ].copy()
        sdf = sdf.sort_values(["chrom", "start"]).reset_index(drop=True)

        (
            boundary_mat,
            profile,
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
            best_res=BEST_RESOLUTION,
            anchor_mode=ANCHOR_MODE,
            anchor_expand_bins=ANCHOR_EXPAND_BINS,
        )

        if boundary_mat.size == 0:
            print(
                f"[WARN] {group_name} sample={sample} failed to extract boundary profile; skipping"
            )
            continue

        baseline_used = np.nan
        if PROFILE_BASELINE_CORRECTION:
            boundary_mat, baselines = baseline_correct_matrix(
                mat=boundary_mat, x_kb=x_kb, flank_bp_kb=BASELINE_FLANK_KB
            )
            profile = np.nanmean(boundary_mat, axis=0)
            baseline_used = np.nanmean(baselines)
        else:
            profile = np.nanmean(boundary_mat, axis=0)

        one = pd.DataFrame(
            {"sample": sample, "group": grp, "position_kb": x_kb, "profile": profile}
        )
        sample_profiles.append(one)

        sample_qc.append(
            {
                "sample": sample,
                "group": grp,
                "n_boundaries_total": len(anchors),
                "n_boundary_kept": kept_n,
                "n_boundary_skipped": skipped_n,
                "baseline_used": baseline_used,
                "anchor_mode": ANCHOR_MODE,
                "anchor_expand_bins": ANCHOR_EXPAND_BINS,
            }
        )

        anchor_df_one = pd.DataFrame(
            {
                "sample": sample,
                "group": grp,
                "boundary_id": kept_boundary_ids,
                "anchor_bin_start": kept_anchor_bin_starts,
                "anchor_score_norm": kept_anchor_scores,
            }
        )
        anchor_records.append(anchor_df_one)

        per_sample_boundary_mats[sample] = boundary_mat
        per_sample_kept_boundary_ids[sample] = kept_boundary_ids

    if len(sample_profiles) == 0:
        print(f"[WARN] {group_name} no valid sample profiles; skipping")
        continue

    sample_profile_df = pd.concat(sample_profiles, axis=0, ignore_index=True)
    sample_qc_df = pd.DataFrame(sample_qc)
    anchor_info_df = (
        pd.concat(anchor_records, axis=0, ignore_index=True)
        if len(anchor_records) > 0
        else pd.DataFrame()
    )

    sample_profile_file = os.path.join(
        group_outdir,
        f"sample_level_boundary_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.tsv",
    )
    sample_qc_file = os.path.join(
        group_outdir,
        f"sample_level_boundary_profiles_qc_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.tsv",
    )
    anchor_info_file = os.path.join(
        group_outdir,
        f"boundary_anchor_positions_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.tsv",
    )

    sample_profile_df.to_csv(sample_profile_file, sep="\t", index=False)
    sample_qc_df.to_csv(sample_qc_file, sep="\t", index=False)
    if not anchor_info_df.empty:
        anchor_info_df.to_csv(anchor_info_file, sep="\t", index=False)

    # -----------------------------------------------------
    # -----------------------------------------------------
    group_rows = []
    for grp in [group_name, "Control"]:
        sub = sample_profile_df[sample_profile_df["group"] == grp].copy()
        if sub.empty:
            continue

        pivot = sub.pivot_table(index="sample", columns="position_kb", values="profile")
        pivot = pivot.sort_index(axis=1)

        group_mean = np.nanmean(pivot.values, axis=0)
        group_sem = sem(pivot.values, axis=0)

        tmp = pd.DataFrame(
            {
                "group": grp,
                "position_kb": pivot.columns.values.astype(float),
                "mean_profile": group_mean,
                "sem_profile": group_sem,
                "n_samples": pivot.shape[0],
            }
        )
        group_rows.append(tmp)

    group_summary_df = pd.concat(group_rows, axis=0, ignore_index=True)

    group_summary_file = os.path.join(
        group_outdir,
        f"group_summary_boundary_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.tsv",
    )
    group_summary_df.to_csv(group_summary_file, sep="\t", index=False)

    # -----------------------------------------------------
    # 9J. average delta insulation score
    # -----------------------------------------------------
    valid_group_samples = [s for s in group_samples if s in per_sample_boundary_mats]
    valid_control_samples = [
        s for s in control_samples if s in per_sample_boundary_mats
    ]

    if len(valid_group_samples) == 0 or len(valid_control_samples) == 0:
        print(f"[WARN] {group_name} not enough valid samples for delta calculation")
        continue

    common_boundary_ids = None
    for sample in valid_group_samples + valid_control_samples:
        ids = set(per_sample_kept_boundary_ids[sample].tolist())
        if common_boundary_ids is None:
            common_boundary_ids = ids
        else:
            common_boundary_ids = common_boundary_ids & ids

    common_boundary_ids = sorted(list(common_boundary_ids))

    if len(common_boundary_ids) == 0:
        print(f"[WARN] {group_name} group/control no jointly available boundaries")
        continue

    def build_group_stack(sample_list):
        mats = []
        for sample in sample_list:
            ids = per_sample_kept_boundary_ids[sample]
            mat = per_sample_boundary_mats[sample]
            id2row = {bid: i for i, bid in enumerate(ids.tolist())}
            selected_rows = [id2row[bid] for bid in common_boundary_ids]
            mat_selected = mat[selected_rows, :]
            mats.append(mat_selected)
        return np.stack(mats, axis=0)  # [n_samples, n_boundaries, n_pos]

    group_stack = build_group_stack(valid_group_samples)
    control_stack = build_group_stack(valid_control_samples)

    group_boundary_mean = np.nanmean(group_stack, axis=0)
    control_boundary_mean = np.nanmean(control_stack, axis=0)

    boundary_delta_mat = group_boundary_mean - control_boundary_mean
    delta_mean = np.nanmean(boundary_delta_mat, axis=0)
    delta_sem = sem(boundary_delta_mat, axis=0)

    delta_df = pd.DataFrame(
        {
            "group": group_name,
            "position_kb": x_kb,
            "delta_mean": delta_mean,
            "delta_sem": delta_sem,
            "n_boundaries": boundary_delta_mat.shape[0],
            "n_group_samples": len(valid_group_samples),
            "n_control_samples": len(valid_control_samples),
            "boundary_mode": BOUNDARY_MODE,
            "anchor_mode": ANCHOR_MODE,
        }
    )

    boundary_delta_long = pd.DataFrame(boundary_delta_mat, columns=x_kb)
    boundary_delta_long["group"] = group_name
    boundary_delta_long["boundary_id"] = common_boundary_ids
    boundary_delta_long = boundary_delta_long.melt(
        id_vars=["group", "boundary_id"],
        var_name="position_kb",
        value_name="delta_score",
    )

    delta_file = os.path.join(
        group_outdir,
        f"average_delta_boundary_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.tsv",
    )
    boundary_delta_file = os.path.join(
        group_outdir,
        f"boundary_level_delta_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.tsv",
    )

    delta_df.to_csv(delta_file, sep="\t", index=False)
    boundary_delta_long.to_csv(boundary_delta_file, sep="\t", index=False)

    all_delta_records.append(delta_df.copy())
    all_delta_plot_meta.append(
        {
            "group": group_name,
            "n_boundaries": len(common_boundary_ids),
            "n_group_samples": len(valid_group_samples),
            "n_control_samples": len(valid_control_samples),
            "color": get_group_color(group_name),
        }
    )

    # -----------------------------------------------------
    # -----------------------------------------------------
    group_color = get_group_color(group_name)

    plt.figure(figsize=(8.0, 6.2))

    for sample in valid_control_samples:
        sub = sample_profile_df[sample_profile_df["sample"] == sample].sort_values(
            "position_kb"
        )
        y = sub["profile"].values
        x = sub["position_kb"].values
        if DISPLAY_SMOOTH:
            y = smooth_signal(y, window=SMOOTH_WINDOW_BINS, method=SMOOTH_METHOD)
        plt.plot(x, y, color=CONTROL_COLOR, alpha=INDIVIDUAL_ALPHA, linewidth=0.8)

    for sample in valid_group_samples:
        sub = sample_profile_df[sample_profile_df["sample"] == sample].sort_values(
            "position_kb"
        )
        y = sub["profile"].values
        x = sub["position_kb"].values
        if DISPLAY_SMOOTH:
            y = smooth_signal(y, window=SMOOTH_WINDOW_BINS, method=SMOOTH_METHOD)
        plt.plot(x, y, color=group_color, alpha=INDIVIDUAL_ALPHA, linewidth=0.8)

    for grp, color, label_txt in [
        ("Control", CONTROL_COLOR, "Control"),
        (group_name, group_color, group_name),
    ]:
        sub = group_summary_df[group_summary_df["group"] == grp].sort_values(
            "position_kb"
        )
        x = sub["position_kb"].values
        y = sub["mean_profile"].values
        ysem = sub["sem_profile"].values

        if DISPLAY_SMOOTH:
            y_plot = smooth_signal(y, window=SMOOTH_WINDOW_BINS, method=SMOOTH_METHOD)
            ysem_plot = smooth_signal(
                ysem, window=SMOOTH_WINDOW_BINS, method=SMOOTH_METHOD
            )
        else:
            y_plot = y
            ysem_plot = ysem

        plt.plot(x, y_plot, color=color, linewidth=2.3, label=f"{label_txt} mean")
        if PLOT_SEM:
            plt.fill_between(
                x,
                y_plot - ysem_plot,
                y_plot + ysem_plot,
                color=color,
                alpha=0.18,
                linewidth=0,
            )

    plt.axvline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.8)
    plt.axhline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.8)

    plt.xlabel("Distance from TAD boundary anchor (kb)", fontsize=11)
    plt.ylabel("Centered insulation profile", fontsize=11)

    plt.xlim(-FLANK_BP / 1000, FLANK_BP / 1000)
    plt.xticks([-FLANK_BP / 1000, 0, FLANK_BP / 1000])
    if FIX_LINEPLOT_YLIM:
        plt.ylim(LINEPLOT_YMIN, LINEPLOT_YMAX)
        plt.yticks(LINEPLOT_YTICKS)

    ax = plt.gca()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.legend(frameon=False, fontsize=9, loc="best")
    plt.tight_layout()

    suffix = f"smoothed{SMOOTH_WINDOW_BINS}bins" if DISPLAY_SMOOTH else "raw"

    pdf_file = os.path.join(
        group_outdir,
        f"{group_name}_vs_Control_boundary_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}_{suffix}.pdf",
    )
    png_file = os.path.join(
        group_outdir,
        f"{group_name}_vs_Control_boundary_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}_{suffix}.png",
    )

    plt.savefig(pdf_file, dpi=300, bbox_inches="tight")
    plt.savefig(png_file, dpi=300, bbox_inches="tight")
    plt.close()

    # -----------------------------------------------------
    # -----------------------------------------------------
    plt.figure(figsize=(6.5, 5.2))

    x = delta_df["position_kb"].values
    y = delta_df["delta_mean"].values
    ysem = delta_df["delta_sem"].values

    if DISPLAY_SMOOTH:
        y_plot = smooth_signal(y, window=SMOOTH_WINDOW_BINS, method=SMOOTH_METHOD)
        ysem_plot = smooth_signal(ysem, window=SMOOTH_WINDOW_BINS, method=SMOOTH_METHOD)
    else:
        y_plot = y
        ysem_plot = ysem

    plt.plot(x, y_plot, color=group_color, linewidth=2.2, label=group_name)

    if PLOT_SEM:
        plt.fill_between(
            x,
            y_plot - ysem_plot,
            y_plot + ysem_plot,
            color=group_color,
            alpha=0.18,
            linewidth=0,
        )

    plt.axvline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.8)
    plt.axhline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.8)

    plt.xlabel("Distance from TAD boundary anchor (kb)", fontsize=11)
    plt.ylabel("Average Δ insulation score", fontsize=11)

    plt.xlim(-FLANK_BP / 1000, FLANK_BP / 1000)
    plt.xticks([-FLANK_BP / 1000, 0, FLANK_BP / 1000])
    if FIX_LINEPLOT_YLIM:
        plt.ylim(LINEPLOT_YMIN, LINEPLOT_YMAX)
        plt.yticks(LINEPLOT_YTICKS)

    ax = plt.gca()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.legend(frameon=False, loc="best", fontsize=9)
    plt.tight_layout()

    delta_pdf = os.path.join(
        group_outdir,
        f"{group_name}_average_delta_boundary_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}_{suffix}.pdf",
    )
    delta_png = os.path.join(
        group_outdir,
        f"{group_name}_average_delta_boundary_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}_{suffix}.png",
    )

    plt.savefig(delta_pdf, dpi=300, bbox_inches="tight")
    plt.savefig(delta_png, dpi=300, bbox_inches="tight")
    plt.close()

    # -----------------------------------------------------
    # 9M. summary
    # -----------------------------------------------------
    summary_txt = os.path.join(group_outdir, f"{TEST_BOUNDARY_SET}_summary.txt")
    with open(summary_txt, "w") as f:
        f.write(f"GROUP={group_name}\n")
        f.write(f"BEST_RESOLUTION={BEST_RESOLUTION}\n")
        f.write(f"BEST_WINDOW={BEST_WINDOW}\n")
        f.write(f"CONSENSUS_RATIO={CONSENSUS_RATIO}\n")
        f.write(f"LOCAL_VALLEY_RADIUS={LOCAL_VALLEY_RADIUS}\n")
        f.write(f"LOCAL_VALLEY_MODE={LOCAL_VALLEY_MODE}\n")
        f.write(f"BIN_RADIUS={BIN_RADIUS}\n")
        f.write(f"FDR_THRESHOLD={FDR_THRESHOLD}\n")
        f.write(f"MIN_EFFECT_SIZE={MIN_EFFECT_SIZE}\n")
        f.write(f"TEST_BOUNDARY_SET={TEST_BOUNDARY_SET}\n")
        f.write(f"BOUNDARY_MODE={BOUNDARY_MODE}\n")
        f.write(f"CENTER_BY_CHROM={CENTER_BY_CHROM}\n")
        f.write(f"USE_MAD_SCALING={USE_MAD_SCALING}\n")
        f.write(f"PROFILE_BASELINE_CORRECTION={PROFILE_BASELINE_CORRECTION}\n")
        f.write(f"BASELINE_FLANK_KB={BASELINE_FLANK_KB}\n")
        f.write(f"ANCHOR_MODE={ANCHOR_MODE}\n")
        f.write(f"ANCHOR_EXPAND_BINS={ANCHOR_EXPAND_BINS}\n")
        f.write(
            f"DIFF_TEST_USE_BASELINE_CORRECTED_CENTER={DIFF_TEST_USE_BASELINE_CORRECTED_CENTER}\n"
        )
        f.write(f"TOTAL_TEST_BOUNDARIES={len(boundary_score_df)}\n")
        f.write(f"PROFILE_BOUNDARIES={len(profile_boundaries)}\n")
        f.write(f"REINFORCED={len(reinforced_df)}\n")
        f.write(f"ATTENUATED={len(attenuated_df)}\n")
        f.write(f"STABLE={len(stable_df)}\n")
        f.write(f"N_CONTROL_SAMPLES={len(valid_control_samples)}\n")
        f.write(f"N_GROUP_SAMPLES={len(valid_group_samples)}\n")
        f.write(f"N_BOUNDARIES_USED_FOR_DELTA={len(common_boundary_ids)}\n")

    stacked_bar_records.append(
        {
            "group": group_name,
            "reinforced": len(reinforced_df),
            "attenuated": len(attenuated_df),
            "stable": len(stable_df),
            "total": len(reinforced_df) + len(attenuated_df) + len(stable_df),
        }
    )

    print("\n" + "-" * 100)
    print(f"[SUMMARY] {group_name} vs Control")
    print(f"Best resolution: {BEST_RESOLUTION}")
    print(f"Best window: {BEST_WINDOW}")
    print(f"Total test boundaries: {len(boundary_score_df)}")
    print(f"Profile boundaries: {len(profile_boundaries)}")
    print(f"Boundaries used for delta: {len(common_boundary_ids)}")
    print(
        f"Reinforced in {group_name}: {len(reinforced_df)} ({len(reinforced_df)/len(boundary_score_df)*100:.2f}%)"
    )
    print(
        f"Attenuated in {group_name}: {len(attenuated_df)} ({len(attenuated_df)/len(boundary_score_df)*100:.2f}%)"
    )
    print(
        f"Stable boundaries: {len(stable_df)} ({len(stable_df)/len(boundary_score_df)*100:.2f}%)"
    )
    print(f"Control samples: {len(valid_control_samples)}")
    print(f"Group samples: {len(valid_group_samples)}")
    print("-" * 100)

# =========================================================
# =========================================================
if len(stacked_bar_records) == 0:
    raise ValueError("No boundary classification results are available for plotting.")

stacked_df = pd.DataFrame(stacked_bar_records)
stacked_df["group"] = stacked_df["group"].astype(str)

plot_order = order_groups_for_plot(
    stacked_df["group"].tolist(), last_groups=LAST_GROUPS
)
stacked_df["plot_order"] = stacked_df["group"].map(
    {g: i for i, g in enumerate(plot_order)}
)
stacked_df = stacked_df.sort_values("plot_order").reset_index(drop=True)

counts_file = os.path.join(OUTDIR, "all_groups_boundary_class_counts.tsv")
stacked_df[["group", "reinforced", "attenuated", "stable", "total"]].to_csv(
    counts_file, sep="\t", index=False
)
print(f"[INFO] saved counts table: {counts_file}")

# -------------------------
# -------------------------
for cls in ["reinforced", "attenuated", "stable"]:
    stacked_df[f"{cls}_percent"] = stacked_df[cls] / stacked_df["total"] * 100

percent_file = os.path.join(OUTDIR, "all_groups_boundary_class_percent.tsv")
stacked_df[
    [
        "group",
        "reinforced",
        "attenuated",
        "stable",
        "total",
        "reinforced_percent",
        "attenuated_percent",
        "stable_percent",
    ]
].to_csv(percent_file, sep="\t", index=False)

print(f"[INFO] saved percent table: {percent_file}")

# -------------------------
# -------------------------
x = np.arange(len(stacked_df))

reinforced_vals = stacked_df["reinforced_percent"].values
attenuated_vals = stacked_df["attenuated_percent"].values
stable_vals = stacked_df["stable_percent"].values

group_labels = stacked_df["group"].tolist()

plt.figure(figsize=(10, 6))

plt.bar(
    x, reinforced_vals, label="Reinforced", color=BOUNDARY_CLASS_COLORS["reinforced"]
)

plt.bar(
    x,
    attenuated_vals,
    bottom=reinforced_vals,
    label="Attenuated",
    color=BOUNDARY_CLASS_COLORS["attenuated"],
)

plt.bar(
    x,
    stable_vals,
    bottom=reinforced_vals + attenuated_vals,
    label="Stable",
    color=BOUNDARY_CLASS_COLORS["stable"],
)

plt.xticks(x, group_labels, rotation=45, ha="right")
plt.ylabel("Percentage of TAD boundaries (%)")
plt.xlabel("Cancer type")
plt.ylim(0, 100)
plt.yticks([0, 25, 50, 75, 100])

plt.title(
    f"TAD boundary changes relative to Control\n"
    f"Best parameter: res={BEST_RESOLUTION}, win={BEST_WINDOW}"
)

ax = plt.gca()
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1))
plt.tight_layout()

stacked_pdf = os.path.join(
    OUTDIR, "all_groups_boundary_class_percent_stacked_barplot.pdf"
)
stacked_png = os.path.join(
    OUTDIR, "all_groups_boundary_class_percent_stacked_barplot.png"
)

plt.savefig(stacked_pdf, dpi=300, bbox_inches="tight")
plt.savefig(stacked_png, dpi=300, bbox_inches="tight")
plt.close()

print(f"[INFO] saved percent stacked barplot: {stacked_pdf}")
print(f"[INFO] saved percent stacked barplot: {stacked_png}")

# =========================================================
# =========================================================
if len(all_delta_records) == 0:
    raise ValueError("No results are available for the pan-cancer delta figure.")

delta_all_df = pd.concat(all_delta_records, axis=0, ignore_index=True)
delta_all_file = os.path.join(
    OUTDIR,
    f"all_groups_average_delta_boundary_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.tsv",
)
delta_all_df.to_csv(delta_all_file, sep="\t", index=False)
print(f"[INFO] saved combined delta table: {delta_all_file}")

plot_order_delta = order_groups_for_plot(
    delta_all_df["group"].dropna().unique().tolist(), last_groups=LAST_GROUPS
)

plt.figure(figsize=(7.2, 5.8))

for group_name in plot_order_delta:
    sub = delta_all_df[delta_all_df["group"] == group_name].sort_values("position_kb")
    if sub.empty:
        continue

    x = sub["position_kb"].values
    y = sub["delta_mean"].values
    ysem = sub["delta_sem"].values

    if DISPLAY_SMOOTH:
        y_plot = smooth_signal(y, window=SMOOTH_WINDOW_BINS, method=SMOOTH_METHOD)
        ysem_plot = smooth_signal(ysem, window=SMOOTH_WINDOW_BINS, method=SMOOTH_METHOD)
    else:
        y_plot = y
        ysem_plot = ysem

    line_color = (
        get_group_color(group_name)
        if USE_GROUP_COLORS_IN_MAIN_DELTA
        else DEFAULT_GROUP_COLOR
    )

    plt.plot(x, y_plot, color=line_color, linewidth=2.2, label=group_name)

    if MAIN_DELTA_PLOT_SEM:
        plt.fill_between(
            x,
            y_plot - ysem_plot,
            y_plot + ysem_plot,
            color=line_color,
            alpha=0.12,
            linewidth=0,
        )

plt.axvline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.8)
plt.axhline(0, color="grey", linestyle="--", linewidth=0.8, alpha=0.8)

plt.xlabel("Distance from TAD boundary anchor (kb)", fontsize=11)
plt.ylabel("Average Δ insulation score", fontsize=11)

plt.xlim(-FLANK_BP / 1000, FLANK_BP / 1000)
plt.xticks([-FLANK_BP / 1000, 0, FLANK_BP / 1000])
if FIX_LINEPLOT_YLIM:
    plt.ylim(LINEPLOT_YMIN, LINEPLOT_YMAX)
    plt.yticks(LINEPLOT_YTICKS)

ax = plt.gca()
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.legend(frameon=False, fontsize=8.5, loc="best", ncol=2)
plt.tight_layout()

suffix = f"smoothed{SMOOTH_WINDOW_BINS}bins" if DISPLAY_SMOOTH else "raw"

pan_delta_pdf = os.path.join(
    OUTDIR,
    f"pan_cancer_average_delta_boundary_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}_{suffix}.pdf",
)
pan_delta_png = os.path.join(
    OUTDIR,
    f"pan_cancer_average_delta_boundary_profiles_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}_{suffix}.png",
)

plt.savefig(pan_delta_pdf, dpi=300, bbox_inches="tight")
plt.savefig(pan_delta_png, dpi=300, bbox_inches="tight")
plt.close()

print(f"[INFO] saved pan-cancer delta plot: {pan_delta_pdf}")
print(f"[INFO] saved pan-cancer delta plot: {pan_delta_png}")

# =========================================================
# =========================================================
main_delta_meta_file = os.path.join(
    OUTDIR,
    f"pan_cancer_delta_plot_metadata_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.tsv",
)
pd.DataFrame(all_delta_plot_meta).to_csv(main_delta_meta_file, sep="\t", index=False)
print(f"[INFO] saved pan-cancer delta metadata: {main_delta_meta_file}")

run_summary = os.path.join(
    OUTDIR,
    f"run_summary_pan_cancer_delta_{BOUNDARY_MODE}_{ANCHOR_MODE}_res{BEST_RESOLUTION}_win{BEST_WINDOW}.txt",
)

with open(run_summary, "w") as f:
    f.write(f"BEST_RESOLUTION={BEST_RESOLUTION}\n")
    f.write(f"BEST_WINDOW={BEST_WINDOW}\n")
    f.write(f"CONSENSUS_RATIO={CONSENSUS_RATIO}\n")
    f.write(f"LOCAL_VALLEY_RADIUS={LOCAL_VALLEY_RADIUS}\n")
    f.write(f"LOCAL_VALLEY_MODE={LOCAL_VALLEY_MODE}\n")
    f.write(f"BIN_RADIUS={BIN_RADIUS}\n")
    f.write(f"FDR_THRESHOLD={FDR_THRESHOLD}\n")
    f.write(f"MIN_EFFECT_SIZE={MIN_EFFECT_SIZE}\n")
    f.write(f"TEST_BOUNDARY_SET={TEST_BOUNDARY_SET}\n")
    f.write(f"BOUNDARY_MODE={BOUNDARY_MODE}\n")
    f.write(f"FLANK_BP={FLANK_BP}\n")
    f.write(f"PLOT_SEM={PLOT_SEM}\n")
    f.write(f"MAIN_DELTA_PLOT_SEM={MAIN_DELTA_PLOT_SEM}\n")
    f.write(f"FIX_LINEPLOT_YLIM={FIX_LINEPLOT_YLIM}\n")
    f.write(f"LINEPLOT_YMIN={LINEPLOT_YMIN}\n")
    f.write(f"LINEPLOT_YMAX={LINEPLOT_YMAX}\n")
    f.write(f"LINEPLOT_YTICKS={LINEPLOT_YTICKS}\n")
    f.write(f"CENTER_BY_CHROM={CENTER_BY_CHROM}\n")
    f.write(f"USE_MAD_SCALING={USE_MAD_SCALING}\n")
    f.write(f"MAD_EPS={MAD_EPS}\n")
    f.write(f"PROFILE_BASELINE_CORRECTION={PROFILE_BASELINE_CORRECTION}\n")
    f.write(f"BASELINE_FLANK_KB={BASELINE_FLANK_KB}\n")
    f.write(f"DISPLAY_SMOOTH={DISPLAY_SMOOTH}\n")
    f.write(f"SMOOTH_WINDOW_BINS={SMOOTH_WINDOW_BINS}\n")
    f.write(f"SMOOTH_METHOD={SMOOTH_METHOD}\n")
    f.write(f"ANCHOR_MODE={ANCHOR_MODE}\n")
    f.write(f"ANCHOR_EXPAND_BINS={ANCHOR_EXPAND_BINS}\n")
    f.write(
        f"DIFF_TEST_USE_BASELINE_CORRECTED_CENTER={DIFF_TEST_USE_BASELINE_CORRECTED_CENTER}\n"
    )
    f.write(f"N_GROUPS_INCLUDED={len(all_delta_plot_meta)}\n")
    f.write("\n")
    for rec in all_delta_plot_meta:
        f.write(
            f"{rec['group']}\t"
            f"n_boundaries={rec['n_boundaries']}\t"
            f"n_group_samples={rec['n_group_samples']}\t"
            f"n_control_samples={rec['n_control_samples']}\t"
            f"color={rec['color']}\n"
        )

print(f"[INFO] saved run summary: {run_summary}")

print("\n" + "=" * 100)
print("[ALL DONE] Pan-cancer boundary analysis finished.")
print(f"Main results saved in: {OUTDIR}")
print("=" * 100)
