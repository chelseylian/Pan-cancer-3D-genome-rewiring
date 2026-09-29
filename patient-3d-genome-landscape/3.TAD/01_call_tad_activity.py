import os
import pandas as pd
import numpy as np

# =========================================================
# 1. Parameters
# =========================================================

# English comment: see the corresponding parameter or operation below.
boundary_statistics_file = "results/patient-3d-genome-landscape/3.TAD/1.multi_res_boundary_analysis/01_final_res_50000_win_250000/candidate_boundary_statistics_res50000_win250000.tsv"

# Output directory
output_dir = "results/patient-3d-genome-landscape/3.TAD/2.tad_activity"

os.makedirs(output_dir, exist_ok=True)

output_prefix = "NSCLC"

reciprocal_overlap_threshold = 0.8

include_boundary_bins = False

# domain Length filtering
min_domain_size = 0
max_domain_size = None


# =========================================================
# 2. Utility functions
# =========================================================


def chrom_sort_key(chrom):
    c = str(chrom).replace("chr", "").replace("CHR", "")

    if c.isdigit():
        return int(c)
    elif c.upper() == "X":
        return 23
    elif c.upper() == "Y":
        return 24
    elif c.upper() in ["M", "MT"]:
        return 25
    else:
        return 100


def normalize_bool_series(s):
    if s.dtype == bool:
        return s

    return (
        s.astype(str)
        .str.lower()
        .map(
            {
                "true": True,
                "false": False,
                "1": True,
                "0": False,
                "yes": True,
                "no": False,
            }
        )
        .fillna(False)
        .astype(bool)
    )


def check_required_columns(df, required_cols):
    missing = [c for c in required_cols if c not in df.columns]

    if len(missing) > 0:
        raise ValueError(
            "Input file is missing required columns: {}\nColumns in current file: {}".format(
                missing, df.columns.tolist()
            )
        )


def build_domains_from_boundaries(boundary_df):
    """
    Build consensus boundaries Build TAD domains。
    """
    boundary_df = boundary_df.copy()

    boundary_df["start"] = pd.to_numeric(boundary_df["start"], errors="coerce")
    boundary_df["end"] = pd.to_numeric(boundary_df["end"], errors="coerce")

    boundary_df = boundary_df.dropna(subset=["chrom", "start", "end"]).copy()
    boundary_df["start"] = boundary_df["start"].astype(int)
    boundary_df["end"] = boundary_df["end"].astype(int)

    boundary_df = boundary_df[boundary_df["end"] > boundary_df["start"]].copy()

    boundary_df["chrom_order"] = boundary_df["chrom"].apply(chrom_sort_key)
    boundary_df = boundary_df.sort_values(["chrom_order", "start", "end"]).reset_index(
        drop=True
    )

    records = []

    for chrom, sub in boundary_df.groupby("chrom", sort=False):
        sub = sub.sort_values(["start", "end"]).reset_index(drop=True)

        if len(sub) < 2:
            continue

        for i in range(len(sub) - 1):
            left = sub.iloc[i]
            right = sub.iloc[i + 1]

            if include_boundary_bins:
                domain_start = int(left["start"])
                domain_end = int(right["end"])
            else:
                domain_start = int(left["end"])
                domain_end = int(right["start"])

            domain_size = domain_end - domain_start

            if domain_size <= 0:
                continue

            if min_domain_size is not None and domain_size < min_domain_size:
                continue

            if max_domain_size is not None and domain_size > max_domain_size:
                continue

            records.append(
                {
                    "chrom": chrom,
                    "start": domain_start,
                    "end": domain_end,
                    "domain_size": domain_size,
                }
            )

    domain_df = pd.DataFrame(records)

    if len(domain_df) > 0:
        domain_df["chrom_order"] = domain_df["chrom"].apply(chrom_sort_key)
        domain_df = (
            domain_df.sort_values(["chrom_order", "start", "end"])
            .drop(columns=["chrom_order"])
            .reset_index(drop=True)
        )

    return domain_df


def interval_overlap(start1, end1, start2, end2):
    return max(0, min(end1, end2) - max(start1, start2))


def find_exact_common_domains(control_domains, cancer_domains):
    """
    English documentation for this operation.
    """
    control_domains = control_domains.copy()
    cancer_domains = cancer_domains.copy()

    control_domains["domain_id"] = (
        control_domains["chrom"].astype(str)
        + ":"
        + control_domains["start"].astype(str)
        + "-"
        + control_domains["end"].astype(str)
    )

    cancer_domains["domain_id"] = (
        cancer_domains["chrom"].astype(str)
        + ":"
        + cancer_domains["start"].astype(str)
        + "-"
        + cancer_domains["end"].astype(str)
    )

    common_ids = set(control_domains["domain_id"]).intersection(
        set(cancer_domains["domain_id"])
    )

    exact_common = control_domains[control_domains["domain_id"].isin(common_ids)].copy()

    if len(exact_common) > 0:
        exact_common["chrom_order"] = exact_common["chrom"].apply(chrom_sort_key)
        exact_common = (
            exact_common.sort_values(["chrom_order", "start", "end"])
            .drop(columns=["chrom_order", "domain_id"])
            .reset_index(drop=True)
        )

    return exact_common


def find_reciprocal_overlap_common_domains(
    control_domains, cancer_domains, threshold=0.8
):
    """
    Find reciprocal overlap common TAD domains。

    Criteria:
        overlap / control_domain_length >= threshold
        overlap / cancer_domain_length >= threshold

    Output BED intervals:
    English documentation for this operation.
    """
    records = []

    control_domains = control_domains.copy()
    cancer_domains = cancer_domains.copy()

    for chrom, control_sub in control_domains.groupby("chrom", sort=False):
        cancer_sub = cancer_domains[cancer_domains["chrom"] == chrom].copy()

        if len(cancer_sub) == 0:
            continue

        cancer_sub = cancer_sub.sort_values(["start", "end"]).reset_index(drop=True)

        for _, ctrl in control_sub.iterrows():
            ctrl_start = int(ctrl["start"])
            ctrl_end = int(ctrl["end"])
            ctrl_len = ctrl_end - ctrl_start

            if ctrl_len <= 0:
                continue

            candidates = cancer_sub[
                (cancer_sub["start"] < ctrl_end) & (cancer_sub["end"] > ctrl_start)
            ].copy()

            if len(candidates) == 0:
                continue

            for _, can in candidates.iterrows():
                can_start = int(can["start"])
                can_end = int(can["end"])
                can_len = can_end - can_start

                if can_len <= 0:
                    continue

                ov = interval_overlap(ctrl_start, ctrl_end, can_start, can_end)

                if ov <= 0:
                    continue

                ctrl_frac = ov / ctrl_len
                can_frac = ov / can_len

                if ctrl_frac >= threshold and can_frac >= threshold:
                    common_start = max(ctrl_start, can_start)
                    common_end = min(ctrl_end, can_end)

                    if common_end > common_start:
                        records.append(
                            {"chrom": chrom, "start": common_start, "end": common_end}
                        )

    out = pd.DataFrame(records)

    if len(out) > 0:
        # Remove duplicates to avoid duplicate common intervals
        out = out.drop_duplicates(["chrom", "start", "end"]).copy()

        out["chrom_order"] = out["chrom"].apply(chrom_sort_key)
        out = (
            out.sort_values(["chrom_order", "start", "end"])
            .drop(columns=["chrom_order"])
            .reset_index(drop=True)
        )

    return out


# =========================================================
# 3. Read candidate boundary statistics
# =========================================================

if not os.path.exists(boundary_statistics_file):
    raise FileNotFoundError(f"Input file not found: {boundary_statistics_file}")

boundary_df = pd.read_csv(boundary_statistics_file, sep="\t")

required_cols = ["chrom", "start", "end", "control_consensus", "cancer_consensus"]

check_required_columns(boundary_df, required_cols)

boundary_df["control_consensus"] = normalize_bool_series(
    boundary_df["control_consensus"]
)

boundary_df["cancer_consensus"] = normalize_bool_series(boundary_df["cancer_consensus"])

boundary_df["start"] = pd.to_numeric(boundary_df["start"], errors="coerce")
boundary_df["end"] = pd.to_numeric(boundary_df["end"], errors="coerce")

boundary_df = boundary_df.dropna(subset=["chrom", "start", "end"]).copy()
boundary_df["start"] = boundary_df["start"].astype(int)
boundary_df["end"] = boundary_df["end"].astype(int)

boundary_df = boundary_df[boundary_df["end"] > boundary_df["start"]].copy()

print("=" * 100)
print("[INFO] Loaded boundary statistics")
print(f"[INFO] File: {boundary_statistics_file}")
print(f"[INFO] Total candidate boundaries: {len(boundary_df)}")
print(f"[INFO] Control consensus boundaries: {boundary_df['control_consensus'].sum()}")
print(f"[INFO] Cancer consensus boundaries : {boundary_df['cancer_consensus'].sum()}")
print("=" * 100)


# =========================================================
# 4. Build control / cancer consensus TAD domains
# =========================================================

control_boundaries = boundary_df[boundary_df["control_consensus"]].copy()

cancer_boundaries = boundary_df[boundary_df["cancer_consensus"]].copy()

control_domains = build_domains_from_boundaries(control_boundaries)
cancer_domains = build_domains_from_boundaries(cancer_boundaries)

print("[INFO] Built consensus TAD domains")
print(f"[INFO] Control TAD domains: {len(control_domains)}")
print(f"[INFO] Cancer TAD domains : {len(cancer_domains)}")


# =========================================================
# 5. exact common TAD domains
# =========================================================

exact_common = find_exact_common_domains(control_domains, cancer_domains)

exact_common_bed = os.path.join(
    output_dir, f"{output_prefix}_common_TAD_domains_exact.bed"
)

if len(exact_common) > 0:
    exact_common[["chrom", "start", "end"]].to_csv(
        exact_common_bed, sep="\t", index=False, header=False
    )
else:
    pd.DataFrame(columns=["chrom", "start", "end"]).to_csv(
        exact_common_bed, sep="\t", index=False, header=False
    )

print(f"[INFO] Saved: {exact_common_bed}")
print(f"[INFO] Exact common TAD domains: {len(exact_common)}")


# =========================================================
# 6. reciprocal overlap common TAD domains
# =========================================================

overlap_common = find_reciprocal_overlap_common_domains(
    control_domains, cancer_domains, threshold=reciprocal_overlap_threshold
)

overlap_common_bed = os.path.join(
    output_dir,
    f"{output_prefix}_common_TAD_domains_reciprocalOverlap{reciprocal_overlap_threshold}.bed",
)

if len(overlap_common) > 0:
    overlap_common[["chrom", "start", "end"]].to_csv(
        overlap_common_bed, sep="\t", index=False, header=False
    )
else:
    pd.DataFrame(columns=["chrom", "start", "end"]).to_csv(
        overlap_common_bed, sep="\t", index=False, header=False
    )

print(f"[INFO] Saved: {overlap_common_bed}")
print(f"[INFO] Reciprocal-overlap common TAD domains: {len(overlap_common)}")


print("\n" + "=" * 100)
print("[DONE] Only two BED files were generated:")
print(exact_common_bed)
print(overlap_common_bed)
print("=" * 100)

# ============================================================================
# Integrated TAD activity analysis
# ============================================================================

"""
Calculate TAD strength in common TAD domains from .cool files.

Input:
    1. BRCA_common_TAD_domains_reciprocalOverlap0.8.bed
    2. cancer group .cool files
    3. control group .cool files

Output:
    1. cancer_tad_strength_in_common_TADs.csv
    2. control_tad_strength_in_common_TADs.csv

Output format:
    chrom,start,end,activity

No header, compatible with downstream scatter-plot code.

TAD strength definition:
    English documentation for this operation.
    English documentation for this operation.

Between-group comparison:
    English documentation for this operation.
    English documentation for this operation.
    English documentation for this operation.
"""

import os
import re
import glob
import numpy as np
import pandas as pd
import cooler

# =========================================================
# 1. Parameters
# =========================================================

# English comment: see the corresponding parameter or operation below.
COMMON_TAD_BED = "results/patient-3d-genome-landscape/3.TAD/2.tad_activity/NSCLC_common_TAD_domains_reciprocalOverlap0.8.bed"

# English comment: see the corresponding parameter or operation below.
CANCER_COOL_DIR = (
    "data/pan_cancer_hic_analysis/3_type_patient/NSCLC/single_sample/cool/cancer"
)

CONTROL_COOL_DIR = (
    "data/pan_cancer_hic_analysis/3_type_patient/NSCLC/single_sample/cool/control"
)

# Output directory
OUTDIR = "results/patient-3d-genome-landscape/3.TAD/2.tad_activity"

os.makedirs(OUTDIR, exist_ok=True)

# Output files
CANCER_OUT = os.path.join(OUTDIR, "cancer_tad_strength_in_common_TADs.csv")

CONTROL_OUT = os.path.join(OUTDIR, "control_tad_strength_in_common_TADs.csv")

# English comment: see the corresponding parameter or operation below.
# English comment: see the corresponding parameter or operation below.
USE_BALANCED = True

# Number of diagonals near the main diagonal to ignore diagonal
# Hi-C The main diagonal signal is usually strong and can affect the mean strength within a domain.
# English comment: see the corresponding parameter or operation below.
IGNORE_DIAGS = 2

# Target resolution.
# English comment: see the corresponding parameter or operation below.
# English comment: see the corresponding parameter or operation below.
TARGET_RESOLUTION = 50000

# English comment: see the corresponding parameter or operation below.
ALLOW_NAN = True

# English comment: see the corresponding parameter or operation below.
# English comment: see the corresponding parameter or operation below.
SAVE_PER_SAMPLE_MATRIX = False


# =========================================================
# 2. Utility functions
# =========================================================


def chrom_sort_key(chrom):
    """
    Natural chromosome sorting.
    """
    c = str(chrom).replace("chr", "").replace("CHR", "")

    if c.isdigit():
        return int(c)
    elif c.upper() == "X":
        return 23
    elif c.upper() == "Y":
        return 24
    elif c.upper() in ["M", "MT"]:
        return 25
    else:
        return 100


def parse_sample_name(cool_path):
    """
    English documentation for this operation.

    For example：
        cancer1_50kb.cool -> cancer1
        cancer1.50kb.cool -> cancer1
        cancer1-50kb.cool -> cancer1
    """
    base = os.path.basename(cool_path)
    base = re.sub(r"\.cool$", "", base)

    m = re.search(r"(.+?)[._-](10|25|40|50|100)kb$", base)
    if m:
        return m.group(1)

    return base


def get_cool_resolution(cool_path):
    """
    English documentation for this operation.
    """
    clr = cooler.Cooler(cool_path)
    return clr.binsize


def collect_cool_files(cool_dir, target_resolution=None):
    """
    English documentation for this operation.
    English documentation for this operation.
    """
    files = sorted(glob.glob(os.path.join(cool_dir, "*.cool")))

    if len(files) == 0:
        raise FileNotFoundError(f"No .cool files found in directory: {cool_dir}")

    selected = []

    for f in files:
        try:
            res = get_cool_resolution(f)
        except Exception as e:
            print(f"[WARNING] Unable to read .cool resolution; skipping: {f}")
            print(f"          Error: {e}")
            continue

        if target_resolution is None or res == target_resolution:
            selected.append(f)

    if len(selected) == 0:
        raise ValueError(f"Input file error: no matching .cool files found: {cool_dir}")

    return selected


def read_common_tad_bed(bed_file):
    """
    Read the common TAD domain BED.
    Requires at least the first three columns:chrom, start, end。
    """
    if not os.path.exists(bed_file):
        raise FileNotFoundError(f"Common TAD BED file not found: {bed_file}")

    df = pd.read_csv(
        bed_file,
        sep="\t",
        header=None,
        usecols=[0, 1, 2],
        names=["chrom", "start", "end"],
    )

    df["start"] = pd.to_numeric(df["start"], errors="coerce")
    df["end"] = pd.to_numeric(df["end"], errors="coerce")

    df = df.dropna(subset=["chrom", "start", "end"]).copy()
    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)

    df = df[df["end"] > df["start"]].copy()

    df["chrom_order"] = df["chrom"].apply(chrom_sort_key)
    df = (
        df.sort_values(["chrom_order", "start", "end"])
        .drop(columns=["chrom_order"])
        .reset_index(drop=True)
    )

    df = df.drop_duplicates(["chrom", "start", "end"]).reset_index(drop=True)

    return df


def matrix_mean_strength(mat, ignore_diags=2):
    """
    English documentation for this operation.

    English documentation for this operation.
    English documentation for this operation.
    """
    if mat is None:
        return np.nan

    mat = np.asarray(mat, dtype=float)

    if mat.ndim != 2:
        return np.nan

    n, m = mat.shape

    if n == 0 or m == 0:
        return np.nan

    if n != m:
        # The fetched region should theoretically be square
        min_n = min(n, m)
        mat = mat[:min_n, :min_n]
        n = min_n

    if n < 2:
        return np.nan

    # English comment: see the corresponding parameter or operation below.
    k = ignore_diags + 1

    if n <= k:
        # English comment: see the corresponding parameter or operation below.
        # fall back to ignoring only the main diagonal.
        k = 1

    rows, cols = np.triu_indices(n, k=k)

    if len(rows) == 0:
        return np.nan

    vals = mat[rows, cols]
    vals = vals[np.isfinite(vals)]

    if len(vals) == 0:
        return np.nan

    return float(np.nanmean(vals))


def calculate_strength_for_one_sample(cool_path, tad_df):
    """
    English documentation for this operation.
    """
    sample = parse_sample_name(cool_path)

    clr = cooler.Cooler(cool_path)

    # Determine whether balanced matrix
    bins_columns = clr.bins().columns
    has_weight = "weight" in bins_columns

    if USE_BALANCED and has_weight:
        balance = True
        print(f"[INFO] {sample}: use balanced matrix")
    else:
        balance = False
        if USE_BALANCED and not has_weight:
            print(f"[WARNING] {sample}: no weight column found, use raw matrix instead")
        else:
            print(f"[INFO] {sample}: use raw matrix")

    mat_selector = clr.matrix(balance=balance, sparse=False)

    chromsizes = clr.chromsizes.to_dict()

    strengths = []

    for _, row in tad_df.iterrows():
        chrom = str(row["chrom"])
        start = int(row["start"])
        end = int(row["end"])

        # Check whether the chromosome exists
        if chrom not in chromsizes:
            strengths.append(np.nan)
            continue

        # Prevent exceeding chromosome length
        chrom_len = int(chromsizes[chrom])
        start2 = max(0, start)
        end2 = min(end, chrom_len)

        if end2 <= start2:
            strengths.append(np.nan)
            continue

        region = f"{chrom}:{start2}-{end2}"

        try:
            mat = mat_selector.fetch(region)
            strength = matrix_mean_strength(mat, ignore_diags=IGNORE_DIAGS)
        except Exception as e:
            print(f"[WARNING] {sample}: failed region {region}, set NaN")
            print(f"          Error: {e}")
            strength = np.nan

        strengths.append(strength)

    return sample, np.array(strengths, dtype=float)


def calculate_group_strength(cool_files, tad_df, group_name):
    """
    English documentation for this operation.

    Returns:
        group_mean_df: chrom/start/end/activity
        per_sample_df: one column per sample
    """
    per_sample = {}

    print("\n" + "=" * 100)
    print(f"[INFO] Calculating TAD strength for group: {group_name}")
    print(f"[INFO] Number of samples: {len(cool_files)}")
    print("=" * 100)

    for cool_path in cool_files:
        sample, vals = calculate_strength_for_one_sample(cool_path, tad_df)
        per_sample[sample] = vals

        n_valid = np.isfinite(vals).sum()
        print(
            f"[INFO] Finished {group_name} sample {sample}: "
            f"valid domains = {n_valid}/{len(vals)}"
        )

    per_sample_df = tad_df[["chrom", "start", "end"]].copy()

    for sample, vals in per_sample.items():
        per_sample_df[sample] = vals

    sample_cols = list(per_sample.keys())

    # Key point:
    # take the mean across samples for each TAD domain,
    # rather than directly pooling contacts from all samples.
    # Thus cancer/control groups can be compared even with different sample counts.
    per_sample_df["activity"] = per_sample_df[sample_cols].mean(axis=1, skipna=True)

    group_mean_df = per_sample_df[["chrom", "start", "end", "activity"]].copy()

    return group_mean_df, per_sample_df


# =========================================================
# 3. Main program
# =========================================================

print("=" * 100)
print("[INFO] Start calculating TAD strength in common TAD domains")
print("=" * 100)

# Read common TAD domains
tad_df = read_common_tad_bed(COMMON_TAD_BED)

print(f"[INFO] Common TAD domains loaded: {len(tad_df)}")
print(f"[INFO] Common TAD BED: {COMMON_TAD_BED}")

if len(tad_df) == 0:
    raise ValueError("common TAD domain BED  is empty; cannot continue.")

# Collect .cool files
cancer_cool_files = collect_cool_files(
    CANCER_COOL_DIR, target_resolution=TARGET_RESOLUTION
)

control_cool_files = collect_cool_files(
    CONTROL_COOL_DIR, target_resolution=TARGET_RESOLUTION
)

print("\n[INFO] Cancer .cool files:")
for f in cancer_cool_files:
    print(f"  {f}")

print("\n[INFO] Control .cool files:")
for f in control_cool_files:
    print(f"  {f}")

# Calculate cancer / control group strength
cancer_strength_df, cancer_per_sample_df = calculate_group_strength(
    cancer_cool_files, tad_df, group_name="Cancer"
)

control_strength_df, control_per_sample_df = calculate_group_strength(
    control_cool_files, tad_df, group_name="Control"
)

# Check that output regions match exactly
same_regions = cancer_strength_df[["chrom", "start", "end"]].equals(
    control_strength_df[["chrom", "start", "end"]]
)

if not same_regions:
    raise ValueError(
        "Cancer and Control output regions do not match; check the common TAD BED."
    )


cancer_strength_df.to_csv(
    CANCER_OUT, sep=",", index=False, header=False, float_format="%.8g"
)

control_strength_df.to_csv(
    CONTROL_OUT, sep=",", index=False, header=False, float_format="%.8g"
)

print("\n" + "=" * 100)
print("[INFO] Final output files saved")
print(f"[INFO] Cancer : {CANCER_OUT}")
print(f"[INFO] Control: {CONTROL_OUT}")
print("=" * 100)

# Optionally output per-sample matrix
if SAVE_PER_SAMPLE_MATRIX:
    cancer_per_sample_out = os.path.join(
        OUTDIR, "cancer_tad_strength_in_common_TADs_per_sample.tsv"
    )

    control_per_sample_out = os.path.join(
        OUTDIR, "control_tad_strength_in_common_TADs_per_sample.tsv"
    )

    cancer_per_sample_df.to_csv(
        cancer_per_sample_out, sep="\t", index=False, float_format="%.8g"
    )

    control_per_sample_df.to_csv(
        control_per_sample_out, sep="\t", index=False, float_format="%.8g"
    )

    print(f"[INFO] Cancer per-sample matrix saved : {cancer_per_sample_out}")
    print(f"[INFO] Control per-sample matrix saved: {control_per_sample_out}")

# Basic QC
print("\n" + "=" * 100)
print("[QC] Output summary")
print(f"[QC] Number of common TAD domains: {len(tad_df)}")
print(f"[QC] Number of cancer samples: {len(cancer_cool_files)}")
print(f"[QC] Number of control samples: {len(control_cool_files)}")

print(
    f"[QC] Cancer valid activity: "
    f"{np.isfinite(cancer_strength_df['activity']).sum()}/{len(cancer_strength_df)}"
)

print(
    f"[QC] Control valid activity: "
    f"{np.isfinite(control_strength_df['activity']).sum()}/{len(control_strength_df)}"
)

print("[DONE]")
print("=" * 100)
