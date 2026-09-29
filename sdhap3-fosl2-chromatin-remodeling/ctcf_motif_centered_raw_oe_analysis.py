#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
============================================================
CTCF motif-restricted ATAC / FOSL2 peak-centered
aggregate Hi-C O/E analysis
============================================================

Functional site groups:

1. ATAC only + CTCF motif
2. FOSL2 only + CTCF motif
3. ATAC + FOSL2 + CTCF motif
4. CTCF motif without ATAC/FOSL2


Groups 1-3:

    CTCF motif criterion:

        motif_center >= functional_region_start
        AND
        motif_center < functional_region_end

    Aggregate center:

        midpoint of the retained functional region


Group 4:

    CTCF motif center does NOT overlap any:

        ATAC-only region
        FOSL2-only region
        ATAC + FOSL2 overlap region

    Aggregate center:

        CTCF motif center


Hi-C:

    resolution = 10 kb
    flank      = ±1 Mb
    matrix     = 201 x 201


Normalization:

    raw Hi-C contacts
        ↓
    chromosome-wise sequencing-depth normalization
        ↓
    replicate merge
        ↓
    chromosome-specific distance-dependent expected
        ↓
    O/E
        ↓
    aggregate across sites


Output:

                                      Control      SDHAP3-OE      OE-Control

ATAC only + CTCF motif                   ▣              ▣              ▣

FOSL2 only + CTCF motif                  ▣              ▣              ▣

ATAC + FOSL2 + CTCF motif                ▣              ▣              ▣

CTCF motif without ATAC/FOSL2            ▣              ▣              ▣

============================================================
"""

# ============================================================
# IMPORT
# ============================================================

import os
import warnings

import numpy as np
import pandas as pd

import cooler
import pybedtools

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

warnings.filterwarnings("ignore")


# ============================================================
# 1. INPUT
# ============================================================


# ------------------------------------------------------------
# Hi-C
#
# Additional replicates can be appended to these lists.
# ------------------------------------------------------------

CONTROL_COOLS = [
    "data/" "sdhap3_multi_omics/sdhap3_ov_hic/" "sample_merge/cool/gcontrol_10kb.cool"
]


OE_COOLS = [
    "data/" "sdhap3_multi_omics/sdhap3_ov_hic/" "sample_merge/cool/ov_10kb.cool"
]


# ============================================================
# FUNCTIONAL PEAK FILES
# ============================================================

ATAC_ONLY_BED = (
    "data/"
    "sdhap3_multi_omics/sdhap3_ov_hic/"
    "0.analysis/3.hic_fosl2/1.APA/"
    "ATAC_gained_only.bed"
)


FOSL2_ONLY_BED = (
    "data/"
    "sdhap3_multi_omics/sdhap3_ov_hic/"
    "0.analysis/3.hic_fosl2/1.APA/"
    "FOSL2_gained_only.bed"
)


BOTH_BED = (
    "data/"
    "sdhap3_multi_omics/sdhap3_ov_hic/"
    "0.analysis/3.hic_fosl2/1.APA/"
    "ATAC_gained_with_FOSL2_overlap.bed"
)


# ============================================================
# CTCF MOTIF BED
#
# At least the first three columns are required:
#
# chr    start    end
#
# For example:
# FIMO results converted to BED format
# ============================================================

CTCF_MOTIF_BED = (
    "data/"
    "sdhap3_multi_omics/sdhap3_ov_hic/"
    "0.analysis/3.hic_fosl2/1.APA/"
    "CTCF_Fimo/motif/CTCF_MA0139.2_FIMO_hg38/"
    "CTCF_MA0139.2_hg38_fimo_p1e-4.bed"
)


# ============================================================
# 2. OUTPUT
# ============================================================

OUTPUT_DIR = (
    "data/"
    "sdhap3_multi_omics/sdhap3_ov_hic/"
    "0.analysis/3.hic_fosl2/1.APA/"
    "12.CTCF_motif_peak_centered_raw_OE"
)


os.makedirs(OUTPUT_DIR, exist_ok=True)


# ============================================================
# 3. PARAMETERS
# ============================================================

BIN_SIZE = 10_000


FLANK = 1_000_000


BIN_EXTEND = FLANK // BIN_SIZE


MATRIX_SIZE = BIN_EXTEND * 2 + 1


MIN_VALID_FRACTION = 0.50


# ------------------------------------------------------------
# Choose whether to merge sites in the same 10-kb Hi-C bin.
#
# False:
# Treat each peak or motif as an independent site.
#
# True:
# Avoid repeated aggregation of identical Hi-C bins.
# ------------------------------------------------------------

COLLAPSE_SAME_HIC_BIN = False


# ============================================================
# COLOR SCALE
# ============================================================

OE_VMIN = 0.8

OE_VMAX = 1.4


DELTA_LIM = 0.5


# ============================================================
# FIGURE
# ============================================================

plt.rcParams["font.family"] = "Arial"


plt.rcParams["font.size"] = 9


GROUP_ORDER = [
    "ATAC only + CTCF motif",
    "FOSL2 only + CTCF motif",
    "ATAC + FOSL2 + CTCF motif",
    "CTCF motif without ATAC/FOSL2",
]


# ============================================================
# 4. LOAD COOLERS
# ============================================================

ctrl_clrs = [cooler.Cooler(x) for x in CONTROL_COOLS]


oe_clrs = [cooler.Cooler(x) for x in OE_COOLS]


all_clrs = ctrl_clrs + oe_clrs


# ============================================================
# 5. RESOLUTION CHECK
# ============================================================

for clr in all_clrs:

    if clr.binsize != BIN_SIZE:

        raise ValueError(
            f"{clr.filename}: " f"resolution={clr.binsize}, " f"expected={BIN_SIZE}"
        )


# ============================================================
# 6. COMMON CHROMOSOMES
# ============================================================

exclude_chroms = {"chrY", "Y", "chrM", "M", "MT"}


common_chroms = set(ctrl_clrs[0].chromnames)


for clr in all_clrs[1:]:

    common_chroms &= set(clr.chromnames)


common_chroms = [
    chrom
    for chrom in ctrl_clrs[0].chromnames
    if (chrom in common_chroms and chrom not in exclude_chroms)
]


valid_chroms = set(common_chroms)


print("\n========================================")

print("Hi-C configuration")

print("========================================")


print("Control samples:", len(ctrl_clrs))


print("OE samples:", len(oe_clrs))


print("Resolution:", BIN_SIZE)


print("Flank:", FLANK)


print("Matrix size:", MATRIX_SIZE, "x", MATRIX_SIZE)


# ============================================================
# 7. CHROMOSOME NAME
# ============================================================


def normalize_chrom(chrom):

    chrom = str(chrom)

    if chrom in valid_chroms:

        return chrom

    if chrom.startswith("chr"):

        x = chrom[3:]

        if x in valid_chroms:

            return x

    else:

        x = "chr" + chrom

        if x in valid_chroms:

            return x

    return None


# ============================================================
# 8. READ BED
# ============================================================


def read_bed(path):

    df = pd.read_csv(path, sep="\t", header=None, comment="#")

    if df.shape[1] < 3:

        raise ValueError(f"{path}: fewer than 3 BED columns")

    df = df.iloc[:, :3].copy()

    df.columns = ["chrom", "start", "end"]

    df["chrom"] = df["chrom"].astype(str).apply(normalize_chrom)

    df["start"] = pd.to_numeric(df["start"], errors="coerce")

    df["end"] = pd.to_numeric(df["end"], errors="coerce")

    df = df.dropna(subset=["chrom", "start", "end"])

    df["start"] = df["start"].astype(int)

    df["end"] = df["end"].astype(int)

    df = df[df["end"] > df["start"]].copy()

    df["center"] = (df["start"] + df["end"]) // 2

    return df.reset_index(drop=True)


# ============================================================
# 9. LOAD ORIGINAL FUNCTIONAL SITES
# ============================================================

atac_original = read_bed(ATAC_ONLY_BED)


fosl2_original = read_bed(FOSL2_ONLY_BED)


both_original = read_bed(BOTH_BED)


ctcf_motifs = read_bed(CTCF_MOTIF_BED)


print("\n========================================")

print("Original sites")

print("========================================")


print("ATAC only:", len(atac_original))


print("FOSL2 only:", len(fosl2_original))


print("ATAC + FOSL2:", len(both_original))


print("CTCF motifs:", len(ctcf_motifs))


# ============================================================
# 10. FILTER FUNCTIONAL REGIONS BY CTCF MOTIF CENTER
#
# Criterion:
#
# region_start <= motif_center < region_end
#
# ============================================================


def filter_regions_by_motif_center(regions_df, motif_df):

    regions = regions_df.copy()

    regions["region_idx"] = np.arange(len(regions))

    # --------------------------------------------------------
    # motif center -> 1 bp interval
    # --------------------------------------------------------

    motif_centers = pd.DataFrame(
        {
            "chrom": motif_df["chrom"],
            "start": motif_df["center"],
            "end": motif_df["center"] + 1,
        }
    )

    region_bt = pybedtools.BedTool.from_dataframe(
        regions[["chrom", "start", "end", "region_idx"]]
    )

    motif_bt = pybedtools.BedTool.from_dataframe(
        motif_centers[["chrom", "start", "end"]]
    )

    overlap = region_bt.intersect(motif_bt, wa=True, u=True)

    if len(overlap) == 0:

        return regions.iloc[0:0].drop(columns=["region_idx"])

    overlap_df = overlap.to_dataframe(names=["chrom", "start", "end", "region_idx"])

    matched_idx = (
        pd.to_numeric(overlap_df["region_idx"], errors="coerce")
        .dropna()
        .astype(int)
        .unique()
    )

    filtered = regions[regions["region_idx"].isin(matched_idx)].copy()

    filtered = filtered.drop(columns=["region_idx"])

    filtered = filtered.reset_index(drop=True)

    return filtered


# ============================================================
# 11. APPLY CTCF MOTIF FILTER
# ============================================================

atac_ctcf = filter_regions_by_motif_center(atac_original, ctcf_motifs)


fosl2_ctcf = filter_regions_by_motif_center(fosl2_original, ctcf_motifs)


both_ctcf = filter_regions_by_motif_center(both_original, ctcf_motifs)


# ============================================================
# 12. DEFINE CTCF-ONLY GROUP
#
# Keep CTCF motifs whose motif center does NOT overlap:
#
#   ATAC-only regions
#   FOSL2-only regions
#   ATAC+FOSL2 regions
#
# Aggregate center = CTCF motif center
# ============================================================


def filter_ctcf_without_functional_peaks(motif_df, peak_dfs):

    motifs = motif_df.copy()

    motifs["motif_idx"] = np.arange(len(motifs))

    # --------------------------------------------------------
    # motif center represented as 1-bp interval
    # --------------------------------------------------------

    motif_centers = pd.DataFrame(
        {
            "chrom": motifs["chrom"],
            "start": motifs["center"],
            "end": motifs["center"] + 1,
            "motif_idx": motifs["motif_idx"],
        }
    )

    # --------------------------------------------------------
    # Merge all functional regions
    # --------------------------------------------------------

    functional_regions = pd.concat(
        [x[["chrom", "start", "end"]] for x in peak_dfs], ignore_index=True
    )

    functional_regions = functional_regions.drop_duplicates().reset_index(drop=True)

    motif_bt = pybedtools.BedTool.from_dataframe(
        motif_centers[["chrom", "start", "end", "motif_idx"]]
    )

    functional_bt = pybedtools.BedTool.from_dataframe(
        functional_regions[["chrom", "start", "end"]]
    )

    # --------------------------------------------------------
    # -v:
    #
    # Keep entries in motif center BED that have NO overlap
    # with any functional peak.
    # --------------------------------------------------------

    non_overlap = motif_bt.intersect(functional_bt, v=True)

    if len(non_overlap) == 0:

        return motifs.iloc[0:0].drop(columns=["motif_idx"])

    non_overlap_df = non_overlap.to_dataframe(
        names=["chrom", "start", "end", "motif_idx"]
    )

    keep_idx = (
        pd.to_numeric(non_overlap_df["motif_idx"], errors="coerce")
        .dropna()
        .astype(int)
        .unique()
    )

    filtered = motifs[motifs["motif_idx"].isin(keep_idx)].copy()

    filtered = filtered.drop(columns=["motif_idx"])

    filtered = filtered.reset_index(drop=True)

    return filtered


ctcf_no_atac_fosl2 = filter_ctcf_without_functional_peaks(
    ctcf_motifs, [atac_original, fosl2_original, both_original]
)


print("\nCTCF motif without ATAC/FOSL2:", len(ctcf_no_atac_fosl2))


# ============================================================
# 13. ADD Hi-C CENTER BIN
# ============================================================


def prepare_functional_sites(df, prefix):

    x = df.copy()

    # --------------------------------------------------------
    # For groups 1-3:
    # center = functional peak center
    #
    # For CTCF-only:
    # df itself is CTCF motif BED,
    # so this is naturally motif center
    # --------------------------------------------------------

    x["center"] = (x["start"] + x["end"]) // 2

    x["hic_bin"] = x["center"] // BIN_SIZE

    if COLLAPSE_SAME_HIC_BIN:

        x = x.sort_values(["chrom", "center"]).drop_duplicates(
            subset=["chrom", "hic_bin"]
        )

    x = x.reset_index(drop=True)

    x["site_id"] = [f"{prefix}_{i+1}" for i in range(len(x))]

    return x


atac_ctcf = prepare_functional_sites(atac_ctcf, "ATAC_CTCF")


fosl2_ctcf = prepare_functional_sites(fosl2_ctcf, "FOSL2_CTCF")


both_ctcf = prepare_functional_sites(both_ctcf, "BOTH_CTCF")


ctcf_no_atac_fosl2 = prepare_functional_sites(ctcf_no_atac_fosl2, "CTCF_NO_ATAC_FOSL2")


peak_groups = {
    "ATAC only + CTCF motif": atac_ctcf,
    "FOSL2 only + CTCF motif": fosl2_ctcf,
    "ATAC + FOSL2 + CTCF motif": both_ctcf,
    "CTCF motif without ATAC/FOSL2": ctcf_no_atac_fosl2,
}


# ============================================================
# 14. FILTER SUMMARY
# ============================================================

filter_summary = pd.DataFrame(
    {
        "Group": [
            "ATAC only",
            "FOSL2 only",
            "ATAC + FOSL2",
            "CTCF motif without ATAC/FOSL2",
        ],
        "Original_sites": [
            len(atac_original),
            len(fosl2_original),
            len(both_original),
            len(ctcf_motifs),
        ],
        "Retained_sites": [
            len(atac_ctcf),
            len(fosl2_ctcf),
            len(both_ctcf),
            len(ctcf_no_atac_fosl2),
        ],
    }
)


filter_summary["Retained_fraction"] = (
    filter_summary["Retained_sites"] / filter_summary["Original_sites"]
)


print("\n========================================")

print("CTCF motif filtering")

print("========================================")


print(filter_summary.to_string(index=False))


filter_summary.to_csv(
    os.path.join(OUTPUT_DIR, "CTCF_motif_filter_summary.csv"), index=False
)


# ============================================================
# 15. SAVE RETAINED SITE BED FILES
# ============================================================

for group in GROUP_ORDER:

    safe = group.replace(" ", "_").replace("+", "plus").replace("/", "_")

    peak_groups[group][["chrom", "start", "end"]].to_csv(
        os.path.join(OUTPUT_DIR, f"{safe}.bed"), sep="\t", header=False, index=False
    )


# ============================================================
# 16. GET CHROMOSOME RAW PIXELS
# ============================================================


def get_chrom_bin_range(clr, chrom):

    chrom_offset = clr.offset(chrom)

    chrom_nbins = int(np.ceil(clr.chromsizes[chrom] / BIN_SIZE))

    return (chrom_offset, chrom_offset + chrom_nbins)


def get_raw_chrom_pixels(clr, chrom):

    bin_start, bin_end = get_chrom_bin_range(clr, chrom)

    pixels = clr.pixels()[:]

    mask = (
        (pixels["bin1_id"] >= bin_start)
        & (pixels["bin1_id"] < bin_end)
        & (pixels["bin2_id"] >= bin_start)
        & (pixels["bin2_id"] < bin_end)
    )

    pixels = pixels.loc[mask, ["bin1_id", "bin2_id", "count"]].copy()

    pixels["i"] = pixels["bin1_id"] - bin_start

    pixels["j"] = pixels["bin2_id"] - bin_start

    pixels["distance"] = pixels["j"] - pixels["i"]

    return pixels


# ============================================================
# 17. CHROMOSOME CONTACT DEPTH
# ============================================================


def chromosome_contact_depth(clr, chrom):

    pixels = get_raw_chrom_pixels(clr, chrom)

    return float(pixels["count"].sum())


# ============================================================
# 18. DEPTH NORMALIZATION
# ============================================================


def calculate_depth_scales(chrom):

    reference_depth = chromosome_contact_depth(ctrl_clrs[0], chrom)

    if reference_depth <= 0:

        raise RuntimeError(f"{chrom}: reference depth = 0")

    ctrl_scales = []

    for clr in ctrl_clrs:

        depth = chromosome_contact_depth(clr, chrom)

        if depth <= 0:

            raise RuntimeError(f"{clr.filename} {chrom}: depth = {depth}")

        ctrl_scales.append(reference_depth / depth)

    oe_scales = []

    for clr in oe_clrs:

        depth = chromosome_contact_depth(clr, chrom)

        if depth <= 0:

            raise RuntimeError(f"{clr.filename} {chrom}: depth = {depth}")

        oe_scales.append(reference_depth / depth)

    return (reference_depth, ctrl_scales, oe_scales)


# ============================================================
# 19. EXPECTED BY GENOMIC DISTANCE
# ============================================================


def expected_for_condition(clrs, scales, chrom, max_distance):

    chrom_size = int(min([clr.chromsizes[chrom] for clr in clrs]))

    n_bins = int(np.ceil(chrom_size / BIN_SIZE))

    combined_sum = np.zeros(max_distance + 1, dtype=float)

    for clr, scale in zip(clrs, scales):

        pixels = get_raw_chrom_pixels(clr, chrom)

        pixels = pixels[
            (pixels["distance"] >= 0) & (pixels["distance"] <= max_distance)
        ]

        grouped = pixels.groupby("distance")["count"].sum()

        for distance, count in grouped.items():

            combined_sum[int(distance)] += float(count) * scale

    expected = np.full(max_distance + 1, np.nan, dtype=float)

    for d in range(max_distance + 1):

        n_pairs = n_bins - d

        if n_pairs > 0:

            expected[d] = combined_sum[d] / n_pairs

    return expected


# ============================================================
# 20. BUILD LOCAL EXPECTED MATRIX
# ============================================================


def build_local_expected_matrix(expected):

    idx = np.arange(MATRIX_SIZE)

    distance = np.abs(idx[:, None] - idx[None, :])

    return expected[distance]


# ============================================================
# 21. PRE-CALCULATE CHROMOSOME INFO
# ============================================================

MAX_LOCAL_DISTANCE = MATRIX_SIZE - 1


chrom_info = {}


print("\n========================================")

print("Calculating depth normalization and expected")

print("========================================")


for chrom in common_chroms:

    print(chrom)

    reference_depth, ctrl_scales, oe_scales = calculate_depth_scales(chrom)

    ctrl_expected = expected_for_condition(
        ctrl_clrs, ctrl_scales, chrom, MAX_LOCAL_DISTANCE
    )

    oe_expected = expected_for_condition(oe_clrs, oe_scales, chrom, MAX_LOCAL_DISTANCE)

    chrom_info[chrom] = {
        "reference_depth": reference_depth,
        "ctrl_scales": ctrl_scales,
        "oe_scales": oe_scales,
        "ctrl_expected_matrix": build_local_expected_matrix(ctrl_expected),
        "oe_expected_matrix": build_local_expected_matrix(oe_expected),
    }


# ============================================================
# 22. RAW LOCAL MATRIX
# ============================================================


def fetch_raw_local_matrix(clr, chrom, center_bin):

    chrom_size = int(clr.chromsizes[chrom])

    chrom_nbins = int(np.ceil(chrom_size / BIN_SIZE))

    start_bin = center_bin - BIN_EXTEND

    end_bin = center_bin + BIN_EXTEND + 1

    if start_bin < 0:

        return None

    if end_bin > chrom_nbins:

        return None

    start_bp = start_bin * BIN_SIZE

    end_bp = min(end_bin * BIN_SIZE, chrom_size)

    region = (chrom, start_bp, end_bp)

    matrix = clr.matrix(balance=False).fetch(region)

    matrix = np.asarray(matrix, dtype=float)

    if matrix.shape != (MATRIX_SIZE, MATRIX_SIZE):

        return None

    return matrix


# ============================================================
# 23. MERGE NORMALIZED REPLICATE MATRICES
# ============================================================


def merged_local_observed(clrs, scales, chrom, center_bin):

    merged = np.zeros((MATRIX_SIZE, MATRIX_SIZE), dtype=float)

    for clr, scale in zip(clrs, scales):

        matrix = fetch_raw_local_matrix(clr, chrom, center_bin)

        if matrix is None:

            return None

        merged += matrix * scale

    return merged


# ============================================================
# 24. SITE-SPECIFIC O/E
# ============================================================


def extract_site_oe(chrom, center_bin):

    info = chrom_info[chrom]

    ctrl_observed = merged_local_observed(
        ctrl_clrs, info["ctrl_scales"], chrom, center_bin
    )

    oe_observed = merged_local_observed(oe_clrs, info["oe_scales"], chrom, center_bin)

    if ctrl_observed is None or oe_observed is None:

        return None

    with np.errstate(divide="ignore", invalid="ignore"):

        ctrl_oe = ctrl_observed / info["ctrl_expected_matrix"]

        oe_oe = oe_observed / info["oe_expected_matrix"]

    ctrl_oe[~np.isfinite(ctrl_oe)] = np.nan

    oe_oe[~np.isfinite(oe_oe)] = np.nan

    return (ctrl_oe, oe_oe)


# ============================================================
# 25. AGGREGATE ONE GROUP
# ============================================================


def aggregate_group(sites_df, group_name):

    print("\n========================================")

    print("Aggregate:", group_name)

    print("Input sites:", len(sites_df))

    ctrl_sum = np.zeros((MATRIX_SIZE, MATRIX_SIZE), dtype=float)

    oe_sum = np.zeros((MATRIX_SIZE, MATRIX_SIZE), dtype=float)

    ctrl_count = np.zeros((MATRIX_SIZE, MATRIX_SIZE), dtype=float)

    oe_count = np.zeros((MATRIX_SIZE, MATRIX_SIZE), dtype=float)

    valid_site_ids = []

    for _, site in sites_df.iterrows():

        chrom = site["chrom"]

        center_bin = int(site["hic_bin"])

        result = extract_site_oe(chrom, center_bin)

        if result is None:

            continue

        ctrl_oe, oe_oe = result

        ctrl_fraction = np.mean(np.isfinite(ctrl_oe))

        oe_fraction = np.mean(np.isfinite(oe_oe))

        if ctrl_fraction < MIN_VALID_FRACTION or oe_fraction < MIN_VALID_FRACTION:

            continue

        ctrl_mask = np.isfinite(ctrl_oe)

        ctrl_sum[ctrl_mask] += ctrl_oe[ctrl_mask]

        ctrl_count[ctrl_mask] += 1

        oe_mask = np.isfinite(oe_oe)

        oe_sum[oe_mask] += oe_oe[oe_mask]

        oe_count[oe_mask] += 1

        valid_site_ids.append(site["site_id"])

    ctrl_mean = np.full((MATRIX_SIZE, MATRIX_SIZE), np.nan)

    oe_mean = np.full((MATRIX_SIZE, MATRIX_SIZE), np.nan)

    valid_ctrl_pixels = ctrl_count > 0

    valid_oe_pixels = oe_count > 0

    ctrl_mean[valid_ctrl_pixels] = (
        ctrl_sum[valid_ctrl_pixels] / ctrl_count[valid_ctrl_pixels]
    )

    oe_mean[valid_oe_pixels] = oe_sum[valid_oe_pixels] / oe_count[valid_oe_pixels]

    diff_mean = oe_mean - ctrl_mean

    valid_sites = sites_df[sites_df["site_id"].isin(valid_site_ids)].copy()

    print("Valid sites:", len(valid_sites))

    return {
        "input_n": len(sites_df),
        "valid_n": len(valid_sites),
        "valid_sites": valid_sites,
        "ctrl_mean": ctrl_mean,
        "oe_mean": oe_mean,
        "diff_mean": diff_mean,
    }


# ============================================================
# 26. RUN
# ============================================================

results = {}


for group in GROUP_ORDER:

    results[group] = aggregate_group(peak_groups[group], group)


# ============================================================
# 27. SAVE VALID SITES
# ============================================================

for group in GROUP_ORDER:

    safe = group.replace(" ", "_").replace("+", "plus").replace("/", "_")

    results[group]["valid_sites"].to_csv(
        os.path.join(OUTPUT_DIR, f"{safe}_valid_sites.tsv"), sep="\t", index=False
    )


# ============================================================
# 28. PLOT
# ============================================================

extent = [-FLANK / 1e6, FLANK / 1e6, FLANK / 1e6, -FLANK / 1e6]


fig, axes = plt.subplots(4, 3, figsize=(8.8, 10.5))


diff_norm = TwoSlopeNorm(vmin=-DELTA_LIM, vcenter=0, vmax=DELTA_LIM)


for row, group in enumerate(GROUP_ORDER):

    result = results[group]

    im1 = axes[row, 0].imshow(
        result["ctrl_mean"],
        cmap="jet",
        vmin=OE_VMIN,
        vmax=OE_VMAX,
        extent=extent,
        interpolation="nearest",
        aspect="equal",
    )

    im2 = axes[row, 1].imshow(
        result["oe_mean"],
        cmap="jet",
        vmin=OE_VMIN,
        vmax=OE_VMAX,
        extent=extent,
        interpolation="nearest",
        aspect="equal",
    )

    im3 = axes[row, 2].imshow(
        result["diff_mean"],
        cmap="RdBu_r",
        norm=diff_norm,
        extent=extent,
        interpolation="nearest",
        aspect="equal",
    )

    axes[row, 0].set_ylabel(
        group + "\nN = " + str(result["valid_n"]) + "\nDistance from site (Mb)"
    )

    for col in range(3):

        axes[row, col].set_xlabel("Distance from site (Mb)")

        axes[row, col].set_xticks([-1, 0, 1])

        axes[row, col].set_yticks([-1, 0, 1])

        if col > 0:

            axes[row, col].set_yticklabels([])


axes[0, 0].set_title("Control")


axes[0, 1].set_title("SDHAP3-OE")


axes[0, 2].set_title("OE - Control")


# ============================================================
# COLORBARS
# ============================================================

cbar1 = fig.colorbar(im2, ax=axes[:, 0:2], fraction=0.020, pad=0.02)


cbar1.set_label("Observed / expected")


cbar2 = fig.colorbar(im3, ax=axes[:, 2], fraction=0.035, pad=0.03)


cbar2.set_label("Δ O/E\n" "(OE − Control)")


plt.subplots_adjust(
    left=0.21, right=0.90, bottom=0.06, top=0.96, wspace=0.15, hspace=0.25
)


# ============================================================
# 29. SAVE FIGURE
# ============================================================

PDF_FILE = os.path.join(
    OUTPUT_DIR, "CTCF_motif_ATAC_FOSL2_CTCFonly_peak_centered_raw_HiC_OE.pdf"
)


PNG_FILE = os.path.join(
    OUTPUT_DIR, "CTCF_motif_ATAC_FOSL2_CTCFonly_peak_centered_raw_HiC_OE.png"
)


plt.savefig(PDF_FILE, bbox_inches="tight")


plt.savefig(PNG_FILE, dpi=600, bbox_inches="tight")


plt.close()


# ============================================================
# 30. SAVE MATRICES
# ============================================================

for group in GROUP_ORDER:

    safe = group.replace(" ", "_").replace("+", "plus").replace("/", "_")

    np.savetxt(
        os.path.join(OUTPUT_DIR, f"{safe}_Control_OE_matrix.txt"),
        results[group]["ctrl_mean"],
        delimiter="\t",
    )

    np.savetxt(
        os.path.join(OUTPUT_DIR, f"{safe}_OE_OE_matrix.txt"),
        results[group]["oe_mean"],
        delimiter="\t",
    )

    np.savetxt(
        os.path.join(OUTPUT_DIR, f"{safe}_Delta_OE_matrix.txt"),
        results[group]["diff_mean"],
        delimiter="\t",
    )


# ============================================================
# 31. SUMMARY
# ============================================================

summary_rows = []


for group in GROUP_ORDER:

    result = results[group]

    summary_rows.append(
        [
            group,
            result["input_n"],
            result["valid_n"],
            np.nanmean(result["ctrl_mean"]),
            np.nanmean(result["oe_mean"]),
            np.nanmean(result["diff_mean"]),
            np.nanmedian(result["ctrl_mean"]),
            np.nanmedian(result["oe_mean"]),
            np.nanmedian(result["diff_mean"]),
        ]
    )


summary_df = pd.DataFrame(
    summary_rows,
    columns=[
        "Group",
        "Input_sites",
        "Valid_sites",
        "Mean_Control_OE",
        "Mean_OE_OE",
        "Mean_Delta_OE",
        "Median_Control_OE",
        "Median_OE_OE",
        "Median_Delta_OE",
    ],
)


summary_df.to_csv(
    os.path.join(OUTPUT_DIR, "CTCF_motif_ATAC_FOSL2_CTCFonly_OE_summary.csv"),
    index=False,
)


print("\n========================================")

print("FINAL SUMMARY")

print("========================================")


print(summary_df.to_string(index=False))


print("\nPDF:")


print(PDF_FILE)


print("\nPNG:")


print(PNG_FILE)


print("\nFinished.")
