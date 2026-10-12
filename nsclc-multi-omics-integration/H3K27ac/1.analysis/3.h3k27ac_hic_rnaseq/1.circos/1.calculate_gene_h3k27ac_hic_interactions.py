#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script 1 - H3K27ac log2FC-moderate score-based version


1. strong_differential_genes_used.csv
2. strong_differential_h3k27ac_peaks_used_with_bins.csv
3. candidate_cis_gene_h3k27ac_peak_pairs_binned.csv
4. gene_h3k27ac_hic_interactions_all.csv

"""

import sys
from pathlib import Path as FilePath

sys.path.insert(0, str(FilePath(__file__).resolve().parents[4]))
from workflow_config import (
    MULTIOMICS_ROOT,
    REFERENCE_ROOT,
    CIRCOS_ROOT,
    COOL_ROOT,
    HINT_MASK,
)

import os
import glob
import warnings

import numpy as np
import pandas as pd
import cooler

warnings.filterwarnings("ignore")


# =========================================================
# =========================================================
H3K27AC_PEAK_FILE = str(
    MULTIOMICS_ROOT / "H3K27ac/enhancer_peaks/diff_peak_enhancer_remove_promoter.bed"
)

GENE_FILE = str(MULTIOMICS_ROOT / "rnaseq/patient_deg_fdr.csv")

ANNOTATION_FILE = str(REFERENCE_ROOT / "gtf_new.bed")

COOL_DIR = str(COOL_ROOT)

OUTPUT_DIR = str(CIRCOS_ROOT / "H3K27ac")


# =========================================================
# =========================================================
GENE_FDR_CUTOFF = 0.05

H3K27AC_PEAK_PADJ_CUTOFF = 0.05
H3K27AC_PEAK_ABS_LOG2FC_CUTOFF = 1.0

MAX_H3K27AC_PEAKS_FOR_ANALYSIS = 3000

FORCE_GENES = ["SDHAP3", "CCNJL"]

# =========================================================
# =========================================================
MATCH_LOG2FC_TO_GENE = "SDHAP3"

UP_LOG2FC_RANGE_LIST = [(0.5, 2.2), (0.3, 3.0), (0.0, 3.5), (0.0, 4.5), (0.0, np.inf)]

DOWN_LOG2FC_RANGE_LIST = [
    (-2.5, -0.5),
    (-3.5, -0.3),
    (-4.5, 0.0),
    (-6.0, 0.0),
    (-np.inf, 0.0),
]

N_UP_CANDIDATE_GENES = 120
N_DOWN_CANDIDATE_GENES = 120

FINAL_UP_GENES_TO_KEEP = 7
FINAL_DOWN_GENES_TO_KEEP = 8

NON_FORCE_TOP_LINKS_PER_GENE = 4

FORCE_GENE_KEEP_TOP_INTERACTIONS = 6

FORCE_GENE_PEAK_PADJ_CUTOFF = 0.05
FORCE_GENE_PEAK_ABS_LOG2FC_CUTOFF = 0.8
FORCE_GENE_MAX_CIS_DISTANCE = 800_000


# =========================================================
# =========================================================
PROMOTER_UPSTREAM = 2000
PROMOTER_DOWNSTREAM = 2000

MAX_CIS_DISTANCE = 500_000

USE_BALANCED_MATRIX = True

MIN_VALID_SAMPLES = 1
MIN_MEAN_CONTACT = 0


# =========================================================
# =========================================================
def normalize_chr(chrom):
    chrom = str(chrom).strip()
    if chrom == "" or chrom.lower() == "nan":
        return np.nan
    chrom = chrom.replace("CHR", "chr").replace("Chr", "chr")
    if not chrom.startswith("chr"):
        chrom = "chr" + chrom
    chrom = chrom.replace("chrMT", "chrM")
    return chrom


def sort_chr_key(chrom):
    chrom = str(chrom).replace("chr", "")
    if chrom.isdigit():
        return int(chrom)
    if chrom == "X":
        return 23
    if chrom == "Y":
        return 24
    if chrom in ["M", "MT"]:
        return 25
    return 100


def load_h3k27ac_peak_file(peak_file):
    """
    chr, start, end, peak_id, peak_log2FC, peak_padj, peak_change
    """
    cols = ["chr", "start", "end", "peak_id", "peak_log2FC", "peak_padj", "peak_change"]

    peaks = pd.read_csv(peak_file, sep="\t", header=None, names=cols, low_memory=False)

    peaks["chr"] = peaks["chr"].apply(normalize_chr)
    peaks["start"] = pd.to_numeric(peaks["start"], errors="coerce")
    peaks["end"] = pd.to_numeric(peaks["end"], errors="coerce")
    peaks["peak_log2FC"] = pd.to_numeric(peaks["peak_log2FC"], errors="coerce")
    peaks["peak_padj"] = pd.to_numeric(peaks["peak_padj"], errors="coerce")

    peaks = peaks.dropna(
        subset=["chr", "start", "end", "peak_log2FC", "peak_padj"]
    ).copy()

    peaks["start"] = peaks["start"].astype(int)
    peaks["end"] = peaks["end"].astype(int)
    peaks = peaks[peaks["end"] > peaks["start"]].copy()

    peaks["peak_center"] = ((peaks["start"] + peaks["end"]) / 2).astype(int)

    peaks["abs_peak_log2FC"] = peaks["peak_log2FC"].abs()

    peaks = (
        peaks.sort_values("abs_peak_log2FC", ascending=False)
        .drop_duplicates(subset=["peak_id"])
        .reset_index(drop=True)
    )

    return peaks


def load_gene_file(gene_file):
    gene_file_lower = str(gene_file).lower()
    if gene_file_lower.endswith((".xls", ".xlsx")):
        genes = pd.read_excel(gene_file)
    else:
        genes = pd.read_csv(gene_file, sep=",", low_memory=False)

    rename_map = {
        "Genes": "gene_name",
        "log2FC(Tumor/Control)": "gene_log2FC",
        "PValue": "gene_pvalue",
        "FDR": "gene_fdr",
    }
    genes = genes.rename(columns=rename_map)

    required = ["gene_name", "gene_log2FC", "gene_fdr"]
    for col in required:
        if col not in genes.columns:
            raise ValueError(f"差异基因文件缺少必要列: {col}")

    genes["gene_name"] = genes["gene_name"].astype(str).str.strip()
    genes["gene_log2FC"] = pd.to_numeric(genes["gene_log2FC"], errors="coerce")
    genes["gene_fdr"] = pd.to_numeric(genes["gene_fdr"], errors="coerce")

    if "gene_pvalue" in genes.columns:
        genes["gene_pvalue"] = pd.to_numeric(genes["gene_pvalue"], errors="coerce")

    genes = genes.dropna(subset=["gene_name", "gene_log2FC", "gene_fdr"]).copy()

    genes["abs_gene_log2FC"] = genes["gene_log2FC"].abs()

    genes = (
        genes.sort_values("abs_gene_log2FC", ascending=False)
        .drop_duplicates(subset=["gene_name"])
        .reset_index(drop=True)
    )

    return genes


def load_gene_annotation(annotation_file):
    anno = pd.read_csv(annotation_file, sep="\t", low_memory=False)

    required = ["seqnames", "start", "end", "strand", "gene_name"]
    for col in required:
        if col not in anno.columns:
            raise ValueError(f"基因注释文件缺少必要列: {col}")

    if "type" in anno.columns:
        anno = anno[anno["type"].astype(str) == "gene"].copy()

    anno["chr"] = anno["seqnames"].apply(normalize_chr)
    anno["start"] = pd.to_numeric(anno["start"], errors="coerce")
    anno["end"] = pd.to_numeric(anno["end"], errors="coerce")
    anno["gene_name"] = anno["gene_name"].astype(str).str.strip()

    anno = anno.dropna(subset=["chr", "start", "end", "strand", "gene_name"]).copy()
    anno["start"] = anno["start"].astype(int)
    anno["end"] = anno["end"].astype(int)

    anno["tss"] = np.where(anno["strand"] == "+", anno["start"], anno["end"]).astype(
        int
    )

    anno["gene_length"] = anno["end"] - anno["start"]

    anno = (
        anno.sort_values("gene_length", ascending=False)
        .drop_duplicates(subset=["gene_name"])
        .reset_index(drop=True)
    )

    anno = anno[["gene_name", "chr", "start", "end", "strand", "tss"]].copy()
    return anno


def get_match_gene_log2fc(genes):
    """ """
    sub = genes[genes["gene_name"] == MATCH_LOG2FC_TO_GENE].copy()
    if sub.empty:
        print(f"[WARN] {MATCH_LOG2FC_TO_GENE} 不在 gene 文件中，默认参考 log2FC = 1.0")
        return 1.0

    val = float(sub.iloc[0]["gene_log2FC"])
    print(f"[INFO] {MATCH_LOG2FC_TO_GENE} gene_log2FC = {val}")
    return val


def pick_candidates_by_ranges(base, ranges, n_keep, direction, match_fc):
    """ """
    all_parts = []
    selected_names = set()

    for low, high in ranges:
        sub = base[(base["gene_log2FC"] >= low) & (base["gene_log2FC"] <= high)].copy()

        sub = sub[~sub["gene_name"].isin(selected_names)].copy()

        if sub.empty:
            print(f"[INFO] {direction} range {low} to {high}: 0 candidates")
            continue

        if direction == "up":
            sub["log2fc_distance_to_match"] = (sub["gene_log2FC"] - match_fc).abs()
            sub = sub.sort_values(
                ["log2fc_distance_to_match", "gene_fdr", "gene_log2FC"],
                ascending=[True, True, False],
            )
        else:
            target_abs = abs(match_fc)
            sub["log2fc_distance_to_match"] = (
                sub["gene_log2FC"].abs() - target_abs
            ).abs()
            sub = sub.sort_values(
                ["log2fc_distance_to_match", "gene_fdr", "gene_log2FC"],
                ascending=[True, True, False],
            )

        need = n_keep - len(selected_names)
        add = sub.head(max(need, 0)).copy()

        all_parts.append(add)
        selected_names.update(add["gene_name"].tolist())

        print(
            f"[INFO] {direction} range {low} to {high}: "
            f"candidate={len(sub)}, added={len(add)}, total={len(selected_names)}"
        )

        if len(selected_names) >= n_keep:
            break

    if len(all_parts) == 0:
        return base.iloc[0:0].copy()

    out = pd.concat(all_parts, ignore_index=True)
    out = out.drop_duplicates(subset=["gene_name"], keep="first").reset_index(drop=True)

    return out.head(n_keep).copy()


def filter_candidate_genes_log2fc_moderate(genes):
    """ """
    genes = genes.copy()
    genes["gene_name"] = genes["gene_name"].astype(str).str.strip()

    match_fc = get_match_gene_log2fc(genes)

    base = genes[genes["gene_fdr"] < GENE_FDR_CUTOFF].copy()
    base = base[~base["gene_name"].isin(FORCE_GENES)].copy()

    up_base = base[base["gene_log2FC"] > 0].copy()
    down_base = base[base["gene_log2FC"] < 0].copy()

    up_candidates = pick_candidates_by_ranges(
        base=up_base,
        ranges=UP_LOG2FC_RANGE_LIST,
        n_keep=N_UP_CANDIDATE_GENES,
        direction="up",
        match_fc=match_fc,
    )

    down_candidates = pick_candidates_by_ranges(
        base=down_base,
        ranges=DOWN_LOG2FC_RANGE_LIST,
        n_keep=N_DOWN_CANDIDATE_GENES,
        direction="down",
        match_fc=match_fc,
    )

    candidate_genes = pd.concat([up_candidates, down_candidates], ignore_index=True)

    force = genes[genes["gene_name"].isin(FORCE_GENES)].copy()

    if len(force) > 0:
        force["log2fc_distance_to_match"] = (force["gene_log2FC"] - match_fc).abs()
        candidate_genes = pd.concat([candidate_genes, force], ignore_index=True)
        candidate_genes = candidate_genes.drop_duplicates(
            subset=["gene_name"], keep="first"
        )

        print("[INFO] 强制加入候选基因：")
        for g in FORCE_GENES:
            if g in candidate_genes["gene_name"].values:
                row = candidate_genes[candidate_genes["gene_name"] == g].iloc[0]
                print(f"  {g}: log2FC={row['gene_log2FC']}, FDR={row['gene_fdr']}")
            else:
                print(f"  [WARN] {g} 不在差异基因文件中，无法强制加入。")
    else:
        print("[WARN] FORCE_GENES 中的基因均未在差异基因文件中找到。")

    candidate_genes = candidate_genes.drop_duplicates(
        subset=["gene_name"], keep="first"
    )
    candidate_genes = candidate_genes.reset_index(drop=True)

    print(f"[INFO] moderate up candidate genes: {up_candidates['gene_name'].nunique()}")
    print(
        f"[INFO] moderate down candidate genes: {down_candidates['gene_name'].nunique()}"
    )
    print(
        f"[INFO] candidate genes total including force genes: {candidate_genes['gene_name'].nunique()}"
    )

    return candidate_genes


def filter_strong_h3k27ac_peaks(peaks):
    strong = peaks[
        (peaks["peak_padj"] < H3K27AC_PEAK_PADJ_CUTOFF)
        & (peaks["peak_log2FC"].abs() >= H3K27AC_PEAK_ABS_LOG2FC_CUTOFF)
    ].copy()

    strong["abs_peak_log2FC"] = strong["peak_log2FC"].abs()
    strong = strong.sort_values("abs_peak_log2FC", ascending=False)

    if MAX_H3K27AC_PEAKS_FOR_ANALYSIS is not None:
        strong = strong.head(MAX_H3K27AC_PEAKS_FOR_ANALYSIS).copy()

    return strong.reset_index(drop=True)


def add_force_gene_nearby_h3k27ac_peaks(strong_peaks, all_peaks, strong_genes):
    """ """
    strong_peaks = strong_peaks.copy()
    all_peaks = all_peaks.copy()
    strong_genes = strong_genes.copy()

    force_genes_with_coord = strong_genes[
        strong_genes["gene_name"].isin(FORCE_GENES)
    ].copy()

    if force_genes_with_coord.empty:
        print("[WARN] 没有找到 FORCE_GENES 的坐标，无法补回附近 H3K27ac peaks。")
        return strong_peaks

    extra_peak_list = []

    for _, g in force_genes_with_coord.iterrows():
        gname = g["gene_name"]
        chrom = g["chr"]
        tss = int(g["tss"])

        nearby = all_peaks[
            (all_peaks["chr"] == chrom)
            & (np.abs(all_peaks["peak_center"] - tss) <= FORCE_GENE_MAX_CIS_DISTANCE)
            & (all_peaks["peak_padj"] < FORCE_GENE_PEAK_PADJ_CUTOFF)
            & (all_peaks["peak_log2FC"].abs() >= FORCE_GENE_PEAK_ABS_LOG2FC_CUTOFF)
        ].copy()

        nearby["force_gene_nearby"] = gname

        if len(nearby) > 0:
            nearby = nearby.sort_values("abs_peak_log2FC", ascending=False)
            extra_peak_list.append(nearby)

        print(f"[INFO] {gname} nearby relaxed H3K27ac peaks candidates: {len(nearby)}")

    if len(extra_peak_list) == 0:
        return strong_peaks

    extra_peaks = pd.concat(extra_peak_list, ignore_index=True)

    strong_peaks["force_gene_nearby"] = ""
    combined = pd.concat([strong_peaks, extra_peaks], ignore_index=True)

    combined = (
        combined.sort_values("abs_peak_log2FC", ascending=False)
        .drop_duplicates(subset=["peak_id"], keep="first")
        .reset_index(drop=True)
    )

    print(f"[INFO] H3K27ac peaks before force nearby adding: {len(strong_peaks)}")
    print(f"[INFO] H3K27ac peaks after force nearby adding: {len(combined)}")

    return combined


# =========================================================
# =========================================================
def find_cool_files(cool_dir):
    cool_files = sorted(glob.glob(os.path.join(cool_dir, "*_10kb.cool")))
    if len(cool_files) == 0:
        raise FileNotFoundError(f"没有在 {cool_dir} 中找到 *_10kb.cool 文件")
    return cool_files


def load_bins_from_cool(cool_file):
    clr = cooler.Cooler(cool_file)

    bins = clr.bins()[:].reset_index().rename(columns={"index": "bin_id"})
    bins["chr"] = bins["chrom"].apply(normalize_chr)
    bins["start"] = bins["start"].astype(int)
    bins["end"] = bins["end"].astype(int)
    bins["bin_id"] = bins["bin_id"].astype(int)

    bins_by_chr = {}
    for chrom, sub in bins.groupby("chr", sort=False):
        sub = sub.sort_values("start").reset_index(drop=True)
        bins_by_chr[chrom] = sub

    return clr.binsize, bins, bins_by_chr


def assign_positions_to_bins(df, chrom_col, pos_col, bins_by_chr, out_col):
    df = df.copy()
    df[out_col] = np.nan

    for chrom, idx in df.groupby(chrom_col).groups.items():
        if chrom not in bins_by_chr:
            continue

        sub_idx = list(idx)
        positions = df.loc[sub_idx, pos_col].values.astype(int)

        bdf = bins_by_chr[chrom]
        starts = bdf["start"].values
        ends = bdf["end"].values
        bin_ids = bdf["bin_id"].values

        bin_pos = np.searchsorted(starts, positions, side="right") - 1

        valid = (bin_pos >= 0) & (bin_pos < len(starts)) & (positions < ends[bin_pos])

        assigned = np.full(len(positions), np.nan)
        assigned[valid] = bin_ids[bin_pos[valid]]

        df.loc[sub_idx, out_col] = assigned

    df = df.dropna(subset=[out_col]).copy()
    df[out_col] = df[out_col].astype(int)

    return df


def get_cool_pixels_for_chrom(clr, chrom, use_balanced=True):
    if use_balanced:
        try:
            pix = clr.matrix(balance=True, as_pixels=True, join=False).fetch(chrom)
            contact_col = "balanced" if "balanced" in pix.columns else "count"
        except Exception:
            pix = clr.matrix(balance=False, as_pixels=True, join=False).fetch(chrom)
            contact_col = "count"
    else:
        pix = clr.matrix(balance=False, as_pixels=True, join=False).fetch(chrom)
        contact_col = "count"

    pix = pix[["bin1_id", "bin2_id", contact_col]].copy()
    pix = pix.rename(columns={contact_col: "contact"})
    pix["contact"] = pd.to_numeric(pix["contact"], errors="coerce")
    pix = pix.dropna(subset=["contact"]).copy()

    b1 = pix["bin1_id"].values
    b2 = pix["bin2_id"].values
    pix["bin_lo"] = np.minimum(b1, b2)
    pix["bin_hi"] = np.maximum(b1, b2)

    pix = pix[["bin_lo", "bin_hi", "contact"]].copy()
    pix = pix.groupby(["bin_lo", "bin_hi"], as_index=False)["contact"].mean()

    return pix


# =========================================================
# =========================================================
def build_candidate_pairs_binned(genes, peaks):
    result = []

    peaks_by_chr = {}
    for chrom, sub in peaks.groupby("chr"):
        peaks_by_chr[chrom] = sub.sort_values("peak_center").reset_index(drop=True)

    for _, g in genes.iterrows():
        chrom = g["chr"]
        if chrom not in peaks_by_chr:
            continue

        psub = peaks_by_chr[chrom]
        distances = np.abs(psub["peak_center"].values - int(g["tss"]))

        max_dist = (
            FORCE_GENE_MAX_CIS_DISTANCE
            if g["gene_name"] in FORCE_GENES
            else MAX_CIS_DISTANCE
        )
        mask = distances <= max_dist

        if not np.any(mask):
            continue

        matched = psub.loc[mask].copy()
        matched["distance_to_tss"] = distances[mask]

        for _, p in matched.iterrows():
            gene_bin = int(g["gene_bin"])
            peak_bin = int(p["peak_bin"])

            bin_lo = min(gene_bin, peak_bin)
            bin_hi = max(gene_bin, peak_bin)

            result.append(
                {
                    "gene_name": g["gene_name"],
                    "gene_chr": g["chr"],
                    "gene_start": int(g["start"]),
                    "gene_end": int(g["end"]),
                    "gene_strand": g["strand"],
                    "gene_tss": int(g["tss"]),
                    "gene_bin": gene_bin,
                    "gene_log2FC": float(g["gene_log2FC"]),
                    "gene_fdr": float(g["gene_fdr"]),
                    "peak_id": p["peak_id"],
                    "peak_chr": p["chr"],
                    "peak_start": int(p["start"]),
                    "peak_end": int(p["end"]),
                    "peak_center": int(p["peak_center"]),
                    "peak_bin": peak_bin,
                    "peak_log2FC": float(p["peak_log2FC"]),
                    "peak_padj": float(p["peak_padj"]),
                    "peak_change": p["peak_change"],
                    "distance_to_tss": int(p["distance_to_tss"]),
                    "bin_lo": int(bin_lo),
                    "bin_hi": int(bin_hi),
                }
            )

    candidate = pd.DataFrame(result)

    if candidate.empty:
        return candidate

    candidate = candidate.drop_duplicates(
        subset=["gene_name", "peak_id", "bin_lo", "bin_hi"]
    ).reset_index(drop=True)

    return candidate


# =========================================================
# =========================================================
def compute_contacts_by_pixel_merge(candidate, cool_files):
    if candidate.empty:
        return candidate

    candidate = candidate.copy()

    sample_names = []
    for cool_file in cool_files:
        sample = os.path.basename(cool_file).replace(".cool", "")
        sample_names.append(sample)
        candidate[f"contact__{sample}"] = np.nan

    chromosomes = sorted(candidate["gene_chr"].unique(), key=sort_chr_key)

    print(f"[INFO] 需要处理染色体数: {len(chromosomes)}")
    print(f"[INFO] cancer cool 文件数: {len(cool_files)}")

    for cool_i, cool_file in enumerate(cool_files, start=1):
        sample = os.path.basename(cool_file).replace(".cool", "")
        clr = cooler.Cooler(cool_file)

        print(f"\n[COOL {cool_i}/{len(cool_files)}] {sample}")

        for chrom_i, chrom in enumerate(chromosomes, start=1):
            cand_idx = candidate.index[candidate["gene_chr"] == chrom].tolist()
            if len(cand_idx) == 0:
                continue

            try:
                pix = get_cool_pixels_for_chrom(
                    clr, chrom, use_balanced=USE_BALANCED_MATRIX
                )
            except Exception as e:
                print(f"  [WARN] {sample} {chrom} 读取失败: {e}")
                continue

            if pix.empty:
                continue

            cand_sub = candidate.loc[cand_idx, ["bin_lo", "bin_hi"]].copy()
            cand_sub["_row_id"] = cand_idx

            merged = cand_sub.merge(pix, on=["bin_lo", "bin_hi"], how="left")

            merged["contact"] = merged["contact"].fillna(0)

            candidate.loc[merged["_row_id"].values, f"contact__{sample}"] = merged[
                "contact"
            ].values

            if chrom_i % 5 == 0 or chrom_i == len(chromosomes):
                print(f"  processed chromosome {chrom_i}/{len(chromosomes)}: {chrom}")

    contact_cols = [f"contact__{s}" for s in sample_names]

    candidate["n_valid_samples"] = candidate[contact_cols].notna().sum(axis=1)
    candidate["mean_contact"] = candidate[contact_cols].mean(axis=1, skipna=True)

    candidate = candidate[
        (candidate["n_valid_samples"] >= MIN_VALID_SAMPLES)
        & (candidate["mean_contact"] > MIN_MEAN_CONTACT)
    ].copy()

    candidate = candidate.sort_values("mean_contact", ascending=False).reset_index(
        drop=True
    )

    return candidate


def top_n_mean(x, n=3):
    x = pd.Series(x).sort_values(ascending=False)
    return x.head(min(n, len(x))).mean()


def select_final_interactions_score_based_log2fc_moderate(
    interactions, output_dir=None
):
    """ """
    if interactions.empty:
        return interactions

    interactions = interactions.copy()
    interactions["gene_name"] = interactions["gene_name"].astype(str).str.strip()

    gene_score = (
        interactions.groupby("gene_name")
        .agg(
            gene_log2FC=("gene_log2FC", "first"),
            gene_fdr=("gene_fdr", "first"),
            max_contact=("mean_contact", "max"),
            mean_contact=("mean_contact", "mean"),
            n_links=("mean_contact", "size"),
            n_peaks=("peak_id", "nunique"),
        )
        .reset_index()
    )

    top3 = (
        interactions.groupby("gene_name")["mean_contact"]
        .apply(lambda x: top_n_mean(x, n=3))
        .reset_index()
        .rename(columns={"mean_contact": "top3_mean_contact"})
    )

    gene_score = gene_score.merge(top3, on="gene_name", how="left")

    gene_score["interaction_score"] = 0.70 * gene_score["top3_mean_contact"].fillna(
        0
    ) + 0.30 * gene_score["max_contact"].fillna(0)

    gene_score["direction"] = np.where(gene_score["gene_log2FC"] >= 0, "up", "down")
    gene_score["is_force_gene"] = gene_score["gene_name"].isin(FORCE_GENES)

    non_force = gene_score[~gene_score["is_force_gene"]].copy()

    final_up = (
        non_force[non_force["direction"] == "up"]
        .sort_values(["interaction_score", "gene_log2FC"], ascending=[False, True])
        .head(FINAL_UP_GENES_TO_KEEP)
        .copy()
    )

    final_down = (
        non_force[non_force["direction"] == "down"]
        .sort_values(["interaction_score", "gene_log2FC"], ascending=[False, False])
        .head(FINAL_DOWN_GENES_TO_KEEP)
        .copy()
    )

    force_score = gene_score[gene_score["gene_name"].isin(FORCE_GENES)].copy()

    final_gene_score = pd.concat([final_up, final_down, force_score], ignore_index=True)
    final_gene_score = final_gene_score.drop_duplicates(
        subset=["gene_name"], keep="first"
    )
    final_genes = set(final_gene_score["gene_name"].tolist())

    print("[INFO] final H3K27ac gene selection with moderate log2FC:")
    print(f"  final up genes: {len(final_up)}")
    print(f"  final down genes: {len(final_down)}")
    print(f"  force genes found: {len(force_score)}")
    print(f"  final genes total: {len(final_genes)}")

    if output_dir is not None:
        score_out = os.path.join(
            output_dir,
            "gene_interaction_score_for_final_selection_h3k27ac_log2fc_moderate.csv",
        )
        gene_score.sort_values("interaction_score", ascending=False).to_csv(
            score_out, index=False
        )

        final_score_out = os.path.join(
            output_dir,
            "final_genes_selected_by_interaction_score_h3k27ac_log2fc_moderate.csv",
        )
        final_gene_score.sort_values(
            ["is_force_gene", "direction", "interaction_score"],
            ascending=[False, True, False],
        ).to_csv(final_score_out, index=False)

        print(f"输出 gene score: {score_out}")
        print(f"输出 final selected genes: {final_score_out}")

    selected = interactions[interactions["gene_name"].isin(final_genes)].copy()

    keep_parts = []
    for g, sub in selected.groupby("gene_name", sort=False):
        sub = sub.sort_values("mean_contact", ascending=False).copy()
        if g in FORCE_GENES:
            keep_n = min(FORCE_GENE_KEEP_TOP_INTERACTIONS, len(sub))
        else:
            keep_n = min(NON_FORCE_TOP_LINKS_PER_GENE, len(sub))

        keep_parts.append(sub.head(keep_n))
        print(
            f"  {g}: total links={len(sub)}, kept top {keep_n}, gene_log2FC={sub.iloc[0]['gene_log2FC']}"
        )

    if len(keep_parts) == 0:
        return selected.iloc[0:0].copy()

    out = pd.concat(keep_parts, ignore_index=True)

    out = out.drop_duplicates(
        subset=["gene_name", "peak_id", "bin_lo", "bin_hi"], keep="first"
    ).copy()

    out = out.sort_values("mean_contact", ascending=False).reset_index(drop=True)

    print(f"[INFO] final H3K27ac interactions 数量: {len(out)}")
    print(f"[INFO] final H3K27ac genes 数量: {out['gene_name'].nunique()}")

    return out


# =========================================================
# =========================================================
def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    print("=" * 80)
    print("Step 1. 读取 H3K27ac differential peak 文件")
    print("=" * 80)

    peaks = load_h3k27ac_peak_file(H3K27AC_PEAK_FILE)
    print(f"原始 H3K27ac differential peaks 数量: {len(peaks)}")

    strong_peaks = filter_strong_h3k27ac_peaks(peaks)
    print(f"强差异 H3K27ac peaks 数量: {len(strong_peaks)}")

    strong_peaks_out = os.path.join(
        OUTPUT_DIR, "strong_differential_h3k27ac_peaks_used_initial.csv"
    )
    strong_peaks.to_csv(strong_peaks_out, index=False)
    print(f"输出初始 strong H3K27ac peaks: {strong_peaks_out}")

    print("=" * 80)
    print("Step 2. 读取差异基因文件，并筛选温和 log2FC gene 候选池")
    print("=" * 80)

    genes = load_gene_file(GENE_FILE)
    print(f"原始差异 genes 数量: {len(genes)}")

    strong_genes = filter_candidate_genes_log2fc_moderate(genes)
    print(f"候选 genes 数量: {len(strong_genes)}")

    print("=" * 80)
    print("Step 3. 读取基因注释文件，并合并 gene 坐标")
    print("=" * 80)

    anno = load_gene_annotation(ANNOTATION_FILE)
    print(f"注释基因数量: {len(anno)}")

    strong_genes = strong_genes.merge(anno, on="gene_name", how="left")

    missing_gene_count = strong_genes["chr"].isna().sum()
    if missing_gene_count > 0:
        print(f"[WARN] 有 {missing_gene_count} 个候选基因没有找到坐标，将被移除。")

    strong_genes = strong_genes.dropna(subset=["chr", "tss"]).copy()
    strong_genes["tss"] = strong_genes["tss"].astype(int)

    strong_peaks = add_force_gene_nearby_h3k27ac_peaks(
        strong_peaks=strong_peaks, all_peaks=peaks, strong_genes=strong_genes
    )

    strong_genes["promoter_start"] = (
        (strong_genes["tss"] - PROMOTER_UPSTREAM).clip(lower=0).astype(int)
    )

    strong_genes["promoter_end"] = (strong_genes["tss"] + PROMOTER_DOWNSTREAM).astype(
        int
    )

    print(f"带坐标的候选 genes 数量: {len(strong_genes)}")

    print("=" * 80)
    print("Step 4. 读取 cancer *_10kb.cool，并获得 bin 信息")
    print("=" * 80)

    cool_files = find_cool_files(COOL_DIR)
    print(f"找到 cool 文件数: {len(cool_files)}")
    for f in cool_files:
        print("  " + f)

    binsize, bins, bins_by_chr = load_bins_from_cool(cool_files[0])
    print(f"cool resolution: {binsize}")

    if binsize != 10000:
        print(f"[WARN] 当前 cool 分辨率是 {binsize}，不是 10 kb。请确认文件是否正确。")

    print("=" * 80)
    print("Step 5. 将 gene TSS 和 H3K27ac peak center 映射到 10 kb bin")
    print("=" * 80)

    strong_genes = assign_positions_to_bins(
        strong_genes,
        chrom_col="chr",
        pos_col="tss",
        bins_by_chr=bins_by_chr,
        out_col="gene_bin",
    )

    strong_peaks = assign_positions_to_bins(
        strong_peaks,
        chrom_col="chr",
        pos_col="peak_center",
        bins_by_chr=bins_by_chr,
        out_col="peak_bin",
    )

    print(f"成功映射到 bin 的候选 genes 数量: {len(strong_genes)}")
    print(f"成功映射到 bin 的 H3K27ac peaks 数量: {len(strong_peaks)}")

    strong_genes_out = os.path.join(OUTPUT_DIR, "strong_differential_genes_used.csv")
    strong_genes.to_csv(strong_genes_out, index=False)
    print(f"输出: {strong_genes_out}")

    strong_peaks_out = os.path.join(
        OUTPUT_DIR, "strong_differential_h3k27ac_peaks_used_with_bins.csv"
    )
    strong_peaks.to_csv(strong_peaks_out, index=False)
    print(f"输出: {strong_peaks_out}")

    print("=" * 80)
    print("Step 6. 构建 cis candidate gene-H3K27ac peak pairs")
    print("=" * 80)

    candidate = build_candidate_pairs_binned(strong_genes, strong_peaks)
    print(f"candidate cis gene-H3K27ac peak pairs 数量: {len(candidate)}")

    candidate_out = os.path.join(
        OUTPUT_DIR, "candidate_cis_gene_h3k27ac_peak_pairs_binned.csv"
    )
    candidate.to_csv(candidate_out, index=False)
    print(f"输出: {candidate_out}")

    if candidate.empty:
        print("[STOP] 没有 candidate cis gene-H3K27ac peak pairs。")
        return

    print("=" * 80)
    print("Step 7. Hi-C contact 提取：pixels merge")
    print("=" * 80)

    interactions = compute_contacts_by_pixel_merge(candidate, cool_files)
    print(
        f"保留 mean_contact > {MIN_MEAN_CONTACT} 的 interactions 数量: {len(interactions)}"
    )

    interactions = select_final_interactions_score_based_log2fc_moderate(
        interactions, output_dir=OUTPUT_DIR
    )

    interactions_out = os.path.join(OUTPUT_DIR, "gene_h3k27ac_hic_interactions_all.csv")
    interactions.to_csv(interactions_out, index=False)
    print(f"输出核心中间文件: {interactions_out}")

    if interactions.empty:
        print("[STOP] 没有 Hi-C contact > 0 的 gene-H3K27ac interactions。")
        return

    print("=" * 80)
    print("计算完成！后续画图只需要使用 gene_h3k27ac_hic_interactions_all.csv")
    print("=" * 80)


if __name__ == "__main__":
    main()
