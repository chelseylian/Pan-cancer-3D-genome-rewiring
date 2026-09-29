#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import glob
import pandas as pd
import numpy as np
from collections import defaultdict
from pathlib import Path

# ==========================
# ==========================
out_root = "output/2.compartment"
annotation_file = os.path.join(out_root, "cell_group.csv")
resolution_label = "100kb"


def get_threshold(n_samples):
    """Return a threshold based on the sample count."""
    if n_samples == 1:
        return 1.0
    else:
        return 1.0


# ==========================
# ==========================
print("[INFO] Loading sample annotation...")

if not os.path.exists(annotation_file):
    print(f"[ERROR] Annotation file not found: {annotation_file}")
    print("Please make sure cell_group.csv exists")
    exit(1)

annotation_df = pd.read_csv(annotation_file, header=None, names=["sample", "group"])

annotation_df["folder_name"] = annotation_df["sample"].str.replace("-", "_")

print(f"[INFO] Loaded {len(annotation_df)} samples")
print("\nSample mapping (first 10):")
print(annotation_df[["sample", "folder_name", "group"]].head(10))

print("\n[INFO] Group statistics:")
group_stats = annotation_df.groupby("group").size()
print(group_stats)

# ==========================
# ==========================
print(f"\n[INFO] Scanning for AB compartment files...")

ab_files = glob.glob(
    os.path.join(
        out_root, "single_cell_line", "*", f"*_hg19_PC1_{resolution_label}_AB.bedgraph"
    )
)

print(f"[INFO] Found {len(ab_files)} AB compartment files")

if len(ab_files) == 0:
    print("[ERROR] No AB compartment files found in single_cell_line directory")
    exit(1)

sample_to_file = {}
for f in ab_files:
    folder_name = os.path.basename(os.path.dirname(f))
    sample_to_file[folder_name] = f

print(f"[INFO] Found {len(sample_to_file)} unique samples")

print("\n[DEBUG] Sample folders found in single_cell_line (first 10):")
for sample in list(sample_to_file.keys())[:10]:
    print(f"  - {sample}")

# ==========================
# ==========================
matched_samples = []
unmatched_annotation = []

for idx, row in annotation_df.iterrows():
    folder_name = row["folder_name"]
    if folder_name in sample_to_file:
        matched_samples.append(
            {
                "sample": row["sample"],
                "folder_name": folder_name,
                "group": row["group"],
                "file": sample_to_file[folder_name],
            }
        )
    else:
        unmatched_annotation.append(folder_name)

print(f"\n[INFO] Matched {len(matched_samples)} samples with AB files")
print(f"[INFO] Unmatched in annotation: {len(unmatched_annotation)} samples")

if len(matched_samples) == 0:
    print("\n[ERROR] No samples matched!")
    print("\nSamples in annotation (first 10):")
    for sample in annotation_df["folder_name"][:10]:
        print(f"  - {sample}")
    print("\nFolders in single_cell_line (first 10):")
    for folder in list(sample_to_file.keys())[:10]:
        print(f"  - {folder}")
    exit(1)

matched_df = pd.DataFrame(matched_samples)
print("\n[INFO] Matched samples by group:")
print(matched_df.groupby("group").size())

groups = matched_df.groupby("group")
group_samples = {group: group_data.to_dict("records") for group, group_data in groups}


# ==========================
# ==========================
def load_compartment_data(file_path):
    """Load an A/B compartment file."""
    try:
        df = pd.read_csv(
            file_path,
            sep="\t",
            header=None,
            names=["chr", "start", "end", "score", "compartment"],
        )
        df["interval"] = (
            df["chr"] + ":" + df["start"].astype(str) + "-" + df["end"].astype(str)
        )
        return df
    except Exception as e:
        print(f"[ERROR] Failed to load {file_path}: {e}")
        return None


# ==========================
# ==========================
def find_consensus_compartments(group_name, samples_list, threshold_func=get_threshold):
    """Identify stable A/B compartments within a group."""

    n_samples = len(samples_list)
    threshold = threshold_func(n_samples)

    print(f"\n{'='*60}")
    print(f"[PROCESSING] Group: {group_name} (n={n_samples} samples)")
    print(f"[THRESHOLD] {threshold*100}% agreement")

    if n_samples == 1:
        print(
            f"[NOTE] Single sample group: using 100% threshold (all compartments are considered stable)"
        )

    all_intervals = {}
    successful_samples = 0
    loaded_samples = []

    for sample_info in samples_list:
        sample_name = sample_info["sample"]
        file_path = sample_info["file"]

        print(f"  Loading: {sample_name}")
        df = load_compartment_data(file_path)
        if df is None:
            print(f"    [WARNING] Failed to load")
            continue

        loaded_samples.append(sample_name)
        successful_samples += 1

        for idx, row in df.iterrows():
            interval = row["interval"]
            comp = row["compartment"]

            if interval not in all_intervals:
                all_intervals[interval] = {
                    "chr": row["chr"],
                    "start": row["start"],
                    "end": row["end"],
                    "A_count": 0,
                    "B_count": 0,
                    "total_count": 0,
                    "samples": {},
                }

            if comp == "A":
                all_intervals[interval]["A_count"] += 1
            elif comp == "B":
                all_intervals[interval]["B_count"] += 1

            all_intervals[interval]["total_count"] += 1
            all_intervals[interval]["samples"][sample_name] = comp

    if successful_samples == 0:
        print(f"[ERROR] No successful samples loaded for {group_name}")
        return (
            pd.DataFrame(),
            pd.DataFrame(),
            {"total_intervals": 0, "A_stable": 0, "B_stable": 0, "unstable": 0},
        )

    print(f"  Successfully loaded {successful_samples}/{n_samples} samples")
    print(f"  Total unique intervals: {len(all_intervals):,}")

    consensus_A = []
    consensus_B = []
    stats = {
        "total_intervals": len(all_intervals),
        "A_stable": 0,
        "B_stable": 0,
        "unstable": 0,
    }

    for interval, data in all_intervals.items():
        ratio_A = data["A_count"] / successful_samples
        ratio_B = data["B_count"] / successful_samples

        if ratio_A >= threshold:
            consensus_A.append(
                {
                    "chr": data["chr"],
                    "start": data["start"],
                    "end": data["end"],
                    "interval": interval,
                    "consensus": "A",
                    "confidence": ratio_A,
                    "A_count": data["A_count"],
                    "B_count": data["B_count"],
                    "total_samples": successful_samples,
                }
            )
            stats["A_stable"] += 1
        elif ratio_B >= threshold:
            consensus_B.append(
                {
                    "chr": data["chr"],
                    "start": data["start"],
                    "end": data["end"],
                    "interval": interval,
                    "consensus": "B",
                    "confidence": ratio_B,
                    "A_count": data["A_count"],
                    "B_count": data["B_count"],
                    "total_samples": successful_samples,
                }
            )
            stats["B_stable"] += 1
        else:
            stats["unstable"] += 1

    df_A = pd.DataFrame(consensus_A) if consensus_A else pd.DataFrame()
    df_B = pd.DataFrame(consensus_B) if consensus_B else pd.DataFrame()

    print(f"\n[STATS] {group_name}:")
    print(f"  Total intervals: {stats['total_intervals']:,}")
    print(
        f"  Stable A compartments: {stats['A_stable']:,} ({100*stats['A_stable']/stats['total_intervals']:.2f}%)"
    )
    print(
        f"  Stable B compartments: {stats['B_stable']:,} ({100*stats['B_stable']/stats['total_intervals']:.2f}%)"
    )
    print(
        f"  Unstable: {stats['unstable']:,} ({100*stats['unstable']/stats['total_intervals']:.2f}%)"
    )

    return df_A, df_B, stats


# ==========================
# ==========================
def save_results(group_name, df_A, df_B, output_dir):
    """Save stable compartment results."""

    group_output_dir = os.path.join(output_dir, group_name)
    os.makedirs(group_output_dir, exist_ok=True)

    if not df_A.empty:
        bed_A_file = os.path.join(group_output_dir, f"{group_name}_A_compartments.bed")
        with open(bed_A_file, "w") as f:
            for _, row in df_A.iterrows():
                f.write(
                    f"{row['chr']}\t{row['start']}\t{row['end']}\tA\t{row['confidence']:.3f}\t.\n"
                )

        detail_A_file = os.path.join(
            group_output_dir, f"{group_name}_A_compartments_detailed.tsv"
        )
        df_A.to_csv(detail_A_file, sep="\t", index=False)

        print(f"  Saved {len(df_A)} A compartments")

    if not df_B.empty:
        bed_B_file = os.path.join(group_output_dir, f"{group_name}_B_compartments.bed")
        with open(bed_B_file, "w") as f:
            for _, row in df_B.iterrows():
                f.write(
                    f"{row['chr']}\t{row['start']}\t{row['end']}\tB\t{row['confidence']:.3f}\t.\n"
                )

        detail_B_file = os.path.join(
            group_output_dir, f"{group_name}_B_compartments_detailed.tsv"
        )
        df_B.to_csv(detail_B_file, sep="\t", index=False)

        print(f"  Saved {len(df_B)} B compartments")

    if not df_A.empty or not df_B.empty:
        all_consensus = pd.concat([df_A, df_B], ignore_index=True)
        all_file = os.path.join(
            group_output_dir, f"{group_name}_all_stable_compartments.bed"
        )
        with open(all_file, "w") as f:
            for _, row in all_consensus.iterrows():
                f.write(
                    f"{row['chr']}\t{row['start']}\t{row['end']}\t{row['consensus']}\t{row['confidence']:.3f}\t.\n"
                )

    return group_output_dir


# ==========================
# ==========================
def generate_comparison_report(all_stats, output_dir):
    """Generate the between-group comparison report."""

    report_file = os.path.join(output_dir, "comparison_report.tsv")

    summary_data = []
    for group, stats in all_stats.items():
        summary_data.append(
            {
                "group": group,
                "n_samples": stats["n_samples"],
                "threshold": f"{stats['threshold']*100}%",
                "total_intervals": stats["total_intervals"],
                "stable_A": stats["A_stable"],
                "stable_B": stats["B_stable"],
                "unstable": stats["unstable"],
                "pct_stable_A": (
                    100 * stats["A_stable"] / stats["total_intervals"]
                    if stats["total_intervals"] > 0
                    else 0
                ),
                "pct_stable_B": (
                    100 * stats["B_stable"] / stats["total_intervals"]
                    if stats["total_intervals"] > 0
                    else 0
                ),
                "pct_stable_total": (
                    100
                    * (stats["A_stable"] + stats["B_stable"])
                    / stats["total_intervals"]
                    if stats["total_intervals"] > 0
                    else 0
                ),
            }
        )

    summary_df = pd.DataFrame(summary_data)
    summary_df.to_csv(report_file, sep="\t", index=False)

    print(f"\n[INFO] Comparison report saved to: {report_file}")

    print("\n" + "=" * 80)
    print("GROUP COMPARISON REPORT")
    print("=" * 80)
    print(summary_df.to_string(index=False))

    return summary_df


# ==========================
# ==========================
def main():
    output_dir = os.path.join(out_root, "stable_compartments")
    os.makedirs(output_dir, exist_ok=True)

    all_stats = {}

    for group_name, samples_list in group_samples.items():
        n_samples = len(samples_list)
        threshold = get_threshold(n_samples)

        df_A, df_B, stats = find_consensus_compartments(
            group_name, samples_list, threshold_func=get_threshold
        )

        if stats["total_intervals"] > 0:
            save_results(group_name, df_A, df_B, output_dir)

            stats["n_samples"] = n_samples
            stats["threshold"] = threshold
            all_stats[group_name] = stats

    if all_stats:
        generate_comparison_report(all_stats, output_dir)
    else:
        print("\n[WARNING] No groups were successfully processed")

    summary_file = os.path.join(output_dir, "README.txt")
    with open(summary_file, "w") as f:
        f.write("Stable AB Compartments Analysis\n")
        f.write("=" * 50 + "\n\n")
        f.write("Threshold strategy:\n")
        f.write("  - Single sample groups: 100% agreement\n")
        f.write("  - Groups with 2+ samples: 80% agreement\n\n")
        f.write("Output files:\n")
        f.write("  - *_A_compartments.bed: Stable A compartments in BED format\n")
        f.write("  - *_B_compartments.bed: Stable B compartments in BED format\n")
        f.write("  - *_detailed.tsv: Detailed information with confidence scores\n")
        f.write("  - comparison_report.tsv: Summary statistics for all groups\n\n")
        f.write("File format:\n")
        f.write("  BED files: chr\\tstart\\tend\\tcompartment\\tconfidence\\t.\n")
        f.write(
            "  TSV files: chr\\tstart\\tend\\tinterval\\tconsensus\\tconfidence\\tA_count\\tB_count\\ttotal_samples\n"
        )

    print(f"\n{'='*60}")
    print("[ALL DONE]")
    print(f"Results saved to: {output_dir}")
    print(f"Summary file: {summary_file}")

    print("\n[SUMMARY] Thresholds used:")
    for group_name, samples_list in group_samples.items():
        n_samples = len(samples_list)
        threshold = get_threshold(n_samples)
        print(f"  {group_name}: {n_samples} sample(s) -> {threshold*100}% threshold")


if __name__ == "__main__":
    main()
