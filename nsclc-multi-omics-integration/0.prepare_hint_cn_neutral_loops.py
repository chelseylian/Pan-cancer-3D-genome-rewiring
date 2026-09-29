#!/usr/bin/env python3
"""Filter original NSCLC loop sets with the shared HiNT CNV mask.

Control and cancer loops are filtered independently. A loop is retained only
when neither anchor overlaps a 100-kb bin classified as a relative CN change
by the NSCLC cancer-level HiNT mask. The cancer loop set is then annotated with
genes whose transcription start sites lie within 1 kb or 100 kb of an anchor.
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from workflow_config import (
    ASSOCIATED_LOOP_ANNOTATION,
    FILTERED_LOOPS,
    HINT_MASK,
    LOOP_RESULT_ROOT,
    ORIGINAL_LOOPS,
    REFERENCE_ROOT,
    TARGETED_LOOP_ANNOTATION,
)


def canonical_chromosome(value: object) -> str:
    chromosome = str(value)
    return chromosome if chromosome.startswith("chr") else f"chr{chromosome}"


def load_mask(path: Path) -> dict[str, np.ndarray]:
    table = pd.read_csv(path, sep="\t")
    if not {"chrom", "start", "end"}.issubset(table.columns):
        table = table.iloc[:, :3].copy()
        table.columns = ["chrom", "start", "end"]
    table["chrom"] = table["chrom"].map(canonical_chromosome)
    table[["start", "end"]] = table[["start", "end"]].astype(int)
    return {
        chromosome: group[["start", "end"]].sort_values("start").to_numpy(int)
        for chromosome, group in table.groupby("chrom", sort=False)
    }


def overlaps_mask(
    mask: dict[str, np.ndarray], chromosome: object, start: object, end: object
) -> bool:
    intervals = mask.get(canonical_chromosome(chromosome))
    if intervals is None or not len(intervals):
        return False
    stop = np.searchsorted(intervals[:, 0], int(end), side="left")
    return bool(stop and np.any(intervals[:stop, 1] > int(start)))


def filter_loops(input_path: Path, output_path: Path, mask) -> tuple[int, int]:
    loops = pd.read_csv(input_path, sep="\t", header=None, comment="#")
    if loops.shape[1] < 6:
        raise ValueError(f"BEDPE file has fewer than six columns: {input_path}")
    keep = [
        not (
            overlaps_mask(mask, row[0], row[1], row[2])
            or overlaps_mask(mask, row[3], row[4], row[5])
        )
        for row in loops.itertuples(index=False, name=None)
    ]
    filtered = loops.loc[np.asarray(keep)].copy()
    filtered.to_csv(output_path, sep="\t", header=False, index=False)
    return len(loops), len(filtered)


def load_gene_tss(path: Path):
    genes = pd.read_csv(path, sep="\t", dtype=str)
    required = {"seqnames", "start", "end", "strand", "gene_name"}
    if not required.issubset(genes.columns):
        raise ValueError(
            f"Gene annotation lacks {sorted(required - set(genes.columns))}"
        )
    if "type" in genes.columns:
        genes = genes.loc[genes["type"].eq("gene")].copy()
    genes = genes.loc[genes["gene_name"].notna()].copy()
    genes = genes.loc[~genes["gene_name"].isin(["", "NA"])].copy()
    genes[["start", "end"]] = genes[["start", "end"]].astype(int)
    genes["tss"] = np.where(genes["strand"].eq("+"), genes["start"], genes["end"])

    index = defaultdict(list)
    for row in genes.itertuples(index=False):
        index[canonical_chromosome(row.seqnames)].append((int(row.tss), row.gene_name))
    for chromosome in index:
        index[chromosome].sort()
    return index


def genes_near_anchor(index, chromosome, start, end, window: int) -> str:
    records = index.get(canonical_chromosome(chromosome), [])
    if not records:
        return "."
    positions = [record[0] for record in records]
    left = bisect_left(positions, max(0, int(start) - window))
    right = bisect_right(positions, int(end) + window)
    return ",".join(dict.fromkeys(record[1] for record in records[left:right])) or "."


def annotate_loops(loop_path: Path, gene_index, output_path: Path, window: int) -> None:
    loops = pd.read_csv(loop_path, sep="\t", header=None, comment="#")
    if loops.shape[1] < 12:
        raise ValueError(f"Expected observed contact in BEDPE column 12: {loop_path}")
    output = pd.DataFrame(
        {
            "chr1": loops.iloc[:, 0].map(canonical_chromosome),
            "x1": loops.iloc[:, 1].astype(int),
            "x2": loops.iloc[:, 2].astype(int),
            "chr2": loops.iloc[:, 3].map(canonical_chromosome),
            "y1": loops.iloc[:, 4].astype(int),
            "y2": loops.iloc[:, 5].astype(int),
            "observed": pd.to_numeric(loops.iloc[:, 11], errors="coerce"),
        }
    )
    output["anchor1_genes"] = [
        genes_near_anchor(gene_index, row.chr1, row.x1, row.x2, window)
        for row in output.itertuples(index=False)
    ]
    output["anchor2_genes"] = [
        genes_near_anchor(gene_index, row.chr2, row.y1, row.y2, window)
        for row in output.itertuples(index=False)
    ]
    output.to_csv(output_path, sep="\t", index=False)


def main() -> None:
    LOOP_RESULT_ROOT.mkdir(parents=True, exist_ok=True)
    required = [HINT_MASK, REFERENCE_ROOT / "gtf_new.bed", *ORIGINAL_LOOPS.values()]
    for path in required:
        if not path.exists():
            raise FileNotFoundError(path)

    mask = load_mask(HINT_MASK)
    audit = []
    for group, input_path in ORIGINAL_LOOPS.items():
        input_count, retained_count = filter_loops(
            input_path, FILTERED_LOOPS[group], mask
        )
        audit.append(
            {
                "group": group,
                "input_loops": input_count,
                "CNV_associated_removed": input_count - retained_count,
                "CN_neutral_retained": retained_count,
                "retained_fraction": retained_count / input_count,
                "input_file": str(input_path),
                "filtered_file": str(FILTERED_LOOPS[group]),
            }
        )
    pd.DataFrame(audit).to_csv(
        LOOP_RESULT_ROOT / "input_loop_filter_audit.tsv", sep="\t", index=False
    )

    gene_index = load_gene_tss(REFERENCE_ROOT / "gtf_new.bed")
    annotate_loops(
        FILTERED_LOOPS["Cancer"], gene_index, TARGETED_LOOP_ANNOTATION, 1_000
    )
    annotate_loops(
        FILTERED_LOOPS["Cancer"], gene_index, ASSOCIATED_LOOP_ANNOTATION, 100_000
    )


if __name__ == "__main__":
    main()
