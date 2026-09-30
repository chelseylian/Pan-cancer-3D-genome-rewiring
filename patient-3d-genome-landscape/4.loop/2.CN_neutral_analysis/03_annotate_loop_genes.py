#!/usr/bin/env python3
"""Annotate CN-neutral loop anchors with nearby gene transcription start sites."""

from __future__ import annotations

import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--loops", type=Path, required=True)
    parser.add_argument("--genes", type=Path, required=True)
    parser.add_argument("--output-prefix", type=Path, required=True)
    parser.add_argument("--targeted-window", type=int, default=1_000)
    parser.add_argument("--associated-window", type=int, default=100_000)
    return parser.parse_args()


def load_gene_tss(annotation_file: Path) -> dict[str, list[tuple[int, str]]]:
    genes = pd.read_csv(annotation_file, sep="\t", dtype=str)
    required = {"seqnames", "start", "end", "strand", "gene_name"}
    missing = required.difference(genes.columns)
    if missing:
        raise ValueError(f"Gene annotation is missing columns: {sorted(missing)}")

    if "type" in genes.columns:
        genes = genes.loc[genes["type"].eq("gene")].copy()
    genes = genes.dropna(subset=["gene_name"]).copy()
    genes = genes.loc[~genes["gene_name"].isin(["", "NA"])].copy()
    genes["start"] = genes["start"].astype(int)
    genes["end"] = genes["end"].astype(int)
    genes["tss"] = genes["start"].where(genes["strand"].eq("+"), genes["end"])

    gene_index: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for row in genes.itertuples(index=False):
        gene_index[str(row.seqnames)].append((int(row.tss), str(row.gene_name)))
    for chromosome in gene_index:
        gene_index[chromosome].sort(key=lambda item: item[0])
    return gene_index


def nearby_genes(
    gene_index: dict[str, list[tuple[int, str]]],
    chromosome: str,
    start: int,
    end: int,
    window: int,
) -> str:
    entries = gene_index.get(chromosome, [])
    if not entries:
        return "."

    positions = [entry[0] for entry in entries]
    left = bisect_left(positions, max(0, start - window))
    right = bisect_right(positions, end + window)
    names = list(dict.fromkeys(entry[1] for entry in entries[left:right]))
    return ",".join(names) if names else "."


def load_loops(path: Path) -> pd.DataFrame:
    loops = pd.read_csv(path, sep="\t", comment="#", header=None)
    if loops.shape[1] < 6:
        raise ValueError("The loop BEDPE file must contain at least six columns.")
    loops = loops.iloc[:, :6].copy()
    loops.columns = ["chr1", "x1", "x2", "chr2", "y1", "y2"]
    for column in ["x1", "x2", "y1", "y2"]:
        loops[column] = pd.to_numeric(loops[column], errors="raise").astype(int)
    return loops


def annotate(loops: pd.DataFrame, gene_index, window: int) -> pd.DataFrame:
    annotated = loops.copy()
    annotated["anchor1_genes"] = [
        nearby_genes(gene_index, row.chr1, row.x1, row.x2, window)
        for row in loops.itertuples(index=False)
    ]
    annotated["anchor2_genes"] = [
        nearby_genes(gene_index, row.chr2, row.y1, row.y2, window)
        for row in loops.itertuples(index=False)
    ]
    return annotated


def main() -> None:
    args = parse_args()
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    gene_index = load_gene_tss(args.genes)
    loops = load_loops(args.loops)

    targeted = annotate(loops, gene_index, args.targeted_window)
    associated = annotate(loops, gene_index, args.associated_window)
    targeted.to_csv(
        args.output_prefix.with_suffix(".targeted_genes.tsv"), sep="\t", index=False
    )
    associated.to_csv(
        args.output_prefix.with_suffix(".associated_genes.tsv"), sep="\t", index=False
    )


if __name__ == "__main__":
    main()
