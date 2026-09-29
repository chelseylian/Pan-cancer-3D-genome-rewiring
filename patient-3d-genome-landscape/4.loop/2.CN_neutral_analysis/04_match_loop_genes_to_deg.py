#!/usr/bin/env python3
"""Match genes linked to CN-neutral loops against a differential-expression table."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--loop-gene-table", type=Path, required=True)
    parser.add_argument("--deg-table", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--deg-gene-column", default="external_gene_name")
    return parser.parse_args()


def extract_genes(table: pd.DataFrame) -> set[str]:
    columns = [
        column for column in ["anchor1_genes", "anchor2_genes"] if column in table
    ]
    if not columns:
        raise ValueError("No anchor gene columns were found in the loop annotation.")

    genes: set[str] = set()
    for column in columns:
        for value in table[column].dropna().astype(str):
            if value == ".":
                continue
            genes.update(gene.strip() for gene in value.split(",") if gene.strip())
    return genes


def main() -> None:
    args = parse_args()
    loop_genes = pd.read_csv(args.loop_gene_table, sep="\t")
    deg = pd.read_csv(args.deg_table)
    if args.deg_gene_column not in deg.columns:
        raise ValueError(f"DEG gene column not found: {args.deg_gene_column}")

    genes = extract_genes(loop_genes)
    matched = deg.loc[deg[args.deg_gene_column].astype(str).isin(genes)].copy()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    matched.to_csv(args.output, index=False)
    print(f"Loop-associated genes: {len(genes)}")
    print(f"Matched differential genes: {len(matched)}")


if __name__ == "__main__":
    main()
