#!/usr/bin/env python3
"""Rebuild ATAC and H3K27ac chord plots after HiNT CNV masking.

Candidate gene--peak pairs are filtered when either endpoint overlaps the
100-kb NSCLC HiNT relative-CNV mask. Hi-C contact extraction, interaction
ranking, and plotting retain the original modality-specific implementations.
"""

from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNNERS = {
    "ATAC": (
        HERE / "atac/1.analysis/3.atac_hic_rnaseq/1.circos/"
        "0.run_HiNT_CN_neutral_circos.py"
    ),
    "H3K27ac": (
        HERE / "H3K27ac/1.analysis/3.h3k27ac_hic_rnaseq/1.circos/"
        "0.run_HiNT_CN_neutral_circos.py"
    ),
}


def load_runner(name: str, path: Path):
    specification = importlib.util.spec_from_file_location(name, path)
    if specification is None or specification.loader is None:
        raise ImportError(f"Cannot import {path}")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dataset",
        choices=["ATAC", "H3K27ac", "all"],
        default="all",
    )
    arguments = parser.parse_args()

    datasets = list(RUNNERS) if arguments.dataset == "all" else [arguments.dataset]
    for dataset in datasets:
        print(f"Running HiNT CN-neutral {dataset} chord analysis")
        runner = load_runner(f"hint_circos_{dataset}", RUNNERS[dataset])
        runner.main()


if __name__ == "__main__":
    main()
