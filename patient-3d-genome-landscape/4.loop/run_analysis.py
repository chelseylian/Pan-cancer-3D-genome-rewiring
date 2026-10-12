#!/usr/bin/env python3
"""Run the seven current figure analyses after HiNT CNV filtering."""

import argparse
from pathlib import Path
import subprocess
import sys

from workflow_paths import RESULT_ROOT, REPOSITORY_ROOT

SCRIPTS = (
    "01_loop_length.py",
    "02_loop_intensity.py",
    "03_aml_liftover.py",
    "04_anchor_CDS_regions.py",
    "05_direct_loop_biotypes.py",
    "06_loop_similarity_hg19.py",
    "07_cell_cycle_correlations.py",
    "08_plot_cell_cycle_grouped_heatmap.py",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--start",
        type=int,
        choices=range(1, 9),
        default=1,
        help="First numbered analysis to run (1–8).",
    )
    parser.add_argument("--stop", type=int, choices=range(1, 9), default=8)
    parser.add_argument(
        "--dry-run", action="store_true", help="Print commands without running them."
    )
    args = parser.parse_args()
    if args.start > args.stop:
        parser.error("--start must not exceed --stop")
    if not args.dry_run:
        for cancer in ("NSCLC", "BRCA", "LAML"):
            folder = RESULT_ROOT / "03_CN_neutral_loops" / cancer / "res_100kb"
            for filename in (
                "CN_neutral_differential_loops.bedpe",
                "cancer_level_HiNT_CNV_mask.bed",
            ):
                if not (folder / filename).is_file():
                    raise FileNotFoundError(
                        f"Run CNV filtering first: {folder / filename}"
                    )
    for script in SCRIPTS[args.start - 1 : args.stop]:
        path = Path(__file__).resolve().parent / "2.CN_neutral_analysis" / script
        print(f"python {path.relative_to(REPOSITORY_ROOT)}", flush=True)
        if not args.dry_run:
            subprocess.run([sys.executable, str(path)], cwd=REPOSITORY_ROOT, check=True)


if __name__ == "__main__":
    main()
