"""Shared paths and settings for the cell-line HiNT-CNV workflow."""

from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
DATA_ROOT = REPOSITORY_ROOT / "data/pan_cancer_hic_analysis/pan_cancer_cell_line"
LOOP_ROOT = DATA_ROOT / "0.analysis/3.loop"
HIC_ROOT = DATA_ROOT / "hic"
RESULT_ROOT = REPOSITORY_ROOT / "output/4.loop/HiNT_CNV"
REFERENCE_ROOT = REPOSITORY_ROOT / "reference"
SOFTWARE_ROOT = REPOSITORY_ROOT / "software"

RESOLUTION = 100_000
GENOME_BUILD = "hg19"
HINT_LOG2_RATIO_CUTOFF = 0.3
EXPECTED_HIC_FILES = 45
